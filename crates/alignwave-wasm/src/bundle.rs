//! Bundles and plots in the browser: [`build_bundle`] writes the same
//! `.awb` as the CLI (core's `write_pairwise_bundle_pairs` /
//! `write_msa_bundle` into the in-memory `BundleBuilder`), [`open_bundle`]
//! reads one, [`render_plot`] draws one figure with the core plot
//! functions.

use std::collections::{BTreeMap, HashMap};
use std::rc::Rc;

use alignwave_core::bundle::{
    write_msa_bundle, write_pairwise_bundle_pairs, Bundle, BundleOptions, Environment, PairResults,
    RunStore, RunStores,
};
use alignwave_core::io::{read_tile_with_meta, TileMeta};
use alignwave_core::plots::{
    builder_comparison, conservation_track, dendrogram, dp_heatmap, gap_grid_surface,
    identity_heatmap, lod_mosaic, refine_trace, PlotFormat,
};
use alignwave_core::{from_units, AwError, CheckpointStore, MemStore, Mode, Result, SeqRecord};
use js_sys::{Function, Map};
use serde::Deserialize;
use serde_json::json;
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;

use crate::convert::{bytes_of, err, from_js, get, invalid, set, to_js, with_fetch, WarningIn};
use crate::job::{with_job, ResultEntry};
use crate::registry::{self, Entry};
use crate::tile::FetchStore;

type JsResult<T> = std::result::Result<T, JsError>;

#[derive(Deserialize)]
struct BundleRequest {
    results: Vec<u32>,
    #[serde(default)]
    created_utc: String,
    #[serde(default)]
    command: String,
    #[serde(default)]
    png: bool,
    #[serde(default)]
    no_inputs: bool,
    #[serde(default)]
    bundle_name: String,
    #[serde(default)]
    timings_ms: BTreeMap<String, u64>,
    /// Required (pass `[]` for none): the `parse_inputs` warnings of the
    /// inputs, which must reach the manifest.
    input_warnings: Vec<WarningIn>,
    /// The manifest's `environment` (`{cross_origin_isolated, opfs,
    /// workers, simd}`, each optional; `simd` left out is taken from the
    /// results' kernels). Absent: no `environment` in the manifest.
    #[serde(default)]
    environment: Option<Environment>,
}

/// `tiles/<run_id>/t_<ti>_<tj>.bin` -> `(run_id, ti, tj)`.
fn tile_key(k: &str) -> Option<(&str, usize, usize)> {
    let rest = k.strip_prefix("tiles/")?;
    let (run, file) = rest.rsplit_once('/')?;
    let (ti, tj) = file
        .strip_prefix("t_")?
        .strip_suffix(".bin")?
        .split_once('_')?;
    Some((run, ti.parse().ok()?, tj.parse().ok()?))
}

/// Write a result bundle (`.awb` zip bytes) with the CLI's layout
/// (`docs/formats.md`).
///
/// `request`: `{results: [handle, ...], created_utc, command, png?,
/// no_inputs?, bundle_name?, timings_ms?: {stage: ms}, input_warnings:
/// [{code, message}], environment?: {cross_origin_isolated?, opfs?,
/// workers?, simd?}}` (`environment` goes to the manifest as given, a
/// missing `simd` filled from the results' kernels); `input_warnings` is required: the `warnings` that
/// `parse_inputs` returned for these inputs (`[]` if none), each of them
/// with one of core's codes. `results` are handles from `finish_pairwise` /
/// `align_pairwise` (one or more pairwise results, consecutive results of
/// the same pair grouped as the CLI's `--pair-all` does; the options of the
/// first go to the manifest) or exactly one from `msa_finish`.
/// `created_utc` and `command` go to the manifest as given (the module
/// never reads the clock).
///
/// `files`: a `Map<string, Uint8Array>` of
/// - `inputs/<name>`: the input files, in order (hashed into the manifest
///   and, unless `no_inputs`, copied);
/// - `viewer.html`: the self-contained viewer;
/// - `tiles/<run_id>/t_<ti>_<tj>.bin`: the dpbin tiles of each DP run (the
///   OPFS files of `/<job_id>/<run_id>/`), which become the bundle's
///   `dp/<run>/` tiles, heatmaps and matrices. A run without tiles gets the
///   bundle's `dp_tiles_skipped_no_store` warning, as in the CLI.
///
/// Any other key, or a tile of a run id the results do not have, is an
/// error.
#[wasm_bindgen]
pub fn build_bundle(request: JsValue, files: &Map) -> JsResult<Vec<u8>> {
    let run = || -> Result<Vec<u8>> {
        let req: BundleRequest = from_js(request, "bundle request")?;
        if req.results.is_empty() {
            return Err(invalid("bundle request has no results"));
        }
        let entries = req
            .results
            .iter()
            .map(|&h| registry::result(h))
            .collect::<Result<Vec<Rc<ResultEntry>>>>()?;
        let mut input_files = Vec::new();
        let mut viewer = Vec::new();
        let mut tiles: Vec<(String, usize, usize, Vec<u8>)> = Vec::new();
        let mut bad: Option<AwError> = None;
        files.for_each(&mut |v, k| {
            if bad.is_some() {
                return;
            }
            let Some(key) = k.as_string() else {
                bad = Some(invalid("bundle file keys must be strings"));
                return;
            };
            let bytes = match bytes_of(&v, &key) {
                Ok(b) => b,
                Err(e) => {
                    bad = Some(e);
                    return;
                }
            };
            if let Some(name) = key.strip_prefix("inputs/") {
                input_files.push((name.to_string(), bytes));
            } else if key == "viewer.html" {
                viewer = bytes;
            } else if let Some((run, ti, tj)) = tile_key(&key) {
                tiles.push((run.to_string(), ti, tj, bytes));
            } else {
                bad = Some(invalid(format!(
                    "unknown bundle file key '{key}' (inputs/<name>, viewer.html or \
                     tiles/<run_id>/t_<ti>_<tj>.bin)"
                )));
            }
        });
        if let Some(e) = bad {
            return Err(e);
        }
        let bo = BundleOptions {
            png: req.png,
            no_inputs: req.no_inputs,
            created_utc: req.created_utc,
            command: req.command,
            input_files,
            input_warnings: req
                .input_warnings
                .iter()
                .map(WarningIn::to_warning)
                .collect::<Result<Vec<_>>>()?,
            timings_ms: req.timings_ms,
            viewer_html: viewer,
            bundle_name: req.bundle_name,
            environment: req.environment,
        };

        // Every DP run of the results, with its mode and gaps.
        let mut runs: HashMap<String, TileMeta> = HashMap::new();
        for e in &entries {
            match &**e {
                ResultEntry::Pair { result, .. } => {
                    let meta = TileMeta {
                        mode: result.mode,
                        gaps: result.gaps,
                    };
                    runs.insert(result.run_id.clone(), meta);
                    for w in &result.windows {
                        runs.insert(w.run_id.clone(), meta);
                    }
                }
                ResultEntry::Msa { result, .. } => {
                    for s in &result.steps {
                        runs.insert(
                            s.run_id.clone(),
                            TileMeta {
                                mode: Mode::Global,
                                gaps: result.gaps,
                            },
                        );
                    }
                }
            }
        }
        let mut mem: BTreeMap<String, MemStore> = BTreeMap::new();
        for (run, ti, tj, bytes) in tiles {
            let meta = runs
                .get(&run)
                .ok_or_else(|| invalid(format!("tiles of run '{run}', which no result has")))?;
            let (hm, t, r) = read_tile_with_meta(&mut &bytes[..])?;
            if (t.ti, t.tj) != (ti, tj) || hm != *meta {
                return Err(AwError::Store(format!(
                    "tiles/{run}/t_{ti}_{tj}.bin holds tile ({},{}) of {hm:?}; expected ({ti},{tj}) of {meta:?}",
                    t.ti, t.tj
                )));
            }
            mem.entry(run).or_default().put(t, &r)?;
        }
        let mut stores = RunStores::new();
        for (run, s) in &mem {
            stores.insert(run, RunStore::Store(s));
        }
        for e in &entries {
            if let ResultEntry::Pair { stores: own, .. } = &**e {
                for (run, s) in own {
                    if !mem.contains_key(run) {
                        stores.insert(run, RunStore::Store(s.as_ref()));
                    }
                }
            }
        }

        let contents = match &*entries[0] {
            ResultEntry::Msa { opts, result } => {
                if entries.len() != 1 {
                    return Err(invalid("an msa bundle takes exactly one result"));
                }
                write_msa_bundle(result, opts, &stores, &bo)?
            }
            ResultEntry::Pair { opts, .. } => {
                // Consecutive results of the same two records form one pair.
                let mut groups: Vec<(&SeqRecord, &SeqRecord, Vec<alignwave_core::PairwiseResult>)> =
                    Vec::new();
                for e in &entries {
                    let ResultEntry::Pair { a, b, result, .. } = &**e else {
                        return Err(invalid("a bundle cannot mix pairwise and msa results"));
                    };
                    match groups.last_mut() {
                        Some((ga, gb, rs)) if *ga == a && *gb == b => rs.push((**result).clone()),
                        _ => groups.push((a, b, vec![(**result).clone()])),
                    }
                }
                let pairs: Vec<PairResults> = groups
                    .iter()
                    .map(|(a, b, rs)| PairResults { a, b, results: rs })
                    .collect();
                write_pairwise_bundle_pairs(&pairs, opts, &stores, &bo)?
            }
        };
        contents.to_zip()
    };
    run().map_err(err)
}

/// Open `.awb` bytes: `{handle, manifest, files}` (`files`: every entry
/// path). Read entries with [`bundle_file`]; free with `free_job`.
/// `manifest` is what `JSON.parse` makes of the manifest, as for any JS
/// reader of `manifest.json`: integers beyond 2^53 (a u64 seed) are rounded
/// there; `bundle_file(handle, "manifest.json")` has the exact text.
/// Errors: not a zip, no or an unreadable manifest, an unsupported format
/// version.
#[wasm_bindgen]
pub fn open_bundle(bytes: &[u8]) -> JsResult<JsValue> {
    let run = || -> Result<JsValue> {
        let b = Bundle::open(bytes)?;
        let text =
            serde_json::to_string(b.manifest()).map_err(|e| invalid(format!("manifest: {e}")))?;
        let manifest = js_sys::JSON::parse(&text)
            .map_err(|_| invalid("manifest: not JSON the browser can read"))?;
        let files: Vec<String> = b.files().map(str::to_string).collect();
        let h = registry::insert(Entry::Bundle(Rc::new(b)));
        let out = to_js(&json!({"handle": h, "files": files}))?;
        set(&out, "manifest", &manifest);
        Ok(out)
    };
    run().map_err(err)
}

/// The bytes of entry `rel` of an opened bundle (dpbin tiles under
/// `dp/<run>/`, decode them with `decode_tile`).
#[wasm_bindgen]
pub fn bundle_file(handle: u32, rel: &str) -> JsResult<Vec<u8>> {
    registry::bundle(handle)
        .and_then(|b| b.read(rel))
        .map_err(err)
}

fn format_of(s: &str) -> Result<PlotFormat> {
    match s.to_ascii_lowercase().as_str() {
        "pdf" => Ok(PlotFormat::Pdf),
        "svg" => Ok(PlotFormat::Svg),
        "png" => Ok(PlotFormat::Png),
        _ => Err(invalid(format!(
            "unknown plot format '{s}' (pdf, svg or png)"
        ))),
    }
}

/// Render one figure as `format` (`"pdf"`, `"svg"` or `"png"`) with the
/// core plot functions (the bundle's plots, same look).
///
/// `kind` and `data`:
/// - `identity_heatmap`, `dendrogram`, `conservation`, `gap_grid`,
///   `builder_comparison`, `refine_trace`: `{result, title?}` with an
///   `msa_finish` result handle (`gap_grid` needs a gap search);
/// - `dp_heatmap`: `{mosaic, title?}` with a [`crate::mosaic_begin`]
///   handle whose tiles were added (the OPFS path), or `{job, fetch_tile,
///   title?}`, the LOD summaries read synchronously through
///   `fetch_tile(ti, tj)` as in `traceback` (the in-memory path). The job
///   must be traced. Tiles the band skips are blank; any other missing
///   tile is an error naming it.
#[wasm_bindgen]
pub fn render_plot(kind: &str, data: JsValue, format: &str) -> JsResult<Vec<u8>> {
    let run = || -> Result<Vec<u8>> {
        let fmt = format_of(format)?;
        let fmts = [fmt];
        let title = get(&data, "title").as_string();
        let t = |d: &str| title.clone().unwrap_or_else(|| d.to_string());
        let set = if kind == "dp_heatmap" {
            let heat = |j: &crate::job::Job, mosaic: &alignwave_core::plots::LodMosaic| {
                let path = j.path.as_ref().ok_or_else(|| {
                    invalid(format!(
                        "job of {} has no path yet: run the traceback first",
                        j.run_id
                    ))
                })?;
                dp_heatmap(
                    mosaic,
                    path,
                    j.mode,
                    &t(&format!("DP matrix ({})", j.run_id)),
                    &fmts,
                )
            };
            if let Some(h) = get(&data, "mosaic").as_f64() {
                crate::walk::assemble(h as u32, heat)?
            } else {
                let job = get(&data, "job")
                    .as_f64()
                    .ok_or_else(|| invalid("dp_heatmap needs {mosaic} or {job, fetch_tile}"))?
                    as u32;
                let fetch: Function = get(&data, "fetch_tile")
                    .dyn_into()
                    .map_err(|_| invalid("dp_heatmap with {job} needs a fetch_tile function"))?;
                with_job(job, |j| {
                    let _guard = with_fetch(fetch);
                    let store = FetchStore::new(j.grid, j.meta());
                    let mosaic =
                        lod_mosaic(&store as &dyn CheckpointStore, j.grid, j.mask.as_ref())?;
                    heat(j, &mosaic)
                })?
            }
        } else {
            let h = get(&data, "result")
                .as_f64()
                .ok_or_else(|| invalid(format!("{kind} needs {{result}}")))?
                as u32;
            let e = registry::result(h)?;
            let ResultEntry::Msa { result: r, .. } = &*e else {
                return Err(invalid(format!("{kind} needs an msa result")));
            };
            match kind {
                "identity_heatmap" => identity_heatmap(r, &t("Percent identity"), &fmts)?,
                "dendrogram" => dendrogram(r, &t("Guide tree"), &fmts)?,
                "conservation" => {
                    conservation_track(&r.conservation, &t("Column conservation"), &fmts)?
                }
                "gap_grid" => {
                    let g = r
                        .grid
                        .as_ref()
                        .ok_or_else(|| invalid("this msa ran no gap search (no gap grid)"))?;
                    let d = format!(
                        "Gap-penalty grid search (SP under reference gaps {} / {})",
                        from_units(g.ref_gaps.open as i64),
                        from_units(g.ref_gaps.extend as i64)
                    );
                    gap_grid_surface(g, &t(&d), &fmts)?
                }
                "builder_comparison" => {
                    builder_comparison(&r.builder_scores, r.chosen, &t("MSA builders"), &fmts)?
                }
                "refine_trace" => refine_trace(&r.refine_trace, &t("Refinement"), &fmts)?,
                _ => {
                    return Err(invalid(format!(
                        "unknown plot kind '{kind}' (dp_heatmap, identity_heatmap, dendrogram, \
                         conservation, gap_grid, builder_comparison, refine_trace)"
                    )))
                }
            }
        };
        set.files
            .into_iter()
            .next()
            .map(|(_, b)| b)
            .ok_or_else(|| AwError::Plot("no file rendered".into()))
    };
    run().map_err(err)
}
