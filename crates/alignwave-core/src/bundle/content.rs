//! Assembling the files of a pairwise or MSA bundle (spec §7; the path
//! list is in `docs/formats.md`, "Result bundle").

use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;
use std::path::PathBuf;

use serde_json::json;

use super::manifest::{InputEntry, Manifest, ManifestWarning, RunEntry};
use super::writer::{store_tiles, tile_files, RunDirs};
use super::{
    check_rel, run_dir, run_path, safe_name, BundleContents, BundleOptions, RunStore, RunStores,
    Source, MANIFEST, VIEWER,
};
use crate::align::{PairwiseOptions, PairwiseResult};
use crate::analysis::{
    compare_methods, conserved_blocks, residue_support, substitution_counts, Block, SupportRow,
};
use crate::dp::{
    assemble_h, run_forward, traceback_chars, CellScorer, CheckpointStore, DirStore, DpProblem,
    ForwardSummary, LcsScorer, MemStore, Mode, ResidueScorer, TileGrid, TileMask,
    FULL_MATRIX_MAX_CELLS,
};
use crate::io::dpbin::TileMeta;
use crate::io::{
    write_clustal, write_fasta_aln, write_full_matrix_tsv, write_newick, write_pair_plain,
    write_pair_stats_json, write_stockholm, write_submission_xml, write_traceback_tsv,
    write_tsv_matrix, SubmissionInfo,
};
use crate::msa::{replay_merges, MergeStep, MsaDp, MsaOptions, MsaResult, Replayed, TreeMethod};
use crate::plots::{
    anchor_segments, blocks_comparison, dp_heatmap, dp_heatmap_anchored, lod_mosaic,
    method_comparison, msa_plots, residue_support_panel, stitched_mosaic, substitution_heatmap,
    LodMosaic, PlotFormat, PlotSet,
};
use crate::{from_units, Alphabet, AnchorPolicy, AwError, NoProgress, Result, SeqRecord, SCALE};

/// `residue_support` window of the bundle's support profiles (the plan's
/// default).
pub const SUPPORT_WINDOW: usize = 5;
/// `conserved_blocks` minimum length and identity of the bundle's block
/// report (the plan's defaults).
pub const BLOCK_MIN_LEN: usize = 5;
pub const BLOCK_MIN_IDENTITY: f64 = 0.8;
/// Line width of the aligned FASTA and block width of the Clustal file.
const MSA_WIDTH: usize = 60;

/// The file list under construction.
#[derive(Default)]
struct Files {
    files: Vec<(String, Source)>,
    seen: BTreeSet<String>,
    runs: RunDirs,
    warnings: Vec<ManifestWarning>,
}

impl Files {
    fn claim(&mut self, rel: &str) -> Result<()> {
        check_rel(rel)?;
        if rel == MANIFEST || rel == VIEWER || !self.seen.insert(rel.to_string()) {
            return Err(AwError::InvalidInput(format!(
                "bundle path '{rel}' produced twice"
            )));
        }
        Ok(())
    }

    fn add(&mut self, rel: String, bytes: Vec<u8>) -> Result<()> {
        self.claim(&rel)?;
        self.files.push((rel, Source::Bytes(bytes)));
        Ok(())
    }

    fn add_file(&mut self, rel: String, path: PathBuf) -> Result<()> {
        self.claim(&rel)?;
        self.files.push((rel, Source::File(path)));
        Ok(())
    }

    fn text(&mut self, rel: String, f: impl FnOnce(&mut dyn Write) -> Result<()>) -> Result<()> {
        let mut out = Vec::new();
        f(&mut out)?;
        self.add(rel, out)
    }

    fn plots(&mut self, set: PlotSet) -> Result<()> {
        for (p, b) in set.files {
            self.add(p, b)?;
        }
        Ok(())
    }

    fn warn(&mut self, code: &str, message: String, run_id: Option<&str>) {
        self.warnings.push(ManifestWarning {
            code: code.into(),
            message,
            run_id: run_id.map(str::to_string),
        });
    }

    /// The `dp/<dir>/` tiles of one run.
    fn tiles(&mut self, dir: &str, store: &RunStore, grid: TileGrid, meta: TileMeta) -> Result<()> {
        match store {
            RunStore::Dir(root) => {
                for (name, path) in tile_files(root)? {
                    self.add_file(format!("dp/{dir}/{name}"), path)?;
                }
            }
            RunStore::Store(s) => {
                for (name, bytes) in store_tiles(*s, grid, meta)? {
                    self.add(format!("dp/{dir}/{name}"), bytes)?;
                }
            }
        }
        Ok(())
    }
}

/// A [`RunStore`] opened as a [`CheckpointStore`].
enum Opened<'s> {
    Borrowed(&'s dyn CheckpointStore),
    Dir(DirStore),
}

impl Opened<'_> {
    fn get(&self) -> &dyn CheckpointStore {
        match self {
            Opened::Borrowed(s) => *s,
            Opened::Dir(d) => d,
        }
    }
}

fn open_store<'s>(s: &'s RunStore<'_>) -> Result<Opened<'s>> {
    match s {
        RunStore::Store(s) => Ok(Opened::Borrowed(*s)),
        RunStore::Dir(root) => {
            if !root.is_dir() {
                return Err(AwError::Store(format!(
                    "run directory {} does not exist",
                    root.display()
                )));
            }
            Ok(Opened::Dir(DirStore::new(root.clone())?))
        }
    }
}

fn formats(png: bool) -> Vec<PlotFormat> {
    let mut f = vec![PlotFormat::Pdf, PlotFormat::Svg];
    if png {
        f.push(PlotFormat::Png);
    }
    f
}

/// `plots/<name>.<ext>` -> `plots/<name>_<suffix>.<ext>`: one file per
/// result for the per-result plots.
fn suffixed(set: PlotSet, suffix: &str) -> PlotSet {
    PlotSet {
        files: set
            .files
            .into_iter()
            .map(|(p, b)| match p.rsplit_once('.') {
                Some((stem, ext)) => (format!("{stem}_{suffix}.{ext}"), b),
                None => (format!("{p}_{suffix}"), b),
            })
            .collect(),
    }
}

fn json_bytes(v: &serde_json::Value) -> Result<Vec<u8>> {
    let mut out = serde_json::to_vec_pretty(v)
        .map_err(|e| AwError::Io(std::io::Error::other(e.to_string())))?;
    out.push(b'\n');
    Ok(out)
}

/// Manifest inputs, and `inputs/` unless `no_inputs`.
fn inputs(f: &mut Files, bo: &BundleOptions) -> Result<Vec<InputEntry>> {
    let mut entries = Vec::with_capacity(bo.input_files.len());
    let mut names: BTreeMap<String, String> = BTreeMap::new();
    for (name, bytes) in &bo.input_files {
        entries.push(InputEntry::from_bytes(name, bytes)?);
        if bo.no_inputs {
            continue;
        }
        let base = name.rsplit(['/', '\\']).next().unwrap_or(name);
        let safe = safe_name(base);
        if let Some(prev) = names.insert(safe.clone(), name.clone()) {
            return Err(AwError::InvalidInput(format!(
                "input files '{prev}' and '{name}' collide: both map to inputs/{safe}"
            )));
        }
        f.add(format!("inputs/{safe}"), bytes.clone())?;
    }
    for w in &bo.input_warnings {
        f.warnings.push(ManifestWarning::from_warning(w, None));
    }
    Ok(entries)
}

fn contents(f: Files, mut manifest: Manifest, bo: &BundleOptions) -> BundleContents {
    manifest.warnings = f.warnings;
    manifest.timings_ms = bo.timings_ms.clone();
    manifest.environment = bo.environment.clone().map(|mut env| {
        if env.simd.is_none() {
            env.simd = Some(
                manifest
                    .kernel
                    .split(',')
                    .any(|k| !k.is_empty() && k != "scalar"),
            );
        }
        env
    });
    BundleContents {
        files: f.files,
        viewer_html: bo.viewer_html.clone(),
        manifest,
    }
}

fn anchoring_name(a: AnchorPolicy) -> &'static str {
    match a {
        AnchorPolicy::Auto => "auto",
        AnchorPolicy::Off => "off",
        AnchorPolicy::Force => "force",
    }
}

fn alphabet_name(a: Alphabet) -> &'static str {
    match a {
        Alphabet::Dna => "dna",
        Alphabet::Rna => "rna",
        Alphabet::Protein => "protein",
    }
}

fn tree_name(t: TreeMethod) -> &'static str {
    match t {
        TreeMethod::Upgma => "upgma",
        TreeMethod::Nj => "nj",
    }
}

fn is_anchored(r: &PairwiseResult) -> bool {
    !r.windows.is_empty() || r.warnings.iter().any(|w| w.code == "anchored_alignment")
}

/// A residue byte for a TSV cell: itself when printable ASCII, else `0x..`.
fn residue(b: u8) -> String {
    if b.is_ascii_graphic() {
        char::from(b).to_string()
    } else {
        format!("0x{b:02x}")
    }
}

fn support_tsv(rows: &[SupportRow]) -> Vec<u8> {
    let mut s = String::from(
        "a_pos\tdp_score\tlocal_support\tin_strong_block\tgap_distance\tgap_proximity\n",
    );
    for r in rows {
        let gd = if r.gap_distance == usize::MAX {
            "NA".to_string()
        } else {
            r.gap_distance.to_string()
        };
        s.push_str(&format!(
            "{}\t{}\t{}\t{}\t{gd}\t{}\n",
            r.a_pos, r.dp_score, r.local_support, r.in_strong_block, r.gap_proximity
        ));
    }
    s.into_bytes()
}

/// Assemble the bundle of one pair aligned in one or more modes (a
/// `--mode all` run gives four results). Writes nothing: the returned
/// [`BundleContents`] goes to [`BundleContents::to_zip`],
/// [`BundleContents::write_bundle`] or [`super::write_outdir`].
///
/// Arguments: `results` of `a` vs `b`, in the order to report them;
/// `opts` the options they ran with (matrix and tile; mode, gaps and
/// kernel come from each result); `stores` the checkpoint store of each
/// run id that kept one (a result's `run_id`, or its windows' run ids for
/// an anchored result); `bo` the bundle options.
///
/// Files, `<id>` being each result's run directory name ([`super::run_path`]):
///
/// - `inputs/<name>` per input file, unless `bo.no_inputs`.
/// - `alignment/<id>.fasta`: [`write_pair_plain`] with width 0 (upstream's
///   one line per row); `alignment/<id>.stats.json`:
///   [`write_pair_stats_json`]; `alignment/stats.tsv`: one row per result.
/// - `dp/<id>/t_<ti>_<tj>.awdp`: the run's tiles (and `dp/<window id>/`
///   for each window of an anchored run), when `stores` has them. With
///   `opts.playback` (the tiles were asked for), a run or window without
///   one gets warning `dp_tiles_skipped_no_store`; without playback there
///   are no tiles and no warning.
/// - `dp/<id>/h.tsv` ([`write_full_matrix_tsv`], via [`assemble_h`]) and
///   `dp/<id>/traceback.tsv` ([`write_traceback_tsv`], via
///   [`traceback_chars`]) for a non-anchored result with
///   `(m + 1)(n + 1) <= 4e6`. They are recomputed from the run's store, or,
///   without one (playback off), from a forward pass into a [`MemStore`]
///   with the result's mode, gaps and kernel. Otherwise warning
///   `full_matrix_skipped`.
/// - Per result, `<id>` as suffix: `plots/dp_heatmap_<mode>_<id>.*`
///   ([`lod_mosaic`] + [`dp_heatmap`], from the same store; for an
///   anchored result [`stitched_mosaic`] of its windows' stores +
///   [`dp_heatmap_anchored`] with the [`anchor_segments`], windows without
///   a store left blank; results with no store that are too large to
///   recompute, and anchored results without any window store, get
///   `dp_heatmap_skipped_no_store`),
///   `plots/residue_support_<id>.*` and `plots/substitution_heatmap_<id>.*`.
///   Over all results: `plots/blocks_comparison.*` and
///   `plots/method_comparison.*`. PDF and SVG, plus PNG with `bo.png`.
/// - `report/<id>.support.tsv` ([`residue_support`], window
///   [`SUPPORT_WINDOW`], with the same store), `report/<id>.substitution.tsv`,
///   `report/conserved_blocks.tsv` ([`conserved_blocks`] with
///   [`BLOCK_MIN_LEN`], [`BLOCK_MIN_IDENTITY`]), `report/summary.json`.
/// - `manifest.json`, `viewer.html` (`bo.viewer_html`).
///
/// Errors: `InvalidInput` for no results, a result whose path does not fit
/// `a` x `b`, duplicate run ids or run ids that collide after sanitising
/// (every per-result path carries the run directory, so nothing else can
/// collide) and input-name collisions; store, analysis and plot errors
/// unchanged.
pub fn write_pairwise_bundle(
    results: &[PairwiseResult],
    a: &SeqRecord,
    b: &SeqRecord,
    opts: &PairwiseOptions,
    stores: &RunStores,
    bo: &BundleOptions,
) -> Result<BundleContents> {
    write_pairwise_bundle_pairs(&[PairResults { a, b, results }], opts, stores, bo)
}

/// The results of one pair `a` vs `b` (see [`write_pairwise_bundle_pairs`]).
#[derive(Debug, Clone, Copy)]
pub struct PairResults<'r> {
    pub a: &'r SeqRecord,
    pub b: &'r SeqRecord,
    pub results: &'r [PairwiseResult],
}

/// [`write_pairwise_bundle`] for several pairs in one bundle (the CLI's
/// `--pair-all`). Every result keeps its own files exactly as for one pair;
/// run ids must be distinct over all pairs. With one pair the bundle is
/// byte-for-byte that of [`write_pairwise_bundle`]. With more than one:
///
/// - `report/summary.json` has `"pairs"` (`[{"a": {id, length}, "b": {id,
///   length}}, ...]`) in place of `"a"` and `"b"`, and each result entry
///   carries `"a"` and `"b"` (the ids).
/// - Manifest `options` has `"pairs"` (`[[a id, b id], ...]`) in place of
///   `"a"` and `"b"`.
/// - `plots/blocks_comparison.*` and `plots/method_comparison.*` label each
///   result by its run id instead of its mode.
///
/// Errors: as [`write_pairwise_bundle`]; no pairs or no results at all is
/// `InvalidInput`.
pub fn write_pairwise_bundle_pairs(
    pairs: &[PairResults<'_>],
    opts: &PairwiseOptions,
    stores: &RunStores,
    bo: &BundleOptions,
) -> Result<BundleContents> {
    let items: Vec<(&SeqRecord, &SeqRecord, &PairwiseResult)> = pairs
        .iter()
        .flat_map(|p| p.results.iter().map(move |r| (p.a, p.b, r)))
        .collect();
    if items.is_empty() {
        return Err(AwError::InvalidInput(
            "pairwise bundle needs at least one result".into(),
        ));
    }
    let multi = pairs.len() > 1;
    let mut f = Files::default();
    let mut man = Manifest::new(&bo.command, &bo.created_utc);
    man.inputs = inputs(&mut f, bo)?;

    for &(a, b, r) in &items {
        let (m, n) = (a.seq.len(), b.seq.len());
        if r.path.end.0 > m || r.path.end.1 > n {
            return Err(AwError::InvalidInput(format!(
                "result '{}' ends at {:?}, outside {m} x {n}",
                r.run_id, r.path.end
            )));
        }
        f.runs.register(&r.run_id)?;
        let mode = r.mode.name().to_string();
        man.runs.push(RunEntry {
            run_id: r.run_id.clone(),
            kind: "pair".into(),
            m,
            n,
            tile: opts.tile,
            mode: mode.clone(),
        });
        for w in &r.windows {
            f.runs.register(&w.run_id)?;
            man.runs.push(RunEntry {
                run_id: w.run_id.clone(),
                kind: "window".into(),
                m: w.grid.m,
                n: w.grid.n,
                tile: w.grid.tile,
                mode: mode.clone(),
            });
        }
        for w in &r.warnings {
            f.warnings
                .push(ManifestWarning::from_warning(w, Some(&r.run_id)));
        }
    }

    let fmts = formats(bo.png);
    let mut stats = String::from(
        "run_id\tmode\tscore\tlength\tidentities\tsimilarities\tgaps\tgap_opens\tidentity_pct\tsimilarity_pct\n",
    );
    let mut blocks_tsv = String::from("run_id\tmode\ta_start\tb_start\tlen\tidentity\n");
    let mut block_sets: Vec<(&str, Vec<Block>)> = Vec::new();
    let mut summary = Vec::new();

    for &(a, b, r) in &items {
        let (m, n) = (a.seq.len(), b.seq.len());
        let grid = TileGrid {
            m,
            n,
            tile: opts.tile,
        };
        let id = r.run_id.as_str();
        let dir = run_dir(id);
        let mode = r.mode.name();
        let meta = TileMeta {
            mode: r.mode,
            gaps: r.gaps,
        };
        let anchored = is_anchored(r);
        if let Some(s) = stores.get(id) {
            f.tiles(&dir, s, grid, meta)?;
        }
        for w in &r.windows {
            if let Some(s) = stores.get(&w.run_id) {
                f.tiles(&run_dir(&w.run_id), s, w.grid, meta)?;
            }
        }

        f.text(format!("alignment/{dir}.fasta"), |w| {
            write_pair_plain(r, (&a.id, &b.id), w, 0)
        })?;
        f.text(format!("alignment/{dir}.stats.json"), |w| {
            write_pair_stats_json(r, w)
        })?;
        let st = &r.stats;
        stats.push_str(&format!(
            "{id}\t{mode}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            r.score,
            st.length,
            st.identities,
            st.similarities,
            st.gaps,
            st.gap_opens,
            st.identity_pct,
            st.similarity_pct
        ));

        let small = (m + 1)
            .checked_mul(n + 1)
            .is_some_and(|c| c <= FULL_MATRIX_MAX_CELLS);
        let (ls, rs);
        let scorer: &dyn CellScorer = if r.mode == Mode::Lcs {
            ls = LcsScorer::new(&a.seq, &b.seq);
            &ls
        } else {
            rs = ResidueScorer::new(&a.seq, &b.seq, &opts.matrix);
            &rs
        };
        let p = DpProblem {
            mode: r.mode,
            gaps: r.gaps,
            scorer,
            kernel: r.kernel,
        };
        // The store the matrices, the heatmap and the support profile read:
        // the run's own, or (small runs without one) a forward pass into a
        // MemStore. Anchored results have no single grid: none.
        let given = match stores.get(id) {
            Some(s) if !anchored => Some(open_store(s)?),
            _ => None,
        };
        let mem = MemStore::new();
        let (store, summary_fw): (Option<&dyn CheckpointStore>, Option<ForwardSummary>) =
            if anchored {
                (None, None)
            } else if let Some(o) = &given {
                let s = ForwardSummary {
                    score: (r.score * SCALE as f64).round() as i32,
                    end: r.path.end,
                    grid,
                    kernel: r.kernel,
                };
                (Some(o.get()), Some(s))
            } else if small {
                let s = run_forward(&p, grid, &mem, &NoProgress)?;
                (Some(&mem), Some(s))
            } else {
                (None, None)
            };
        if opts.playback && !anchored && given.is_none() {
            f.warn(
                "dp_tiles_skipped_no_store",
                format!("{id}: no checkpoint store; no dp/{dir}/ tiles"),
                Some(id),
            );
        }
        for w in &r.windows {
            if opts.playback && stores.get(&w.run_id).is_none() {
                f.warn(
                    "dp_tiles_skipped_no_store",
                    format!(
                        "{}: no checkpoint store; no {}/ tiles",
                        w.run_id,
                        run_path(&w.run_id)
                    ),
                    Some(&w.run_id),
                );
            }
        }

        match (store, &summary_fw) {
            _ if anchored => f.warn(
                "full_matrix_skipped",
                format!("{id}: anchored alignment has no single DP matrix; no dp/{dir}/h.tsv"),
                Some(id),
            ),
            (Some(st), Some(sum)) if small => {
                let h = assemble_h(&p, sum, st)?;
                f.text(format!("dp/{dir}/h.tsv"), |w| write_full_matrix_tsv(&h, w))?;
                let tb = traceback_chars(&p, sum, st)?;
                f.text(format!("dp/{dir}/traceback.tsv"), |w| {
                    write_traceback_tsv(&tb, w)
                })?;
            }
            _ => f.warn(
                "full_matrix_skipped",
                format!(
                    "{id}: the {} x {} matrix exceeds the {FULL_MATRIX_MAX_CELLS}-cell limit of the text export",
                    m + 1,
                    n + 1
                ),
                Some(id),
            ),
        }

        match store {
            _ if anchored => {
                let opened: Vec<Option<Opened>> = r
                    .windows
                    .iter()
                    .map(|w| stores.get(&w.run_id).map(open_store).transpose())
                    .collect::<Result<_>>()?;
                if opened.iter().all(Option::is_none) {
                    f.warn(
                        "dp_heatmap_skipped_no_store",
                        format!("{id}: anchored alignment without window stores; no DP heatmap"),
                        Some(id),
                    );
                } else {
                    let refs: Vec<Option<&dyn CheckpointStore>> =
                        opened.iter().map(|o| o.as_ref().map(Opened::get)).collect();
                    let mosaic = stitched_mosaic(m, n, &r.windows, &refs)?;
                    let anchors = anchor_segments(&r.path, &r.windows);
                    f.plots(suffixed(
                        dp_heatmap_anchored(
                            &mosaic,
                            &r.path,
                            &anchors,
                            r.mode,
                            &format!("DP matrix ({id})"),
                            &fmts,
                        )?,
                        &dir,
                    ))?;
                }
            }
            None => f.warn(
                "dp_heatmap_skipped_no_store",
                format!("{id}: no checkpoint store and too large to recompute; no DP heatmap"),
                Some(id),
            ),
            Some(st) => {
                let mosaic = lod_mosaic(st, grid, None)?;
                f.plots(suffixed(
                    dp_heatmap(
                        &mosaic,
                        &r.path,
                        r.mode,
                        &format!("DP matrix ({id})"),
                        &fmts,
                    )?,
                    &dir,
                ))?;
            }
        }

        let support = residue_support(r, &a.seq, &b.seq, opts, store, SUPPORT_WINDOW)?;
        for w in &support.warnings {
            f.warnings.push(ManifestWarning::from_warning(w, Some(id)));
        }
        f.add(
            format!("report/{dir}.support.tsv"),
            support_tsv(&support.rows),
        )?;
        let subs = substitution_counts(r);
        let mut t = String::from("a\tb\tcount\n");
        for (x, y, c) in &subs {
            t.push_str(&format!("{}\t{}\t{c}\n", residue(*x), residue(*y)));
        }
        f.add(format!("report/{dir}.substitution.tsv"), t.into_bytes())?;
        f.plots(suffixed(
            residue_support_panel(&support.rows, &format!("Residue support ({id})"), &fmts)?,
            &dir,
        ))?;
        f.plots(suffixed(
            substitution_heatmap(&subs, &format!("Substitutions ({id})"), &fmts)?,
            &dir,
        ))?;

        let blocks = conserved_blocks(r, BLOCK_MIN_LEN, BLOCK_MIN_IDENTITY);
        for bl in &blocks {
            blocks_tsv.push_str(&format!(
                "{id}\t{mode}\t{}\t{}\t{}\t{}\n",
                bl.a_start, bl.b_start, bl.len, bl.identity
            ));
        }
        block_sets.push((if multi { id } else { mode }, blocks));

        let mut entry = json!({
            "run_id": id,
            "mode": mode,
            "score": r.score,
            "anchored": anchored,
            "windows": r.windows.len(),
            "path": {
                "start": [r.path.start.0, r.path.start.1],
                "end": [r.path.end.0, r.path.end.1],
                "columns": r.path.ops.len(),
            },
            "stats": {
                "length": st.length,
                "identities": st.identities,
                "similarities": st.similarities,
                "gaps": st.gaps,
                "gap_opens": st.gap_opens,
                "identity_pct": st.identity_pct,
                "similarity_pct": st.similarity_pct,
            },
        });
        if multi {
            entry["a"] = json!(a.id);
            entry["b"] = json!(b.id);
        }
        summary.push(entry);
    }

    f.add("alignment/stats.tsv".into(), stats.into_bytes())?;
    f.add(
        "report/conserved_blocks.tsv".into(),
        blocks_tsv.into_bytes(),
    )?;
    let sets: Vec<(&str, &[Block])> = block_sets.iter().map(|(n, b)| (*n, &b[..])).collect();
    f.plots(blocks_comparison(&sets, "Conserved blocks", &fmts)?)?;
    let mut rows = Vec::new();
    for p in pairs {
        for (row, r) in compare_methods(p.results).into_iter().zip(p.results) {
            rows.push(if multi {
                (r.run_id.clone(), row.1, row.2)
            } else {
                row
            });
        }
    }
    f.plots(method_comparison(&rows, "Alignment methods", &fmts)?)?;
    let side = |s: &SeqRecord| json!({"id": s.id, "length": s.seq.len()});
    let mut sum = json!({
        "kind": "pairwise",
        "score_scale": SCALE,
        "results": summary,
    });
    if multi {
        sum["pairs"] = pairs
            .iter()
            .map(|p| json!({"a": side(p.a), "b": side(p.b)}))
            .collect();
    } else {
        sum["a"] = side(pairs[0].a);
        sum["b"] = side(pairs[0].b);
    }
    f.add("report/summary.json".into(), json_bytes(&sum)?)?;

    let mut kernels: Vec<&str> = Vec::new();
    for &(_, _, r) in &items {
        if !kernels.contains(&r.kernel.name()) {
            kernels.push(r.kernel.name());
        }
    }
    man.kernel = kernels.join(",");
    let mut modes: Vec<&str> = Vec::new();
    for &(_, _, r) in &items {
        if !multi || !modes.contains(&r.mode.name()) {
            modes.push(r.mode.name());
        }
    }
    man.options = json!({
        "kind": "pairwise",
        "modes": modes,
        "matrix": opts.matrix.name,
        "gap_open": from_units(opts.gaps.open as i64),
        "gap_extend": from_units(opts.gaps.extend as i64),
        "tile": opts.tile,
        "kernel": opts.kernel.name(),
        "playback": opts.playback,
        "anchoring": anchoring_name(opts.anchoring),
        "local_hits": opts.local_hits,
        "png": bo.png,
        "no_inputs": bo.no_inputs,
    });
    if multi {
        man.options["pairs"] = pairs.iter().map(|p| json!([p.a.id, p.b.id])).collect();
    } else {
        man.options["a"] = json!(pairs[0].a.id);
        man.options["b"] = json!(pairs[0].b.id);
    }
    Ok(contents(f, man, bo))
}

/// The per-merge DP heatmaps of an MSA bundle (see [`write_msa_bundle`]).
fn merge_heatmaps(
    f: &mut Files,
    r: &MsaResult,
    opts: &MsaOptions,
    stores: &RunStores,
    fmts: &[PlotFormat],
) -> Result<()> {
    let grid_of = |s: &MergeStep| TileGrid {
        m: s.left_len,
        n: s.right_len,
        tile: opts.tile,
    };
    let small = |s: &MergeStep| {
        (s.left_len + 1)
            .checked_mul(s.right_len + 1)
            .is_some_and(|c| c <= FULL_MATRIX_MAX_CELLS)
    };
    // One merge at a time: mosaic, pool and plot, then drop the mosaic.
    // Rendered files (or the warning) are kept by step index and added in
    // step order.
    let render = |s: &MergeStep, mo: &LodMosaic| -> Result<PlotSet> {
        let set = dp_heatmap(
            mo,
            &s.path,
            Mode::Global,
            &format!("DP matrix (merge {})", s.run_id),
            fmts,
        )?;
        let prefix = format!("plots/dp_heatmap_{}", Mode::Global.name());
        let dir = run_dir(&s.run_id);
        Ok(PlotSet {
            files: set
                .files
                .into_iter()
                .map(|(p, b)| {
                    let ext = p.strip_prefix(&prefix).unwrap_or(&p).to_string();
                    (format!("plots/dp_heatmap_merge_{dir}{ext}"), b)
                })
                .collect(),
        })
    };
    let mut done: BTreeMap<usize, std::result::Result<PlotSet, (&str, String)>> = BTreeMap::new();
    for s in &r.steps {
        if let Some(st) = stores.get(&s.run_id) {
            let o = open_store(st)?;
            let grid = grid_of(s);
            let mask = s.band.map(|(lo, hi)| TileMask::band(grid, lo, hi));
            let mo = lod_mosaic(o.get(), grid, mask.as_ref())?;
            done.insert(s.index, Ok(render(s, &mo)?));
        }
    }
    let want = |s: &MergeStep| stores.get(&s.run_id).is_none() && small(s);
    let mismatch = |s: &MergeStep, why: &str| {
        (
            "dp_heatmap_skipped_replay_mismatch",
            format!(
                "{}: recomputing the merge without its store {why}; no DP heatmap",
                s.run_id
            ),
        )
    };
    if r.steps.iter().any(want) {
        let seqs: Vec<SeqRecord> = (0..r.msa.nseq())
            .map(|k| SeqRecord {
                id: r.msa.ids[k].clone(),
                description: String::new(),
                original_header: r.msa.ids[k].clone(),
                seq: r.msa.ungapped(k),
                source_file: String::new(),
            })
            .collect();
        let dp = MsaDp {
            tile: opts.tile,
            kernel: r.kernel,
        };
        let replayed = replay_merges(
            r.chosen,
            &seqs,
            &r.tree,
            &opts.matrix,
            r.gaps,
            dp,
            &r.steps,
            &want,
            &mut |s, rep| {
                let out = match rep {
                    Replayed::Store(st, mask) => Ok(render(s, &lod_mosaic(st, grid_of(s), mask)?)?),
                    Replayed::Mismatch => Err(mismatch(s, "gave another path or score")),
                };
                done.insert(s.index, out);
                Ok(())
            },
        );
        match replayed {
            Ok(()) => {}
            // The steps do not fit the tree and sequences: every wanted
            // step not rendered yet is skipped with the warning.
            Err(AwError::InvalidInput(e)) => {
                for s in r.steps.iter().filter(|s| want(s)) {
                    done.entry(s.index)
                        .or_insert_with(|| Err(mismatch(s, &format!("failed ({e})"))));
                }
            }
            Err(e) => return Err(e),
        }
    }
    for s in &r.steps {
        match done.remove(&s.index) {
            Some(Ok(set)) => f.plots(set)?,
            Some(Err((code, msg))) => f.warn(code, msg, Some(&s.run_id)),
            None => f.warn(
                "dp_heatmap_skipped_large",
                format!(
                    "{}: no checkpoint store and the {} x {} merge exceeds the \
                     {FULL_MATRIX_MAX_CELLS}-cell recompute limit; no DP heatmap",
                    s.run_id,
                    s.left_len + 1,
                    s.right_len + 1
                ),
                Some(&s.run_id),
            ),
        }
    }
    Ok(())
}

/// Assemble the bundle of an MSA run. Writes nothing (see
/// [`write_pairwise_bundle`]).
///
/// Arguments: the result, the options it ran with, the stores of its merge
/// steps (`stores` by [`crate::MergeStep::run_id`]; a run with playback
/// keeps one per merge) and the bundle options.
///
/// Files:
///
/// - `inputs/<name>` per input file, unless `bo.no_inputs`.
/// - `alignment/msa.fasta` (aligned FASTA, 60 columns), `alignment/msa.aln`
///   (Clustal, 60-column blocks), `alignment/msa.sto` (Stockholm with the
///   consensus line).
/// - `tree/guide_tree.nwk`.
/// - `matrices/percent_identity.tsv` (identity x 100) and
///   `matrices/distances.tsv`.
/// - `dp/<step id>/t_<ti>_<tj>.awdp` for every merge with a store (an
///   FFT-banded merge has only its band's tiles).
/// - `plots/`: [`msa_plots`] (PDF and SVG, plus PNG with `bo.png`), and
///   one DP heatmap per merge step, `plots/dp_heatmap_merge_<id>.*`
///   ([`lod_mosaic`] with the merge's band mask, so tiles a banded merge
///   skipped are NaN, + [`dp_heatmap`] with [`crate::MergeStep::path`]).
///   Tiles come from the step's store when `stores` has one; otherwise a
///   merge of `(m + 1)(n + 1) <= 4e6` cells is recomputed into a
///   [`MemStore`] (the chosen builder's merges replayed from the input
///   sequences, the tree and the recorded paths); a larger merge gets
///   warning `dp_heatmap_skipped_large` with its run id. A recompute that
///   does not reproduce the recorded path and score, or steps that do not
///   fit the tree, skip the plot with warning
///   `dp_heatmap_skipped_replay_mismatch` (run id) instead of failing the
///   bundle. One merge's mosaic is held at a time.
/// - `report/consensus.fasta`, `report/conservation.tsv`,
///   `report/builder_scores.tsv`, `report/refine_trace.tsv`,
///   `report/merge_steps.tsv`, `report/gap_grid.tsv` (when the grid search
///   ran: a `#` line naming the reference gaps, then `gap_open`,
///   `gap_extend`, `sp_ref`, `sp_self`; `NA` for skipped points),
///   `report/summary.json` and `report/submission.xml` (filled from this
///   run: `bo.command`, `bo.bundle_name`, the input names, the alphabet
///   and `opts.refine_rounds` as `iterations`).
/// - `manifest.json` (seeds `[opts.seed]`, kernel [`MsaResult::kernel`];
///   with `opts.playback`, warning `dp_tiles_skipped_no_store` per merge
///   without a store; without playback no tiles and no warning),
///   `viewer.html`.
///
/// Errors: an invalid MSA, run-id and input-name collisions
/// (`InvalidInput`); store, writer and plot errors unchanged.
pub fn write_msa_bundle(
    r: &MsaResult,
    opts: &MsaOptions,
    stores: &RunStores,
    bo: &BundleOptions,
) -> Result<BundleContents> {
    r.msa.validate()?;
    let mut f = Files::default();
    let mut man = Manifest::new(&bo.command, &bo.created_utc);
    man.inputs = inputs(&mut f, bo)?;
    for w in &r.warnings {
        f.warnings.push(ManifestWarning::from_warning(w, None));
    }
    let meta = TileMeta {
        mode: Mode::Global,
        gaps: r.gaps,
    };
    for s in &r.steps {
        let dir = f.runs.register(&s.run_id)?;
        man.runs.push(RunEntry {
            run_id: s.run_id.clone(),
            kind: "merge".into(),
            m: s.left_len,
            n: s.right_len,
            tile: opts.tile,
            mode: Mode::Global.name().into(),
        });
        if let Some(st) = stores.get(&s.run_id) {
            let grid = TileGrid {
                m: s.left_len,
                n: s.right_len,
                tile: opts.tile,
            };
            f.tiles(&dir, st, grid, meta)?;
        } else if opts.playback {
            f.warn(
                "dp_tiles_skipped_no_store",
                format!("{}: no checkpoint store; no dp/{dir}/ tiles", s.run_id),
                Some(&s.run_id),
            );
        }
    }

    let msa = &r.msa;
    f.text("alignment/msa.fasta".into(), |w| {
        write_fasta_aln(msa, w, MSA_WIDTH)
    })?;
    f.text("alignment/msa.aln".into(), |w| {
        write_clustal(msa, w, MSA_WIDTH)
    })?;
    f.text("alignment/msa.sto".into(), |w| {
        write_stockholm(msa, &r.consensus, w)
    })?;
    f.text("tree/guide_tree.nwk".into(), |w| write_newick(&r.newick, w))?;
    let pct: Vec<Vec<f64>> = r
        .identity
        .iter()
        .map(|row| row.iter().map(|v| v * 100.0).collect())
        .collect();
    f.text("matrices/percent_identity.tsv".into(), |w| {
        write_tsv_matrix(&msa.ids, &pct, w)
    })?;
    f.text("matrices/distances.tsv".into(), |w| {
        write_tsv_matrix(&msa.ids, &r.distances, w)
    })?;

    let fmts = formats(bo.png);
    f.plots(msa_plots(r, &fmts)?)?;
    merge_heatmaps(&mut f, r, opts, stores, &fmts)?;

    let mut cons = b">consensus\n".to_vec();
    cons.extend_from_slice(&r.consensus);
    cons.push(b'\n');
    f.add("report/consensus.fasta".into(), cons)?;
    let mut t = String::from("column\tidentity\tgap\n");
    for (k, (id, gap)) in r.conservation.iter().enumerate() {
        t.push_str(&format!("{}\t{id}\t{gap}\n", k + 1));
    }
    f.add("report/conservation.tsv".into(), t.into_bytes())?;
    let mut t = String::from("builder\tsp_score\tchosen\n");
    for (bld, sp) in &r.builder_scores {
        t.push_str(&format!(
            "{}\t{}\t{}\n",
            bld.name(),
            from_units(*sp),
            *bld == r.chosen
        ));
    }
    f.add("report/builder_scores.tsv".into(), t.into_bytes())?;
    let mut t = String::from("round\tsp_score\n");
    for (k, sp) in r.refine_trace.iter().enumerate() {
        t.push_str(&format!("{}\t{}\n", k + 1, from_units(*sp)));
    }
    f.add("report/refine_trace.tsv".into(), t.into_bytes())?;
    let mut t = String::from("index\trun_id\tleft\tright\tleft_len\tright_len\tscore\n");
    for s in &r.steps {
        t.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            s.index, s.run_id, s.left, s.right, s.left_len, s.right_len, s.score
        ));
    }
    f.add("report/merge_steps.tsv".into(), t.into_bytes())?;
    if let Some(g) = &r.grid {
        let na = |sp: i64| {
            if sp == i64::MIN {
                "NA".to_string()
            } else {
                from_units(sp).to_string()
            }
        };
        let mut t = format!(
            "# sp_ref: SP under reference gaps open {}, extend {} (selection score); \
             sp_self: SP under the point's own gaps\ngap_open\tgap_extend\tsp_ref\tsp_self\n",
            from_units(g.ref_gaps.open as i64),
            from_units(g.ref_gaps.extend as i64)
        );
        for (k, o) in g.open.iter().enumerate() {
            for (l, e) in g.extend.iter().enumerate() {
                t.push_str(&format!(
                    "{o}\t{e}\t{}\t{}\n",
                    na(g.sp_ref[k][l]),
                    na(g.sp_self[k][l])
                ));
            }
        }
        f.add("report/gap_grid.tsv".into(), t.into_bytes())?;
    }
    let sp_final = r.refine_trace.last().copied().or_else(|| {
        r.builder_scores
            .iter()
            .find(|(b, _)| *b == r.chosen)
            .map(|(_, s)| *s)
    });
    f.add(
        "report/summary.json".into(),
        json_bytes(&json!({
            "kind": "msa",
            "sequences": msa.nseq(),
            "columns": msa.len(),
            "chosen_builder": r.chosen.name(),
            "gap_open": from_units(r.gaps.open as i64),
            "gap_extend": from_units(r.gaps.extend as i64),
            "gap_search_ref_gaps": r.grid.as_ref().map(|g| json!({
                "open": from_units(g.ref_gaps.open as i64),
                "extend": from_units(g.ref_gaps.extend as i64),
            })),
            "sp_score": sp_final.map(from_units),
            "score_scale": SCALE,
            "builder_scores": r.builder_scores.iter()
                .map(|(b, s)| json!({"builder": b.name(), "sp_score": from_units(*s)}))
                .collect::<Vec<_>>(),
            "refine_trace": r.refine_trace.iter().map(|s| from_units(*s)).collect::<Vec<_>>(),
            "merges": r.steps.len(),
        }))?,
    )?;
    let bundle_name = if bo.bundle_name.is_empty() {
        "result.awb"
    } else {
        bo.bundle_name.as_str()
    };
    let info = SubmissionInfo {
        command_line: bo.command.clone(),
        job_id: bundle_name
            .strip_suffix(".awb")
            .unwrap_or(bundle_name)
            .to_string(),
        sequence_file: bo
            .input_files
            .iter()
            .map(|(n, _)| n.as_str())
            .collect::<Vec<_>>()
            .join(","),
        zip: bundle_name.to_string(),
        sequence_type: alphabet_name(opts.alphabet).to_string(),
        iterations: opts.refine_rounds,
    };
    f.text("report/submission.xml".into(), |w| {
        write_submission_xml(&info, w)
    })?;

    man.seeds = vec![opts.seed];
    man.kernel = r.kernel.name().to_string();
    man.options = json!({
        "kind": "msa",
        "alphabet": alphabet_name(opts.alphabet),
        "matrix": opts.matrix.name,
        "gap_open": opts.gaps.map(|g| from_units(g.open as i64)),
        "gap_extend": opts.gaps.map(|g| from_units(g.extend as i64)),
        "gaps_used": {
            "open": from_units(r.gaps.open as i64),
            "extend": from_units(r.gaps.extend as i64),
        },
        "ref_gaps": opts.ref_gaps.map(|g| json!({
            "open": from_units(g.open as i64),
            "extend": from_units(g.extend as i64),
        })),
        "tree": tree_name(opts.tree),
        "builders": opts.builders.iter().map(|b| b.name()).collect::<Vec<_>>(),
        "refine_rounds": opts.refine_rounds,
        "refine_iters": opts.refine_iters,
        "seed": opts.seed,
        "tile": opts.tile,
        "kernel": opts.kernel.name(),
        "playback": opts.playback,
        "png": bo.png,
        "no_inputs": bo.no_inputs,
    });
    Ok(contents(f, man, bo))
}
