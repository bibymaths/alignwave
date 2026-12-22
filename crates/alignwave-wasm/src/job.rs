//! Tile jobs: one tiled DP (a pairwise run or one MSA merge) driven tile by
//! tile from JS.

use std::cell::RefCell;
use std::rc::Rc;
use std::sync::Arc;

use alignwave_core::align::{check_full_range, pairwise_run_id, prepare, Prepared};
use alignwave_core::dp::{left_for_masked, top_for_masked, EndTracker, ForwardSummary};
use alignwave_core::io::TileMeta;
use alignwave_core::msa::{MergeScorer, MsaOptions, MsaResult, RowBonus};
use alignwave_core::{
    align, from_units, traceback_masked, AnchorPolicy, Boundary, CellScorer, CheckpointStore,
    DpProblem, GapModel, KernelKind, MemStore, Mode, Msa, PairwiseOptions, PairwiseResult, Path,
    Result, SeqRecord, TileCells, TileCoords, TileGrid, TileMask, TileResult, MAX_GAP_UNITS,
};
use js_sys::{Function, Int32Array, Object};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use wasm_bindgen::prelude::*;

use crate::convert::{
    err, from_js, gaps_full_json, invalid, matrix_from_spec, parse_kernel, parse_record, path_json,
    set, to_js, warnings_json, with_fetch, with_progress, JsProgress, MatrixSpec, PairOpts,
    RecordIn,
};
use crate::registry::{self, Entry};
use crate::tile::{
    boundary, coords, result_from_js, result_to_js, ArgStore, FetchStore, SeqScorer,
};

type JsResult<T> = std::result::Result<T, JsError>;

/// Gaps in quarter units, exact.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub(crate) struct GapUnits {
    pub open: i32,
    pub extend: i32,
}

/// An MSA as rows of text.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub(crate) struct MsaIn {
    pub ids: Vec<String>,
    pub rows: Vec<String>,
}

impl MsaIn {
    pub(crate) fn from_msa(m: &Msa) -> MsaIn {
        MsaIn {
            ids: m.ids.clone(),
            rows: m
                .rows
                .iter()
                .map(|r| String::from_utf8_lossy(r).into_owned())
                .collect(),
        }
    }

    fn to_msa(&self) -> Msa {
        Msa {
            ids: self.ids.clone(),
            rows: self.rows.iter().map(|r| r.as_bytes().to_vec()).collect(),
        }
    }
}

/// Everything a worker needs to rebuild a job (`job_spec` /
/// `job_from_spec`): plain data, structured-clone safe.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub(crate) enum JobSpec {
    Pairwise {
        a: RecordIn,
        b: RecordIn,
        opts: PairOpts,
    },
    Merge {
        run_id: String,
        a: MsaIn,
        b: MsaIn,
        matrix: MatrixSpec,
        gaps: GapUnits,
        tile: usize,
        kernel: String,
        band: Option<(i64, i64)>,
        bonus: Option<RowBonus>,
    },
}

/// What a pairwise job keeps to build its result.
pub(crate) struct PairCtx {
    pub a: SeqRecord,
    pub b: SeqRecord,
    pub opts: PairwiseOptions,
    pub prep: Prepared,
}

pub(crate) struct Job {
    pub spec: JobSpec,
    pub run_id: String,
    pub mode: Mode,
    pub gaps: GapModel,
    pub grid: TileGrid,
    pub mask: Option<TileMask>,
    /// The resolved kernel every tile runs.
    pub kernel: KernelKind,
    pub scorer: Box<dyn CellScorer>,
    pub end: EndTracker,
    recorded: Vec<bool>,
    n_recorded: usize,
    n_computed: usize,
    pub path: Option<Path>,
    pub pair: Option<PairCtx>,
}

impl Job {
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        spec: JobSpec,
        run_id: String,
        mode: Mode,
        gaps: GapModel,
        grid: TileGrid,
        mask: Option<TileMask>,
        kernel: KernelKind,
        scorer: Box<dyn CellScorer>,
        pair: Option<PairCtx>,
    ) -> Result<Job> {
        if grid.tile == 0 {
            return Err(invalid("tile size must be >= 1"));
        }
        let kernel = kernel.resolve()?;
        let (tr, tc) = (grid.tiles_r(), grid.tiles_c());
        let n_computed = match &mask {
            Some(mk) => mk.computed_count(),
            None => tr * tc,
        };
        Ok(Job {
            spec,
            run_id,
            mode,
            gaps,
            grid,
            end: EndTracker::new(mode, gaps, grid),
            mask,
            kernel,
            scorer,
            recorded: vec![false; tr * tc],
            n_recorded: 0,
            n_computed,
            path: None,
            pair,
        })
    }

    pub(crate) fn meta(&self) -> TileMeta {
        TileMeta {
            mode: self.mode,
            gaps: self.gaps,
        }
    }

    pub(crate) fn problem(&self) -> DpProblem<'_> {
        DpProblem {
            mode: self.mode,
            gaps: self.gaps,
            scorer: self.scorer.as_ref(),
            kernel: self.kernel,
        }
    }

    pub(crate) fn computed(&self, ti: usize, tj: usize) -> bool {
        self.mask.as_ref().is_none_or(|mk| mk.computed(ti, tj))
    }

    fn record(&mut self, t: &TileCoords, r: &TileResult) {
        self.end.add(t, r);
        let k = t.ti * self.grid.tiles_c() + t.tj;
        if !self.recorded[k] {
            self.recorded[k] = true;
            self.n_recorded += 1;
        }
    }

    /// The forward summary once every computed tile is recorded.
    pub(crate) fn summary(&self) -> Result<ForwardSummary> {
        if self.n_recorded < self.n_computed {
            return Err(invalid(format!(
                "{} of {} tiles recorded; compute or record every tile first",
                self.n_recorded, self.n_computed
            )));
        }
        let (score, i, j) = self.end.finish();
        Ok(ForwardSummary {
            score,
            end: (i, j),
            grid: self.grid,
            kernel: self.kernel,
        })
    }

    /// Which neighbour boundaries tile `(ti, tj)` takes: the bottom of the
    /// tile above, the right of the tile to the left, and (below a skipped
    /// tile) the right of the diagonal tile, for its corner.
    fn deps(&self, ti: usize, tj: usize) -> [Option<(usize, usize)>; 3] {
        let top = (ti > 0 && self.computed(ti - 1, tj)).then(|| (ti - 1, tj));
        let left = (tj > 0 && self.computed(ti, tj - 1)).then(|| (ti, tj - 1));
        let diag =
            (ti > 0 && tj > 0 && !self.computed(ti - 1, tj) && self.computed(ti - 1, tj - 1))
                .then(|| (ti - 1, tj - 1));
        [top, left, diag]
    }

    /// The top and left boundaries of tile `(ti, tj)` from the arrays JS
    /// passed, by core's rules (edges, mask, corner).
    fn inputs(
        &self,
        ti: u32,
        tj: u32,
        top: Option<Vec<i32>>,
        left: Option<Vec<i32>>,
        diag: Option<Vec<i32>>,
    ) -> Result<(TileCoords, Boundary, Boundary)> {
        let t = coords(self.grid, ti, tj)?;
        if !self.computed(t.ti, t.tj) {
            return Err(invalid(format!(
                "tile ({ti},{tj}) is skipped by the job's band mask"
            )));
        }
        let [dt, dl, dd] = self.deps(t.ti, t.tj);
        let take = |v: Option<Vec<i32>>,
                    at: Option<(usize, usize)>,
                    name: &str|
         -> Result<Option<((usize, usize), Boundary)>> {
            match (v, at) {
                (Some(_), None) => Err(invalid(format!(
                    "tile ({ti},{tj}) takes no {name} boundary (see tile_deps)"
                ))),
                (Some(v), Some(k)) => Ok(Some((k, boundary(v, name)?))),
                (None, _) => Ok(None),
            }
        };
        let store = ArgStore {
            above: take(top, dt, "top")?,
            left: take(left, dl, "left")?,
            diag: take(diag, dd, "diag")?,
        };
        let p = self.problem();
        let mask = self.mask.as_ref();
        let tb = top_for_masked(&p, self.grid, &store, mask, t.ti, t.tj)?;
        let lb = left_for_masked(&p, self.grid, &store, mask, t.ti, t.tj)?;
        Ok((t, tb, lb))
    }
}

/// A finished result kept for bundles and plots (few and long-lived, so
/// the variants' size difference does not matter).
#[allow(clippy::large_enum_variant)]
pub(crate) enum ResultEntry {
    Pair {
        a: SeqRecord,
        b: SeqRecord,
        opts: Box<PairwiseOptions>,
        result: Box<PairwiseResult>,
        /// Stores of a whole-job run (`align_pairwise`), by run id.
        stores: Vec<(String, Arc<MemStore>)>,
    },
    Msa {
        opts: Box<MsaOptions>,
        result: Box<MsaResult>,
    },
}

pub(crate) fn with_job<T>(h: u32, f: impl FnOnce(&Job) -> Result<T>) -> Result<T> {
    let j = registry::job(h)?;
    let j = j.try_borrow().map_err(|_| registry::busy(h))?;
    f(&j)
}

pub(crate) fn with_job_mut<T>(h: u32, f: impl FnOnce(&mut Job) -> Result<T>) -> Result<T> {
    let j = registry::job(h)?;
    let mut j = j.try_borrow_mut().map_err(|_| registry::busy(h))?;
    f(&mut j)
}

/// The plan object of a job: `{job, run_id, mode, gaps, grid: {m, n,
/// tile, tiles_r, tiles_c}, wavefronts, computed_tiles, kernel}`.
pub(crate) fn plan_json(h: u32, j: &Job) -> Value {
    let g = j.grid;
    json!({
        "job": h,
        "run_id": j.run_id,
        "mode": j.mode.name(),
        "gaps": gaps_full_json(j.gaps),
        "grid": {"m": g.m, "n": g.n, "tile": g.tile, "tiles_r": g.tiles_r(), "tiles_c": g.tiles_c()},
        "wavefronts": (g.tiles_r() + g.tiles_c()).saturating_sub(1),
        "computed_tiles": j.n_computed,
        "kernel": j.kernel.name(),
    })
}

fn register(j: Job) -> Result<JsValue> {
    let v = {
        let h = registry::insert(Entry::Job(Rc::new(RefCell::new(j))));
        let j = registry::job(h)?;
        let j = j.borrow();
        plan_json(h, &j)
    };
    to_js(&v)
}

fn pairwise_job(spec: JobSpec) -> Result<Job> {
    let JobSpec::Pairwise { a, b, opts } = &spec else {
        return Err(invalid("not a pairwise job spec"));
    };
    let (ra, rb) = (a.to_record(), b.to_record());
    let mut o = opts.to_options(&ra, &rb)?;
    if o.local_hits != 1 {
        return Err(invalid(format!(
            "local_hits = {} needs the whole-job align_pairwise",
            o.local_hits
        )));
    }
    if o.anchoring == AnchorPolicy::Force {
        return Err(invalid(
            "anchoring 'force' needs the whole-job align_pairwise",
        ));
    }
    // The tile path is the full DP: align() with anchoring off and
    // playback on.
    o.anchoring = AnchorPolicy::Off;
    o.playback = true;
    let prep = prepare(&ra, &rb, &o)?;
    check_full_range(ra.seq.len(), rb.seq.len(), &o, prep.gaps)?;
    let scorer: Box<dyn CellScorer> = if o.mode == Mode::Lcs {
        Box::new(SeqScorer::lcs(&ra.seq, &rb.seq))
    } else {
        Box::new(SeqScorer::residue(&ra.seq, &rb.seq, &o.matrix))
    };
    let grid = TileGrid {
        m: ra.seq.len(),
        n: rb.seq.len(),
        tile: o.tile,
    };
    let run_id = pairwise_run_id(o.mode, &ra, &rb);
    let mode = o.mode;
    Job::new(
        spec,
        run_id,
        mode,
        prep.gaps,
        grid,
        None,
        prep.kernel,
        scorer,
        Some(PairCtx {
            a: ra,
            b: rb,
            opts: o,
            prep,
        }),
    )
}

pub(crate) fn merge_job(spec: JobSpec) -> Result<Job> {
    let JobSpec::Merge {
        run_id,
        a,
        b,
        matrix,
        gaps,
        tile,
        kernel,
        band,
        bonus,
    } = &spec
    else {
        return Err(invalid("not a merge job spec"));
    };
    let m = matrix_from_spec(matrix)?;
    let g = GapModel {
        open: gaps.open,
        extend: gaps.extend,
    };
    if g.open > 0 || g.extend > 0 || g.open > g.extend || g.open < -MAX_GAP_UNITS {
        return Err(invalid(format!(
            "gap penalties must satisfy -{MAX_GAP_UNITS} <= open <= extend <= 0 (quarter units)"
        )));
    }
    let (a, b) = (a.to_msa(), b.to_msa());
    let scorer = MergeScorer::new(&a, &b, &m, g, bonus.clone())?;
    if *tile == 0 {
        return Err(invalid("tile size must be >= 1"));
    }
    let grid = TileGrid {
        m: a.len(),
        n: b.len(),
        tile: *tile,
    };
    let mask = band.map(|(lo, hi)| TileMask::band(grid, lo, hi));
    let kernel = parse_kernel(&Some(kernel.clone()))?;
    let run_id = run_id.clone();
    Job::new(
        spec,
        run_id,
        Mode::Global,
        g,
        grid,
        mask,
        kernel,
        Box::new(scorer),
        None,
    )
}

pub(crate) fn register_job(j: Job) -> Result<(u32, Value)> {
    let h = registry::insert(Entry::Job(Rc::new(RefCell::new(j))));
    let v = with_job(h, |j| Ok(plan_json(h, j)))?;
    Ok((h, v))
}

/// Plan the full tiled DP of `rec_a` (rows) against `rec_b` (columns) and
/// create its tile job.
///
/// `opts`: `{mode, matrix?, alphabet?, gap_open?, gap_extend?, tile?,
/// kernel?, anchoring?, local_hits?}` (defaults as the CLI's `align`:
/// detected alphabet, its default matrix, −5/−1, tile 256). The job is
/// `align()` with anchoring off and one hit (`anchoring: "force"` or
/// `local_hits > 1` need the whole-job [`align_pairwise`]).
///
/// Returns `{job, run_id, mode, gaps: {open, extend, open_units,
/// extend_units}, grid: {m, n, tile, tiles_r, tiles_c}, wavefronts,
/// computed_tiles, kernel}`.
#[wasm_bindgen]
pub fn plan_pairwise(rec_a: JsValue, rec_b: JsValue, opts: JsValue) -> JsResult<JsValue> {
    let a = parse_record(rec_a, "record a").map_err(err)?;
    let b = parse_record(rec_b, "record b").map_err(err)?;
    let opts: PairOpts = from_js(opts, "pairwise options").map_err(err)?;
    let j = pairwise_job(JobSpec::Pairwise { a, b, opts }).map_err(err)?;
    register(j).map_err(err)
}

/// The job's spec: plain data to send to a pool worker, which calls
/// [`job_from_spec`] to get its own handle for the same job.
#[wasm_bindgen]
pub fn job_spec(job: u32) -> JsResult<JsValue> {
    with_job(job, |j| to_js(&j.spec)).map_err(err)
}

/// Create a job in this instance from a [`job_spec`]; returns its plan (as
/// [`plan_pairwise`]).
#[wasm_bindgen]
pub fn job_from_spec(spec: JsValue) -> JsResult<JsValue> {
    let spec: JobSpec = from_js(spec, "job spec").map_err(err)?;
    let j = match spec {
        JobSpec::Pairwise { .. } => pairwise_job(spec),
        JobSpec::Merge { .. } => merge_job(spec),
    }
    .map_err(err)?;
    register(j).map_err(err)
}

/// The tiles of wavefront `d` (`ti + tj == d`) that the job computes, in
/// `ti` order, as `[[ti, tj], ...]` (a banded merge leaves some out).
/// Tiles of one wavefront depend only on earlier wavefronts.
#[wasm_bindgen]
pub fn wavefront(job: u32, d: u32) -> JsResult<JsValue> {
    with_job(job, |j| {
        let (tr, tc) = (j.grid.tiles_r(), j.grid.tiles_c());
        let d = d as usize;
        let lo = d.saturating_sub(tc.saturating_sub(1));
        let hi = d.min(tr.saturating_sub(1));
        let tiles: Vec<[usize; 2]> = (lo..=hi)
            .filter(|&ti| d >= ti && d - ti < tc && j.computed(ti, d - ti))
            .map(|ti| [ti, d - ti])
            .collect();
        to_js(&tiles)
    })
    .map_err(err)
}

/// What tile `(ti, tj)` needs: `{computed, top, left, diag}`, each of the
/// last three `[ti, tj]` of the neighbour whose boundary to pass, or
/// `null`. `top`: pass that tile's `bottom`; `left` and `diag`: its
/// `right`. Edges and tiles a band mask skips need nothing (the job
/// derives them).
#[wasm_bindgen]
pub fn tile_deps(job: u32, ti: u32, tj: u32) -> JsResult<JsValue> {
    with_job(job, |j| {
        let t = coords(j.grid, ti, tj)?;
        let [a, l, d] = j.deps(t.ti, t.tj);
        let k = |x: Option<(usize, usize)>| x.map(|(a, b)| [a, b]);
        to_js(&json!({
            "computed": j.computed(t.ti, t.tj),
            "top": k(a), "left": k(l), "diag": k(d),
        }))
    })
    .map_err(err)
}

/// Fill tile `(ti, tj)` with the kernel of this build (simd128 in the
/// release build): the per-worker hot call.
///
/// `top`: the `bottom` of tile `(ti - 1, tj)`, `Int32Array(3 * (w + 1))`;
/// `left`: the `right` of `(ti, tj - 1)`, `Int32Array(3 * h)`; `diag`: the
/// `right` of `(ti - 1, tj - 1)`, only below a tile the band skips. Pass
/// `null`/`undefined` for what [`tile_deps`] lists as `null`; the job
/// derives edges (the initial row and column) and skipped neighbours
/// itself. Wrong lengths, values outside the DP range, a boundary the tile
/// does not take, or a missing one are errors.
///
/// Returns `{bottom: Int32Array(3 * (w + 1)), right: Int32Array(3 * h),
/// best: [score, i, j], lod: Int32Array}` (planar `h, e, f`; `best` in
/// quarter units and global DP coordinates). The job also records the
/// tile for its end cell, as [`record_tile`] does.
#[wasm_bindgen]
pub fn compute_tile(
    job: u32,
    ti: u32,
    tj: u32,
    top: Option<Vec<i32>>,
    left: Option<Vec<i32>>,
    diag: Option<Vec<i32>>,
) -> JsResult<JsValue> {
    with_job_mut(job, |j| {
        let (t, tb, lb) = j.inputs(ti, tj, top, left, diag)?;
        let r = alignwave_core::fill_tile(
            j.kernel,
            j.mode,
            j.gaps,
            j.scorer.as_ref(),
            t,
            &tb,
            &lb,
            None,
        );
        j.record(&t, &r);
        result_to_js(&r)
    })
    .map_err(err)
}

/// Record a tile result computed by another worker (the orchestrator
/// calls this for every result the pool sends back), for the job's end
/// cell. Recording a tile twice changes nothing.
#[wasm_bindgen]
pub fn record_tile(job: u32, ti: u32, tj: u32, result: JsValue) -> JsResult<()> {
    with_job_mut(job, |j| {
        let t = coords(j.grid, ti, tj)?;
        if !j.computed(t.ti, t.tj) {
            return Err(invalid(format!(
                "tile ({ti},{tj}) is skipped by the job's band mask"
            )));
        }
        let r = result_from_js(&result, &t)?;
        j.record(&t, &r);
        Ok(())
    })
    .map_err(err)
}

/// The forward pass's outcome once every computed tile is recorded:
/// `{score, score_units, end: [i, j], kernel, computed_tiles}`. Errors
/// while tiles are missing.
#[wasm_bindgen]
pub fn forward_summary(job: u32) -> JsResult<JsValue> {
    with_job(job, |j| {
        let s = j.summary()?;
        to_js(&json!({
            "score": from_units(s.score as i64),
            "score_units": s.score,
            "end": [s.end.0, s.end.1],
            "kernel": s.kernel.name(),
            "computed_tiles": j.n_computed,
        }))
    })
    .map_err(err)
}

/// Recompute every cell of tile `(ti, tj)` from its boundaries (arguments
/// as [`compute_tile`]), for DP playback: `{r0, r1, c0, c1, h, e, f}` with
/// the three layers as row-major `Int32Array((r1 - r0) * (c1 - c0))`.
#[wasm_bindgen]
pub fn recompute_tile(
    job: u32,
    ti: u32,
    tj: u32,
    top: Option<Vec<i32>>,
    left: Option<Vec<i32>>,
    diag: Option<Vec<i32>>,
) -> JsResult<JsValue> {
    with_job(job, |j| {
        let (t, tb, lb) = j.inputs(ti, tj, top, left, diag)?;
        let mut cells = TileCells::default();
        alignwave_core::fill_tile(
            j.kernel,
            j.mode,
            j.gaps,
            j.scorer.as_ref(),
            t,
            &tb,
            &lb,
            Some(&mut cells),
        );
        let o: JsValue = Object::new().into();
        for (k, v) in [("r0", t.r0), ("r1", t.r1), ("c0", t.c0), ("c1", t.c1)] {
            set(&o, k, &JsValue::from(v as f64));
        }
        set(&o, "h", &Int32Array::from(&cells.h[..]));
        set(&o, "e", &Int32Array::from(&cells.e[..]));
        set(&o, "f", &Int32Array::from(&cells.f[..]));
        Ok(o)
    })
    .map_err(err)
}

/// Trace the optimal path back from the end cell ([`forward_summary`]),
/// recomputing each tile on the way from boundaries that
/// `fetch_tile(ti, tj)` returns: the tile's dpbin bytes (`Uint8Array`, as
/// stored in OPFS) or its [`compute_tile`] result object, or `null` if it
/// is not stored (an error when the walk needs it). Synchronous: in a
/// worker, read OPFS with a sync access handle. Returns `{start, end,
/// ops}` (ops: `D`, `U`, `L`) and keeps the path in the job.
#[wasm_bindgen]
pub fn traceback(job: u32, fetch_tile: &Function) -> JsResult<JsValue> {
    // Borrowed shared during the walk, so that fetch_tile may call other
    // exports on this job (encode_tile, say).
    let run = || -> Result<JsValue> {
        let path = with_job(job, |j| {
            let s = j.summary()?;
            let _guard = with_fetch(fetch_tile.clone());
            let store = FetchStore::new(j.grid, j.meta());
            traceback_masked(&j.problem(), &s, &store, j.mask.as_ref())
        })?;
        let v = path_json(&path);
        with_job_mut(job, |j| {
            j.path = Some(path);
            Ok(())
        })?;
        to_js(&v)
    };
    run().map_err(err)
}

pub(crate) fn pair_result_json(h: u32, r: &PairwiseResult) -> Value {
    let st = &r.stats;
    json!({
        "result": h,
        "run_id": r.run_id,
        "mode": r.mode.name(),
        "score": r.score,
        "path": path_json(&r.path),
        "aligned_a": String::from_utf8_lossy(&r.aligned_a),
        "aligned_b": String::from_utf8_lossy(&r.aligned_b),
        "stats": {
            "length": st.length, "identities": st.identities, "similarities": st.similarities,
            "gaps": st.gaps, "gap_opens": st.gap_opens,
            "identity_pct": st.identity_pct, "similarity_pct": st.similarity_pct,
        },
        "hits": r.hits.iter().map(path_json).collect::<Vec<_>>(),
        "gaps": gaps_full_json(r.gaps),
        "kernel": r.kernel.name(),
        "warnings": warnings_json(&r.warnings),
        "windows": r.windows.iter().map(|w| json!({
            "run_id": w.run_id,
        })).collect::<Vec<_>>(),
    })
}

/// The pairwise result of a traced job: `{result, run_id, mode, score,
/// path, aligned_a, aligned_b, stats, hits, gaps, kernel, warnings,
/// windows}`, equal to native `align()` (anchoring off). `result` is a new
/// handle for [`crate::build_bundle`] and [`crate::render_plot`].
#[wasm_bindgen]
pub fn finish_pairwise(job: u32) -> JsResult<JsValue> {
    let entry = with_job(job, |j| {
        let ctx = j
            .pair
            .as_ref()
            .ok_or_else(|| invalid(format!("job {job} is not a pairwise job")))?;
        let s = j.summary()?;
        let path = j
            .path
            .clone()
            .ok_or_else(|| invalid(format!("job {job} has no path yet: run traceback first")))?;
        let r = PairwiseResult::from_tiled(&ctx.a, &ctx.b, &ctx.opts, ctx.prep, s.score, path);
        Ok(ResultEntry::Pair {
            a: ctx.a.clone(),
            b: ctx.b.clone(),
            opts: Box::new(ctx.opts.clone()),
            result: Box::new(r),
            stores: Vec::new(),
        })
    })
    .map_err(err)?;
    finish_entry(entry).map_err(err)
}

fn finish_entry(entry: ResultEntry) -> Result<JsValue> {
    let e = Rc::new(entry);
    let h = registry::insert(Entry::Result(e.clone()));
    match &*e {
        ResultEntry::Pair { result, .. } => to_js(&pair_result_json(h, result)),
        ResultEntry::Msa { .. } => Err(invalid("not a pairwise result")),
    }
}

/// A [`CheckpointStore`] over a shared [`MemStore`], so a whole-job run's
/// stores outlive the run (for the bundle).
struct Shared(Arc<MemStore>);

impl CheckpointStore for Shared {
    fn put(&self, t: TileCoords, r: &TileResult) -> Result<()> {
        self.0.put(t, r)
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.0.bottom(ti, tj)
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.0.right(ti, tj)
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        self.0.lod(ti, tj)
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        self.0.best(ti, tj)
    }
    fn contains(&self, ti: usize, tj: usize) -> bool {
        self.0.contains(ti, tj)
    }
}

/// The whole pairwise pipeline in this worker (native `align()`: anchoring,
/// several local hits, linear-space Global without playback), for what the
/// tile path does not cover. `opts` as [`plan_pairwise`] plus `playback`
/// semantics fixed on (checkpoints kept in memory for the bundle).
/// `on_progress(event)` receives the progress events. Returns what
/// [`finish_pairwise`] returns.
#[wasm_bindgen]
pub fn align_pairwise(
    rec_a: JsValue,
    rec_b: JsValue,
    opts: JsValue,
    on_progress: Option<Function>,
) -> JsResult<JsValue> {
    let run = || -> Result<JsValue> {
        let a = parse_record(rec_a, "record a")?.to_record();
        let b = parse_record(rec_b, "record b")?.to_record();
        let opts: PairOpts = from_js(opts, "pairwise options")?;
        let o = opts.to_options(&a, &b)?;
        let _guard = with_progress(on_progress);
        let stores: RefCell<Vec<(String, Arc<MemStore>)>> = RefCell::new(Vec::new());
        let store_for = |id: &str| -> Result<Box<dyn CheckpointStore>> {
            let s = Arc::new(MemStore::new());
            stores.borrow_mut().push((id.to_string(), s.clone()));
            Ok(Box::new(Shared(s)))
        };
        let r = align(&a, &b, &o, &store_for, &JsProgress)?;
        finish_entry(ResultEntry::Pair {
            a,
            b,
            opts: Box::new(o),
            result: Box::new(r),
            stores: stores.into_inner(),
        })
    };
    run().map_err(err)
}
