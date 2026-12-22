//! `align` and `PairwiseResult`, with the DP matrix as NumPy arrays.

use std::collections::BTreeSet;
use std::sync::{Arc, Mutex};
use std::time::Instant;

use alignwave_core::dp::TileGrid;
use alignwave_core::{
    align as core_align, from_units, initial_left, initial_top, recompute_tile, run_forward,
    AnchorPolicy, CellScorer, CheckpointStore, DpProblem, ForwardSummary, GapModel, KernelKind,
    LcsScorer, MemStore, Mode, Op, PairwiseOptions, PairwiseResult, ResidueScorer, SeqRecord,
    SubstMatrix, Warning, NEG_INF, SCALE,
};
use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray2};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use crate::input::{gather, load_matrix, parse_alphabet, warnings_list, Ids, Inputs, SeqIn};
use crate::run::{call_text, ms_since, obj, py_err, run, value_err};
use crate::store::Kept;

/// Largest `(m + 1) * (n + 1)` that [`PyPairwiseResult::dp`] returns whole.
pub const DP_MAX_CELLS: usize = 25_000_000;

/// The default tile of `align` (the engine's and the CLI's).
pub const ALIGN_TILE: usize = 256;

pub fn parse_mode(s: &str) -> PyResult<Mode> {
    match s.to_ascii_lowercase().as_str() {
        "global" => Ok(Mode::Global),
        "local" => Ok(Mode::Local),
        "semiglobal" => Ok(Mode::SemiGlobal),
        "lcs" => Ok(Mode::Lcs),
        _ => Err(value_err(format!(
            "unknown mode '{s}' (global, local, semiglobal or lcs)"
        ))),
    }
}

pub fn parse_kernel(s: &str) -> PyResult<KernelKind> {
    let k = match s.to_ascii_lowercase().as_str() {
        "auto" => KernelKind::Auto,
        "scalar" => KernelKind::Scalar,
        "avx2" => KernelKind::Avx2,
        "neon" => KernelKind::Neon,
        "simd128" => KernelKind::Simd128,
        other => {
            return Err(value_err(format!(
                "unknown kernel '{other}' (auto, scalar, avx2, neon or simd128)"
            )))
        }
    };
    // An unavailable kernel is refused here, before any work.
    k.resolve().map_err(py_err)?;
    Ok(k)
}

fn parse_anchoring(s: &str) -> PyResult<AnchorPolicy> {
    match s.to_ascii_lowercase().as_str() {
        "auto" => Ok(AnchorPolicy::Auto),
        "off" => Ok(AnchorPolicy::Off),
        "force" => Ok(AnchorPolicy::Force),
        x => Err(value_err(format!(
            "unknown anchoring '{x}' (auto, off or force)"
        ))),
    }
}

/// A forward pass to recompute tiles from: the run's kept store, or one
/// made on demand.
struct Forward {
    store: Arc<MemStore>,
    summary: ForwardSummary,
}

/// The result of [`align`].
#[pyclass(frozen, name = "PairwiseResult", module = "alignwave")]
pub struct PyPairwiseResult {
    pub r: PairwiseResult,
    pub a: Arc<SeqRecord>,
    pub b: Arc<SeqRecord>,
    pub opts: Arc<PairwiseOptions>,
    /// Checkpoint stores kept by a run with playback (`None` without).
    pub kept: Option<Kept>,
    pub inputs: Inputs,
    pub align_ms: u64,
    pub command: String,
    forward: Mutex<Option<Arc<Forward>>>,
}

fn anchored(r: &PairwiseResult) -> bool {
    !r.windows.is_empty() || r.warnings.iter().any(|w| w.code == "anchored_alignment")
}

/// Ops as run-length `(op, count)`, `op` one of `D` (diagonal), `U` (up:
/// a residue of `a` against a gap) and `L` (left: a gap against `b`).
fn run_length(ops: &[Op]) -> Vec<(String, usize)> {
    let mut out: Vec<(String, usize)> = Vec::new();
    for op in ops {
        let c = match op {
            Op::Diag => "D",
            Op::Up => "U",
            Op::Left => "L",
        };
        match out.last_mut() {
            Some((p, k)) if p == c => *k += 1,
            _ => out.push((c.to_string(), 1)),
        }
    }
    out
}

fn gaps_tuple(g: GapModel) -> (f64, f64) {
    (from_units(g.open as i64), from_units(g.extend as i64))
}

/// Internal units as a reported score; `NEG_INF` (and anything at or below
/// it) is `-inf`.
fn cell(v: i32) -> f64 {
    if v <= NEG_INF {
        f64::NEG_INFINITY
    } else {
        v as f64 / SCALE as f64
    }
}

#[derive(Clone, Copy)]
enum Layer {
    H,
    E,
    F,
}

fn parse_layer(s: &str) -> PyResult<Layer> {
    match s {
        "H" | "h" => Ok(Layer::H),
        "E" | "e" => Ok(Layer::E),
        "F" | "f" => Ok(Layer::F),
        _ => Err(value_err(format!(
            "unknown layer '{s}' (H, E or F: best score, gap in a, gap in b)"
        ))),
    }
}

fn with_problem<T>(
    a: &SeqRecord,
    b: &SeqRecord,
    opts: &PairwiseOptions,
    r: &PairwiseResult,
    f: impl FnOnce(&DpProblem) -> T,
) -> T {
    let (ls, rs);
    let scorer: &dyn CellScorer = if r.mode == Mode::Lcs {
        ls = LcsScorer::new(&a.seq, &b.seq);
        &ls
    } else {
        rs = ResidueScorer::new(&a.seq, &b.seq, &opts.matrix);
        &rs
    };
    f(&DpProblem {
        mode: r.mode,
        gaps: r.gaps,
        scorer,
        kernel: r.kernel,
    })
}

impl PyPairwiseResult {
    fn grid(&self) -> TileGrid {
        TileGrid {
            m: self.a.seq.len(),
            n: self.b.seq.len(),
            tile: self.opts.tile,
        }
    }

    fn check_single_grid(&self) -> PyResult<()> {
        if anchored(&self.r) {
            return Err(value_err(
                "an anchored alignment has no single DP matrix (it ran in windows)",
            ));
        }
        Ok(())
    }

    /// The forward pass to recompute from: the kept store of a playback
    /// run, else one forward pass into a MemStore (once, then cached).
    fn forward(&self, py: Python<'_>) -> PyResult<Arc<Forward>> {
        self.check_single_grid()?;
        if let Some(f) = self
            .forward
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .as_ref()
        {
            return Ok(Arc::clone(f));
        }
        let grid = self.grid();
        let fw = match self.kept.as_ref().and_then(|k| k.get(&self.r.run_id)) {
            Some(store) => Forward {
                store,
                summary: ForwardSummary {
                    score: (self.r.score * SCALE as f64).round() as i32,
                    end: self.r.path.end,
                    grid,
                    kernel: self.r.kernel,
                },
            },
            None => {
                let (a, b, opts) = (
                    Arc::clone(&self.a),
                    Arc::clone(&self.b),
                    Arc::clone(&self.opts),
                );
                let r = self.r.clone();
                run(py, move |sink| {
                    let store = Arc::new(MemStore::new());
                    let summary =
                        with_problem(&a, &b, &opts, &r, |p| run_forward(p, grid, &*store, sink))?;
                    Ok(Forward { store, summary })
                })?
            }
        };
        let fw = Arc::new(fw);
        *self.forward.lock().unwrap_or_else(|p| p.into_inner()) = Some(Arc::clone(&fw));
        Ok(fw)
    }
}

#[pymethods]
impl PyPairwiseResult {
    /// Reported score (internal quarter units / 4). In lcs mode, the LCS
    /// length.
    #[getter]
    fn score(&self) -> f64 {
        self.r.score
    }

    #[getter]
    fn aligned_a(&self) -> String {
        String::from_utf8_lossy(&self.r.aligned_a).into_owned()
    }

    #[getter]
    fn aligned_b(&self) -> String {
        String::from_utf8_lossy(&self.r.aligned_b).into_owned()
    }

    #[getter]
    fn mode(&self) -> &'static str {
        self.r.mode.name()
    }

    #[getter]
    fn run_id(&self) -> &str {
        &self.r.run_id
    }

    #[getter]
    fn id_a(&self) -> &str {
        &self.a.id
    }

    #[getter]
    fn id_b(&self) -> &str {
        &self.b.id
    }

    /// `(open, extend)` that ran (`(0.0, 0.0)` in lcs mode).
    #[getter]
    fn gaps(&self) -> (f64, f64) {
        gaps_tuple(self.r.gaps)
    }

    /// The kernel that ran (`scalar`, `avx2`, `neon`).
    #[getter]
    fn kernel(&self) -> &'static str {
        self.r.kernel.name()
    }

    #[getter]
    fn playback(&self) -> bool {
        self.opts.playback
    }

    /// DP cell where the path starts, `(i, j)`.
    #[getter]
    fn start(&self) -> (usize, usize) {
        self.r.path.start
    }

    /// DP cell where the path ends, `(i, j)`.
    #[getter]
    fn end(&self) -> (usize, usize) {
        self.r.path.end
    }

    /// The path as run-length ops `[(op, count), ...]` from `start` to
    /// `end`: `D` diagonal, `U` residue of `a` against a gap, `L` gap
    /// against a residue of `b`.
    #[getter]
    fn path(&self) -> Vec<(String, usize)> {
        run_length(&self.r.path.ops)
    }

    /// Extra local hits (`local_hits > 1`), best first: dicts with
    /// `start`, `end` and `path`.
    #[getter]
    fn hits<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let out = PyList::empty(py);
        for h in &self.r.hits {
            let d = PyDict::new(py);
            d.set_item("start", h.start)?;
            d.set_item("end", h.end)?;
            d.set_item("path", run_length(&h.ops))?;
            out.append(d)?;
        }
        Ok(out)
    }

    /// Column statistics of the aligned region.
    #[getter]
    fn stats<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let s = &self.r.stats;
        let d = PyDict::new(py);
        d.set_item("length", s.length)?;
        d.set_item("identities", s.identities)?;
        d.set_item("similarities", s.similarities)?;
        d.set_item("gaps", s.gaps)?;
        d.set_item("gap_opens", s.gap_opens)?;
        d.set_item("identity_pct", s.identity_pct)?;
        d.set_item("similarity_pct", s.similarity_pct)?;
        Ok(d)
    }

    /// Every change made to the inputs and every note about the run, as
    /// dicts with `code` and `message` (the manifest's warnings).
    #[getter]
    fn warnings<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let all: Vec<Warning> = self
            .inputs
            .warnings
            .iter()
            .chain(&self.r.warnings)
            .cloned()
            .collect();
        warnings_list(py, &all)
    }

    /// The tile grid: dict with `m`, `n`, `tile`, `tiles_r`, `tiles_c`
    /// (`None` for an anchored alignment).
    #[getter]
    fn tile_grid<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyDict>>> {
        if anchored(&self.r) {
            return Ok(None);
        }
        let g = self.grid();
        let d = PyDict::new(py);
        d.set_item("m", g.m)?;
        d.set_item("n", g.n)?;
        d.set_item("tile", g.tile)?;
        d.set_item("tiles_r", g.tiles_r())?;
        d.set_item("tiles_c", g.tiles_c())?;
        Ok(Some(d))
    }

    /// The whole DP matrix of one layer, shape `(m + 1, n + 1)`, float64 in
    /// score units (`-inf` for unreachable cells). `H` is the best score
    /// per cell, `E` ends in a gap in `a` (a left move), `F` in a gap in
    /// `b` (an up move). At most 25 M cells; larger runs: use
    /// [`dp_tile`](Self::dp_tile). Recomputed from the run's checkpoints
    /// (a forward pass first when the run kept none).
    #[pyo3(signature = (layer = "H"))]
    fn dp<'py>(&self, py: Python<'py>, layer: &str) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let layer = parse_layer(layer)?;
        self.check_single_grid()?;
        let g = self.grid();
        let (rows, cols) = (g.m + 1, g.n + 1);
        if rows.checked_mul(cols).is_none_or(|c| c > DP_MAX_CELLS) {
            return Err(value_err(format!(
                "the DP matrix has {rows} x {cols} cells, over the {DP_MAX_CELLS}-cell limit of \
                 dp(); read it tile by tile with .dp_tile(ti, tj) (see .tile_grid)"
            )));
        }
        let fw = self.forward(py)?;
        let (a, b, opts) = (
            Arc::clone(&self.a),
            Arc::clone(&self.b),
            Arc::clone(&self.opts),
        );
        let r = self.r.clone();
        let v = run(py, move |_sink| {
            with_problem(&a, &b, &opts, &r, |p| {
                let mut out = vec![0f64; rows * cols];
                let top = initial_top(p.mode, p.gaps, 1, g.n + 1);
                let left = initial_left(p.mode, p.gaps, 1, g.m + 1);
                let pick = |bd: &alignwave_core::Boundary, k: usize| match layer {
                    Layer::H => bd.h[k],
                    Layer::E => bd.e[k],
                    Layer::F => bd.f[k],
                };
                for (j, o) in out[..cols].iter_mut().enumerate() {
                    *o = cell(pick(&top, j));
                }
                for i in 1..rows {
                    out[i * cols] = cell(pick(&left, i - 1));
                }
                for ti in 0..g.tiles_r() {
                    for tj in 0..g.tiles_c() {
                        let c = recompute_tile(p, &fw.summary, &*fw.store, ti, tj)?;
                        let t = c.coords;
                        let w = t.width();
                        let src = match layer {
                            Layer::H => &c.h,
                            Layer::E => &c.e,
                            Layer::F => &c.f,
                        };
                        for (k, row) in src.chunks_exact(w).enumerate() {
                            let at = (t.r0 + k) * cols + t.c0;
                            for (o, &x) in out[at..at + w].iter_mut().zip(row) {
                                *o = cell(x);
                            }
                        }
                    }
                }
                Ok(out)
            })
        })?;
        let arr = Array2::from_shape_vec((rows, cols), v).map_err(|e| value_err(e.to_string()))?;
        Ok(arr.into_pyarray(py))
    }

    /// One tile of the DP matrix, recomputed from the checkpoints:
    /// float64 of shape `(r1 - r0, c1 - c0)` covering DP rows `r0..r1` and
    /// columns `c0..c1`, where `r0 = 1 + ti * tile` and `c0 = 1 + tj *
    /// tile` (row 0 and column 0 are the initial edges, not in any tile).
    #[pyo3(signature = (ti, tj, layer = "H"))]
    fn dp_tile<'py>(
        &self,
        py: Python<'py>,
        ti: usize,
        tj: usize,
        layer: &str,
    ) -> PyResult<Bound<'py, PyArray2<f64>>> {
        let layer = parse_layer(layer)?;
        self.check_single_grid()?;
        let g = self.grid();
        if ti >= g.tiles_r() || tj >= g.tiles_c() {
            return Err(value_err(format!(
                "tile ({ti}, {tj}) is outside the {} x {} tile grid",
                g.tiles_r(),
                g.tiles_c()
            )));
        }
        let fw = self.forward(py)?;
        let (a, b, opts) = (
            Arc::clone(&self.a),
            Arc::clone(&self.b),
            Arc::clone(&self.opts),
        );
        let r = self.r.clone();
        let (h, w, v) = run(py, move |_sink| {
            with_problem(&a, &b, &opts, &r, |p| {
                let c = recompute_tile(p, &fw.summary, &*fw.store, ti, tj)?;
                let src = match layer {
                    Layer::H => c.h,
                    Layer::E => c.e,
                    Layer::F => c.f,
                };
                Ok((
                    c.coords.height(),
                    c.coords.width(),
                    src.into_iter().map(cell).collect::<Vec<f64>>(),
                ))
            })
        })?;
        let arr = Array2::from_shape_vec((h, w), v).map_err(|e| value_err(e.to_string()))?;
        Ok(arr.into_pyarray(py))
    }

    fn __repr__(&self) -> String {
        format!(
            "PairwiseResult(run_id={:?}, mode={:?}, score={}, length={})",
            self.r.run_id,
            self.r.mode.name(),
            self.r.score,
            self.r.stats.length
        )
    }
}

/// Align `a` with `b` (strings or `Record`s). See the package docs and
/// `__init__.pyi` for every option.
#[pyfunction]
#[pyo3(signature = (
    a, b, mode = "global", matrix = None, gap_open = -5.0, gap_extend = -1.0,
    alphabet = None, playback = false, *, r#match = None, mismatch = None,
    tile = ALIGN_TILE, kernel = "auto", anchoring = "auto", local_hits = 1
))]
#[allow(clippy::too_many_arguments)]
pub fn align(
    py: Python<'_>,
    a: &Bound<'_, PyAny>,
    b: &Bound<'_, PyAny>,
    mode: &str,
    matrix: Option<String>,
    gap_open: f64,
    gap_extend: f64,
    alphabet: Option<String>,
    playback: bool,
    r#match: Option<f64>,
    mismatch: Option<f64>,
    tile: usize,
    kernel: &str,
    anchoring: &str,
    local_hits: usize,
) -> PyResult<PyPairwiseResult> {
    let mode_k = parse_mode(mode)?;
    let items = vec![SeqIn::extract(a, "a")?, SeqIn::extract(b, "b")?];
    let inputs = gather(
        py,
        items,
        |k| if k == 0 { "a".into() } else { "b".into() },
        Ids::AsGiven,
    )?;
    let (ra, rb) = (inputs.records[0].clone(), inputs.records[1].clone());
    let alpha = parse_alphabet(alphabet.as_deref(), &[&ra, &rb])?;
    let subst = match (r#match, mismatch, &matrix) {
        (None, None, m) => load_matrix(m.as_deref(), alpha)?,
        (Some(_), Some(_), Some(_)) => {
            return Err(value_err("give either matrix or match/mismatch, not both"))
        }
        (Some(mt), Some(mm), None) => {
            // Match on identical residues over every residue that occurs.
            let letters: BTreeSet<u8> = ra.seq.iter().chain(&rb.seq).copied().collect();
            let letters: Vec<u8> = letters.into_iter().collect();
            SubstMatrix::simple(mt, mm, &letters).map_err(py_err)?
        }
        _ => {
            return Err(value_err(
                "match and mismatch go together: give both or neither",
            ))
        }
    };
    let mut opts = PairwiseOptions::defaults(alpha, mode_k);
    opts.matrix = subst;
    if mode_k != Mode::Lcs {
        opts.gaps = GapModel::new(gap_open, gap_extend).map_err(py_err)?;
    }
    opts.tile = tile;
    opts.kernel = parse_kernel(kernel)?;
    opts.playback = playback;
    opts.anchoring = parse_anchoring(anchoring)?;
    opts.local_hits = local_hits;

    let command = call_text(
        "alignwave.align",
        "",
        &[obj(py, &ra.id)?, obj(py, &rb.id)?],
        &[
            ("mode", obj(py, mode_k.name())?),
            ("matrix", obj(py, &opts.matrix.name)?),
            ("gap_open", obj(py, from_units(opts.gaps.open as i64))?),
            ("gap_extend", obj(py, from_units(opts.gaps.extend as i64))?),
            (
                "alphabet",
                obj(py, format!("{alpha:?}").to_ascii_lowercase())?,
            ),
            ("playback", obj(py, playback)?),
            ("tile", obj(py, tile)?),
            ("kernel", obj(py, opts.kernel.name())?),
            ("anchoring", obj(py, anchoring.to_ascii_lowercase())?),
            ("local_hits", obj(py, local_hits)?),
        ],
    )?;

    let (a, b, opts) = (Arc::new(ra), Arc::new(rb), Arc::new(opts));
    let kept = Kept::default();
    let (a2, b2, o2, k2) = (
        Arc::clone(&a),
        Arc::clone(&b),
        Arc::clone(&opts),
        kept.clone(),
    );
    let t = Instant::now();
    let r = run(py, move |sink| {
        let store_for = |id: &str| -> alignwave_core::Result<Box<dyn CheckpointStore>> {
            if o2.playback {
                Ok(Box::new(k2.store_for(id)))
            } else {
                // Without playback the store is dropped unused.
                Ok(Box::new(MemStore::new()))
            }
        };
        core_align(&a2, &b2, &o2, &store_for, sink)
    })?;
    let align_ms = ms_since(t);
    Ok(PyPairwiseResult {
        r,
        a,
        b,
        kept: opts.playback.then_some(kept),
        opts,
        inputs,
        align_ms,
        command,
        forward: Mutex::new(None),
    })
}
