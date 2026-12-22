//! Tiled forward pass: fill tiles in anti-diagonal wavefronts and keep only
//! tile boundaries, best cells and LOD summaries in a [`CheckpointStore`].
//!
//! Tiles of one wavefront depend only on tiles of earlier wavefronts, so
//! they run in parallel (rayon, feature `native`) or sequentially; the
//! result is identical either way.

use super::grid::TileGrid;
use super::kernel::{fill_tile, KernelKind};
use super::mask::TileMask;
use super::scorer::CellScorer;
use super::store::CheckpointStore;
use super::tiebreak::better_end;
use super::types::{
    initial_left, initial_top, Boundary, Mode, TileCells, TileCoords, TileResult, NEG_INF,
};
use crate::io::dpbin::TileMeta;
use crate::progress::{ProgressEvent, ProgressSink};
use crate::{AwError, GapModel, Result};

/// Progress stage id of the forward pass.
pub const STAGE_FORWARD: &str = "dp.forward";

/// One DP problem: mode, gaps, scores and the kernel to run.
#[derive(Clone, Copy)]
pub struct DpProblem<'a> {
    pub mode: Mode,
    pub gaps: GapModel,
    pub scorer: &'a dyn CellScorer,
    /// The *requested* kernel. [`run_forward`] resolves it once and records
    /// the result in [`ForwardSummary::kernel`]; recompute and traceback use
    /// that, not this field.
    pub kernel: KernelKind,
}

/// Outcome of the forward pass: the optimal score, the traceback end cell
/// (global DP coordinates), the grid the store was filled with and the
/// resolved kernel that wrote the boundaries.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ForwardSummary {
    pub score: i32,
    pub end: (usize, usize),
    pub grid: TileGrid,
    /// The kernel the forward pass ran (never [`KernelKind::Auto`]).
    /// [`recompute_tile`] and [`super::traceback()`] recompute with it, so
    /// recomputed cells come from the kernel that wrote the boundaries.
    pub kernel: KernelKind,
}

/// Fill every tile of `grid` and store its checkpoint.
///
/// The end cell follows the candidate sets on
/// [`super::tiebreak::better_end`]: Global/Lcs `(m, n)`; Local the best of
/// every tile's `best` and `(0, 0)`; SemiGlobal the best over the last row,
/// the last column and the edge cells `(m, 0)` and `(0, n)`.
///
/// The requested kernel is resolved once, before any tile runs
/// ([`KernelKind::resolve`]), and recorded in [`ForwardSummary::kernel`].
///
/// Errors: [`AwError::Unsupported`] for a kernel that is not available here,
/// [`AwError::InvalidInput`] for a bad grid, and the first store error in
/// wavefront order (`ti` order within a wavefront). A failing wavefront
/// stops the run; later wavefronts never start.
pub fn run_forward(
    p: &DpProblem,
    grid: TileGrid,
    store: &dyn CheckpointStore,
    progress: &dyn ProgressSink,
) -> Result<ForwardSummary> {
    forward(p, grid, store, progress, None, true)
}

/// [`run_forward`] over the computed tiles of `mask` only (`None`: every
/// tile, exactly [`run_forward`]).
///
/// A skipped tile is not filled and never `put` to `store`; to its
/// neighbours its cells are [`NEG_INF`] in every layer (see
/// [`super::mask`]). End-cell candidates come from computed tiles only, so
/// a Global/Lcs run whose bottom-right tile is skipped ends at `(m, n)` with
/// score [`NEG_INF`]. The caller chooses a mask that holds a path between
/// the end cells it needs; [`TileMask::band`] around a band that contains
/// both corner diagonals does.
///
/// Errors: as [`run_forward`], plus [`AwError::InvalidInput`] when the mask
/// was made for a different grid shape.
pub fn run_forward_masked(
    p: &DpProblem,
    grid: TileGrid,
    store: &dyn CheckpointStore,
    progress: &dyn ProgressSink,
    mask: Option<&TileMask>,
) -> Result<ForwardSummary> {
    forward(p, grid, store, progress, mask, true)
}

/// [`run_forward`] without rayon, for tests that compare both paths.
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
pub fn run_forward_sequential(
    p: &DpProblem,
    grid: TileGrid,
    store: &dyn CheckpointStore,
    progress: &dyn ProgressSink,
) -> Result<ForwardSummary> {
    forward(p, grid, store, progress, None, false)
}

/// Top boundary of tile `(ti, tj)` (length `w + 1`): the initial row at the
/// top edge, otherwise the stored bottom of the tile above. Its index 0 (the
/// corner) is therefore the bottom-right cell of the diagonal neighbour.
pub fn top_for(
    p: &DpProblem,
    grid: TileGrid,
    store: &dyn CheckpointStore,
    ti: usize,
    tj: usize,
) -> Result<Boundary> {
    top_for_masked(p, grid, store, None, ti, tj)
}

/// [`top_for`] under a tile mask (`None`: exactly [`top_for`]): below a
/// skipped tile the top boundary is [`NEG_INF`] except its corner (index
/// 0), which is the last cell of the skipped tile's left boundary
/// ([`left_for_masked`] of the tile above, so the stored right boundary of
/// the diagonal neighbour, or the initial column).
///
/// Reads from `store` only: the bottom of `(ti - 1, tj)` when that tile is
/// computed, otherwise (for `ti > 0`) the right of `(ti - 1, tj - 1)` when
/// `tj > 0` and that tile is computed. A caller that drives tiles itself
/// (the browser's worker pool) can therefore hand it a store holding just
/// those boundaries.
pub fn top_for_masked(
    p: &DpProblem,
    grid: TileGrid,
    store: &dyn CheckpointStore,
    mask: Option<&TileMask>,
    ti: usize,
    tj: usize,
) -> Result<Boundary> {
    let t = checked_coords(grid, ti, tj)?;
    if ti == 0 {
        return Ok(initial_top(p.mode, p.gaps, t.c0, t.c1));
    }
    if mask.is_some_and(|mk| !mk.computed(ti - 1, tj)) {
        let corner = left_for_masked(p, grid, store, mask, ti - 1, tj)?;
        let last = corner.len() - 1;
        let mut top = Boundary::filled(t.width() + 1, NEG_INF, NEG_INF, NEG_INF);
        top.h[0] = corner.h[last];
        top.e[0] = corner.e[last];
        top.f[0] = corner.f[last];
        return Ok(top);
    }
    let top = store.bottom(ti - 1, tj)?;
    check_len(&top, t.width() + 1, "bottom", ti - 1, tj)?;
    #[cfg(debug_assertions)]
    if tj > 0 {
        if let Ok(diag) = store.right(ti - 1, tj - 1) {
            let last = diag.len() - 1;
            debug_assert!(
                (top.h[0], top.e[0], top.f[0]) == (diag.h[last], diag.e[last], diag.f[last]),
                "corner of tile ({ti},{tj}) disagrees with tile ({},{})",
                ti - 1,
                tj - 1
            );
        }
    }
    Ok(top)
}

/// Left boundary of tile `(ti, tj)` (length `h`): the initial column at the
/// left edge, otherwise the stored right of the tile to the left.
pub fn left_for(
    p: &DpProblem,
    grid: TileGrid,
    store: &dyn CheckpointStore,
    ti: usize,
    tj: usize,
) -> Result<Boundary> {
    left_for_masked(p, grid, store, None, ti, tj)
}

/// [`left_for`] under a tile mask (`None`: exactly [`left_for`]): right of
/// a skipped tile the left boundary is all [`NEG_INF`]. Reads from `store`
/// only the right of `(ti, tj - 1)`, when `tj > 0` and that tile is
/// computed.
pub fn left_for_masked(
    p: &DpProblem,
    grid: TileGrid,
    store: &dyn CheckpointStore,
    mask: Option<&TileMask>,
    ti: usize,
    tj: usize,
) -> Result<Boundary> {
    let t = checked_coords(grid, ti, tj)?;
    if tj == 0 {
        return Ok(initial_left(p.mode, p.gaps, t.r0, t.r1));
    }
    if mask.is_some_and(|mk| !mk.computed(ti, tj - 1)) {
        return Ok(Boundary::filled(t.height(), NEG_INF, NEG_INF, NEG_INF));
    }
    let left = store.right(ti, tj - 1)?;
    check_len(&left, t.height(), "right", ti, tj - 1)?;
    Ok(left)
}

/// Recompute every H/E/F cell of tile `(ti, tj)` from its stored
/// boundaries (via [`top_for`] / [`left_for`]) on `s.grid`, with the kernel
/// that ran the forward pass (`s.kernel`; `p.kernel` is ignored). Returns
/// the tile interior only, row-major.
///
/// Errors: [`AwError::InvalidInput`] if `s.kernel` is `Auto` (summaries
/// carry a resolved kernel; it is never re-resolved), for a bad grid or
/// tile index; [`AwError::Unsupported`] if `s.kernel` cannot run here; and
/// store errors unchanged.
pub fn recompute_tile(
    p: &DpProblem,
    s: &ForwardSummary,
    store: &dyn CheckpointStore,
    ti: usize,
    tj: usize,
) -> Result<TileCells> {
    check_summary_kernel(s.kernel)?;
    Ok(recompute_view(p, s, store, None, ti, tj)?.0)
}

/// [`recompute_tile`] plus the top and left boundaries it was filled from.
/// The caller has checked `s.kernel` with [`check_summary_kernel`].
pub(crate) fn recompute_view(
    p: &DpProblem,
    s: &ForwardSummary,
    store: &dyn CheckpointStore,
    mask: Option<&TileMask>,
    ti: usize,
    tj: usize,
) -> Result<(TileCells, Boundary, Boundary)> {
    let grid = s.grid;
    check_scorer(p, grid)?;
    let t = checked_coords(grid, ti, tj)?;
    let top = top_for_masked(p, grid, store, mask, ti, tj)?;
    let left = left_for_masked(p, grid, store, mask, ti, tj)?;
    let mut cells = TileCells::default();
    fill_tile(
        s.kernel,
        p.mode,
        p.gaps,
        p.scorer,
        t,
        &top,
        &left,
        Some(&mut cells),
    );
    Ok((cells, top, left))
}

/// A summary's kernel must be resolved and runnable here.
pub(crate) fn check_summary_kernel(k: KernelKind) -> Result<()> {
    if k == KernelKind::Auto {
        return Err(AwError::InvalidInput(
            "ForwardSummary.kernel must be the resolved kernel of the forward pass, not auto"
                .into(),
        ));
    }
    k.resolve().map(|_| ())
}

pub(crate) fn check_scorer(p: &DpProblem, grid: TileGrid) -> Result<()> {
    if (p.scorer.rows(), p.scorer.cols()) != (grid.m, grid.n) {
        return Err(AwError::InvalidInput(format!(
            "grid is {}x{} but the scorer is {}x{}",
            grid.m,
            grid.n,
            p.scorer.rows(),
            p.scorer.cols()
        )));
    }
    Ok(())
}

/// A mask must have been made for `grid`'s shape.
pub(crate) fn check_mask(mask: Option<&TileMask>, grid: TileGrid) -> Result<()> {
    match mask {
        Some(mk) if grid.tile >= 1 && !mk.fits(grid) => Err(AwError::InvalidInput(format!(
            "tile mask is {}x{} but the grid has {}x{} tiles",
            mk.shape().0,
            mk.shape().1,
            grid.tiles_r(),
            grid.tiles_c()
        ))),
        _ => Ok(()),
    }
}

fn checked_coords(grid: TileGrid, ti: usize, tj: usize) -> Result<TileCoords> {
    if grid.tile == 0 {
        return Err(AwError::InvalidInput("tile size must be >= 1".into()));
    }
    if ti >= grid.tiles_r() || tj >= grid.tiles_c() {
        return Err(AwError::InvalidInput(format!(
            "tile ({ti},{tj}) outside the {}x{} grid",
            grid.tiles_r(),
            grid.tiles_c()
        )));
    }
    Ok(grid.coords(ti, tj))
}

fn check_len(b: &Boundary, want: usize, what: &str, ti: usize, tj: usize) -> Result<()> {
    if b.h.len() != want || b.e.len() != want || b.f.len() != want {
        return Err(AwError::Store(format!(
            "tile ({ti},{tj}): stored {what} boundary has length {}, expected {want}",
            b.h.len()
        )));
    }
    Ok(())
}

fn forward(
    p: &DpProblem,
    grid: TileGrid,
    store: &dyn CheckpointStore,
    progress: &dyn ProgressSink,
    mask: Option<&TileMask>,
    parallel: bool,
) -> Result<ForwardSummary> {
    let kernel = p.kernel.resolve()?;
    debug_assert!(
        p.mode != Mode::Lcs || p.gaps == GapModel { open: 0, extend: 0 },
        "Lcs mode requires GapModel {{ open: 0, extend: 0 }}, got {:?}",
        p.gaps
    );
    if grid.tile == 0 {
        return Err(AwError::InvalidInput("tile size must be >= 1".into()));
    }
    check_scorer(p, grid)?;
    check_mask(mask, grid)?;
    store.set_meta(TileMeta {
        mode: p.mode,
        gaps: p.gaps,
    });

    progress.event(ProgressEvent::StageStart {
        id: STAGE_FORWARD.into(),
        label: "DP forward".into(),
        total: grid.tile_count() as u64,
    });

    let mut end = EndTracker::new(p.mode, p.gaps, grid);
    for wf in grid.wavefronts() {
        let fill = |t: &TileCoords| -> Result<Option<TileResult>> {
            if mask.is_some_and(|mk| !mk.computed(t.ti, t.tj)) {
                return Ok(None);
            }
            let top = top_for_masked(p, grid, store, mask, t.ti, t.tj)?;
            let left = left_for_masked(p, grid, store, mask, t.ti, t.tj)?;
            let r = fill_tile(kernel, p.mode, p.gaps, p.scorer, *t, &top, &left, None);
            store.put(*t, &r)?;
            Ok(Some(r))
        };
        let results = map_tiles(&wf, parallel, fill);
        for (t, r) in wf.iter().zip(results) {
            if let Some(r) = r? {
                end.add(t, &r);
            }
        }
        progress.event(ProgressEvent::Advance {
            id: STAGE_FORWARD.into(),
            n: wf.len() as u64,
        });
    }

    progress.event(ProgressEvent::StageEnd {
        id: STAGE_FORWARD.into(),
    });
    let (score, i, j) = end.finish();
    Ok(ForwardSummary {
        score,
        end: (i, j),
        grid,
        kernel,
    })
}

/// Run `f` over the tiles of one wavefront, results in tile order.
fn map_tiles<T, F>(wf: &[TileCoords], parallel: bool, f: F) -> Vec<Result<T>>
where
    T: Send,
    F: Fn(&TileCoords) -> Result<T> + Sync + Send,
{
    #[cfg(feature = "native")]
    if parallel && wf.len() > 1 {
        use rayon::prelude::*;
        return wf.par_iter().map(f).collect();
    }
    #[cfg(not(feature = "native"))]
    let _ = parallel;
    wf.iter().map(f).collect()
}

/// End-cell accumulator over the candidate sets of each mode (see
/// [`run_forward`]): offer every computed tile's result with
/// [`EndTracker::add`], in any order, then read the end cell with
/// [`EndTracker::finish`]. The forward pass uses it; so does a caller that
/// fills tiles itself (the browser's worker pool), which gets exactly
/// [`run_forward`]'s [`ForwardSummary::score`] and [`ForwardSummary::end`].
///
/// Order independence: every candidate is compared with
/// [`super::tiebreak::better_end`], a total order, so the result does not
/// depend on the order tiles are added in, and adding a tile twice changes
/// nothing.
#[derive(Debug, Clone)]
pub struct EndTracker {
    mode: Mode,
    grid: TileGrid,
    best: (i32, usize, usize),
}

impl EndTracker {
    /// The tracker of a run in `mode` with `gaps` over `grid` (the gaps
    /// decide the end score of a Global/Lcs run with `m == 0` or `n == 0`).
    pub fn new(mode: Mode, gaps: GapModel, grid: TileGrid) -> EndTracker {
        let (m, n) = (grid.m, grid.n);
        let best = match mode {
            // (m, n) itself; only an empty matrix has no tile covering it.
            Mode::Global | Mode::Lcs => {
                let h = if m == 0 && n == 0 {
                    0
                } else if m == 0 {
                    initial_top(mode, gaps, 1, n + 1).h[n]
                } else if n == 0 {
                    initial_left(mode, gaps, 1, m + 1).h[m - 1]
                } else {
                    // Replaced by the bottom-right tile; stays NEG_INF only
                    // when a mask skips that tile.
                    NEG_INF
                };
                (h, m, n)
            }
            // Row 0 / col 0 cells have H = 0; (0, 0) is the smallest.
            Mode::Local => (0, 0, 0),
            // Edge cells (0, n) and (m, 0), both H = 0.
            Mode::SemiGlobal => {
                let (a, b) = ((0, 0, n), (0, m, 0));
                if better_end(a, b) {
                    a
                } else {
                    b
                }
            }
        };
        EndTracker { mode, grid, best }
    }

    fn offer(&mut self, c: (i32, usize, usize)) {
        if better_end(c, self.best) {
            self.best = c;
        }
    }

    /// Offer the result `r` of tile `t` (a tile of this tracker's grid).
    pub fn add(&mut self, t: &TileCoords, r: &TileResult) {
        let g = self.grid;
        let last_r = t.ti + 1 == g.tiles_r();
        let last_c = t.tj + 1 == g.tiles_c();
        match self.mode {
            Mode::Global | Mode::Lcs => {
                if last_r && last_c {
                    self.best = (r.right.h[t.height() - 1], g.m, g.n);
                }
            }
            Mode::Local => self.offer(r.best),
            Mode::SemiGlobal => {
                if last_r {
                    for (k, &h) in r.bottom.h.iter().enumerate() {
                        self.offer((h, g.m, t.c0 - 1 + k));
                    }
                }
                if last_c {
                    for (k, &h) in r.right.h.iter().enumerate() {
                        self.offer((h, t.r0 + k, g.n));
                    }
                }
            }
        }
    }

    /// The end cell so far as `(score, i, j)`: after every computed tile
    /// was added, [`run_forward`]'s score and end cell.
    pub fn finish(&self) -> (i32, usize, usize) {
        self.best
    }
}
