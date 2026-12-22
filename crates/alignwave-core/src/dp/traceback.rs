//! Cross-tile traceback over a checkpointed forward pass.
//!
//! The forward pass keeps only tile boundaries. The traceback walks back
//! from the end cell and recomputes each tile it enters from those
//! boundaries, carrying the current layer (H/E/F) across tile edges. Every
//! move decision uses the rules in [`super::tiebreak`], exactly as
//! the full-matrix reference does, so the path is identical to it.

use super::engine::{
    check_mask, check_scorer, check_summary_kernel, recompute_view, DpProblem, ForwardSummary,
};
use super::mask::TileMask;
use super::store::CheckpointStore;
use super::tiebreak::{e_from_open, f_from_open, h_move, local_stop, sat_add};
use super::types::{Boundary, Mode, Op, TileCells, TileCoords};
use crate::{AwError, Result};

/// An alignment path from `start` to `end` (DP coordinates; cell `(i, j)`
/// has consumed `i` residues of `a` and `j` of `b`). `ops` run from `start`
/// to `end`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Path {
    pub start: (usize, usize),
    pub end: (usize, usize),
    pub ops: Vec<Op>,
}

impl Path {
    /// The two gapped rows of the aligned region `a[start.0..end.0]` vs
    /// `b[start.1..end.1]`, with `-` for gaps. For Global/Lcs this is the
    /// whole of both sequences; for Local and SemiGlobal it is only the
    /// aligned subsequences (unaligned flanks and free end gaps are not
    /// included).
    ///
    /// # Panics
    ///
    /// When `a` or `b` is shorter than the path needs (`end.0 > a.len()` or
    /// `end.1 > b.len()`), i.e. they are not the sequences the path was
    /// computed for.
    pub fn aligned(&self, a: &[u8], b: &[u8]) -> (Vec<u8>, Vec<u8>) {
        assert!(
            self.end.0 <= a.len() && self.end.1 <= b.len(),
            "Path::aligned: path ends at {:?} but the sequences have lengths ({}, {})",
            self.end,
            a.len(),
            b.len()
        );
        let (mut i, mut j) = self.start;
        let mut x = Vec::with_capacity(self.ops.len());
        let mut y = Vec::with_capacity(self.ops.len());
        for op in &self.ops {
            match op {
                Op::Diag => {
                    x.push(a[i]);
                    y.push(b[j]);
                    i += 1;
                    j += 1;
                }
                Op::Up => {
                    x.push(a[i]);
                    y.push(b'-');
                    i += 1;
                }
                Op::Left => {
                    x.push(b'-');
                    y.push(b[j]);
                    j += 1;
                }
            }
        }
        (x, y)
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Layer {
    H,
    E,
    F,
}

/// A recomputed tile plus the boundaries it was filled from, so cells in row
/// `r0 - 1` and col `c0 - 1` (needed for Diag, E-open and F-open decisions
/// at the tile's top/left edge) are readable too.
struct TileView {
    t: TileCoords,
    cells: TileCells,
    top: Boundary,
    left: Boundary,
}

impl TileView {
    fn load(
        p: &DpProblem,
        s: &ForwardSummary,
        store: &dyn CheckpointStore,
        mask: Option<&TileMask>,
        i: usize,
        j: usize,
    ) -> Result<TileView> {
        let (ti, tj) = ((i - 1) / s.grid.tile, (j - 1) / s.grid.tile);
        // From a finite end cell every move goes to a cell with a finite
        // score, and skipped cells have none, so this happens only when the
        // store's boundaries are not the forward pass's (corrupt or foreign
        // tiles, e.g. from a browser's OPFS): an error, not a panic.
        if mask.is_some_and(|mk| !mk.computed(ti, tj)) {
            return Err(AwError::Store(format!(
                "traceback entered skipped tile ({ti},{tj}) at cell ({i},{j}): \
                 the stored boundaries are inconsistent"
            )));
        }
        let (cells, top, left) = recompute_view(p, s, store, mask, ti, tj)?;
        Ok(TileView {
            t: cells.coords,
            cells,
            top,
            left,
        })
    }

    /// Whether `(i, j)` is in the tile interior.
    fn contains(&self, i: usize, j: usize) -> bool {
        (self.t.r0..self.t.r1).contains(&i) && (self.t.c0..self.t.c1).contains(&j)
    }

    /// `(H, E, F)` at `(i, j)` for `i` in `r0 - 1 .. r1`, `j` in `c0 - 1 .. c1`.
    fn at(&self, i: usize, j: usize) -> (i32, i32, i32) {
        let t = self.t;
        debug_assert!(i + 1 >= t.r0 && i < t.r1 && j + 1 >= t.c0 && j < t.c1);
        if i + 1 == t.r0 {
            let k = j + 1 - t.c0;
            (self.top.h[k], self.top.e[k], self.top.f[k])
        } else if j + 1 == t.c0 {
            let k = i - t.r0;
            (self.left.h[k], self.left.e[k], self.left.f[k])
        } else {
            let k = (i - t.r0) * t.width() + (j - t.c0);
            (self.cells.h[k], self.cells.e[k], self.cells.f[k])
        }
    }

    fn h(&self, i: usize, j: usize) -> i32 {
        self.at(i, j).0
    }
}

/// A masked run's end cell must be in a computed tile and, in Global/Lcs,
/// reachable from `(0, 0)` through computed cells.
fn check_reachable(mode: Mode, s: &ForwardSummary, mask: &TileMask) -> Result<()> {
    let (i, j) = s.end;
    if i >= 1 && j >= 1 {
        let (ti, tj) = ((i - 1) / s.grid.tile, (j - 1) / s.grid.tile);
        if !mask.computed(ti, tj) {
            return Err(AwError::InvalidInput(format!(
                "tile mask skips tile ({ti},{tj}), which holds the end cell ({i},{j})"
            )));
        }
    }
    if matches!(mode, Mode::Global | Mode::Lcs) && s.score < super::NEG_INF / 2 {
        return Err(AwError::InvalidInput(format!(
            "tile mask cuts every path from (0,0) to the end cell ({i},{j})"
        )));
    }
    Ok(())
}

/// Trace the optimal path back from `s.end`, recomputing each tile the walk
/// enters from the boundaries in `store` with `s.kernel` (the kernel that
/// wrote them; `p.kernel` is ignored).
///
/// Matches `dp::reference` (feature `testing`) exactly (ops, start, end):
/// - Global/Lcs: forced moves along row 0 / col 0 to `start = (0, 0)`.
/// - Local: stops at the first H-layer cell with `H == 0` (that cell is
///   `start`); an end of `(0, 0)` gives an empty path.
/// - SemiGlobal: stops on reaching row 0 or col 0 (that cell is `start`).
/// - Lcs takes Diag only on a match.
///
/// At most two recomputed tiles are in memory at once: the current one and,
/// while it is built, the one being entered. Each tile on the path is
/// recomputed once (the path is monotone, so a tile is never re-entered),
/// and the store is read only for those tiles' top/left neighbours.
///
/// Errors: [`AwError::InvalidInput`] if `s.kernel` is `Auto` or the
/// summary's grid does not fit the scorer or its end cell,
/// [`AwError::Unsupported`] if `s.kernel` cannot run here, and store errors
/// unchanged.
pub fn traceback(p: &DpProblem, s: &ForwardSummary, store: &dyn CheckpointStore) -> Result<Path> {
    traceback_masked(p, s, store, None)
}

/// [`traceback`] of a [`super::run_forward_masked`] run, with the same
/// `mask` (`None`: exactly [`traceback`]).
///
/// Skipped tiles are never recomputed or read from `store`; their cells are
/// [`super::NEG_INF`] to the walk (see [`super::mask`]). The walk never
/// enters a skipped tile: from an end cell with a finite score every move
/// goes to a cell with a finite score, and skipped cells have none, so
/// entering one means the store does not hold this forward pass's
/// boundaries, an [`AwError::Store`]. Masks that cut every path to the end
/// cell are rejected up front (below).
///
/// Errors: as [`traceback`], plus [`AwError::InvalidInput`] when the mask
/// was made for a different grid shape, when the end cell lies in a skipped
/// tile, or (Global/Lcs) when the mask cuts every path from `(0, 0)` to the
/// end cell (its score is below `NEG_INF / 2`, i.e. it was derived only from
/// skipped cells). These are checked before the walk starts.
pub fn traceback_masked(
    p: &DpProblem,
    s: &ForwardSummary,
    store: &dyn CheckpointStore,
    mask: Option<&TileMask>,
) -> Result<Path> {
    let mut walk = TracebackWalk::new(p, s, mask)?;
    match walk.run(p, s, store, mask, false)? {
        Resume::Done(path) => Ok(path),
        Resume::Need(_) => unreachable!("run without precheck never asks for tiles"),
    }
}

/// What [`TracebackWalk::resume`] returns.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Resume {
    /// The walk is about to enter a tile and the store lacks some of the
    /// stored tiles it is recomputed from: these `(ti, tj)` (the tile above
    /// or, below a skipped tile, the diagonal one, and the tile to the
    /// left). Add them to the store and resume.
    Need(Vec<(usize, usize)>),
    /// The finished path, as [`traceback_masked`] gives it.
    Done(Path),
}

/// [`traceback_masked`] as a resumable walk, for a caller whose tiles
/// arrive asynchronously (the browser reads them from OPFS with promises):
/// [`TracebackWalk::resume`] walks until it needs a tile the store does not
/// hold ([`CheckpointStore::contains`]), returns [`Resume::Need`] with the
/// walk's state kept, and continues from there on the next call. The path
/// is exactly [`traceback_masked`]'s (it is the same walk; that function is
/// this one run with a store that holds everything).
pub struct TracebackWalk {
    i: usize,
    j: usize,
    end: (usize, usize),
    layer: Layer,
    ops: Vec<Op>,
    view: Option<TileView>,
    done: bool,
}

/// The stored tiles that tile `(ti, tj)` is recomputed from (see
/// [`super::top_for_masked`] / [`super::left_for_masked`]).
pub fn tile_sources(mask: Option<&TileMask>, ti: usize, tj: usize) -> Vec<(usize, usize)> {
    let computed = |a: usize, b: usize| mask.is_none_or(|mk| mk.computed(a, b));
    let mut v = Vec::new();
    if ti > 0 {
        if computed(ti - 1, tj) {
            v.push((ti - 1, tj));
        } else if tj > 0 && computed(ti - 1, tj - 1) {
            v.push((ti - 1, tj - 1));
        }
    }
    if tj > 0 && computed(ti, tj - 1) {
        v.push((ti, tj - 1));
    }
    v
}

impl TracebackWalk {
    /// Start the walk of `s` (checks and errors as [`traceback_masked`],
    /// before any store access).
    pub fn new(
        p: &DpProblem,
        s: &ForwardSummary,
        mask: Option<&TileMask>,
    ) -> Result<TracebackWalk> {
        check_summary_kernel(s.kernel)?;
        let grid = s.grid;
        check_scorer(p, grid)?;
        if grid.tile == 0 {
            return Err(AwError::InvalidInput("tile size must be >= 1".into()));
        }
        check_mask(mask, grid)?;
        let end = s.end;
        if end.0 > grid.m || end.1 > grid.n {
            return Err(AwError::InvalidInput(format!(
                "end cell {end:?} outside the {}x{} DP",
                grid.m, grid.n
            )));
        }
        if let Some(mk) = mask {
            check_reachable(p.mode, s, mk)?;
        }
        Ok(TracebackWalk {
            i: end.0,
            j: end.1,
            end,
            layer: Layer::H,
            ops: Vec::new(),
            view: None,
            done: false,
        })
    }

    /// Continue the walk with `store` (`p`, `s` and `mask` as given to
    /// [`TracebackWalk::new`]). Errors as [`traceback_masked`];
    /// `InvalidInput` after the walk is done.
    pub fn resume(
        &mut self,
        p: &DpProblem,
        s: &ForwardSummary,
        store: &dyn CheckpointStore,
        mask: Option<&TileMask>,
    ) -> Result<Resume> {
        self.run(p, s, store, mask, true)
    }

    fn run(
        &mut self,
        p: &DpProblem,
        s: &ForwardSummary,
        store: &dyn CheckpointStore,
        mask: Option<&TileMask>,
        precheck: bool,
    ) -> Result<Resume> {
        if self.done {
            return Err(AwError::InvalidInput(
                "the traceback is already done".into(),
            ));
        }
        let mut srow = [0i32; 1];
        loop {
            let (i, j) = (self.i, self.j);
            if i == 0 || j == 0 {
                match p.mode {
                    Mode::Global | Mode::Lcs => {
                        // Forced moves along row 0 / col 0 back to the corner.
                        self.ops.extend(std::iter::repeat_n(Op::Up, i));
                        self.ops.extend(std::iter::repeat_n(Op::Left, j));
                        self.i = 0;
                        self.j = 0;
                    }
                    Mode::Local | Mode::SemiGlobal => {}
                }
                break;
            }
            // The only recomputed tile kept across iterations. Replacing it
            // builds the new view first and then drops the old one, so at
            // most two exist.
            if !self.view.as_ref().is_some_and(|v| v.contains(i, j)) {
                if precheck {
                    let (ti, tj) = ((i - 1) / s.grid.tile, (j - 1) / s.grid.tile);
                    let need: Vec<(usize, usize)> = tile_sources(mask, ti, tj)
                        .into_iter()
                        .filter(|&(a, b)| !store.contains(a, b))
                        .collect();
                    if !need.is_empty() {
                        return Ok(Resume::Need(need));
                    }
                }
                self.view = Some(TileView::load(p, s, store, mask, i, j)?);
            }
            let v = self.view.as_ref().expect("view loaded above");
            let (hv, ev, fv) = v.at(i, j);
            match self.layer {
                Layer::H => {
                    if local_stop(p.mode, hv) {
                        break;
                    }
                    p.scorer.fill_row(i - 1, j - 1, &mut srow);
                    let diag = sat_add(v.h(i - 1, j - 1), srow[0]);
                    let mv = h_move(p.mode, hv, diag, fv, ev, p.scorer.is_match(i - 1, j - 1));
                    match mv {
                        Op::Diag => {
                            self.ops.push(Op::Diag);
                            self.i -= 1;
                            self.j -= 1;
                        }
                        Op::Up => self.layer = Layer::F,
                        Op::Left => self.layer = Layer::E,
                    }
                }
                Layer::F => {
                    self.ops.push(Op::Up);
                    if f_from_open(fv, v.h(i - 1, j), p.gaps) {
                        self.layer = Layer::H;
                    }
                    self.i -= 1;
                }
                Layer::E => {
                    self.ops.push(Op::Left);
                    if e_from_open(ev, v.h(i, j - 1), p.gaps) {
                        self.layer = Layer::H;
                    }
                    self.j -= 1;
                }
            }
        }
        self.done = true;
        self.view = None;
        let mut ops = std::mem::take(&mut self.ops);
        ops.reverse();
        Ok(Resume::Done(Path {
            start: (self.i, self.j),
            end: self.end,
            ops,
        }))
    }
}
