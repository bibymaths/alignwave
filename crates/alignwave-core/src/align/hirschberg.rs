//! Linear-space global alignment that returns the *canonical* path.
//!
//! The canonical path is the one the tiled engine's [`crate::traceback()`]
//! (and the full-matrix reference) returns: a greedy walk back from
//! `(m, n)` that decides each move with the rules in
//! [`crate::dp::tiebreak`] (Diag > Up > Left in the H layer, open beats
//! extend in E/F). `--no-playback` must give the identical alignment, so
//! this module reproduces that walk exactly.
//!
//! # Why this is not textbook Myers–Miller
//!
//! Myers–Miller splits at the middle row by combining a forward and a
//! reverse DP and picking a crossing point that maximises the sum. When
//! several co-optimal paths exist it can pick a crossing that the greedy
//! backward walk would never take, so its alignment can differ from the
//! tiled engine's. Instead, this divide and conquer is driven only by
//! forward DP values, which are all the greedy walk ever reads:
//!
//! 1. A region is rows `r0..=r1`, cols `0..=c`, with the H/E/F values of
//!    row `r0` given (the top boundary) and col 0 from
//!    [`crate::initial_left`]. The walk enters it at `(r1, c)` in some layer
//!    and must be followed until it first reaches row `r0`.
//! 2. Fill rows `r0+1..=mid` (one [`crate::fill_tile`] call) keeping only
//!    row `mid`.
//! 3. Recurse into the bottom half (rows `mid..=r1`, top boundary row
//!    `mid`). It returns where the walk first reaches row `mid`: a cell
//!    `(mid, c')` plus the current layer.
//! 4. Recurse into the top half, rows `r0..=mid`, restricted to cols
//!    `0..=c'`, entering at `(mid, c')` in that layer. The restriction is
//!    exact: the walk from `(i, j)` only reads cells `(<= i, <= j)`, and a
//!    DP value depends only on cells above and to the left of it.
//! 5. Below [`LEAF_CELLS`] cells (or at a single row) a leaf fills its
//!    region with `keep` and walks it with the same tiebreak functions as
//!    the traceback.
//!
//! Every region is one "tile" with a given top and left boundary, so all
//! fills go through [`crate::fill_tile`] with the resolved kernel and the
//! values are bit-identical to the tiled engine's.
//!
//! Cost: recursion depth is `O(log m)` and each level keeps one row, so
//! memory is `O(n log m)`; each level of the recursion refills at most
//! `m x n` cells, so time is `O(m n log m)` (Myers–Miller is `O(m n)` time,
//! `O(n)` memory, but not canonical).

use std::cell::Cell;

use crate::dp::tiebreak::{e_from_open, f_from_open, h_move, local_stop, sat_add};
use crate::dp::{
    fill_tile, initial_left, initial_top, Boundary, CellScorer, KernelKind, Mode, Op, Path,
    ResidueScorer, TileCells, TileCoords,
};
use crate::progress::{NoProgress, ProgressEvent, ProgressSink};
use crate::{GapModel, SubstMatrix};

/// Progress stage id of the linear-space global pass.
pub const STAGE_HIRSCHBERG: &str = "dp.hirschberg";

/// Leaf size in DP cells: regions at or below this are filled whole.
pub(crate) const LEAF_CELLS: usize = 4096;

/// Global (Gotoh) alignment of `a` vs `b` in `O(n log m)` memory.
///
/// Returns the score in quarter units and exactly the path that
/// [`crate::run_forward`] + [`crate::traceback()`] give for
/// [`Mode::Global`] (same ops, ties included); see the module docs for
/// how. Uses the best available kernel ([`KernelKind::Auto`]).
///
/// # Panics
///
/// When `g` breaks `open <= extend <= 0` (which [`GapModel::new`]
/// enforces; the fields are public, so a struct literal can bypass it).
/// The check runs in release builds too: an invalid model would otherwise
/// give a wrong path silently.
pub fn hirschberg(a: &[u8], b: &[u8], m: &SubstMatrix, g: GapModel) -> (i32, Path) {
    hirschberg_leaf(a, b, m, g, LEAF_CELLS)
}

/// [`hirschberg`] with a chosen leaf size, so tests can force the deepest
/// recursion (`leaf_cells = 1`). Re-exported only under `testing`.
#[doc(hidden)]
pub fn hirschberg_leaf(
    a: &[u8],
    b: &[u8],
    m: &SubstMatrix,
    g: GapModel,
    leaf_cells: usize,
) -> (i32, Path) {
    assert!(
        g.open <= g.extend && g.extend <= 0,
        "hirschberg: gap open must be <= gap extend <= 0, got {g:?}"
    );
    let kernel = KernelKind::Auto
        .resolve()
        .expect("KernelKind::Auto always resolves");
    let s = ResidueScorer::new(a, b, m);
    linear_global(g, &s, kernel, leaf_cells, &NoProgress)
}

/// The linear-space canonical global alignment over any scorer, with a
/// resolved `kernel`. Emits [`STAGE_HIRSCHBERG`] with `total = m` (rows)
/// and one `Advance` per leaf (the rows it covered).
pub(crate) fn linear_global(
    gaps: GapModel,
    scorer: &dyn CellScorer,
    kernel: KernelKind,
    leaf_cells: usize,
    progress: &dyn ProgressSink,
) -> (i32, Path) {
    debug_assert!(kernel != KernelKind::Auto && kernel.is_available());
    debug_assert!(
        gaps.open <= gaps.extend && gaps.extend <= 0,
        "gap open must be <= gap extend <= 0: {gaps:?}"
    );
    let mode = Mode::Global;
    let (m, n) = (scorer.rows(), scorer.cols());
    progress.event(ProgressEvent::StageStart {
        id: STAGE_HIRSCHBERG.into(),
        label: "DP linear-space global".into(),
        total: m as u64,
    });
    let (score, ops) = if m == 0 || n == 0 {
        let score = if m > 0 {
            initial_left(mode, gaps, 1, m + 1).h[m - 1]
        } else if n > 0 {
            initial_top(mode, gaps, 1, n + 1).h[n]
        } else {
            0
        };
        let mut ops = vec![Op::Up; m];
        ops.extend(std::iter::repeat_n(Op::Left, n));
        if m > 0 {
            advance(progress, m);
        }
        (score, ops)
    } else {
        let ctx = Ctx {
            mode,
            gaps,
            scorer,
            kernel,
            leaf_cells: leaf_cells.max(1),
            progress,
            score: Cell::new(None),
        };
        let mut cur = Cursor {
            i: m,
            j: n,
            layer: Layer::H,
        };
        // Walk order (end to start); reversed at the end.
        let mut ops = Vec::with_capacity(m + n);
        ctx.solve(&initial_top(mode, gaps, 1, n + 1), 0, &mut cur, &mut ops);
        debug_assert_eq!(cur.i, 0);
        // Forced moves along row 0 back to the corner.
        ops.extend(std::iter::repeat_n(Op::Left, cur.j));
        ops.reverse();
        let score = ctx.score.get().expect("the first leaf records H(m, n)");
        (score, ops)
    };
    progress.event(ProgressEvent::StageEnd {
        id: STAGE_HIRSCHBERG.into(),
    });
    (
        score,
        Path {
            start: (0, 0),
            end: (m, n),
            ops,
        },
    )
}

fn advance(progress: &dyn ProgressSink, rows: usize) {
    progress.event(ProgressEvent::Advance {
        id: STAGE_HIRSCHBERG.into(),
        n: rows as u64,
    });
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Layer {
    H,
    E,
    F,
}

/// Position of the backward walk: cell `(i, j)` in `layer`.
#[derive(Debug, Clone, Copy)]
struct Cursor {
    i: usize,
    j: usize,
    layer: Layer,
}

struct Ctx<'a> {
    mode: Mode,
    gaps: GapModel,
    scorer: &'a dyn CellScorer,
    kernel: KernelKind,
    leaf_cells: usize,
    progress: &'a dyn ProgressSink,
    /// `H(m, n)`, recorded by the first leaf (the one the walk starts in).
    score: Cell<Option<i32>>,
}

impl Ctx<'_> {
    /// Follow the walk from `cur` (row `cur.i > r0`, col `cur.j`) until it
    /// first reaches row `r0`, appending its ops in walk order. `top` holds
    /// row `r0` for cols `0..=cur.j`. On return `cur.i == r0`.
    fn solve(&self, top: &Boundary, r0: usize, cur: &mut Cursor, ops: &mut Vec<Op>) {
        let (r1, c) = (cur.i, cur.j);
        debug_assert!(r1 > r0 && top.len() == c + 1);
        let rows = r1 - r0;
        if c == 0 {
            // Col 0: forced Up moves (Global/Lcs).
            ops.extend(std::iter::repeat_n(Op::Up, rows));
            cur.i = r0;
            cur.layer = Layer::H;
            advance(self.progress, rows);
            return;
        }
        if rows == 1 || rows.saturating_mul(c) <= self.leaf_cells {
            self.leaf(top, r0, cur, ops);
            advance(self.progress, rows);
            return;
        }
        let mid = r0 + rows / 2;
        let t = TileCoords {
            ti: 0,
            tj: 0,
            r0: r0 + 1,
            r1: mid + 1,
            c0: 1,
            c1: c + 1,
        };
        let left = initial_left(self.mode, self.gaps, r0 + 1, mid + 1);
        let mid_row = fill_tile(
            self.kernel,
            self.mode,
            self.gaps,
            self.scorer,
            t,
            top,
            &left,
            None,
        )
        .bottom;
        drop(left);
        self.solve(&mid_row, mid, cur, ops);
        drop(mid_row);
        debug_assert_eq!(cur.i, mid);
        let k = cur.j + 1;
        let top2 = Boundary {
            h: top.h[..k].to_vec(),
            e: top.e[..k].to_vec(),
            f: top.f[..k].to_vec(),
        };
        self.solve(&top2, r0, cur, ops);
    }

    /// Fill rows `r0+1..=cur.i`, cols `1..=cur.j` whole and walk them back
    /// to row `r0`, exactly as [`crate::traceback()`] does.
    fn leaf(&self, top: &Boundary, r0: usize, cur: &mut Cursor, ops: &mut Vec<Op>) {
        let (r1, c) = (cur.i, cur.j);
        let t = TileCoords {
            ti: 0,
            tj: 0,
            r0: r0 + 1,
            r1: r1 + 1,
            c0: 1,
            c1: c + 1,
        };
        let left = initial_left(self.mode, self.gaps, r0 + 1, r1 + 1);
        let mut cells = TileCells::default();
        fill_tile(
            self.kernel,
            self.mode,
            self.gaps,
            self.scorer,
            t,
            top,
            &left,
            Some(&mut cells),
        );
        let w = c;
        // (H, E, F) at (i, j) for i in r0..=r1, j in 0..=c.
        let at = |i: usize, j: usize| -> (i32, i32, i32) {
            if i == r0 {
                (top.h[j], top.e[j], top.f[j])
            } else if j == 0 {
                let k = i - r0 - 1;
                (left.h[k], left.e[k], left.f[k])
            } else {
                let k = (i - r0 - 1) * w + (j - 1);
                (cells.h[k], cells.e[k], cells.f[k])
            }
        };
        if self.score.get().is_none() {
            debug_assert_eq!(cur.layer, Layer::H);
            self.score.set(Some(at(cur.i, cur.j).0));
        }
        let mut srow = [0i32; 1];
        while cur.i > r0 {
            let (i, j) = (cur.i, cur.j);
            if j == 0 {
                // Forced moves along col 0.
                ops.extend(std::iter::repeat_n(Op::Up, i - r0));
                cur.i = r0;
                cur.layer = Layer::H;
                break;
            }
            let (hv, ev, fv) = at(i, j);
            match cur.layer {
                Layer::H => {
                    debug_assert!(!local_stop(self.mode, hv));
                    self.scorer.fill_row(i - 1, j - 1, &mut srow);
                    let diag = sat_add(at(i - 1, j - 1).0, srow[0]);
                    let is_match = self.scorer.is_match(i - 1, j - 1);
                    match h_move(self.mode, hv, diag, fv, ev, is_match) {
                        Op::Diag => {
                            ops.push(Op::Diag);
                            cur.i -= 1;
                            cur.j -= 1;
                        }
                        Op::Up => cur.layer = Layer::F,
                        Op::Left => cur.layer = Layer::E,
                    }
                }
                Layer::F => {
                    ops.push(Op::Up);
                    if f_from_open(fv, at(i - 1, j).0, self.gaps) {
                        cur.layer = Layer::H;
                    }
                    cur.i -= 1;
                }
                Layer::E => {
                    ops.push(Op::Left);
                    if e_from_open(ev, at(i, j - 1).0, self.gaps) {
                        cur.layer = Layer::H;
                    }
                    cur.j -= 1;
                }
            }
        }
    }
}
