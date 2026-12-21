//! Full-matrix textbook Gotoh DP and traceback: the test oracle.
//!
//! O(mn) memory. Not for production use; only built for tests and under the
//! `testing` feature.

use super::scorer::CellScorer;
use super::tiebreak::{better_end, e_from_open, f_from_open, h_move, local_stop, sat_add};
use super::types::{initial_left, initial_top, Mode, Op};
use crate::GapModel;

/// The three DP layers, each row-major `(m + 1) x (n + 1)` including row 0
/// and col 0: `(H, E, F)`.
pub fn full_matrices(
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
) -> (Vec<i32>, Vec<i32>, Vec<i32>) {
    let (m, n) = (scorer.rows(), scorer.cols());
    let w = n + 1;
    let size = (m + 1) * w;
    let (mut h, mut e, mut f) = (vec![0; size], vec![0; size], vec![0; size]);
    let top = initial_top(mode, gaps, 1, n + 1);
    h[..w].copy_from_slice(&top.h);
    e[..w].copy_from_slice(&top.e);
    f[..w].copy_from_slice(&top.f);
    let left = initial_left(mode, gaps, 1, m + 1);
    for i in 1..=m {
        h[i * w] = left.h[i - 1];
        e[i * w] = left.e[i - 1];
        f[i * w] = left.f[i - 1];
    }
    let mut s = [0i32; 1];
    for i in 1..=m {
        for j in 1..=n {
            scorer.fill_row(i - 1, j - 1, &mut s);
            let ev =
                sat_add(h[i * w + j - 1], gaps.open).max(sat_add(e[i * w + j - 1], gaps.extend));
            let fv = sat_add(h[(i - 1) * w + j], gaps.open)
                .max(sat_add(f[(i - 1) * w + j], gaps.extend));
            let diag = sat_add(h[(i - 1) * w + j - 1], s[0]);
            let mut hv = diag.max(ev).max(fv);
            if mode == Mode::Local {
                hv = hv.max(0);
            }
            h[i * w + j] = hv;
            e[i * w + j] = ev;
            f[i * w + j] = fv;
        }
    }
    (h, e, f)
}

/// The end cell of the traceback (rulings R4). Same candidate sets and order
/// as documented on [`super::tiebreak::better_end`]:
/// - Global/Lcs: `(m, n)`.
/// - Local: max H over all cells `0..=m x 0..=n`, ties to the smallest
///   `(i, j)`. If no cell is positive this is `(0, 0)`.
/// - SemiGlobal: max H over the last row `(m, 0..=n)` and the last column
///   `(0..=m, n)`, same tie rule. `(0, n)` and `(m, 0)` are candidates with
///   `H = 0`.
pub fn end_cell(mode: Mode, h: &[i32], m: usize, n: usize) -> (usize, usize) {
    let w = n + 1;
    let at = |i: usize, j: usize| (h[i * w + j], i, j);
    match mode {
        Mode::Global | Mode::Lcs => (m, n),
        Mode::Local => {
            let mut best = at(0, 0);
            for i in 0..=m {
                for j in 0..=n {
                    if better_end(at(i, j), best) {
                        best = at(i, j);
                    }
                }
            }
            (best.1, best.2)
        }
        Mode::SemiGlobal => {
            let mut best = at(m, n);
            for c in (0..=m).map(|i| at(i, n)).chain((0..=n).map(|j| at(m, j))) {
                if better_end(c, best) {
                    best = c;
                }
            }
            (best.1, best.2)
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Layer {
    H,
    E,
    F,
}

/// Full DP and traceback: `(score, ops, start, end)`, `ops` running from
/// `start` to `end`. Global/Lcs start at `(0, 0)`. Local starts where the
/// walk met `H == 0`; SemiGlobal where it reached row 0 or column 0 (free
/// leading/trailing gaps are not emitted).
pub fn full_dp(
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
) -> (i32, Vec<Op>, (usize, usize), (usize, usize)) {
    debug_assert!(
        gaps.open <= gaps.extend,
        "gap open must be <= gap extend: {gaps:?}"
    );
    let (m, n) = (scorer.rows(), scorer.cols());
    let w = n + 1;
    let (h, e, f) = full_matrices(mode, gaps, scorer);
    let end = end_cell(mode, &h, m, n);
    let score = h[end.0 * w + end.1];

    let (mut i, mut j) = end;
    let mut layer = Layer::H;
    let mut ops = Vec::new();
    let mut s = [0i32; 1];
    loop {
        if i == 0 || j == 0 {
            match mode {
                Mode::Global | Mode::Lcs => {
                    // Forced moves along row 0 / col 0 back to the corner.
                    ops.extend(std::iter::repeat(Op::Up).take(i));
                    ops.extend(std::iter::repeat(Op::Left).take(j));
                    i = 0;
                    j = 0;
                }
                Mode::Local | Mode::SemiGlobal => {}
            }
            break;
        }
        match layer {
            Layer::H => {
                let hv = h[i * w + j];
                if local_stop(mode, hv) {
                    break;
                }
                scorer.fill_row(i - 1, j - 1, &mut s);
                let diag = sat_add(h[(i - 1) * w + j - 1], s[0]);
                let mv = h_move(
                    mode,
                    hv,
                    diag,
                    f[i * w + j],
                    e[i * w + j],
                    scorer.is_match(i - 1, j - 1),
                );
                match mv {
                    Op::Diag => {
                        ops.push(Op::Diag);
                        i -= 1;
                        j -= 1;
                    }
                    Op::Up => layer = Layer::F,
                    Op::Left => layer = Layer::E,
                }
            }
            Layer::F => {
                ops.push(Op::Up);
                if f_from_open(f[i * w + j], h[(i - 1) * w + j], gaps) {
                    layer = Layer::H;
                }
                i -= 1;
            }
            Layer::E => {
                ops.push(Op::Left);
                if e_from_open(e[i * w + j], h[i * w + j - 1], gaps) {
                    layer = Layer::H;
                }
                j -= 1;
            }
        }
    }
    ops.reverse();
    (score, ops, (i, j), end)
}
