//! Arithmetic and tie-breaking rules, defined once.
//!
//! The reference traceback, the scalar kernel, every SIMD kernel and the
//! tiled traceback all use these functions, so they agree cell for cell and
//! choose the same path.
//!
//! Recurrences (cell `(i, j)`, 1-based):
//! - `E[i][j] = max(H[i][j-1] + open, E[i][j-1] + extend)` (gap in `a`, Left)
//! - `F[i][j] = max(H[i-1][j] + open, F[i-1][j] + extend)` (gap in `b`, Up)
//! - `H[i][j] = max(H[i-1][j-1] + s(i, j), E[i][j], F[i][j])`, and `max 0`
//!   in Local mode.
//!
//! Every `+` is [`sat_add`].

use super::types::{Mode, Op, NEG_INF};
use crate::GapModel;

/// `a + b`, saturating and then clamped at [`NEG_INF`]. For operands in the
/// DP's range (`>= NEG_INF`, penalties `> i32::MIN / 2`) this equals a plain
/// wrapping add followed by `max(NEG_INF)`, which is what SIMD kernels do.
#[inline(always)]
pub fn sat_add(a: i32, b: i32) -> i32 {
    a.saturating_add(b).max(NEG_INF)
}

/// Move out of the H layer at a cell with `i, j >= 1`, given its H value and
/// the three candidates `diag = H[i-1][j-1] + s`, `f = F[i][j]`, `e = E[i][j]`.
///
/// Prefers Diag, then Up (enter the F layer), then Left (enter the E layer).
/// In Lcs mode Diag is taken only when `is_match`; otherwise Up beats Left
/// (falling back to Diag only if neither gap layer explains `h`, which cannot
/// happen with zero gap penalties).
///
/// Check [`local_stop`] first.
#[inline]
pub fn h_move(mode: Mode, h: i32, diag: i32, f: i32, e: i32, is_match: bool) -> Op {
    if mode == Mode::Lcs && !is_match {
        if h == f {
            Op::Up
        } else if h == e {
            Op::Left
        } else {
            Op::Diag
        }
    } else if h == diag {
        Op::Diag
    } else if h == f {
        Op::Up
    } else {
        Op::Left
    }
}

/// Whether `E[i][j] = e` came from opening a gap at `h_left = H[i][j-1]`
/// (true: return to the H layer at `(i, j-1)`) rather than extending
/// `E[i][j-1]` (false: stay in the E layer). Opening wins ties.
#[inline]
pub fn e_from_open(e: i32, h_left: i32, gaps: GapModel) -> bool {
    e == sat_add(h_left, gaps.open)
}

/// Whether `F[i][j] = f` came from opening a gap at `h_up = H[i-1][j]`
/// (true: return to the H layer at `(i-1, j)`) rather than extending
/// `F[i-1][j]` (false: stay in the F layer). Opening wins ties.
#[inline]
pub fn f_from_open(f: i32, h_up: i32, gaps: GapModel) -> bool {
    f == sat_add(h_up, gaps.open)
}

/// Local traceback stops at the first H-layer cell with `H == 0`, checked
/// before choosing a move.
#[inline]
pub fn local_stop(mode: Mode, h: i32) -> bool {
    mode == Mode::Local && h == 0
}

/// End-cell order: `a` beats `b` if it has a larger score, or the same score
/// at a lexicographically smaller `(i, j)` (smaller `i` first, then `j`).
/// Entries are `(score, i, j)`.
///
/// End-cell candidate sets (the single source for the tiled engine):
/// - Global/Lcs: only `(m, n)`.
/// - Local: every cell `(i, j)` with `0 <= i <= m`, `0 <= j <= n`, row 0 and
///   col 0 included (their H is 0). If no H is positive the end is `(0, 0)`
///   with score 0 and an empty path. Tiles only cover `i, j >= 1`, so the
///   engine must take `(0, (0, 0))` as the initial candidate.
/// - SemiGlobal: the last row `(m, 0..=n)` and the last column `(0..=m, n)`,
///   including the H = 0 edge cells `(m, 0)` and `(0, n)`, which tiles never
///   cover and the engine must add itself.
/// - Order: larger H wins; on equal H the lexicographically smaller `(i, j)`
///   wins (smaller `i`, then smaller `j`).
#[inline]
pub fn better_end(a: (i32, usize, usize), b: (i32, usize, usize)) -> bool {
    a.0 > b.0 || (a.0 == b.0 && (a.1, a.2) < (b.1, b.2))
}
