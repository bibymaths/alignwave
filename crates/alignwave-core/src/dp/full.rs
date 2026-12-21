//! The assembled H layer of the whole DP matrix, for the text export of
//! small problems ([`crate::io::write_full_matrix_tsv`]).

use super::engine::{recompute_tile, DpProblem, ForwardSummary};
use super::store::CheckpointStore;
use super::types::{initial_left, initial_top};
use crate::{AwError, Result};

/// Largest `(m + 1) * (n + 1)` that [`assemble_h`] and the text export accept.
pub const FULL_MATRIX_MAX_CELLS: usize = 4_000_000;

/// The H layer of cells `(0..=m) x (0..=n)`, row-major, in internal
/// (quarter) units. `h.len() == rows * cols` with `rows = m + 1` and
/// `cols = n + 1`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct FullMatrix {
    pub rows: usize,
    pub cols: usize,
    pub h: Vec<i32>,
}

/// Assemble the full H matrix of a finished forward pass: row 0 and col 0
/// from the initial edges, every other cell by recomputing each tile of
/// `s.grid` with [`recompute_tile`] (same parameters, same kernel).
///
/// Errors: [`AwError::InvalidInput`] when `(m + 1) * (n + 1)` exceeds
/// [`FULL_MATRIX_MAX_CELLS`] (checked before allocating); store and
/// recompute errors unchanged.
pub fn assemble_h(
    p: &DpProblem,
    s: &ForwardSummary,
    store: &dyn CheckpointStore,
) -> Result<FullMatrix> {
    let (m, n) = (s.grid.m, s.grid.n);
    let (rows, cols) = (m + 1, n + 1);
    match rows.checked_mul(cols) {
        Some(c) if c <= FULL_MATRIX_MAX_CELLS => {}
        _ => {
            return Err(AwError::InvalidInput(format!(
                "full matrix of {rows}x{cols} cells exceeds the {FULL_MATRIX_MAX_CELLS}-cell limit"
            )))
        }
    }
    let mut h = vec![0i32; rows * cols];
    h[..cols].copy_from_slice(&initial_top(p.mode, p.gaps, 1, n + 1).h);
    let left = initial_left(p.mode, p.gaps, 1, m + 1);
    for i in 1..=m {
        h[i * cols] = left.h[i - 1];
    }
    for ti in 0..s.grid.tiles_r() {
        for tj in 0..s.grid.tiles_c() {
            let cells = recompute_tile(p, s, store, ti, tj)?;
            let t = cells.coords;
            let w = t.width();
            for (r, row) in cells.h.chunks_exact(w).enumerate() {
                let at = (t.r0 + r) * cols + t.c0;
                h[at..at + w].copy_from_slice(row);
            }
        }
    }
    Ok(FullMatrix { rows, cols, h })
}

/// The traceback direction of every cell of a small DP, one byte per cell,
/// row-major `rows x cols` = `(m + 1) x (n + 1)` (see
/// [`traceback_chars`]).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct CharMatrix {
    pub rows: usize,
    pub cols: usize,
    pub cells: Vec<u8>,
}

/// The H-layer traceback direction of every cell of a finished forward
/// pass, as upstream SequenceAligner's pointer matrices hold it (`D`
/// diagonal, `U` up, `L` left, `S` start/stop):
///
/// - Interior cells `(i, j >= 1)`: `S` where the traceback stops in Local
///   mode ([`super::tiebreak::local_stop`]: `H == 0`); otherwise the move
///   [`super::tiebreak::h_move`] takes out of the H layer (Diag, then Up,
///   then Left; in Lcs mode Diag only on a match) from the cell's H, E, F
///   and `H[i-1][j-1] + s(i, j)`. This is the direction the traceback
///   leaves the cell by when it is in the H layer; inside a gap run
///   (E or F layer, open-or-extend chosen by `e_from_open` / `f_from_open`)
///   it may continue differently, which one byte per cell cannot show.
/// - `(0, 0)`: `S`. Row 0 (`j >= 1`): `L` in Global and Lcs mode (the
///   path runs left to `(0, 0)`), `S` in Local and SemiGlobal mode (free
///   leading gaps: the path starts there). Column 0 (`i >= 1`): `U` in
///   Global and Lcs mode, `S` otherwise.
///
/// The H, E and F layers come from recomputing every tile of `s.grid`
/// ([`recompute_tile`]). Errors: [`AwError::InvalidInput`] when
/// `(m + 1) * (n + 1)` exceeds [`FULL_MATRIX_MAX_CELLS`]; store and
/// recompute errors unchanged.
pub fn traceback_chars(
    p: &DpProblem,
    s: &ForwardSummary,
    store: &dyn CheckpointStore,
) -> Result<CharMatrix> {
    use super::tiebreak::{h_move, local_stop, sat_add};
    use super::types::{Mode, Op};
    let (m, n) = (s.grid.m, s.grid.n);
    let (rows, cols) = (m + 1, n + 1);
    match rows.checked_mul(cols) {
        Some(c) if c <= FULL_MATRIX_MAX_CELLS => {}
        _ => {
            return Err(AwError::InvalidInput(format!(
                "traceback matrix of {rows}x{cols} cells exceeds the {FULL_MATRIX_MAX_CELLS}-cell limit"
            )))
        }
    }
    let size = rows * cols;
    let (mut h, mut e, mut f) = (vec![0i32; size], vec![0i32; size], vec![0i32; size]);
    let top = initial_top(p.mode, p.gaps, 1, n + 1);
    h[..cols].copy_from_slice(&top.h);
    let left = initial_left(p.mode, p.gaps, 1, m + 1);
    for i in 1..=m {
        h[i * cols] = left.h[i - 1];
    }
    for ti in 0..s.grid.tiles_r() {
        for tj in 0..s.grid.tiles_c() {
            let c = recompute_tile(p, s, store, ti, tj)?;
            let t = c.coords;
            let w = t.width();
            for r in 0..t.height() {
                let at = (t.r0 + r) * cols + t.c0;
                h[at..at + w].copy_from_slice(&c.h[r * w..(r + 1) * w]);
                e[at..at + w].copy_from_slice(&c.e[r * w..(r + 1) * w]);
                f[at..at + w].copy_from_slice(&c.f[r * w..(r + 1) * w]);
            }
        }
    }
    let edges_move = matches!(p.mode, Mode::Global | Mode::Lcs);
    let mut cells = vec![b'S'; size];
    cells[1..cols].fill(if edges_move { b'L' } else { b'S' });
    let mut sc = [0i32; 1];
    for i in 1..=m {
        cells[i * cols] = if edges_move { b'U' } else { b'S' };
        for j in 1..=n {
            let k = i * cols + j;
            if local_stop(p.mode, h[k]) {
                continue; // 'S'
            }
            p.scorer.fill_row(i - 1, j - 1, &mut sc);
            let diag = sat_add(h[(i - 1) * cols + j - 1], sc[0]);
            let is_match = p.scorer.is_match(i - 1, j - 1);
            cells[k] = match h_move(p.mode, h[k], diag, f[k], e[k], is_match) {
                Op::Diag => b'D',
                Op::Up => b'U',
                Op::Left => b'L',
            };
        }
    }
    Ok(CharMatrix { rows, cols, cells })
}
