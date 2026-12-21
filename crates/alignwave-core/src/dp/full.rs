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
