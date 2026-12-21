//! Tile masks: which tiles of a [`TileGrid`] a banded run computes.
//!
//! A masked run ([`super::run_forward_masked`], [`super::traceback_masked`])
//! computes every cell of a computed tile and no cell of a skipped one. A
//! skipped tile is never `put` to the store, and its cells read as
//! [`super::NEG_INF`] in every layer (H, E and F) to its neighbours: its
//! right boundary is all `NEG_INF`, and so is its bottom boundary at the
//! tile's own columns. Index 0 of a bottom boundary is the corner cell
//! (col `c0 - 1`), which belongs to the tile on the left; it keeps that
//! tile's value, so the corner of every tile agrees with its diagonal
//! neighbour whether or not the tile in between is skipped.

use super::grid::TileGrid;

/// Computed / skipped flag per tile of one grid.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TileMask {
    tiles_r: usize,
    tiles_c: usize,
    on: Vec<bool>,
}

impl TileMask {
    /// Every tile computed (a masked run with this mask equals the unmasked
    /// run).
    pub fn all(grid: TileGrid) -> TileMask {
        let (tr, tc) = (grid.tiles_r(), grid.tiles_c());
        TileMask {
            tiles_r: tr,
            tiles_c: tc,
            on: vec![true; tr * tc],
        }
    }

    /// The tiles holding at least one DP cell `(i, j)`, `i, j >= 1`, of the
    /// diagonal band `lo <= j - i <= hi`.
    pub fn band(grid: TileGrid, lo: i64, hi: i64) -> TileMask {
        let mut mask = TileMask::all(grid);
        for ti in 0..mask.tiles_r {
            for tj in 0..mask.tiles_c {
                let t = grid.coords(ti, tj);
                // Diagonals of the tile's cells: c0 - (r1 - 1) ..= (c1 - 1) - r0.
                let dmin = t.c0 as i64 - (t.r1 as i64 - 1);
                let dmax = t.c1 as i64 - 1 - t.r0 as i64;
                mask.on[ti * mask.tiles_c + tj] = dmin <= hi && dmax >= lo;
            }
        }
        mask
    }

    /// Whether tile `(ti, tj)` is computed. Panics outside the grid.
    pub fn computed(&self, ti: usize, tj: usize) -> bool {
        assert!(
            ti < self.tiles_r && tj < self.tiles_c,
            "TileMask: tile ({ti},{tj}) outside {}x{}",
            self.tiles_r,
            self.tiles_c
        );
        self.on[ti * self.tiles_c + tj]
    }

    /// Number of computed tiles.
    pub fn computed_count(&self) -> usize {
        self.on.iter().filter(|&&b| b).count()
    }

    /// `(tiles_r, tiles_c)` of the grid the mask was made for.
    pub fn shape(&self) -> (usize, usize) {
        (self.tiles_r, self.tiles_c)
    }

    /// Whether the mask fits `grid`.
    pub(crate) fn fits(&self, grid: TileGrid) -> bool {
        self.shape() == (grid.tiles_r(), grid.tiles_c())
    }
}
