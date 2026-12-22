//! The tile grid over the DP matrix.

use super::types::TileCoords;

/// Square tiles of side `tile` over DP cells `1..=m x 1..=n`. Edge tiles
/// are smaller when `tile` does not divide `m` or `n`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct TileGrid {
    pub m: usize,
    pub n: usize,
    pub tile: usize,
}

impl TileGrid {
    /// Number of tile rows, `ceil(m / tile)`.
    pub fn tiles_r(&self) -> usize {
        assert!(self.tile >= 1, "TileGrid: tile size must be >= 1");
        self.m.div_ceil(self.tile)
    }

    /// Number of tile columns, `ceil(n / tile)`.
    pub fn tiles_c(&self) -> usize {
        assert!(self.tile >= 1, "TileGrid: tile size must be >= 1");
        self.n.div_ceil(self.tile)
    }

    /// Number of tiles.
    pub fn tile_count(&self) -> usize {
        self.tiles_r() * self.tiles_c()
    }

    /// Cell ranges of tile `(ti, tj)`.
    pub fn coords(&self, ti: usize, tj: usize) -> TileCoords {
        assert!(
            ti < self.tiles_r() && tj < self.tiles_c(),
            "TileGrid: tile ({ti},{tj}) outside {}x{}",
            self.tiles_r(),
            self.tiles_c()
        );
        let r0 = 1 + ti * self.tile;
        let c0 = 1 + tj * self.tile;
        TileCoords {
            ti,
            tj,
            r0,
            r1: (r0 + self.tile).min(self.m + 1),
            c0,
            c1: (c0 + self.tile).min(self.n + 1),
        }
    }

    /// Tile anti-diagonals: wavefront `d` holds every tile with
    /// `ti + tj == d`, ordered by `ti`. Tiles in one wavefront depend only
    /// on tiles of earlier wavefronts.
    pub fn wavefronts(&self) -> Vec<Vec<TileCoords>> {
        let (tr, tc) = (self.tiles_r(), self.tiles_c());
        if tr == 0 || tc == 0 {
            return Vec::new();
        }
        (0..tr + tc - 1)
            .map(|d| {
                let lo = d.saturating_sub(tc - 1);
                let hi = d.min(tr - 1);
                (lo..=hi).map(|ti| self.coords(ti, d - ti)).collect()
            })
            .collect()
    }
}
