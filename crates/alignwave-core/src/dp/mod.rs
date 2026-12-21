//! Dynamic programming: types, scorers, tie-breaking, tile kernels and (for
//! tests) a full-matrix reference.

pub mod kernel;
pub mod scorer;
pub mod tiebreak;
pub mod types;

#[cfg(any(test, feature = "testing"))]
pub mod reference;

pub use kernel::fill_tile_scalar;
pub use scorer::{CellScorer, LcsScorer, ResidueScorer};
pub use types::{
    initial_left, initial_top, Boundary, Mode, Op, TileCells, TileCoords, TileResult, NEG_INF,
};
