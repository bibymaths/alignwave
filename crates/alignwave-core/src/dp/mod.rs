//! Dynamic programming: types, scorers, tie-breaking, tile kernels, the
//! tiled engine and (for tests) a full-matrix reference.

pub mod engine;
pub mod grid;
pub mod kernel;
pub mod scorer;
pub mod store;
pub mod tiebreak;
pub mod traceback;
pub mod types;

#[cfg(any(test, feature = "testing"))]
pub mod reference;

pub use engine::{left_for, recompute_tile, run_forward, top_for, DpProblem, ForwardSummary};
pub use grid::TileGrid;
pub use kernel::{fill_tile, fill_tile_scalar, KernelKind};
pub use scorer::{CellScorer, LcsScorer, ResidueScorer};
pub use store::{CheckpointStore, DirStore, MemStore};
pub use traceback::{traceback, Path};
pub use types::{
    initial_left, initial_top, Boundary, Mode, Op, TileCells, TileCoords, TileResult, NEG_INF,
};
