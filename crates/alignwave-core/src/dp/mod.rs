//! Dynamic programming: types, scorers, tie-breaking, tile kernels, the
//! tiled engine and (for tests) a full-matrix reference.

pub mod engine;
pub mod full;
pub mod grid;
pub mod kernel;
pub mod mask;
pub mod scorer;
pub mod store;
pub mod tiebreak;
pub mod traceback;
pub mod types;

#[cfg(any(test, feature = "testing"))]
pub mod reference;

pub use engine::{
    left_for, left_for_masked, recompute_tile, run_forward, run_forward_masked, top_for,
    top_for_masked, DpProblem, EndTracker, ForwardSummary,
};
pub use full::{assemble_h, traceback_chars, CharMatrix, FullMatrix, FULL_MATRIX_MAX_CELLS};
pub use grid::TileGrid;
pub use kernel::{fill_tile, fill_tile_scalar, KernelKind};
pub use mask::TileMask;
pub use scorer::{CellScorer, LcsScorer, ResidueScorer};
pub use store::{CheckpointStore, DirStore, MemStore};
pub use traceback::{tile_sources, traceback, traceback_masked, Path, Resume, TracebackWalk};
pub use types::{
    initial_left, initial_top, Boundary, Mode, Op, TileCells, TileCoords, TileResult, NEG_INF,
};
