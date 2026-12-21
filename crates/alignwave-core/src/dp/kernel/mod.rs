//! Tile kernels. Every kernel must reproduce [`fill_tile_scalar`] cell for
//! cell.

mod scalar;

pub use scalar::{fill_tile_scalar, LOD_MAX};
