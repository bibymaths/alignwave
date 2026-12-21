//! Tile kernels. Every kernel must reproduce [`fill_tile_scalar`] cell for
//! cell.

mod scalar;

pub use scalar::{fill_tile_scalar, LOD_MAX};

/// Which tile kernel the engine runs.
///
/// Until the SIMD kernels land, `Auto` and `Scalar` run
/// [`fill_tile_scalar`] and the others are rejected with
/// [`crate::AwError::Unsupported`]. The engine never falls back silently.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum KernelKind {
    /// Best kernel available at runtime.
    #[default]
    Auto,
    Scalar,
    Avx2,
    Neon,
    Simd128,
}

impl KernelKind {
    /// Lower-case name, as used by `--kernel`.
    pub fn name(self) -> &'static str {
        match self {
            KernelKind::Auto => "auto",
            KernelKind::Scalar => "scalar",
            KernelKind::Avx2 => "avx2",
            KernelKind::Neon => "neon",
            KernelKind::Simd128 => "simd128",
        }
    }
}
