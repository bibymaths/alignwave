//! Tile kernels. Every kernel must reproduce [`fill_tile_scalar`] bit for
//! bit (results, kept cells, ties and `NEG_INF` clamping).
//!
//! [`fill_tile`] is the single kernel entry point: the engine, tile
//! recompute and traceback all go through it with a kind resolved once by
//! [`KernelKind::resolve`]. The SIMD kernels share one algorithm
//! (`vector.rs`) over per-ISA lane operations (`avx2.rs`, `neon.rs`,
//! `simd128.rs`).

mod dispatch;
mod scalar;

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
mod avx2;
#[cfg(target_arch = "aarch64")]
mod neon;
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
mod simd128;
#[cfg(any(
    target_arch = "x86",
    target_arch = "x86_64",
    target_arch = "aarch64",
    all(target_arch = "wasm32", target_feature = "simd128")
))]
mod vector;

pub use crate::dp::types::LOD_MAX;
pub use dispatch::fill_tile;
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
pub use dispatch::fill_tile_simd_only;
pub use scalar::fill_tile_scalar;

use crate::{AwError, Result};

/// Which tile kernel the engine runs.
///
/// `Auto` is a request, not a kernel: [`KernelKind::resolve`] turns it into
/// the best kernel available at runtime. A specific kind that this machine
/// or build cannot run is an error, never a silent fallback.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub enum KernelKind {
    /// Best kernel available at runtime.
    #[default]
    Auto,
    /// Portable row-wise reference kernel.
    Scalar,
    /// x86/x86_64 AVX2, 8 × i32 lanes (runtime-detected).
    Avx2,
    /// aarch64 NEON, 4 × i32 lanes.
    Neon,
    /// wasm32 simd128, 4 × i32 lanes (only in builds with
    /// `-C target-feature=+simd128`; wasm has no runtime detection).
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

    /// Whether this kind can run here. `Auto` and `Scalar` always can.
    pub fn is_available(self) -> bool {
        match self {
            KernelKind::Auto | KernelKind::Scalar => true,
            KernelKind::Avx2 => avx2_available(),
            KernelKind::Neon => neon_available(),
            KernelKind::Simd128 => {
                cfg!(all(target_arch = "wasm32", target_feature = "simd128"))
            }
        }
    }

    /// The explicit kernels that can run here, `Scalar` first.
    pub fn available() -> Vec<KernelKind> {
        [
            KernelKind::Scalar,
            KernelKind::Avx2,
            KernelKind::Neon,
            KernelKind::Simd128,
        ]
        .into_iter()
        .filter(|k| k.is_available())
        .collect()
    }

    /// The kernel to run for this request. `Auto` becomes AVX2 when the CPU
    /// has it, NEON on aarch64, simd128 on wasm32 built with `+simd128`,
    /// and `Scalar` otherwise; it never fails. Any other kind resolves to
    /// itself, or to [`AwError::Unsupported`] if it cannot run here. The
    /// result is never `Auto`.
    pub fn resolve(self) -> Result<KernelKind> {
        match self {
            KernelKind::Auto => Ok([KernelKind::Avx2, KernelKind::Neon, KernelKind::Simd128]
                .into_iter()
                .find(|k| k.is_available())
                .unwrap_or(KernelKind::Scalar)),
            k if k.is_available() => Ok(k),
            k => Err(AwError::Unsupported(format!(
                "{} kernel is not available on this machine or build",
                k.name()
            ))),
        }
    }
}

fn avx2_available() -> bool {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        avx2::Avx2::detect().is_some()
    }
    #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
    {
        false
    }
}

fn neon_available() -> bool {
    #[cfg(target_arch = "aarch64")]
    {
        neon::Neon::detect().is_some()
    }
    #[cfg(not(target_arch = "aarch64"))]
    {
        false
    }
}
