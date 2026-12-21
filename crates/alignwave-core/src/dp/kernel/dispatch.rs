//! [`fill_tile`]: the single kernel entry point.

use super::scalar::fill_tile_scalar;
use super::KernelKind;
use crate::dp::scorer::CellScorer;
use crate::dp::types::{Boundary, Mode, TileCells, TileCoords, TileResult};
use crate::GapModel;

/// Fill one tile with kernel `kind`. Same parameters and result as
/// [`fill_tile_scalar`], which every kernel reproduces bit for bit.
///
/// This is the only way the engine, tile recompute and traceback run a
/// kernel. `kind` must already be resolved ([`KernelKind::resolve`]) and
/// available: passing `Auto` or a kind this machine cannot run is a
/// programming error. It panics in debug builds; release builds run the
/// scalar kernel, which gives the identical result, so the mistake can cost
/// speed but never change an alignment.
///
/// A SIMD kernel also hands the tile to the scalar kernel when its inputs
/// fall outside the range where lane arithmetic provably cannot wrap (huge
/// scores or penalties, boundaries below `NEG_INF`, `open > extend` or
/// `extend > 0`). Realistic inputs never do.
#[allow(clippy::too_many_arguments)]
pub fn fill_tile(
    kind: KernelKind,
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    mut keep: Option<&mut TileCells>,
) -> TileResult {
    match fill_simd(kind, mode, gaps, scorer, t, top, left, keep.as_deref_mut()) {
        Some(r) => r,
        None => fill_tile_scalar(mode, gaps, scorer, t, top, left, keep),
    }
}

/// The SIMD part of [`fill_tile`] alone: `None` for `Scalar`, or when the
/// SIMD kernel hands the tile to the scalar kernel. Lets tests check that
/// the vector path, not the fallback, produced a result.
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
#[allow(clippy::too_many_arguments)]
pub fn fill_tile_simd_only(
    kind: KernelKind,
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    keep: Option<&mut TileCells>,
) -> Option<TileResult> {
    fill_simd(kind, mode, gaps, scorer, t, top, left, keep)
}

// Targets without any SIMD kernel use none of the arguments.
#[allow(clippy::too_many_arguments, unused_variables)]
fn fill_simd(
    kind: KernelKind,
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    keep: Option<&mut TileCells>,
) -> Option<TileResult> {
    match kind {
        KernelKind::Scalar => None,
        KernelKind::Avx2 => {
            #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
            {
                match super::avx2::Avx2::detect() {
                    Some(tok) => super::avx2::fill(tok, mode, gaps, scorer, t, top, left, keep),
                    None => unresolved(kind),
                }
            }
            #[cfg(not(any(target_arch = "x86", target_arch = "x86_64")))]
            {
                unresolved(kind)
            }
        }
        KernelKind::Neon => {
            #[cfg(target_arch = "aarch64")]
            {
                match super::neon::Neon::detect() {
                    Some(tok) => super::neon::fill(tok, mode, gaps, scorer, t, top, left, keep),
                    None => unresolved(kind),
                }
            }
            #[cfg(not(target_arch = "aarch64"))]
            {
                unresolved(kind)
            }
        }
        KernelKind::Simd128 => {
            #[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
            {
                match super::simd128::Simd128::detect() {
                    Some(tok) => super::simd128::fill(tok, mode, gaps, scorer, t, top, left, keep),
                    None => unresolved(kind),
                }
            }
            #[cfg(not(all(target_arch = "wasm32", target_feature = "simd128")))]
            {
                unresolved(kind)
            }
        }
        KernelKind::Auto => unresolved(kind),
    }
}

/// `Auto` or an unavailable kind reached [`fill_tile`].
fn unresolved(kind: KernelKind) -> Option<TileResult> {
    debug_assert!(
        false,
        "fill_tile: {} is not a resolved, available kernel; call KernelKind::resolve first",
        kind.name()
    );
    None
}
