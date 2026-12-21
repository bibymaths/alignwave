//! NEON lane operations (4 × i32) for the shared SIMD tile algorithm.
//!
//! All `unsafe` of the NEON kernel is in this file. [`Neon`] can only be
//! created by [`Neon::detect`], after `is_aarch64_feature_detected!("neon")`,
//! so holding one proves the instructions exist and its methods are safe.

// NEON is a baseline feature of the aarch64 targets, so with recent
// compilers some intrinsics are safe to call and their `unsafe` blocks are
// redundant; with older ones (rust-version) they are required.
#![allow(unused_unsafe)]

use std::arch::aarch64::*;

use super::vector::{fill_tile_lanes, Lanes};
use crate::dp::scorer::CellScorer;
use crate::dp::types::{Boundary, Mode, TileCells, TileCoords, TileResult, NEG_INF};
use crate::GapModel;

/// Proof that the CPU supports NEON.
#[derive(Clone, Copy)]
pub(crate) struct Neon(());

impl Neon {
    pub(crate) fn detect() -> Option<Neon> {
        if std::arch::is_aarch64_feature_detected!("neon") {
            Some(Neon(()))
        } else {
            None
        }
    }
}

/// The NEON kernel. See [`fill_tile_lanes`] for the contract (`None` =
/// run the scalar kernel instead).
#[allow(clippy::too_many_arguments)]
pub(crate) fn fill(
    tok: Neon,
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    keep: Option<&mut TileCells>,
) -> Option<TileResult> {
    // SAFETY: `tok` exists only if NEON was detected at runtime.
    unsafe { fill_neon(tok, mode, gaps, scorer, t, top, left, keep) }
}

#[target_feature(enable = "neon")]
#[allow(clippy::too_many_arguments)]
unsafe fn fill_neon(
    tok: Neon,
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    keep: Option<&mut TileCells>,
) -> Option<TileResult> {
    fill_tile_lanes(tok, mode, gaps, scorer, t, top, left, keep)
}

// SAFETY (every method): `self` proves NEON is available; loads and stores
// go through slices of at least 4 elements (checked by indexing).
impl Lanes for Neon {
    type V = int32x4_t;
    const L: usize = 4;

    #[inline(always)]
    fn splat(self, x: i32) -> int32x4_t {
        unsafe { vdupq_n_s32(x) }
    }
    #[inline(always)]
    fn load(self, s: &[i32]) -> int32x4_t {
        let s = &s[..4];
        unsafe { vld1q_s32(s.as_ptr()) }
    }
    #[inline(always)]
    fn store(self, d: &mut [i32], v: int32x4_t) {
        let d = &mut d[..4];
        unsafe { vst1q_s32(d.as_mut_ptr(), v) }
    }
    #[inline(always)]
    fn add(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
        unsafe { vaddq_s32(a, b) }
    }
    #[inline(always)]
    fn max(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
        unsafe { vmaxq_s32(a, b) }
    }
    #[inline(always)]
    fn min(self, a: int32x4_t, b: int32x4_t) -> int32x4_t {
        unsafe { vminq_s32(a, b) }
    }
    #[inline(always)]
    fn shift_in(self, a: int32x4_t, prev: int32x4_t) -> int32x4_t {
        // [prev3, a0, a1, a2]
        unsafe { vextq_s32::<3>(prev, a) }
    }
    type ScanConsts = [int32x4_t; 3];
    #[inline(always)]
    fn scan_consts(self, x: i32) -> [int32x4_t; 3] {
        unsafe { [vdupq_n_s32(x), vdupq_n_s32(2 * x), vdupq_n_s32(NEG_INF)] }
    }
    #[inline(always)]
    fn scan(self, y: int32x4_t, c: &[int32x4_t; 3]) -> int32x4_t {
        // [f, y0, y1, y2] then [f, f, e0, e1]
        unsafe {
            let e = vmaxq_s32(y, vaddq_s32(vextq_s32::<3>(c[2], y), c[0]));
            vmaxq_s32(e, vaddq_s32(vextq_s32::<2>(c[2], e), c[1]))
        }
    }
    #[inline(always)]
    fn last(self, a: int32x4_t) -> int32x4_t {
        unsafe { vdupq_laneq_s32::<3>(a) }
    }
    #[inline(always)]
    fn hmax(self, a: int32x4_t) -> i32 {
        unsafe { vmaxvq_s32(a) }
    }
    #[inline(always)]
    fn hmin(self, a: int32x4_t) -> i32 {
        unsafe { vminvq_s32(a) }
    }
    #[inline(always)]
    fn any_eq(self, a: int32x4_t, b: int32x4_t) -> bool {
        unsafe { vmaxvq_u32(vceqq_s32(a, b)) != 0 }
    }
}
