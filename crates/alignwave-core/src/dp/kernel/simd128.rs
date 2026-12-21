//! wasm32 simd128 lane operations (4 × i32) for the shared SIMD tile
//! algorithm.
//!
//! wasm has no runtime feature detection: this module is compiled only
//! when the build enables `simd128` (`-C target-feature=+simd128`), and a
//! module that uses SIMD instructions fails validation on engines without
//! them. [`Simd128`] is therefore always available in such a build. All
//! `unsafe` of the simd128 kernel is in this file.

// With `+simd128` enabled crate-wide, most intrinsics are safe to call on
// recent compilers and their `unsafe` blocks are redundant; older ones
// (rust-version) require them.
#![allow(unused_unsafe)]

use std::arch::wasm32::*;

use super::vector::{fill_tile_lanes, Lanes};
use crate::dp::scorer::CellScorer;
use crate::dp::types::{Boundary, Mode, TileCells, TileCoords, TileResult, NEG_INF};
use crate::GapModel;

/// Proof that the build targets wasm32 with simd128.
#[derive(Clone, Copy)]
pub(crate) struct Simd128(());

impl Simd128 {
    pub(crate) fn detect() -> Option<Simd128> {
        Some(Simd128(()))
    }
}

/// The simd128 kernel. See [`fill_tile_lanes`] for the contract (`None` =
/// run the scalar kernel instead).
#[allow(clippy::too_many_arguments)]
pub(crate) fn fill(
    tok: Simd128,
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

// SAFETY (every method): simd128 is enabled for the whole build; loads and
// stores go through slices of at least 4 elements (checked by indexing).
impl Lanes for Simd128 {
    type V = v128;
    const L: usize = 4;

    #[inline(always)]
    fn splat(self, x: i32) -> v128 {
        unsafe { i32x4_splat(x) }
    }
    #[inline(always)]
    fn load(self, s: &[i32]) -> v128 {
        let s = &s[..4];
        unsafe { v128_load(s.as_ptr() as *const v128) }
    }
    #[inline(always)]
    fn store(self, d: &mut [i32], v: v128) {
        let d = &mut d[..4];
        unsafe { v128_store(d.as_mut_ptr() as *mut v128, v) }
    }
    #[inline(always)]
    fn add(self, a: v128, b: v128) -> v128 {
        unsafe { i32x4_add(a, b) }
    }
    #[inline(always)]
    fn max(self, a: v128, b: v128) -> v128 {
        unsafe { i32x4_max(a, b) }
    }
    #[inline(always)]
    fn min(self, a: v128, b: v128) -> v128 {
        unsafe { i32x4_min(a, b) }
    }
    #[inline(always)]
    fn shift_in(self, a: v128, prev: v128) -> v128 {
        // [prev3, a0, a1, a2]
        unsafe { i32x4_shuffle::<3, 4, 5, 6>(prev, a) }
    }
    type ScanConsts = [v128; 3];
    #[inline(always)]
    fn scan_consts(self, x: i32) -> [v128; 3] {
        unsafe { [i32x4_splat(x), i32x4_splat(2 * x), i32x4_splat(NEG_INF)] }
    }
    #[inline(always)]
    fn scan(self, y: v128, c: &[v128; 3]) -> v128 {
        // [f, y0, y1, y2] then [f, f, e0, e1]
        unsafe {
            let e = i32x4_max(y, i32x4_add(i32x4_shuffle::<3, 4, 5, 6>(c[2], y), c[0]));
            i32x4_max(e, i32x4_add(i32x4_shuffle::<2, 3, 4, 5>(c[2], e), c[1]))
        }
    }
    #[inline(always)]
    fn last(self, a: v128) -> v128 {
        unsafe { i32x4_shuffle::<3, 3, 3, 3>(a, a) }
    }
    #[inline(always)]
    fn hmax(self, a: v128) -> i32 {
        unsafe {
            let m = i32x4_max(a, i32x4_shuffle::<2, 3, 0, 1>(a, a));
            let m = i32x4_max(m, i32x4_shuffle::<1, 0, 3, 2>(m, m));
            i32x4_extract_lane::<0>(m)
        }
    }
    #[inline(always)]
    fn hmin(self, a: v128) -> i32 {
        unsafe {
            let m = i32x4_min(a, i32x4_shuffle::<2, 3, 0, 1>(a, a));
            let m = i32x4_min(m, i32x4_shuffle::<1, 0, 3, 2>(m, m));
            i32x4_extract_lane::<0>(m)
        }
    }
    #[inline(always)]
    fn any_eq(self, a: v128, b: v128) -> bool {
        unsafe { v128_any_true(i32x4_eq(a, b)) }
    }
}
