//! AVX2 lane operations (8 × i32) for the shared SIMD tile algorithm.
//!
//! All `unsafe` of the AVX2 kernel is in this file. [`Avx2`] can only be
//! created by [`Avx2::detect`], after `is_x86_feature_detected!("avx2")`,
//! so holding one proves the instructions exist and its methods are safe.

#[cfg(target_arch = "x86")]
use std::arch::x86::*;
#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

use super::vector::{fill_tile_lanes, Lanes};
use crate::dp::scorer::CellScorer;
use crate::dp::types::{Boundary, Mode, TileCells, TileCoords, TileResult, NEG_INF};
use crate::GapModel;

/// Proof that the CPU supports AVX2.
#[derive(Clone, Copy)]
pub(crate) struct Avx2(());

impl Avx2 {
    pub(crate) fn detect() -> Option<Avx2> {
        if std::is_x86_feature_detected!("avx2") {
            Some(Avx2(()))
        } else {
            None
        }
    }
}

/// The AVX2 kernel. See [`fill_tile_lanes`] for the contract (`None` =
/// run the scalar kernel instead).
#[allow(clippy::too_many_arguments)]
pub(crate) fn fill(
    tok: Avx2,
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    keep: Option<&mut TileCells>,
) -> Option<TileResult> {
    // SAFETY: `tok` exists only if AVX2 was detected at runtime.
    unsafe { fill_avx2(tok, mode, gaps, scorer, t, top, left, keep) }
}

/// Compiled with AVX2 enabled so the lane operations inline into it.
#[target_feature(enable = "avx2")]
#[allow(clippy::too_many_arguments)]
unsafe fn fill_avx2(
    tok: Avx2,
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

/// Loop-invariant constants of the AVX2 scan.
#[derive(Clone, Copy)]
pub(crate) struct Avx2Scan {
    x1: __m256i,
    x2: __m256i,
    ramp_hi: __m256i,
    fill: __m256i,
}

// SAFETY (every method): `self` proves AVX2 is available; loads and stores
// go through slices of at least 8 elements (checked by indexing).
impl Lanes for Avx2 {
    type V = __m256i;
    const L: usize = 8;

    #[inline(always)]
    fn splat(self, x: i32) -> __m256i {
        unsafe { _mm256_set1_epi32(x) }
    }
    #[inline(always)]
    fn load(self, s: &[i32]) -> __m256i {
        let s = &s[..8];
        unsafe { _mm256_loadu_si256(s.as_ptr() as *const __m256i) }
    }
    #[inline(always)]
    fn store(self, d: &mut [i32], v: __m256i) {
        let d = &mut d[..8];
        unsafe { _mm256_storeu_si256(d.as_mut_ptr() as *mut __m256i, v) }
    }
    #[inline(always)]
    fn add(self, a: __m256i, b: __m256i) -> __m256i {
        unsafe { _mm256_add_epi32(a, b) }
    }
    #[inline(always)]
    fn max(self, a: __m256i, b: __m256i) -> __m256i {
        unsafe { _mm256_max_epi32(a, b) }
    }
    #[inline(always)]
    fn min(self, a: __m256i, b: __m256i) -> __m256i {
        unsafe { _mm256_min_epi32(a, b) }
    }
    #[inline(always)]
    fn shift_in(self, a: __m256i, prev: __m256i) -> __m256i {
        // [a0..a6, prev7] rotated right by one lane. vpermd + blend: Zen 1
        // runs vperm2i128 as 8 µops, so it is avoided in the hot loop.
        unsafe {
            let t = _mm256_blend_epi32::<0x80>(a, prev);
            _mm256_permutevar8x32_epi32(t, _mm256_setr_epi32(7, 0, 1, 2, 3, 4, 5, 6))
        }
    }
    type ScanConsts = Avx2Scan;
    #[inline(always)]
    fn scan_consts(self, x: i32) -> Avx2Scan {
        unsafe {
            Avx2Scan {
                x1: _mm256_set1_epi32(x),
                x2: _mm256_set1_epi32(2 * x),
                ramp_hi: _mm256_setr_epi32(0, 0, 0, 0, x, 2 * x, 3 * x, 4 * x),
                fill: _mm256_set1_epi32(NEG_INF),
            }
        }
    }
    #[inline(always)]
    fn scan(self, y: __m256i, c: &Avx2Scan) -> __m256i {
        unsafe {
            // Scan each 128-bit half with in-half shifts (vpalignr against
            // the NEG_INF fill): [f, y0, y1, y2 | f, y4, y5, y6], then by 2.
            let e = _mm256_max_epi32(
                y,
                _mm256_add_epi32(_mm256_alignr_epi8::<12>(y, c.fill), c.x1),
            );
            let e = _mm256_max_epi32(
                e,
                _mm256_add_epi32(_mm256_alignr_epi8::<8>(e, c.fill), c.x2),
            );
            // Carry lane 3 into the high half: [f, f, f, f | e3, e3, e3, e3]
            // plus [0, 0, 0, 0 | x, 2x, 3x, 4x].
            let t = _mm256_shuffle_epi32::<0xFF>(e);
            let t = _mm256_inserti128_si256::<1>(c.fill, _mm256_castsi256_si128(t));
            _mm256_max_epi32(e, _mm256_add_epi32(t, c.ramp_hi))
        }
    }
    #[inline(always)]
    fn last(self, a: __m256i) -> __m256i {
        unsafe { _mm256_permutevar8x32_epi32(a, _mm256_set1_epi32(7)) }
    }
    #[inline(always)]
    fn hmax(self, a: __m256i) -> i32 {
        unsafe {
            let m = _mm_max_epi32(_mm256_castsi256_si128(a), _mm256_extracti128_si256::<1>(a));
            let m = _mm_max_epi32(m, _mm_shuffle_epi32::<0b01_00_11_10>(m));
            let m = _mm_max_epi32(m, _mm_shuffle_epi32::<0b10_11_00_01>(m));
            _mm_cvtsi128_si32(m)
        }
    }
    #[inline(always)]
    fn hmin(self, a: __m256i) -> i32 {
        unsafe {
            let m = _mm_min_epi32(_mm256_castsi256_si128(a), _mm256_extracti128_si256::<1>(a));
            let m = _mm_min_epi32(m, _mm_shuffle_epi32::<0b01_00_11_10>(m));
            let m = _mm_min_epi32(m, _mm_shuffle_epi32::<0b10_11_00_01>(m));
            _mm_cvtsi128_si32(m)
        }
    }
    #[inline(always)]
    fn any_eq(self, a: __m256i, b: __m256i) -> bool {
        unsafe { _mm256_movemask_epi8(_mm256_cmpeq_epi32(a, b)) != 0 }
    }
}
