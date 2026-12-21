//! The SIMD tile algorithm, written once over a small set of lane
//! operations ([`Lanes`]) that `avx2.rs`, `neon.rs` and `simd128.rs`
//! implement. This file has no `unsafe`: a [`Lanes`] value is a token that
//! only its ISA module can create, after checking that the CPU/build
//! supports the instructions, so its methods are safe to call.
//!
//! # Layout
//!
//! Row-wise, like the scalar kernel, with `L` consecutive columns of one
//! row per vector. F (from the row above) and the diagonal are plain
//! (unaligned) loads from the previous row buffer; the score row comes from
//! [`CellScorer::fill_row`] as one contiguous slice. The only in-row
//! dependency is E, which is solved exactly with a max-plus prefix scan:
//!
//! With `open <= extend <= 0`, `E[j] = max(H[j-1] + open, E[j-1] + extend)`
//! equals `max(P[j-1] + open, E[j-1] + extend)` with `P = max(diag, F)`
//! (and `max 0` in Local), because the `E[j-1] + open` term inside
//! `H[j-1] + open` never beats `E[j-1] + extend`. `P` has no in-row
//! dependency, so per vector `E = max(scan(Y), carry + (l + 1) * extend)`
//! where `Y[l] = P[j-1] + open` (lane-shifted `P`), `scan` is a
//! log-step in-register max-plus scan, and `carry` is the previous
//! vector's last E. Only `carry` crosses vectors (one add and one max).
//!
//! Chosen by benchmark (`docs/benchmarks.md`) over an anti-diagonal
//! layout, which would need gathered scores and scattered outputs. Among the
//! row-wise variants measured, a scan kept inside 128-bit halves beat
//! lane-crossing `vperm2i128` shifts, and interleaving two rows did not
//! help.
//!
//! # Exactness
//!
//! Every value equals the scalar kernel's, not just the final score:
//! - Adds are wrapping lane adds followed by `max(NEG_INF)`, which is
//!   [`super::super::tiebreak::sat_add`] whenever no add can wrap. The
//!   kernel proves that before trusting its result: boundaries `>= NEG_INF`,
//!   `open <= extend <= 0`, scores, `open` and `L * extend` `>= i32::MIN -
//!   NEG_INF`, and `max(0, max boundary) + h * max(0, max score) <=
//!   i32::MAX` (an upper bound on every H/E/F of the tile). Otherwise it
//!   returns `None` and the dispatcher runs the scalar kernel, so the result
//!   is exact for every input.
//! - E: clamping commutes with the max-plus terms (`extend <= 0`), so the
//!   scan's max over clamped and unclamped terms equals the scalar's chain
//!   of clamped steps.
//! - `best` is the first maximum in row-major order (strictly larger row
//!   max replaces it, then the first column equal to it), which is the
//!   smallest `(i, j)` among equal scores, as in `tiebreak::better_end`.
//! - LOD bins are reduced from a per-column running max with the scalar
//!   kernel's bin formulas.
//!
//! Lanes past the tile's last column compute garbage that never reaches a
//! real column (E flows rightwards only, F and the diagonal read columns
//! `<= w`) and is never read back.

use crate::dp::scorer::CellScorer;
use crate::dp::types::LOD_MAX;
use crate::dp::types::{Boundary, Mode, TileCells, TileCoords, TileResult, NEG_INF};
use crate::GapModel;

/// Lane operations on `L` × i32. Implementations are zero-sized tokens
/// that prove the instructions are available.
pub(crate) trait Lanes: Copy {
    type V: Copy;
    /// Lane count.
    const L: usize;
    fn splat(self, x: i32) -> Self::V;
    /// Load `s[0..L]`. Panics if `s` is shorter.
    fn load(self, s: &[i32]) -> Self::V;
    /// Store into `d[0..L]`. Panics if `d` is shorter.
    fn store(self, d: &mut [i32], v: Self::V);
    /// Wrapping add.
    fn add(self, a: Self::V, b: Self::V) -> Self::V;
    fn max(self, a: Self::V, b: Self::V) -> Self::V;
    fn min(self, a: Self::V, b: Self::V) -> Self::V;
    /// `[prev[L-1], a[0], .., a[L-2]]`.
    fn shift_in(self, a: Self::V, prev: Self::V) -> Self::V;
    /// Loop-invariant constants of [`Lanes::scan`].
    type ScanConsts: Copy;
    /// Constants for `extend` (`L * extend` does not wrap).
    fn scan_consts(self, extend: i32) -> Self::ScanConsts;
    /// Inclusive max-plus scan: lane `l` becomes
    /// `max over k <= l of y[l-k] + k * extend`, for lanes `>= NEG_INF`
    /// (shifted-in lanes are `NEG_INF`, which never wins).
    fn scan(self, y: Self::V, c: &Self::ScanConsts) -> Self::V;
    /// Splat of lane `L - 1`.
    fn last(self, a: Self::V) -> Self::V;
    fn hmax(self, a: Self::V) -> i32;
    fn hmin(self, a: Self::V) -> i32;
    /// Whether any lane of `a` equals the same lane of `b`.
    fn any_eq(self, a: Self::V, b: Self::V) -> bool;
}

/// `(min, max)` of a non-empty slice.
#[inline(always)]
fn min_max<S: Lanes>(s: S, x: &[i32]) -> (i32, i32) {
    let mut lo = i32::MAX;
    let mut hi = i32::MIN;
    let mut chunks = x.chunks_exact(S::L);
    if x.len() >= S::L {
        let (mut vlo, mut vhi) = (s.splat(i32::MAX), s.splat(i32::MIN));
        for c in &mut chunks {
            let v = s.load(c);
            vlo = s.min(vlo, v);
            vhi = s.max(vhi, v);
        }
        lo = s.hmin(vlo);
        hi = s.hmax(vhi);
    }
    for &v in chunks.remainder() {
        lo = lo.min(v);
        hi = hi.max(v);
    }
    (lo, hi)
}

/// Max of a non-empty slice.
#[inline(always)]
fn max_of<S: Lanes>(s: S, x: &[i32]) -> i32 {
    min_max(s, x).1
}

/// Index of the first element equal to `v` (which must occur).
#[inline(always)]
fn first_eq<S: Lanes>(s: S, x: &[i32], v: i32) -> usize {
    let sv = s.splat(v);
    let mut base = 0;
    for c in x.chunks_exact(S::L) {
        if s.any_eq(s.load(c), sv) {
            break;
        }
        base += S::L;
    }
    base + x[base..]
        .iter()
        .position(|&y| y == v)
        .expect("first_eq: value must occur")
}

/// Fill one tile; same contract as `fill_tile_scalar`. `None` means the
/// inputs are outside the range where lane arithmetic is provably exact
/// (see the module docs); the caller must then run the scalar kernel, which
/// also resets `keep`.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
pub(crate) fn fill_tile_lanes<S: Lanes>(
    s: S,
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    mut keep: Option<&mut TileCells>,
) -> Option<TileResult> {
    let (h, w) = (t.height(), t.width());
    assert!(h >= 1 && w >= 1, "fill_tile: empty tile {t:?}");
    assert!(
        t.r0 >= 1 && t.c0 >= 1 && t.r1 <= scorer.rows() + 1 && t.c1 <= scorer.cols() + 1,
        "fill_tile: tile {t:?} outside the DP"
    );
    assert_eq!(top.h.len(), w + 1, "top boundary length");
    assert_eq!(top.e.len(), w + 1, "top boundary length");
    assert_eq!(top.f.len(), w + 1, "top boundary length");
    assert_eq!(left.h.len(), h, "left boundary length");
    assert_eq!(left.e.len(), h, "left boundary length");
    assert_eq!(left.f.len(), h, "left boundary length");

    // ---- wrap-free preconditions on gaps and boundaries ----
    let (open, extend) = (gaps.open, gaps.extend);
    let lo = i32::MIN as i64 - NEG_INF as i64;
    if !(open <= extend && extend <= 0)
        || (open as i64) < lo
        || (extend as i64) * (S::L as i64) < lo
    {
        return None;
    }
    let mut bmin = i32::MAX;
    let mut bmax = i32::MIN;
    for v in [&top.h, &top.e, &top.f, &left.h, &left.e, &left.f] {
        let (a, b) = min_max(s, v);
        bmin = bmin.min(a);
        bmax = bmax.max(b);
    }
    if bmin < NEG_INF {
        return None;
    }

    let l = S::L;
    let nv = w.div_ceil(l);
    let blen = nv * l + 1;
    let floor = if mode == Mode::Local { 0 } else { NEG_INF };

    if let Some(k) = keep.as_deref_mut() {
        k.coords = t;
        for v in [&mut k.h, &mut k.e, &mut k.f] {
            v.clear();
            v.resize(h * w, 0);
        }
    }

    // Row buffers, index 0 = col c0 - 1, padded to whole vectors.
    let mut hp = vec![0i32; blen];
    let mut fp = vec![0i32; blen];
    hp[..=w].copy_from_slice(&top.h);
    fp[..=w].copy_from_slice(&top.f);
    let mut hc = vec![0i32; blen];
    let mut ec = vec![0i32; blen];
    let mut fc = vec![0i32; blen];
    let mut srow = vec![0i32; nv * l];
    let mut colmax = vec![i32::MIN; blen];

    let vopen = s.splat(open);
    let vext_l = s.splat(extend * l as i32);
    let ninf = s.splat(NEG_INF);
    let vfloor = s.splat(floor);
    let vext = s.splat(extend);
    let sc_consts = s.scan_consts(extend);
    let mut ramp_a = [0i32; 8];
    for (k, r) in ramp_a.iter_mut().enumerate().take(l) {
        *r = extend * (k as i32 + 1);
    }
    let ramp = s.load(&ramp_a);

    let mut right = Boundary::filled(h, 0, 0, 0);
    let mut best = (i32::MIN, 0usize, 0usize);
    let (gh, gw) = (h.min(LOD_MAX), w.min(LOD_MAX));
    let mut lod = vec![i32::MIN; gh * gw];
    let (mut smin, mut smax) = (i32::MAX, i32::MIN);

    for r in 0..h {
        let i = t.r0 + r;
        scorer.fill_row(i - 1, t.c0 - 1, &mut srow[..w]);
        let (a, b) = min_max(s, &srow[..w]);
        smin = smin.min(a);
        smax = smax.max(b);
        hc[0] = left.h[r];
        ec[0] = left.e[r];
        fc[0] = left.f[r];

        let mut prev_p = s.splat(left.h[r]);
        let mut carry = s.splat(left.e[r]);
        for v in 0..nv {
            let k = 1 + v * l;
            let hup = s.load(&hp[k..]);
            let fup = s.load(&fp[k..]);
            let hdg = s.load(&hp[k - 1..]);
            let sc = s.load(&srow[k - 1..]);
            let f = s.max(s.max(s.add(hup, vopen), s.add(fup, vext)), ninf);
            // No clamp needed on the diagonal: f >= NEG_INF, so
            // max(d, f) == max(sat_add(hdg, sc), f).
            let d = s.add(hdg, sc);
            let p = s.max(s.max(d, f), vfloor);
            let y = s.max(s.add(s.shift_in(p, prev_p), vopen), ninf);
            let escan = s.scan(y, &sc_consts);
            let e = s.max(escan, s.add(carry, ramp));
            carry = s.max(s.last(escan), s.add(carry, vext_l));
            let hv = s.max(p, e);
            s.store(&mut hc[k..], hv);
            s.store(&mut ec[k..], e);
            s.store(&mut fc[k..], f);
            let cm = s.load(&colmax[k..]);
            s.store(&mut colmax[k..], s.max(cm, hv));
            prev_p = p;
        }

        // best: a strictly larger row max moves it; first column wins.
        let rmax = max_of(s, &hc[1..=w]);
        if rmax > best.0 {
            let c = first_eq(s, &hc[1..=w], rmax);
            best = (rmax, i, t.c0 + c);
        }
        // LOD: flush the column maxima at the end of each row bin.
        let rb = r * gh / h;
        if r + 1 == h || (r + 1) * gh / h != rb {
            for cb in 0..gw {
                let c_lo = (cb * w).div_ceil(gw);
                let c_hi = ((cb + 1) * w).div_ceil(gw);
                let m = max_of(s, &colmax[1 + c_lo..1 + c_hi]);
                let b = &mut lod[rb * gw + cb];
                *b = (*b).max(m);
            }
            colmax.fill(i32::MIN);
        }
        if let Some(kc) = keep.as_deref_mut() {
            let o = r * w;
            kc.h[o..o + w].copy_from_slice(&hc[1..=w]);
            kc.e[o..o + w].copy_from_slice(&ec[1..=w]);
            kc.f[o..o + w].copy_from_slice(&fc[1..=w]);
        }
        right.h[r] = hc[w];
        right.e[r] = ec[w];
        right.f[r] = fc[w];
        std::mem::swap(&mut hp, &mut hc);
        std::mem::swap(&mut fp, &mut fc);
    }

    // ---- wrap-free postconditions on scores ----
    let ub = (bmax.max(0) as i64) + (h as i64) * (smax.max(0) as i64);
    if (smin as i64) < lo || ub > i32::MAX as i64 {
        return None;
    }

    hp.truncate(w + 1);
    ec.truncate(w + 1);
    fp.truncate(w + 1);
    Some(TileResult {
        bottom: Boundary {
            h: hp,
            e: ec,
            f: fp,
        },
        right,
        best,
        lod,
    })
}
