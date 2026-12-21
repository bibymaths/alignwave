//! Row-wise scalar tile kernel: the reference every SIMD kernel must match
//! cell for cell.

use crate::dp::scorer::CellScorer;
use crate::dp::tiebreak::{better_end, sat_add};
use crate::dp::types::{Boundary, Mode, TileCells, TileCoords, TileResult};
use crate::GapModel;

/// Side length cap of the LOD grid.
pub const LOD_MAX: usize = 16;

/// Fill one tile from its top (`w + 1`, index 0 = corner) and left (`h`)
/// boundaries. If `keep` is given, every H/E/F cell is stored in it.
///
/// Public as the reference for kernel tests; library code runs every kernel,
/// this one included, through [`super::fill_tile`].
pub fn fill_tile_scalar(
    mode: Mode,
    gaps: GapModel,
    scorer: &dyn CellScorer,
    t: TileCoords,
    top: &Boundary,
    left: &Boundary,
    keep: Option<&mut TileCells>,
) -> TileResult {
    debug_assert!(
        gaps.open <= gaps.extend,
        "gap open must be <= gap extend: {gaps:?}"
    );
    let (h, w) = (t.height(), t.width());
    assert!(h >= 1 && w >= 1, "fill_tile_scalar: empty tile {t:?}");
    assert!(
        t.r0 >= 1 && t.c0 >= 1 && t.r1 <= scorer.rows() + 1 && t.c1 <= scorer.cols() + 1,
        "fill_tile_scalar: tile {t:?} outside the DP"
    );
    assert_eq!(top.h.len(), w + 1, "top boundary length");
    assert_eq!(top.e.len(), w + 1, "top boundary length");
    assert_eq!(top.f.len(), w + 1, "top boundary length");
    assert_eq!(left.h.len(), h, "left boundary length");
    assert_eq!(left.e.len(), h, "left boundary length");
    assert_eq!(left.f.len(), h, "left boundary length");

    let (open, extend) = (gaps.open, gaps.extend);
    let local = mode == Mode::Local;

    let mut keep = keep;
    if let Some(k) = keep.as_deref_mut() {
        k.coords = t;
        for v in [&mut k.h, &mut k.e, &mut k.f] {
            v.clear();
            v.resize(h * w, 0);
        }
    }

    // Previous row (H and F), cols c0-1 .. c1; index 0 = col c0-1.
    let mut hp = top.h.clone();
    let mut fp = top.f.clone();
    // Current row.
    let mut hc = vec![0i32; w + 1];
    let mut ec = vec![0i32; w + 1];
    let mut fc = vec![0i32; w + 1];
    let mut srow = vec![0i32; w];

    let mut right = Boundary::filled(h, 0, 0, 0);
    let mut best = (i32::MIN, 0usize, 0usize);
    let (gh, gw) = (h.min(LOD_MAX), w.min(LOD_MAX));
    let mut lod = vec![i32::MIN; gh * gw];
    let col_bin: Vec<usize> = (0..w).map(|c| c * gw / w).collect();

    for r in 0..h {
        let i = t.r0 + r;
        scorer.fill_row(i - 1, t.c0 - 1, &mut srow);
        hc[0] = left.h[r];
        ec[0] = left.e[r];
        fc[0] = left.f[r];
        let lod_row = (r * gh / h) * gw;
        for c in 1..=w {
            let e = sat_add(hc[c - 1], open).max(sat_add(ec[c - 1], extend));
            let f = sat_add(hp[c], open).max(sat_add(fp[c], extend));
            let mut hv = sat_add(hp[c - 1], srow[c - 1]).max(e).max(f);
            if local {
                hv = hv.max(0);
            }
            hc[c] = hv;
            ec[c] = e;
            fc[c] = f;
            let cand = (hv, i, t.c0 + c - 1);
            if better_end(cand, best) {
                best = cand;
            }
            let b = &mut lod[lod_row + col_bin[c - 1]];
            *b = (*b).max(hv);
        }
        if let Some(k) = keep.as_deref_mut() {
            let o = r * w;
            k.h[o..o + w].copy_from_slice(&hc[1..]);
            k.e[o..o + w].copy_from_slice(&ec[1..]);
            k.f[o..o + w].copy_from_slice(&fc[1..]);
        }
        right.h[r] = hc[w];
        right.e[r] = ec[w];
        right.f[r] = fc[w];
        std::mem::swap(&mut hp, &mut hc);
        std::mem::swap(&mut fp, &mut fc);
    }
    // After the final swap, hp/fp hold the last row; E of the last row is
    // still in `ec`. Index 0 is left[h-1] already.
    let bottom = Boundary {
        h: hp,
        e: ec,
        f: fp,
    };
    TileResult {
        bottom,
        right,
        best,
        lod,
    }
}
