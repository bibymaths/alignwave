//! Tile data between JS and the engine: planar boundaries, tile results,
//! the dpbin helpers, the owned pairwise scorer and the two stores the
//! tile calls use (the boundaries passed in, and `fetch_tile`).

use std::collections::HashMap;
use std::sync::Mutex;

use alignwave_core::dp::types::LOD_MAX;
use alignwave_core::io::{read_tile_with_meta, write_tile, TileMeta};
use alignwave_core::{
    AwError, Boundary, CellScorer, CheckpointStore, Result, SubstMatrix, TileCoords, TileGrid,
    TileResult, NEG_INF, SCALE,
};
use js_sys::{Array, Int32Array, Object, Uint8Array};
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;

use crate::convert::{err, get, invalid, set, to_js};
use crate::registry;

/// Largest magnitude a boundary value may have: DP values stay within
/// `NEG_INF ..= -NEG_INF` with headroom for one more score, so values
/// outside it cannot come from the engine and are refused (they could
/// overflow in the kernel).
const MAX_ABS: i32 = -NEG_INF;

/// A planar `[h..., e..., f...]` array as a [`Boundary`].
pub(crate) fn boundary(v: Vec<i32>, what: &str) -> Result<Boundary> {
    if !v.len().is_multiple_of(3) {
        return Err(invalid(format!(
            "{what} boundary length {} is not a multiple of 3 (planar h, e, f)",
            v.len()
        )));
    }
    if let Some(x) = v.iter().find(|&&x| !(NEG_INF..=MAX_ABS).contains(&x)) {
        return Err(invalid(format!(
            "{what} boundary value {x} is outside the DP range"
        )));
    }
    let k = v.len() / 3;
    Ok(Boundary {
        h: v[..k].to_vec(),
        e: v[k..2 * k].to_vec(),
        f: v[2 * k..].to_vec(),
    })
}

pub(crate) fn planar(b: &Boundary) -> Int32Array {
    let out = Int32Array::new_with_length((3 * b.len()) as u32);
    let k = b.len() as u32;
    out.subarray(0, k).copy_from(&b.h);
    out.subarray(k, 2 * k).copy_from(&b.e);
    out.subarray(2 * k, 3 * k).copy_from(&b.f);
    out
}

/// A [`TileResult`] as `{bottom, right, best: [score, i, j], lod}`.
pub(crate) fn result_to_js(r: &TileResult) -> Result<JsValue> {
    let o: JsValue = Object::new().into();
    set(&o, "bottom", &planar(&r.bottom));
    set(&o, "right", &planar(&r.right));
    set(
        &o,
        "best",
        &to_js(&[r.best.0 as f64, r.best.1 as f64, r.best.2 as f64])?,
    );
    set(&o, "lod", &Int32Array::from(&r.lod[..]));
    Ok(o)
}

fn i32_vec(v: &JsValue, what: &str) -> Result<Vec<i32>> {
    if let Some(a) = v.dyn_ref::<Int32Array>() {
        return Ok(a.to_vec());
    }
    if Array::is_array(v) {
        return crate::convert::from_js(v.clone(), what);
    }
    Err(invalid(format!("{what} must be an Int32Array")))
}

/// A `compute_tile` result object of tile `t` back as a [`TileResult`],
/// with every length checked against `t`.
pub(crate) fn result_from_js(v: &JsValue, t: &TileCoords) -> Result<TileResult> {
    if !v.is_object() {
        return Err(invalid(format!(
            "tile ({},{}): result must be an object {{bottom, right, best, lod}}",
            t.ti, t.tj
        )));
    }
    let what = |k: &str| format!("tile ({},{}) {k}", t.ti, t.tj);
    let bottom = boundary(
        i32_vec(&get(v, "bottom"), &what("bottom"))?,
        &what("bottom"),
    )?;
    let right = boundary(i32_vec(&get(v, "right"), &what("right"))?, &what("right"))?;
    let best: Vec<f64> = crate::convert::from_js(get(v, "best"), &what("best"))?;
    let lod = i32_vec(&get(v, "lod"), &what("lod"))?;
    let (h, w) = (t.height(), t.width());
    let lod_len = h.min(LOD_MAX) * w.min(LOD_MAX);
    if bottom.len() != w + 1 || right.len() != h || lod.len() != lod_len || best.len() != 3 {
        return Err(invalid(format!(
            "tile ({},{}) is {h} x {w}: expected bottom length {}, right {}, lod {lod_len} \
             and best [score, i, j]; got {}, {}, {} and {}",
            t.ti,
            t.tj,
            3 * (w + 1),
            3 * h,
            3 * bottom.len(),
            3 * right.len(),
            lod.len(),
            best.len()
        )));
    }
    let coord = |x: f64| -> Result<usize> {
        if x.fract() == 0.0 && (0.0..=u32::MAX as f64).contains(&x) {
            Ok(x as usize)
        } else {
            Err(invalid(format!("{}: bad coordinate {x}", what("best"))))
        }
    };
    let score = best[0];
    if score.fract() != 0.0 || !(NEG_INF as f64..=MAX_ABS as f64).contains(&score) {
        return Err(invalid(format!("{}: bad score {score}", what("best"))));
    }
    let r = TileResult {
        bottom,
        right,
        best: (score as i32, coord(best[1])?, coord(best[2])?),
        lod,
    };
    check_best(&r, t)?;
    Ok(r)
}

/// `best` must name a cell of the tile or of its top/left boundary
/// (`r0 - 1 <= i < r1`, `c0 - 1 <= j < c1`): a cell outside it would move
/// the job's end cell somewhere the tile never computed.
fn check_best(r: &TileResult, t: &TileCoords) -> Result<()> {
    let (_, i, j) = r.best;
    if !(t.r0.saturating_sub(1) <= i && i < t.r1 && t.c0.saturating_sub(1) <= j && j < t.c1) {
        return Err(invalid(format!(
            "tile ({},{}) best cell ({i},{j}) lies outside rows {}..{} and columns {}..{}",
            t.ti,
            t.tj,
            t.r0.saturating_sub(1),
            t.r1,
            t.c0.saturating_sub(1),
            t.c1
        )));
    }
    Ok(())
}

/// A decoded dpbin tile gets the checks a JS result object gets: boundary
/// values in the DP range and `best` inside the tile.
fn check_decoded(r: &TileResult, t: &TileCoords) -> Result<()> {
    for (name, b) in [("bottom", &r.bottom), ("right", &r.right)] {
        if let Some(x) = [&b.h, &b.e, &b.f]
            .into_iter()
            .flatten()
            .find(|&&x| !(NEG_INF..=MAX_ABS).contains(&x))
        {
            return Err(AwError::Store(format!(
                "tile ({},{}) {name} value {x} is outside the DP range",
                t.ti, t.tj
            )));
        }
    }
    check_best(r, t).map_err(|e| AwError::Store(e.to_string()))
}

/// Tile coordinates of `(ti, tj)` on `grid`, or an error.
pub(crate) fn coords(grid: TileGrid, ti: u32, tj: u32) -> Result<TileCoords> {
    let (ti, tj) = (ti as usize, tj as usize);
    if ti >= grid.tiles_r() || tj >= grid.tiles_c() {
        return Err(invalid(format!(
            "tile ({ti},{tj}) outside the {}x{} grid",
            grid.tiles_r(),
            grid.tiles_c()
        )));
    }
    Ok(grid.coords(ti, tj))
}

/// Encode a `compute_tile` result of tile `(ti, tj)` of `job` as dpbin
/// bytes (`docs/formats.md`), with the job's mode and gaps in the header:
/// exactly the bytes the CLI's on-disk store writes for that tile, and
/// what the browser keeps in OPFS at `/<job_id>/<run_id>/t_<ti>_<tj>.bin`.
#[wasm_bindgen]
pub fn encode_tile(
    job: u32,
    ti: u32,
    tj: u32,
    result: JsValue,
) -> std::result::Result<Vec<u8>, JsError> {
    let j = registry::job(job).map_err(err)?;
    let j = j.try_borrow().map_err(|_| err(registry::busy(job)))?;
    let t = coords(j.grid, ti, tj).map_err(err)?;
    let r = result_from_js(&result, &t).map_err(err)?;
    let mut out = Vec::new();
    write_tile(&mut out, &j.meta(), &t, &r).map_err(err)?;
    Ok(out)
}

/// Decode dpbin tile bytes: `{ti, tj, r0, r1, c0, c1, mode, gaps: {open,
/// extend}, bottom, right, best, lod}` (the result fields as
/// `compute_tile` returns them). Errors: anything that is not a valid
/// dpbin tile (bad magic, unknown major version, truncation).
#[wasm_bindgen]
pub fn decode_tile(bytes: &[u8]) -> std::result::Result<JsValue, JsError> {
    let (meta, t, r) = read_tile_with_meta(&mut &bytes[..]).map_err(err)?;
    let o = result_to_js(&r).map_err(err)?;
    for (k, v) in [
        ("ti", t.ti),
        ("tj", t.tj),
        ("r0", t.r0),
        ("r1", t.r1),
        ("c0", t.c0),
        ("c1", t.c1),
    ] {
        set(&o, k, &JsValue::from(v as f64));
    }
    set(&o, "mode", &JsValue::from_str(meta.mode.name()));
    set(
        &o,
        "gaps",
        &to_js(&crate::convert::gaps_json(meta.gaps)).map_err(err)?,
    );
    Ok(o)
}

/// Decode tile bytes for `(ti, tj)` of a run with `meta` on `grid`.
pub(crate) fn decode_for(
    bytes: &[u8],
    meta: TileMeta,
    grid: TileGrid,
    ti: usize,
    tj: usize,
) -> Result<TileResult> {
    let (hm, t, r) = read_tile_with_meta(&mut &bytes[..])?;
    let want = grid.coords(ti, tj);
    if t != want {
        return Err(AwError::Store(format!(
            "dpbin holds tile {:?}, expected {:?}",
            (t.ti, t.tj, t.r0, t.r1, t.c0, t.c1),
            (want.ti, want.tj, want.r0, want.r1, want.c0, want.c1)
        )));
    }
    if hm != meta {
        return Err(AwError::Store(format!(
            "tile ({ti},{tj}): header has {hm:?}, the run is {meta:?}"
        )));
    }
    check_decoded(&r, &t)?;
    Ok(r)
}

// ---------- scorers ----------

/// The pairwise cell scorer, owning its sequences: exactly
/// [`alignwave_core::ResidueScorer`] (query profile over `b`), or
/// [`alignwave_core::LcsScorer`] with `lcs`.
pub(crate) struct SeqScorer {
    a: Vec<u8>,
    b: Vec<u8>,
    /// Matrix index of each residue of `a`, empty for LCS.
    a_idx: Vec<u8>,
    /// `prof[x * n + j]`: score of matrix index `x` against `b[j]`.
    prof: Vec<i32>,
    lcs: bool,
}

impl SeqScorer {
    pub(crate) fn residue(a: &[u8], b: &[u8], m: &SubstMatrix) -> SeqScorer {
        let bidx: Vec<u8> = b.iter().map(|&c| m.index(c)).collect();
        let mut prof = Vec::with_capacity(m.size() * b.len());
        for x in 0..m.size() {
            prof.extend(bidx.iter().map(|&y| m.score_idx(x as u8, y)));
        }
        SeqScorer {
            a: a.to_vec(),
            b: b.to_vec(),
            a_idx: a.iter().map(|&c| m.index(c)).collect(),
            prof,
            lcs: false,
        }
    }

    pub(crate) fn lcs(a: &[u8], b: &[u8]) -> SeqScorer {
        SeqScorer {
            a: a.to_vec(),
            b: b.to_vec(),
            a_idx: Vec::new(),
            prof: Vec::new(),
            lcs: true,
        }
    }
}

impl CellScorer for SeqScorer {
    fn rows(&self) -> usize {
        self.a.len()
    }
    fn cols(&self) -> usize {
        self.b.len()
    }
    #[inline]
    fn fill_row(&self, i: usize, j0: usize, out: &mut [i32]) {
        if self.lcs {
            let x = self.a[i];
            let n = out.len();
            for (o, &y) in out.iter_mut().zip(&self.b[j0..j0 + n]) {
                *o = if x == y { SCALE } else { 0 };
            }
        } else {
            let start = self.a_idx[i] as usize * self.b.len() + j0;
            out.copy_from_slice(&self.prof[start..start + out.len()]);
        }
    }
    #[inline]
    fn is_match(&self, i: usize, j: usize) -> bool {
        self.a[i] == self.b[j]
    }
}

// ---------- stores ----------

/// The boundaries one `compute_tile` / `recompute_tile` call was given, as
/// the stored results of the neighbours they came from: the bottom of the
/// tile above, the right of the tile to the left and the right of the
/// diagonal tile. Core's `top_for_masked` / `left_for_masked` read exactly
/// these (and nothing else), so edge, mask and corner rules are core's.
pub(crate) struct ArgStore {
    pub above: Option<((usize, usize), Boundary)>,
    pub left: Option<((usize, usize), Boundary)>,
    pub diag: Option<((usize, usize), Boundary)>,
}

fn not_found(ti: usize, tj: usize, what: &str) -> AwError {
    AwError::Store(format!(
        "tile ({ti},{tj}) not found: pass its {what} boundary"
    ))
}

impl CheckpointStore for ArgStore {
    fn put(&self, _t: TileCoords, _r: &TileResult) -> Result<()> {
        Err(AwError::Store("argument store is read-only".into()))
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        match &self.above {
            Some((k, b)) if *k == (ti, tj) => Ok(b.clone()),
            _ => Err(not_found(ti, tj, "bottom (as `top`)")),
        }
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        for (k, b) in [&self.left, &self.diag].into_iter().flatten() {
            if *k == (ti, tj) {
                return Ok(b.clone());
            }
        }
        Err(not_found(ti, tj, "right (as `left` or `diag`)"))
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        Err(not_found(ti, tj, "lod"))
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        Err(not_found(ti, tj, "best"))
    }
    fn contains(&self, _ti: usize, _tj: usize) -> bool {
        false
    }
}

/// A read-only store over the current `fetch_tile(ti, tj)` callback, which
/// returns the tile's dpbin bytes (`Uint8Array`, as kept in OPFS) or its
/// `compute_tile` result object, or `null` when the tile is not stored.
/// Each tile is fetched once per call and cached.
pub(crate) struct FetchStore {
    pub grid: TileGrid,
    pub meta: TileMeta,
    cache: Mutex<HashMap<(usize, usize), Option<TileResult>>>,
}

impl FetchStore {
    pub(crate) fn new(grid: TileGrid, meta: TileMeta) -> FetchStore {
        FetchStore {
            grid,
            meta,
            cache: Mutex::new(HashMap::new()),
        }
    }

    fn load(&self, ti: usize, tj: usize) -> Result<Option<TileResult>> {
        if let Some(r) = self
            .cache
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .get(&(ti, tj))
        {
            return Ok(r.clone());
        }
        if ti >= self.grid.tiles_r() || tj >= self.grid.tiles_c() {
            return Ok(None);
        }
        let v = crate::convert::call_fetch(ti, tj)?;
        let r = if v.is_null() || v.is_undefined() {
            None
        } else if let Some(u) = v.dyn_ref::<Uint8Array>() {
            Some(decode_for(&u.to_vec(), self.meta, self.grid, ti, tj)?)
        } else {
            let t = self.grid.coords(ti, tj);
            Some(result_from_js(&v, &t).map_err(|e| AwError::Store(e.to_string()))?)
        };
        self.cache
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .insert((ti, tj), r.clone());
        Ok(r)
    }

    fn need(&self, ti: usize, tj: usize) -> Result<TileResult> {
        self.load(ti, tj)?.ok_or_else(|| {
            AwError::Store(format!("tile ({ti},{tj}) not found (fetch_tile gave null)"))
        })
    }
}

impl CheckpointStore for FetchStore {
    fn put(&self, _t: TileCoords, _r: &TileResult) -> Result<()> {
        Err(AwError::Store("fetch_tile store is read-only".into()))
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.need(ti, tj).map(|r| r.bottom)
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        self.need(ti, tj).map(|r| r.right)
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        self.need(ti, tj).map(|r| r.lod)
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        self.need(ti, tj).map(|r| r.best)
    }
    fn contains(&self, ti: usize, tj: usize) -> bool {
        matches!(self.load(ti, tj), Ok(Some(_)))
    }
}
