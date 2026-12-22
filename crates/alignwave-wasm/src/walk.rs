//! The asynchronous halves of the tile protocol: a resumable traceback and
//! an incremental DP-heatmap mosaic, for an orchestrator whose tiles arrive
//! by promise (OPFS reads in the browser). Both take the dpbin bytes of the
//! tiles they ask for and keep only what they need between calls.

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use alignwave_core::dp::ForwardSummary;
use alignwave_core::plots::{lod_mosaic, LodMosaic};
use alignwave_core::{
    AwError, Boundary, CheckpointStore, MemStore, Result, Resume, TileCoords, TileResult,
    TracebackWalk,
};
use js_sys::{Array, Float32Array, Object, Uint8Array};
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;

use crate::convert::{err, get, invalid, path_json, set, to_js};
use crate::job::Job;
use crate::registry::{self, Entry};
use crate::tile::decode_for;

type JsResult<T> = std::result::Result<T, JsError>;

/// A traceback in progress (`traceback_begin`).
pub(crate) struct WalkSession {
    job: Rc<RefCell<Job>>,
    job_handle: u32,
    summary: ForwardSummary,
    walk: TracebackWalk,
    /// The tiles handed in so far (the walk reads only these).
    store: MemStore,
    done: bool,
}

/// A DP-heatmap mosaic being filled (`mosaic_begin`): the LOD summary of
/// each tile added, nothing else.
pub(crate) struct MosaicSession {
    pub(crate) job: Rc<RefCell<Job>>,
    pub(crate) job_handle: u32,
    lods: HashMap<(usize, usize), Vec<i32>>,
}

/// `Array<{ti, tj, bytes}>` as `(ti, tj, bytes)`.
fn tiles_arg(tiles: &JsValue) -> Result<Vec<(u32, u32, Vec<u8>)>> {
    if tiles.is_null() || tiles.is_undefined() {
        return Ok(Vec::new());
    }
    let arr: &Array = tiles
        .dyn_ref()
        .ok_or_else(|| invalid("tiles must be an Array<{ti, tj, bytes}>"))?;
    let mut out = Vec::with_capacity(arr.length() as usize);
    for (k, v) in arr.iter().enumerate() {
        let idx = |key: &str| -> Result<u32> {
            let x = get(&v, key).as_f64().unwrap_or(f64::NAN);
            if x.fract() == 0.0 && (0.0..=u32::MAX as f64).contains(&x) {
                Ok(x as u32)
            } else {
                Err(invalid(format!("tiles[{k}].{key} must be a tile index")))
            }
        };
        let (ti, tj) = (idx("ti")?, idx("tj")?);
        let bytes = get(&v, "bytes")
            .dyn_into::<Uint8Array>()
            .map_err(|_| invalid(format!("tiles[{k}].bytes must be a Uint8Array (dpbin)")))?
            .to_vec();
        out.push((ti, tj, bytes));
    }
    Ok(out)
}

/// Decode tile `(ti, tj)` of `j` from dpbin bytes; the tile must be one the
/// job computes.
fn decode(j: &Job, ti: u32, tj: u32, bytes: &[u8]) -> Result<(TileCoords, TileResult)> {
    let t = crate::tile::coords(j.grid, ti, tj)?;
    if !j.computed(t.ti, t.tj) {
        return Err(invalid(format!(
            "tile ({ti},{tj}) is skipped by the job's band mask: it has no dpbin"
        )));
    }
    let r = decode_for(bytes, j.meta(), j.grid, t.ti, t.tj)?;
    Ok((t, r))
}

/// Start a traceback of a job whose forward pass is complete, for tiles
/// that arrive asynchronously: returns a handle for [`traceback_step`].
/// The path equals [`crate::traceback`]'s. Free it with `free_job`.
#[wasm_bindgen]
pub fn traceback_begin(job: u32) -> JsResult<u32> {
    let run = || -> Result<u32> {
        let rc = registry::job(job)?;
        let (summary, walk) = {
            let j = rc.try_borrow().map_err(|_| registry::busy(job))?;
            let s = j.summary()?;
            let w = TracebackWalk::new(&j.problem(), &s, j.mask.as_ref())?;
            (s, w)
        };
        Ok(registry::insert(Entry::Walk(Rc::new(RefCell::new(
            WalkSession {
                job: rc,
                job_handle: job,
                summary,
                walk,
                store: MemStore::new(),
                done: false,
            },
        )))))
    };
    run().map_err(err)
}

/// Continue a traceback with the tiles it asked for: `tiles` is
/// `Array<{ti, tj, bytes}>` (dpbin bytes; may be empty, as on the first
/// call). Walks until the next tile it needs is not there and returns
/// `{done: false, need: [[ti, tj], ...]}`, or at the end `{done: true,
/// path: {start, end, ops}}` and keeps the path in the job (as
/// [`crate::traceback`]). Tiles may be handed in before they are asked
/// for; only those of the job's computed tiles are accepted. Errors: a
/// finished walk, a bad or foreign dpbin, the walk's own errors.
#[wasm_bindgen]
pub fn traceback_step(handle: u32, tiles: JsValue) -> JsResult<JsValue> {
    let run = || -> Result<JsValue> {
        let rc = registry::walk(handle)?;
        let mut w = rc.try_borrow_mut().map_err(|_| registry::busy(handle))?;
        if w.done {
            return Err(invalid(format!("traceback {handle} is already done")));
        }
        let tiles = tiles_arg(&tiles)?;
        let job = w.job.clone();
        let j = job.try_borrow().map_err(|_| registry::busy(w.job_handle))?;
        for (ti, tj, bytes) in &tiles {
            let (t, r) = decode(&j, *ti, *tj, bytes)?;
            w.store.put(t, &r)?;
        }
        let s = w.summary;
        let ws = &mut *w;
        let out = ws
            .walk
            .resume(&j.problem(), &s, &ws.store, j.mask.as_ref())?;
        drop(j);
        match out {
            Resume::Need(need) => {
                let need: Vec<[usize; 2]> = need.into_iter().map(|(a, b)| [a, b]).collect();
                to_js(&serde_json::json!({"done": false, "need": need}))
            }
            Resume::Done(path) => {
                w.done = true;
                w.store = MemStore::new();
                let v = path_json(&path);
                job.try_borrow_mut()
                    .map_err(|_| registry::busy(w.job_handle))?
                    .path = Some(path);
                to_js(&serde_json::json!({"done": true, "path": v}))
            }
        }
    };
    run().map_err(err)
}

/// Start the DP-heatmap mosaic of a job: returns a handle for
/// [`mosaic_add`], [`mosaic_missing`], [`mosaic_values`] and
/// `render_plot("dp_heatmap", {mosaic})`. Free it with `free_job`.
#[wasm_bindgen]
pub fn mosaic_begin(job: u32) -> JsResult<u32> {
    let run = || -> Result<u32> {
        let rc = registry::job(job)?;
        Ok(registry::insert(Entry::Mosaic(Rc::new(RefCell::new(
            MosaicSession {
                job: rc,
                job_handle: job,
                lods: HashMap::new(),
            },
        )))))
    };
    run().map_err(err)
}

/// Add tile `(ti, tj)`'s dpbin bytes to a mosaic (any order; adding a
/// tile again replaces it). Only its LOD summary is kept.
#[wasm_bindgen]
pub fn mosaic_add(handle: u32, ti: u32, tj: u32, bytes: &[u8]) -> JsResult<()> {
    let run = || -> Result<()> {
        let rc = registry::mosaic(handle)?;
        let mut m = rc.try_borrow_mut().map_err(|_| registry::busy(handle))?;
        let job = m.job.clone();
        let j = job.try_borrow().map_err(|_| registry::busy(m.job_handle))?;
        let (t, r) = decode(&j, ti, tj, bytes)?;
        m.lods.insert((t.ti, t.tj), r.lod);
        Ok(())
    };
    run().map_err(err)
}

/// The computed tiles not yet added to a mosaic, as `[[ti, tj], ...]` in
/// row-major order.
#[wasm_bindgen]
pub fn mosaic_missing(handle: u32) -> JsResult<JsValue> {
    let run = || -> Result<JsValue> {
        let rc = registry::mosaic(handle)?;
        let m = rc.try_borrow().map_err(|_| registry::busy(handle))?;
        let j = m
            .job
            .try_borrow()
            .map_err(|_| registry::busy(m.job_handle))?;
        let (tr, tc) = if j.grid.m == 0 || j.grid.n == 0 {
            (0, 0)
        } else {
            (j.grid.tiles_r(), j.grid.tiles_c())
        };
        let mut out = Vec::new();
        for ti in 0..tr {
            for tj in 0..tc {
                if j.computed(ti, tj) && !m.lods.contains_key(&(ti, tj)) {
                    out.push([ti, tj]);
                }
            }
        }
        to_js(&out)
    };
    run().map_err(err)
}

/// The LOD summaries of a mosaic as a read-only store: tiles the mask
/// skips are never read; a computed tile not added is an error naming it.
struct LodStore<'a> {
    handle: u32,
    lods: &'a HashMap<(usize, usize), Vec<i32>>,
}

impl CheckpointStore for LodStore<'_> {
    fn put(&self, _t: TileCoords, _r: &TileResult) -> Result<()> {
        Err(AwError::Store("mosaic store is read-only".into()))
    }
    fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary> {
        Err(AwError::Store(format!(
            "mosaic keeps no boundaries (tile ({ti},{tj}))"
        )))
    }
    fn right(&self, ti: usize, tj: usize) -> Result<Boundary> {
        Err(AwError::Store(format!(
            "mosaic keeps no boundaries (tile ({ti},{tj}))"
        )))
    }
    fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>> {
        self.lods.get(&(ti, tj)).cloned().ok_or_else(|| {
            AwError::Store(format!(
                "tile ({ti},{tj}) is missing from mosaic {}: mosaic_add its dpbin first",
                self.handle
            ))
        })
    }
    fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)> {
        Err(AwError::Store(format!(
            "mosaic keeps no best cells (tile ({ti},{tj}))"
        )))
    }
    fn contains(&self, ti: usize, tj: usize) -> bool {
        self.lods.contains_key(&(ti, tj))
    }
}

/// The assembled mosaic of `handle` (core's `lod_mosaic` over the tiles
/// added), with the job for its path and labels.
pub(crate) fn assemble<T>(handle: u32, f: impl FnOnce(&Job, &LodMosaic) -> Result<T>) -> Result<T> {
    let rc = registry::mosaic(handle)?;
    let m = rc.try_borrow().map_err(|_| registry::busy(handle))?;
    let j = m
        .job
        .try_borrow()
        .map_err(|_| registry::busy(m.job_handle))?;
    let store = LodStore {
        handle,
        lods: &m.lods,
    };
    let mo = lod_mosaic(&store, j.grid, j.mask.as_ref())?;
    f(&j, &mo)
}

/// The mosaic as data: `{rows, cols, m, n, row_start, col_start, values}`
/// with `values` a row-major `Float32Array(rows * cols)` in reported units,
/// `NaN` for bins without data (tiles the band skips). `row_start[r]` is
/// the first DP row (1-based) of mosaic row `r`. Errors: a computed tile
/// not added yet (named).
#[wasm_bindgen]
pub fn mosaic_values(handle: u32) -> JsResult<JsValue> {
    let run = || -> Result<JsValue> {
        assemble(handle, |_, mo| {
            let o: JsValue = Object::new().into();
            for (k, v) in [
                ("rows", mo.rows),
                ("cols", mo.cols),
                ("m", mo.m),
                ("n", mo.n),
            ] {
                set(&o, k, &JsValue::from(v as f64));
            }
            set(&o, "row_start", &to_js(&mo.row_start)?);
            set(&o, "col_start", &to_js(&mo.col_start)?);
            set(&o, "values", &Float32Array::from(&mo.values[..]));
            Ok(o)
        })
    };
    run().map_err(err)
}
