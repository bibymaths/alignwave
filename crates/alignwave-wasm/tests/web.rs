//! The JS-visible API under wasm-bindgen-test (Node; CI's wasm job runs
//! it, and Task 19's Playwright covers headless Chrome).
//!
//! - Tile jobs replay the native fixtures (`tests/fixtures.rs`): every
//!   `compute_tile` equals native `run_forward`'s tile, and driving the whole
//!   wavefront schedule gives native's summary and path.
//! - The stepwise MSA (`plan_msa`, one tile job per merge, `msa_finish`)
//!   equals native `run_msa`, for every builder.
//! - Bundles, plots, inputs, the library estimate, errors.
#![cfg(target_arch = "wasm32")]

use std::cell::RefCell;
use std::collections::HashMap;
use std::rc::Rc;

use alignwave_core::msa::{run_msa, Builder, MsaOptions};
use alignwave_core::{
    Alphabet, CheckpointStore, GapModel, MemStore, NoProgress, ProgressEvent, Result as AwResult,
    SeqRecord,
};
use alignwave_wasm::*;
use js_sys::{Array, Function, Int32Array, Reflect, Uint8Array, JSON};
use serde_json::{json, Value};
use wasm_bindgen::prelude::*;
use wasm_bindgen::JsCast;
use wasm_bindgen_test::wasm_bindgen_test as test;

// ---------- helpers ----------

fn js(v: Value) -> JsValue {
    JSON::parse(&v.to_string()).unwrap()
}

fn rs(v: &JsValue) -> Value {
    serde_json::from_str(&String::from(JSON::stringify(v).unwrap())).unwrap()
}

fn get(v: &JsValue, k: &str) -> JsValue {
    Reflect::get(v, &JsValue::from_str(k)).unwrap()
}

fn num(v: &JsValue, k: &str) -> f64 {
    get(v, k)
        .as_f64()
        .unwrap_or_else(|| panic!("{k} is not a number"))
}

fn i32s(v: &JsValue) -> Vec<i32> {
    Int32Array::from(v.clone()).to_vec()
}

fn vec_i32(v: &Value) -> Vec<i32> {
    v.as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_i64().unwrap() as i32)
        .collect()
}

fn err_text(e: JsError) -> String {
    let v: JsValue = e.into();
    assert!(v.is_instance_of::<js_sys::Error>(), "not a JS Error");
    String::from(v.dyn_into::<js_sys::Error>().unwrap().message())
}

fn record(id: &str, seq: &str) -> Value {
    json!({ "id": id, "seq": seq })
}

fn fixture(name: &str) -> Value {
    let text = match name {
        "global" => include_str!("data/pair_global.json"),
        "local" => include_str!("data/pair_local.json"),
        "semiglobal" => include_str!("data/pair_semiglobal.json"),
        "lcs" => include_str!("data/pair_lcs.json"),
        "msa" => include_str!("data/msa_small.json"),
        _ => unreachable!(),
    };
    serde_json::from_str(text).unwrap()
}

type Tiles = Rc<RefCell<HashMap<(u32, u32), JsValue>>>;

/// Drive every computed tile of `job` in wavefront order, feeding each
/// tile the boundaries `tile_deps` names. Returns the results by tile.
fn drive(job: u32, wavefronts: u32) -> Tiles {
    let tiles: Tiles = Rc::new(RefCell::new(HashMap::new()));
    for d in 0..wavefronts {
        let wf = Array::from(&wavefront(job, d).unwrap());
        for t in wf.iter() {
            let t = Array::from(&t);
            let (ti, tj) = (
                t.get(0).as_f64().unwrap() as u32,
                t.get(1).as_f64().unwrap() as u32,
            );
            let deps = tile_deps(job, ti, tj).unwrap();
            assert_eq!(get(&deps, "computed").as_bool(), Some(true));
            let pick = |k: &str, side: &str| -> Option<Vec<i32>> {
                let at = get(&deps, k);
                if at.is_null() {
                    return None;
                }
                let at = Array::from(&at);
                let key = (
                    at.get(0).as_f64().unwrap() as u32,
                    at.get(1).as_f64().unwrap() as u32,
                );
                Some(i32s(&get(&tiles.borrow()[&key], side)))
            };
            let r = compute_tile(
                job,
                ti,
                tj,
                pick("top", "bottom"),
                pick("left", "right"),
                pick("diag", "right"),
            )
            .unwrap();
            tiles.borrow_mut().insert((ti, tj), r);
        }
    }
    tiles
}

/// A `fetch_tile(ti, tj)` callback over `tiles`, returning the
/// `compute_tile` objects, or with `dpbin` the encoded tile bytes.
fn fetcher(job: u32, tiles: &Tiles, dpbin: bool) -> Closure<dyn Fn(u32, u32) -> JsValue> {
    let tiles = tiles.clone();
    Closure::new(move |ti: u32, tj: u32| -> JsValue {
        let Some(r) = tiles.borrow().get(&(ti, tj)).cloned() else {
            return JsValue::NULL;
        };
        if dpbin {
            Uint8Array::from(&encode_tile(job, ti, tj, r).unwrap()[..]).into()
        } else {
            r
        }
    })
}

fn as_fn(c: &Closure<dyn Fn(u32, u32) -> JsValue>) -> &Function {
    c.as_ref().unchecked_ref()
}

fn plan_fixture(f: &Value) -> JsValue {
    plan_pairwise(
        js(record("a", f["a"].as_str().unwrap())),
        js(record("b", f["b"].as_str().unwrap())),
        js(json!({
            "mode": f["mode"], "matrix": f["matrix"], "gap_open": f["gap_open"],
            "gap_extend": f["gap_extend"], "tile": f["tile"],
        })),
    )
    .unwrap()
}

fn job_of(plan: &JsValue) -> u32 {
    num(plan, "job") as u32
}

// ---------- tile jobs against the native fixtures ----------

#[test]
fn compute_tile_replays_native_tiles_exactly() {
    for mode in ["global", "local", "semiglobal", "lcs"] {
        let f = fixture(mode);
        let plan = plan_fixture(&f);
        let job = job_of(&plan);
        assert_eq!(get(&plan, "kernel").as_string().unwrap(), "simd128");
        for t in f["tiles"].as_array().unwrap() {
            let (ti, tj) = (
                t["ti"].as_u64().unwrap() as u32,
                t["tj"].as_u64().unwrap() as u32,
            );
            let top = (ti > 0).then(|| vec_i32(&t["top"]));
            let left = (tj > 0).then(|| vec_i32(&t["left"]));
            let r = compute_tile(job, ti, tj, top, left, None).unwrap();
            for k in ["bottom", "right", "lod"] {
                assert_eq!(i32s(&get(&r, k)), vec_i32(&t[k]), "{mode} ({ti},{tj}) {k}");
            }
            assert_eq!(rs(&get(&r, "best")), t["best"], "{mode} ({ti},{tj}) best");
        }
        let s = forward_summary(job).unwrap();
        assert_eq!(
            num(&s, "score_units") as i64,
            f["score"].as_i64().unwrap(),
            "{mode}"
        );
        assert_eq!(rs(&get(&s, "end")), f["end"], "{mode}");
        free_job(job).unwrap();
    }
}

#[test]
fn full_schedule_gives_native_summary_and_path() {
    for mode in ["global", "local", "semiglobal", "lcs"] {
        let f = fixture(mode);
        let plan = plan_fixture(&f);
        let job = job_of(&plan);
        let tiles = drive(job, num(&plan, "wavefronts") as u32);
        assert_eq!(tiles.borrow().len(), f["tiles"].as_array().unwrap().len());
        let s = forward_summary(job).unwrap();
        assert_eq!(num(&s, "score_units") as i64, f["score"].as_i64().unwrap());
        assert_eq!(rs(&get(&s, "end")), f["end"]);
        for dpbin in [false, true] {
            let fetch = fetcher(job, &tiles, dpbin);
            let path = traceback(job, as_fn(&fetch)).unwrap();
            assert_eq!(rs(&path), f["path"], "{mode} dpbin={dpbin}");
        }
        // The result equals native align() (anchoring off, one hit).
        let r = finish_pairwise(job).unwrap();
        assert_eq!(rs(&get(&r, "path")), f["path"]);
        let whole = align_pairwise(
            js(record("a", f["a"].as_str().unwrap())),
            js(record("b", f["b"].as_str().unwrap())),
            js(
                json!({"mode": mode, "matrix": "BLOSUM62", "gap_open": f["gap_open"],
                      "gap_extend": f["gap_extend"], "tile": 8, "anchoring": "off"}),
            ),
            None,
        )
        .unwrap();
        for k in [
            "score",
            "path",
            "aligned_a",
            "aligned_b",
            "stats",
            "run_id",
            "gaps",
        ] {
            assert_eq!(rs(&get(&r, k)), rs(&get(&whole, k)), "{mode} {k}");
        }
        free_job(job).unwrap();
    }
}

#[test]
fn recompute_tile_matches_the_stored_boundaries() {
    let f = fixture("global");
    let plan = plan_fixture(&f);
    let job = job_of(&plan);
    let tiles = drive(job, num(&plan, "wavefronts") as u32);
    let t = &tiles.borrow()[&(1, 2)];
    let top = i32s(&get(&tiles.borrow()[&(0, 2)], "bottom"));
    let left = i32s(&get(&tiles.borrow()[&(1, 1)], "right"));
    let cells = recompute_tile(job, 1, 2, Some(top), Some(left), None).unwrap();
    let (h, w) = (
        (num(&cells, "r1") - num(&cells, "r0")) as usize,
        (num(&cells, "c1") - num(&cells, "c0")) as usize,
    );
    let hh = i32s(&get(&cells, "h"));
    assert_eq!(hh.len(), h * w);
    let bottom = i32s(&get(t, "bottom"));
    assert_eq!(&hh[(h - 1) * w..], &bottom[1..w + 1]);
    let right = i32s(&get(t, "right"));
    let col: Vec<i32> = (0..h).map(|r| hh[r * w + w - 1]).collect();
    assert_eq!(col, right[..h]);
    free_job(job).unwrap();
}

#[test]
fn a_job_made_from_its_spec_computes_the_same_tiles() {
    let f = fixture("local");
    let plan = plan_fixture(&f);
    let job = job_of(&plan);
    let spec = job_spec(job).unwrap();
    // A pool worker gets the spec through postMessage (structured clone).
    let other = job_of(&job_from_spec(js(rs(&spec))).unwrap());
    assert_ne!(job, other);
    let a = drive(job, num(&plan, "wavefronts") as u32);
    let b = drive(other, num(&plan, "wavefronts") as u32);
    for (k, v) in a.borrow().iter() {
        assert_eq!(
            i32s(&get(v, "bottom")),
            i32s(&get(&b.borrow()[k], "bottom"))
        );
    }
    // The orchestrator records the pool's results.
    let fresh = job_of(&job_from_spec(spec).unwrap());
    assert!(forward_summary(fresh).is_err(), "nothing recorded yet");
    for ((ti, tj), r) in b.borrow().iter() {
        record_tile(fresh, *ti, *tj, r.clone()).unwrap();
    }
    assert_eq!(
        rs(&forward_summary(fresh).unwrap()),
        rs(&forward_summary(job).unwrap())
    );
    for h in [job, other, fresh] {
        free_job(h).unwrap();
    }
}

#[test]
fn encode_decode_tile_round_trip_dpbin() {
    let f = fixture("semiglobal");
    let plan = plan_fixture(&f);
    let job = job_of(&plan);
    let r = compute_tile(job, 0, 0, None, None, None).unwrap();
    let bytes = encode_tile(job, 0, 0, r.clone()).unwrap();
    assert_eq!(&bytes[..4], b"AWDP");
    let d = decode_tile(&bytes).unwrap();
    assert_eq!(get(&d, "mode").as_string().unwrap(), "semiglobal");
    assert_eq!(
        (num(&d, "ti"), num(&d, "tj"), num(&d, "r0"), num(&d, "c0")),
        (0.0, 0.0, 1.0, 1.0)
    );
    for k in ["bottom", "right", "lod"] {
        assert_eq!(i32s(&get(&d, k)), i32s(&get(&r, k)));
    }
    assert!(decode_tile(b"nope").is_err());
    free_job(job).unwrap();
}

// ---------- errors: JS Errors with the AwError text, never a panic ----------

#[test]
fn bad_input_is_a_js_error_not_a_panic() {
    let f = fixture("global");
    let job = job_of(&plan_fixture(&f));
    // Wrong boundary lengths.
    let t = &f["tiles"][1];
    let (ti, tj) = (
        t["ti"].as_u64().unwrap() as u32,
        t["tj"].as_u64().unwrap() as u32,
    );
    assert_eq!((ti, tj), (0, 1));
    let e = compute_tile(job, 0, 1, None, Some(vec![0; 5]), None).unwrap_err();
    assert!(err_text(e).contains("length"));
    let e = compute_tile(job, 0, 1, None, Some(vec![0; 3 * 7]), None).unwrap_err();
    assert!(err_text(e).contains("length"));
    // A boundary the tile does not take, and a missing one.
    let e = compute_tile(job, 0, 0, Some(vec![0; 27]), None, None).unwrap_err();
    assert!(err_text(e).starts_with("invalid input"));
    let e = compute_tile(job, 1, 1, None, None, None).unwrap_err();
    assert!(err_text(e).contains("not found"), "missing top");
    // Outside the grid.
    let e = compute_tile(job, 99, 0, None, None, None).unwrap_err();
    assert!(err_text(e).contains("outside"));
    // Traceback before every tile is recorded.
    let nothing = Closure::<dyn Fn(u32, u32) -> JsValue>::new(|_, _| JsValue::NULL);
    assert!(traceback(job, as_fn(&nothing)).is_err());
    // Unknown handles, freed handles.
    free_job(job).unwrap();
    let e = compute_tile(job, 0, 0, None, None, None).unwrap_err();
    assert!(err_text(e).contains("handle"));
    assert!(free_job(job).is_err());
    // Bad options and records.
    let e = plan_pairwise(
        js(record("a", "ACGT")),
        js(record("b", "AC")),
        js(json!({"mode": "sideways"})),
    )
    .unwrap_err();
    assert!(err_text(e).contains("sideways"));
    let e = plan_pairwise(
        js(record("a", "")),
        js(record("b", "AC")),
        js(json!({"mode": "global"})),
    )
    .unwrap_err();
    assert!(err_text(e).contains("empty"));
    let e = plan_pairwise(
        js(record("a", "ACGT")),
        js(record("b", "AC")),
        js(json!({"mode": "global", "gap_open": -0.3, "gap_extend": -0.25})),
    )
    .unwrap_err();
    assert!(err_text(e).starts_with("invalid input"));
    assert!(plan_pairwise(JsValue::from(3), JsValue::NULL, JsValue::NULL).is_err());
    // A fetch_tile that throws.
    let job = job_of(&plan_fixture(&f));
    let plan = plan_fixture(&f);
    let job2 = job_of(&plan);
    drive(job2, num(&plan, "wavefronts") as u32);
    let thrower = Closure::<dyn Fn(u32, u32) -> JsValue>::new(|_, _| -> JsValue {
        wasm_bindgen::throw_str("disk on fire")
    });
    let e = traceback(job2, as_fn(&thrower)).unwrap_err();
    assert!(err_text(e).contains("disk on fire"));
    free_job(job).unwrap();
    free_job(job2).unwrap();
}

// ---------- the stepwise MSA ----------

fn seqs_of(records: &Value) -> Vec<SeqRecord> {
    records
        .as_array()
        .unwrap()
        .iter()
        .map(|r| SeqRecord {
            id: r["id"].as_str().unwrap().into(),
            description: String::new(),
            original_header: r["id"].as_str().unwrap().into(),
            seq: r["seq"].as_str().unwrap().as_bytes().to_vec(),
            source_file: "browser".into(),
        })
        .collect()
}

/// Drive a whole MSA through the tile API; returns `msa_finish`'s result.
fn drive_msa(records: &Value, opts: &Value, events: Option<&Function>) -> JsValue {
    drive_msa_full(records, opts, events, false).0
}

/// The dpbin tiles of one merge, by run id.
type MergeTiles = Vec<(String, Vec<((u32, u32), Vec<u8>)>)>;

/// [`drive_msa`], also returning every merge's dpbin tiles. With
/// `resumable` each merge is traced with `traceback_begin` /
/// `traceback_step` as well, which must give the sync path.
fn drive_msa_full(
    records: &Value,
    opts: &Value,
    events: Option<&Function>,
    resumable: bool,
) -> (JsValue, MergeTiles) {
    drive_msa_full_js(records, js(opts.clone()), events, resumable)
}

/// [`drive_msa_full`] with the options as a JS value (e.g. a BigInt seed).
fn drive_msa_full_js(
    records: &Value,
    opts: JsValue,
    events: Option<&Function>,
    resumable: bool,
) -> (JsValue, MergeTiles) {
    let plan = plan_msa(js(records.clone()), opts, events.cloned()).unwrap();
    let msa = num(&plan, "msa") as u32;
    let mut kept = Vec::new();
    for b in Array::from(&get(&plan, "builders")).iter() {
        let name = get(&b, "name").as_string().unwrap();
        let mut k = 0;
        loop {
            let task = msa_next_merge(msa, &name).unwrap();
            if task.is_null() {
                break;
            }
            assert_eq!(num(&task, "index") as usize, k);
            let job = num(&task, "job") as u32;
            let tiles = drive(job, num(&task, "wavefronts") as u32);
            let fetch = fetcher(job, &tiles, true);
            let sync = rs(&traceback(job, as_fn(&fetch)).unwrap());
            if resumable {
                assert_eq!(resume_trace(job, &tiles), sync, "{name} merge {k}");
            }
            let mut bins: Vec<((u32, u32), Vec<u8>)> = tiles
                .borrow()
                .iter()
                .map(|(&(ti, tj), r)| ((ti, tj), encode_tile(job, ti, tj, r.clone()).unwrap()))
                .collect();
            bins.sort();
            kept.push((get(&task, "run_id").as_string().unwrap(), bins));
            let done = msa_complete_merge(msa, &name, job).unwrap();
            assert_eq!(num(&done, "completed") as usize, k + 1);
            free_job(job).unwrap();
            k += 1;
        }
        assert_eq!(k, num(&b, "merges") as usize);
    }
    let r = msa_finish(msa, events.cloned()).unwrap();
    free_job(msa).unwrap();
    (r, kept)
}

/// Trace `job` with `traceback_begin` / `traceback_step`, handing in the
/// dpbin of exactly the tiles each step asks for; returns the path.
fn resume_trace(job: u32, tiles: &Tiles) -> Value {
    let h = traceback_begin(job).unwrap();
    let mut given = std::collections::HashSet::new();
    let mut batch = Array::new();
    loop {
        let out = traceback_step(h, batch.into()).unwrap();
        if get(&out, "done").as_bool() == Some(true) {
            let path = rs(&get(&out, "path"));
            assert!(
                traceback_step(h, Array::new().into()).is_err(),
                "done twice"
            );
            free_job(h).unwrap();
            return path;
        }
        batch = Array::new();
        let need: Vec<[u32; 2]> = serde_json::from_value(rs(&get(&out, "need"))).unwrap();
        assert!(!need.is_empty());
        for [ti, tj] in need {
            assert!(given.insert((ti, tj)), "asked twice for ({ti},{tj})");
            let r = tiles.borrow()[&(ti, tj)].clone();
            let o = js(json!({"ti": ti, "tj": tj}));
            let bytes = Uint8Array::from(&encode_tile(job, ti, tj, r).unwrap()[..]);
            Reflect::set(&o, &"bytes".into(), &bytes).unwrap();
            batch.push(&o);
        }
    }
}

/// Three ~170-residue protein records: long enough that the FFT band
/// (half-width max(50, len / 4)) leaves tiles out at tile 16.
fn fft_records() -> Value {
    let mut next = 12345u64;
    let mut rnd = move || {
        next = next
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (next >> 33) as usize
    };
    let aa = b"ARNDCQEGHILKMFPSTWYV";
    let anc: Vec<u8> = (0..170).map(|_| aa[rnd() % 20]).collect();
    let recs: Vec<Value> = (0..3)
        .map(|k| {
            let s: String = anc
                .iter()
                .map(|&c| {
                    if rnd() % 7 == 0 {
                        aa[rnd() % 20] as char
                    } else {
                        c as char
                    }
                })
                .collect();
            record(&format!("s{k}"), &s)
        })
        .collect();
    Value::Array(recs)
}

fn fft_opts() -> Value {
    json!({"gap_open": -6, "gap_extend": -1, "tile": 16, "builders": ["fft"], "refine_rounds": 0})
}

fn native_msa(records: &Value, f: impl FnOnce(&mut MsaOptions)) -> alignwave_core::msa::MsaResult {
    let mut opts = MsaOptions::new(Alphabet::Protein).unwrap();
    f(&mut opts);
    let mem = |_: &str| -> AwResult<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    run_msa(seqs_of(records), &opts, &mem, &NoProgress).unwrap()
}

fn rows(r: &JsValue) -> Vec<String> {
    serde_json::from_value(rs(&get(&get(r, "msa"), "rows"))).unwrap()
}

#[test]
fn stepwise_msa_equals_native_fixture_and_run_msa_for_every_builder() {
    let f = fixture("msa");
    for case in f["cases"].as_array().unwrap() {
        let want = &case["result"];
        let o = &case["opts"];
        let r = drive_msa(&f["records"], o, None);
        let name = case["name"].as_str().unwrap();
        assert_eq!(
            serde_json::to_value(rows(&r)).unwrap(),
            want["rows"],
            "{name}"
        );
        for k in [
            "newick",
            "chosen",
            "builder_scores",
            "refine_trace",
            "consensus",
        ] {
            assert_eq!(rs(&get(&r, k)), want[k], "{name} {k}");
        }
        let steps = rs(&get(&r, "steps"));
        for (got, exp) in steps
            .as_array()
            .unwrap()
            .iter()
            .zip(want["steps"].as_array().unwrap())
        {
            for k in ["index", "left", "right", "run_id", "band", "ops"] {
                assert_eq!(got[k], exp[k], "{name} step {k}");
            }
            assert_eq!(
                got["score"].as_f64(),
                exp["score"].as_f64(),
                "{name} step score"
            );
        }
        // And in-wasm run_msa (the whole MsaResult).
        let builders: Vec<Builder> = o["builders"]
            .as_array()
            .unwrap()
            .iter()
            .map(|b| match b.as_str().unwrap() {
                "progressive" => Builder::Progressive,
                "fft" => Builder::FftBanded,
                _ => Builder::Library,
            })
            .collect();
        let native = native_msa(&f["records"], |op| {
            op.gaps = Some(GapModel::new(-6.0, -1.0).unwrap());
            op.builders = builders;
            op.tile = 16;
        });
        let rows_native: Vec<String> = native
            .msa
            .rows
            .iter()
            .map(|x| String::from_utf8(x.clone()).unwrap())
            .collect();
        assert_eq!(rows(&r), rows_native);
        let mat = |k: &str| -> Vec<Vec<f64>> { serde_json::from_value(rs(&get(&r, k))).unwrap() };
        assert_eq!(mat("identity"), native.identity);
        assert_eq!(mat("distances"), native.distances);
    }
}

#[test]
fn stepwise_fft_banded_msa_skips_tiles_and_equals_run_msa() {
    let records = fft_records();
    let opts = fft_opts();
    let plan = plan_msa(js(records.clone()), js(opts.clone()), None).unwrap();
    let msa = num(&plan, "msa") as u32;
    let task = msa_next_merge(msa, "fft").unwrap();
    let grid = get(&task, "grid");
    let all = num(&grid, "tiles_r") * num(&grid, "tiles_c");
    assert!((num(&task, "computed_tiles")) < all, "the band skips tiles");
    free_job(num(&task, "job") as u32).unwrap();
    free_job(msa).unwrap();

    // Each merge traced both ways (resumable == sync), the MSA == native.
    let (r, _) = drive_msa_full(&records, &opts, None, true);
    let native = native_msa(&records, |op| {
        op.gaps = Some(GapModel::new(-6.0, -1.0).unwrap());
        op.builders = vec![Builder::FftBanded];
        op.tile = 16;
        op.refine_rounds = 0;
    });
    let want: Vec<String> = native
        .msa
        .rows
        .iter()
        .map(|x| String::from_utf8(x.clone()).unwrap())
        .collect();
    assert_eq!(rows(&r), want);
    assert_eq!(
        rs(&get(&r, "steps"))[0]["band"],
        json!(native.steps[0].band)
    );
}

#[test]
fn gap_search_and_refinement_report_progress_and_equal_run_msa() {
    let records = json!([
        record("x", "MKTAYIAKQRQISFVKSHFSRQ"),
        record("y", "MKTAYIAKQRQISFVKAHFSRQ"),
        record("z", "MKTVYIAKQRISFVKSHFSR"),
    ]);
    let events: Rc<RefCell<Vec<Value>>> = Rc::default();
    let ev = events.clone();
    let cb = Closure::<dyn Fn(JsValue)>::new(move |e: JsValue| ev.borrow_mut().push(rs(&e)));
    let opts =
        json!({"builders": ["progressive"], "refine_rounds": 2, "refine_iters": 3, "tile": 16});
    let r = drive_msa(&records, &opts, Some(cb.as_ref().unchecked_ref()));
    let stages: Vec<String> = events
        .borrow()
        .iter()
        .filter(|e| e["type"] == "stage_start")
        .map(|e| e["id"].as_str().unwrap().to_string())
        .collect();
    for s in [
        "msa.gap_search",
        "distances",
        "msa.tree",
        "msa.refine",
        "msa.consensus",
    ] {
        assert!(stages.iter().any(|x| x == s), "{s} in {stages:?}");
    }
    let native = native_msa(&records, |op| {
        op.builders = vec![Builder::Progressive];
        op.refine_rounds = 2;
        op.refine_iters = 3;
        op.tile = 16;
    });
    let want: Vec<String> = native
        .msa
        .rows
        .iter()
        .map(|x| String::from_utf8(x.clone()).unwrap())
        .collect();
    assert_eq!(rows(&r), want);
    let g = rs(&get(&r, "gaps"));
    assert_eq!(g["open_units"].as_i64().unwrap() as i32, native.gaps.open);
    assert!(rs(&get(&r, "grid"))["sp_ref"].is_array());
    let _ = ProgressEvent::StageEnd { id: String::new() };
}

#[test]
fn ref_gaps_option_reaches_the_grid_search() {
    let records = json!([record("x", "MKTAYIAKQR"), record("y", "MKTAYIAKQK")]);
    let plan = plan_msa(
        js(records),
        js(json!({"builders": ["progressive"], "ref_gaps": {"open": -8, "extend": -2}})),
        None,
    )
    .unwrap();
    let rg = rs(&get(&get(&plan, "grid"), "ref_gaps"));
    assert_eq!(
        (rg["open"].as_f64(), rg["extend"].as_f64()),
        (Some(-8.0), Some(-2.0))
    );
    free_job(num(&plan, "msa") as u32).unwrap();
    let rg = rs(&reference_gaps("blosum62".into()).unwrap());
    assert_eq!(
        (rg["open"].as_f64(), rg["extend"].as_f64()),
        (Some(-11.0), Some(-1.0))
    );
    assert!(reference_gaps("PAM120".into()).unwrap().is_null());
}

// ---------- small exports ----------

#[test]
fn version_kernel_and_library_estimate() {
    assert_eq!(version(), env!("CARGO_PKG_VERSION"));
    assert_eq!(kernel_name(), "simd128");
    assert_eq!(
        library_memory_estimate(40, 12000.0, 64),
        alignwave_core::msa::library_memory_estimate(40, 12000, 64) as f64
    );
    assert_eq!(
        library_default_max_bytes(),
        alignwave_core::msa::LIBRARY_DEFAULT_MAX_BYTES as f64
    );
    assert!(
        library_recommended(js(json!([record("a", "ACGT"), record("b", "ACGA")])), 64).unwrap()
    );
}

#[test]
fn parse_inputs_returns_records_warnings_and_alphabet() {
    use std::io::Write;
    let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::fast());
    gz.write_all(b">s1 first\nACGTACGT\n>s1 again\nacgtnn\n")
        .unwrap();
    let files = Array::new();
    for (name, bytes) in [
        ("a.fasta.gz", gz.finish().unwrap()),
        ("b.fasta", b">s1\nACGGT\n".to_vec()),
    ] {
        let o = js(json!({ "name": name }));
        Reflect::set(&o, &"bytes".into(), &Uint8Array::from(&bytes[..])).unwrap();
        files.push(&o);
    }
    let ids_of = |out: &JsValue| -> Vec<String> {
        rs(&get(out, "records"))
            .as_array()
            .unwrap()
            .iter()
            .map(|r| r["id"].as_str().unwrap().to_string())
            .collect()
    };
    // msa: unique across files, as the CLI's msa.
    let out = parse_inputs(files.clone().into(), "msa").unwrap();
    let recs = rs(&get(&out, "records"));
    let ids = ids_of(&out);
    assert_eq!(ids.len(), 3);
    assert_eq!(ids[0], "s1");
    assert!(
        ids[1] != "s1" && ids[2] != "s1" && ids[1] != ids[2],
        "{ids:?}"
    );
    assert_eq!(recs[0]["length"], 8);
    assert_eq!(rs(&get(&out, "alphabet")), json!("dna"));
    let w = rs(&get(&out, "warnings"));
    assert!(
        w.as_array().unwrap().len() >= 2,
        "renames and case folding: {w}"
    );
    // pairwise: unique per file only, as the CLI's align, so the run id of
    // a.fasta's first record against b.fasta's is the CLI's.
    let out = parse_inputs(files.into(), "pairwise").unwrap();
    let ids = ids_of(&out);
    assert_eq!(ids[0], "s1");
    assert_ne!(ids[1], "s1");
    assert_eq!(ids[2], "s1", "no cross-file rename for pairwise");
    let recs = rs(&get(&out, "records"));
    let plan = plan_pairwise(
        js(recs[0].clone()),
        js(recs[2].clone()),
        js(json!({"mode": "global", "tile": 8})),
    )
    .unwrap();
    let rec = |id: &str| SeqRecord {
        id: id.into(),
        description: String::new(),
        original_header: id.into(),
        seq: Vec::new(),
        source_file: String::new(),
    };
    assert_eq!(
        get(&plan, "run_id").as_string().unwrap(),
        alignwave_core::align::pairwise_run_id(
            alignwave_core::Mode::Global,
            &rec("s1"),
            &rec("s1")
        )
    );
    assert_eq!(
        get(&plan, "run_id").as_string().unwrap(),
        "pair-global-s1-s1"
    );
    free_job(job_of(&plan)).unwrap();
    assert!(parse_inputs(js(json!([])), "nonsense").is_err());
    let e = parse_inputs(js(json!([{"name": "x.fa", "bytes": []}])), "msa").unwrap_err();
    assert!(err_text(e).contains("x.fa"));
}

// ---------- bundles and plots ----------

#[test]
fn open_bundle_reads_a_cli_bundle() {
    let bytes = include_bytes!("data/small.awb");
    let b = open_bundle(bytes).unwrap();
    let man = rs(&get(&b, "manifest"));
    assert_eq!(man["format_version"], 1);
    assert!(man["command"]
        .as_str()
        .unwrap()
        .starts_with("alignwave align global"));
    assert_eq!(man["runs"][0]["run_id"], "pair-global-qa-tb");
    let files = rs(&get(&b, "files"));
    assert!(files
        .as_array()
        .unwrap()
        .iter()
        .any(|f| f == "dp/pair-global-qa-tb/t_0_0.awdp"));
    let h = num(&b, "handle") as u32;
    let fasta = bundle_file(h, "alignment/pair-global-qa-tb.fasta").unwrap();
    assert!(fasta.starts_with(b">qa"));
    let tile = bundle_file(h, "dp/pair-global-qa-tb/t_0_0.awdp").unwrap();
    assert_eq!(num(&decode_tile(&tile).unwrap(), "ti"), 0.0);
    assert!(bundle_file(h, "nope.txt").is_err());
    free_job(h).unwrap();
    assert!(open_bundle(b"PK not a zip").is_err());
}

fn files_map(entries: &[(&str, &[u8])]) -> js_sys::Map {
    let m = js_sys::Map::new();
    for (k, v) in entries {
        m.set(&JsValue::from_str(k), &Uint8Array::from(*v));
    }
    m
}

#[test]
fn build_bundle_pairwise_has_the_cli_layout() {
    let (fa, fb) = (
        include_bytes!("data/small_a.fasta").as_slice(),
        include_bytes!("data/small_b.fasta").as_slice(),
    );
    let parsed = parse_inputs(
        js(json!([
            {"name": "small_a.fasta", "bytes": fa}, {"name": "small_b.fasta", "bytes": fb}
        ])),
        "pairwise",
    )
    .unwrap();
    let recs = rs(&get(&parsed, "records"));
    let plan = plan_pairwise(
        js(recs[0].clone()),
        js(recs[1].clone()),
        js(json!({"mode": "global", "tile": 8})),
    )
    .unwrap();
    let job = job_of(&plan);
    let tiles = drive(job, num(&plan, "wavefronts") as u32);
    let fetch = fetcher(job, &tiles, true);
    traceback(job, as_fn(&fetch)).unwrap();
    let r = finish_pairwise(job).unwrap();
    let mut entries: Vec<(String, Vec<u8>)> = vec![
        ("inputs/small_a.fasta".into(), fa.to_vec()),
        ("inputs/small_b.fasta".into(), fb.to_vec()),
        ("viewer.html".into(), b"<html>viewer</html>".to_vec()),
    ];
    let run_id = get(&r, "run_id").as_string().unwrap();
    for ((ti, tj), t) in tiles.borrow().iter() {
        entries.push((
            format!("tiles/{run_id}/t_{ti}_{tj}.bin"),
            encode_tile(job, *ti, *tj, t.clone()).unwrap(),
        ));
    }
    let refs: Vec<(&str, &[u8])> = entries
        .iter()
        .map(|(k, v)| (k.as_str(), v.as_slice()))
        .collect();
    let req = json!({
        "kind": "pairwise", "results": [num(&r, "result")],
        "created_utc": "2026-12-22T00:00:00Z", "command": "browser: align global",
        "input_warnings": rs(&get(&parsed, "warnings")),
        "timings_ms": {"align": 3},
    });
    let zip = build_bundle(js(req.clone()), &files_map(&refs)).unwrap();
    let ob = open_bundle(&zip).unwrap();
    let man = rs(&get(&ob, "manifest"));
    assert_eq!(man["created_utc"], "2026-12-22T00:00:00Z");
    assert_eq!(man["command"], "browser: align global");
    assert_eq!(man["kernel"], "simd128");
    let mut got: Vec<String> = serde_json::from_value(rs(&get(&ob, "files"))).unwrap();
    got.sort();
    // The CLI bundle of the same run has the same files.
    let cli = open_bundle(include_bytes!("data/small.awb")).unwrap();
    let mut want: Vec<String> = serde_json::from_value(rs(&get(&cli, "files"))).unwrap();
    want.sort();
    assert_eq!(got, want);
    let h = num(&ob, "handle") as u32;
    assert_eq!(
        bundle_file(h, "viewer.html").unwrap(),
        b"<html>viewer</html>"
    );
    assert_eq!(
        bundle_file(h, "dp/pair-global-qa-tb/t_1_1.awdp").unwrap(),
        bundle_file(
            num(&cli, "handle") as u32,
            "dp/pair-global-qa-tb/t_1_1.awdp"
        )
        .unwrap()
    );
    // No `environment` in the request: none in the manifest. The committed
    // CLI bundle predates `environment` and still opens (above).
    assert!(man.get("environment").is_none());
    assert!(rs(&get(&cli, "manifest")).get("environment").is_none());
    // The page's environment goes to the manifest, `simd` from the kernel.
    let mut with_env = req.clone();
    with_env["environment"] = json!({"cross_origin_isolated": true, "opfs": false, "workers": 5});
    let zip = build_bundle(js(with_env), &files_map(&refs)).unwrap();
    let ob2 = open_bundle(&zip).unwrap();
    assert_eq!(
        rs(&get(&ob2, "manifest"))["environment"],
        json!({"cross_origin_isolated": true, "opfs": false, "workers": 5, "simd": true})
    );
    free_job(num(&ob2, "handle") as u32).unwrap();
    // A tile key for an unknown run is refused.
    let bad = files_map(&[("tiles/nope/t_0_0.bin", &entries[3].1)]);
    assert!(build_bundle(js(req), &bad).is_err());
    for x in [job, h, num(&cli, "handle") as u32, num(&r, "result") as u32] {
        free_job(x).unwrap();
    }
}

#[test]
fn build_bundle_msa_and_render_plots() {
    let f = fixture("msa");
    let case = &f["cases"][1];
    let r = drive_msa(&f["records"], &case["opts"], None);
    let res = num(&r, "result") as u32;
    let req = json!({"kind": "msa", "results": [res], "created_utc": "t",
                     "command": "browser: msa", "input_warnings": []});
    let zip = build_bundle(js(req), &files_map(&[])).unwrap();
    let ob = open_bundle(&zip).unwrap();
    let files: Vec<String> = serde_json::from_value(rs(&get(&ob, "files"))).unwrap();
    for p in [
        "alignment/msa.fasta",
        "tree/guide_tree.nwk",
        "report/merge_steps.tsv",
        "manifest.json",
    ] {
        assert!(files.iter().any(|x| x == p), "{p}");
    }
    let svg = render_plot("refine_trace", js(json!({"result": res})), "svg").unwrap();
    assert!(String::from_utf8_lossy(&svg).contains("<svg"));
    let pdf = render_plot(
        "dendrogram",
        js(json!({"result": res, "title": "tree"})),
        "pdf",
    )
    .unwrap();
    assert!(pdf.starts_with(b"%PDF"));
    assert!(render_plot("nonsense", js(json!({"result": res})), "svg").is_err());
    assert!(render_plot("refine_trace", js(json!({"result": res})), "gif").is_err());

    // dp_heatmap of a tile job, through fetch_tile.
    let fx = fixture("local");
    let plan = plan_fixture(&fx);
    let job = job_of(&plan);
    let tiles = drive(job, num(&plan, "wavefronts") as u32);
    let fetch = fetcher(job, &tiles, false);
    traceback(job, as_fn(&fetch)).unwrap();
    let data = js(json!({"job": job}));
    Reflect::set(&data, &"fetch_tile".into(), as_fn(&fetch)).unwrap();
    let png = render_plot("dp_heatmap", data, "png").unwrap();
    assert!(png.starts_with(b"\x89PNG"));
    for x in [job, res, num(&ob, "handle") as u32] {
        free_job(x).unwrap();
    }
}

// ---------- the asynchronous traceback and mosaic ----------

#[test]
fn resumable_traceback_equals_sync_and_native() {
    for mode in ["global", "local", "semiglobal", "lcs"] {
        let f = fixture(mode);
        let plan = plan_fixture(&f);
        let job = job_of(&plan);
        let tiles = drive(job, num(&plan, "wavefronts") as u32);
        // Resumable first, on its own: it must set the job's path.
        let path = resume_trace(job, &tiles);
        assert_eq!(path, f["path"], "{mode}");
        let r = finish_pairwise(job).unwrap();
        assert_eq!(rs(&get(&r, "path")), f["path"], "{mode}");
        let fetch = fetcher(job, &tiles, true);
        assert_eq!(rs(&traceback(job, as_fn(&fetch)).unwrap()), path, "{mode}");
        free_job(num(&r, "result") as u32).unwrap();
        free_job(job).unwrap();
    }
    // (The banded FFT merge: stepwise_fft_banded_msa_skips_tiles_and_equals_run_msa.)
}

#[test]
fn resumable_traceback_refuses_bad_tiles() {
    let f = fixture("global");
    let plan = plan_fixture(&f);
    let job = job_of(&plan);
    // Before the forward pass is complete: refused.
    assert!(traceback_begin(job).is_err());
    let tiles = drive(job, num(&plan, "wavefronts") as u32);
    let h = traceback_begin(job).unwrap();
    let item = |ti: u32, tj: u32, bytes: Vec<u8>| {
        let o = js(json!({"ti": ti, "tj": tj}));
        Reflect::set(&o, &"bytes".into(), &Uint8Array::from(&bytes[..])).unwrap();
        Array::of1(&o)
    };
    let good = encode_tile(job, 0, 0, tiles.borrow()[&(0, 0)].clone()).unwrap();
    // The bytes of (0,0) handed in as (1,1): refused, naming both.
    let e = err_text(traceback_step(h, item(1, 1, good.clone()).into()).unwrap_err());
    assert!(e.contains("expected"), "{e}");
    assert!(traceback_step(h, item(0, 0, b"junk".to_vec()).into()).is_err());
    assert!(traceback_step(h, item(99, 0, good).into()).is_err());
    assert!(traceback_step(h, js(json!({"ti": 0}))).is_err());
    // A job handle is not a traceback handle.
    let e = err_text(traceback_step(job, Array::new().into()).unwrap_err());
    assert!(e.contains("is a job, not a traceback"), "{e}");
    // Still usable after the refusals.
    assert_eq!(resume_trace(job, &tiles), f["path"]);
    free_job(h).unwrap();
    free_job(job).unwrap();
}

/// A tile result object as core's `TileResult`.
fn tile_result(r: &JsValue) -> alignwave_core::TileResult {
    let b = |k: &str| {
        let v = i32s(&get(r, k));
        let n = v.len() / 3;
        alignwave_core::Boundary {
            h: v[..n].to_vec(),
            e: v[n..2 * n].to_vec(),
            f: v[2 * n..].to_vec(),
        }
    };
    let best: Vec<i64> = serde_json::from_value(rs(&get(r, "best"))).unwrap();
    alignwave_core::TileResult {
        bottom: b("bottom"),
        right: b("right"),
        best: (best[0] as i32, best[1] as usize, best[2] as usize),
        lod: i32s(&get(r, "lod")),
    }
}

/// Fill a mosaic of `job` with every tile (in reverse order) and check it
/// against core's `lod_mosaic` over the same tiles, and its heatmap against
/// the fetch_tile one.
fn check_mosaic(job: u32, plan: &JsValue, tiles: &Tiles, mask: Option<alignwave_core::TileMask>) {
    let g = get(plan, "grid");
    let grid = alignwave_core::TileGrid {
        m: num(&g, "m") as usize,
        n: num(&g, "n") as usize,
        tile: num(&g, "tile") as usize,
    };
    let mo = mosaic_begin(job).unwrap();
    let mut keys: Vec<(u32, u32)> = tiles.borrow().keys().copied().collect();
    keys.sort();
    let missing: Vec<[u32; 2]> = serde_json::from_value(rs(&mosaic_missing(mo).unwrap())).unwrap();
    assert_eq!(
        missing,
        keys.iter().map(|&(a, b)| [a, b]).collect::<Vec<_>>()
    );
    // A computed tile missing is an error naming it.
    let e = err_text(mosaic_values(mo).unwrap_err());
    assert!(
        e.contains(&format!("tile ({},{})", keys[0].0, keys[0].1)),
        "{e}"
    );
    let store = MemStore::new();
    for &(ti, tj) in keys.iter().rev() {
        let r = tiles.borrow()[&(ti, tj)].clone();
        mosaic_add(mo, ti, tj, &encode_tile(job, ti, tj, r.clone()).unwrap()).unwrap();
        store
            .put(grid.coords(ti as usize, tj as usize), &tile_result(&r))
            .unwrap();
    }
    assert_eq!(rs(&mosaic_missing(mo).unwrap()), json!([]));
    let want = alignwave_core::plots::lod_mosaic(&store, grid, mask.as_ref()).unwrap();
    let got = mosaic_values(mo).unwrap();
    assert_eq!(num(&got, "rows") as usize, want.rows);
    assert_eq!(num(&got, "cols") as usize, want.cols);
    let starts = |k: &str| -> Vec<usize> { serde_json::from_value(rs(&get(&got, k))).unwrap() };
    assert_eq!(starts("row_start"), want.row_start);
    assert_eq!(starts("col_start"), want.col_start);
    let vals = js_sys::Float32Array::from(get(&got, "values")).to_vec();
    assert_eq!(vals.len(), want.values.len());
    for (a, b) in vals.iter().zip(&want.values) {
        assert!(
            a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan()),
            "{a} vs {b}"
        );
    }
    if mask.is_some() {
        assert!(vals.iter().any(|v| v.is_nan()), "skipped tiles are NaN");
    }
    // The heatmap from the mosaic equals the fetch_tile one.
    let fetch = fetcher(job, tiles, true);
    traceback(job, as_fn(&fetch)).unwrap();
    let data = js(json!({"job": job}));
    Reflect::set(&data, &"fetch_tile".into(), as_fn(&fetch)).unwrap();
    let a = render_plot("dp_heatmap", data, "svg").unwrap();
    let b = render_plot("dp_heatmap", js(json!({"mosaic": mo})), "svg").unwrap();
    assert_eq!(a, b);
    free_job(mo).unwrap();
}

#[test]
fn mosaic_equals_native_lod_mosaic() {
    // A full pairwise grid.
    let f = fixture("local");
    let plan = plan_fixture(&f);
    let job = job_of(&plan);
    let tiles = drive(job, num(&plan, "wavefronts") as u32);
    // Before the traceback: rendering needs the path.
    let mo = mosaic_begin(job).unwrap();
    for (&(ti, tj), r) in tiles.borrow().iter() {
        mosaic_add(mo, ti, tj, &encode_tile(job, ti, tj, r.clone()).unwrap()).unwrap();
    }
    let e = err_text(render_plot("dp_heatmap", js(json!({"mosaic": mo})), "svg").unwrap_err());
    assert!(e.contains("no path"), "{e}");
    assert!(mosaic_add(mo, 0, 0, b"junk").is_err());
    free_job(mo).unwrap();
    check_mosaic(job, &plan, &tiles, None);
    free_job(job).unwrap();

    // A banded FFT merge: skipped tiles are NaN, and adding one is refused.
    let plan = plan_msa(js(fft_records()), js(fft_opts()), None).unwrap();
    let msa = num(&plan, "msa") as u32;
    let task = msa_next_merge(msa, "fft").unwrap();
    let job = num(&task, "job") as u32;
    let tiles = drive(job, num(&task, "wavefronts") as u32);
    let g = get(&task, "grid");
    let grid = alignwave_core::TileGrid {
        m: num(&g, "m") as usize,
        n: num(&g, "n") as usize,
        tile: num(&g, "tile") as usize,
    };
    let band: [i64; 2] = serde_json::from_value(rs(&get(&task, "band"))).unwrap();
    let mask = alignwave_core::TileMask::band(grid, band[0], band[1]);
    let (ti, tj) = (0..grid.tiles_r())
        .flat_map(|a| (0..grid.tiles_c()).map(move |b| (a, b)))
        .find(|&(a, b)| !mask.computed(a, b))
        .expect("the band skips a tile");
    let mo = mosaic_begin(job).unwrap();
    let any = tiles
        .borrow()
        .iter()
        .next()
        .map(|(k, r)| (*k, r.clone()))
        .unwrap();
    let bytes = encode_tile(job, any.0 .0, any.0 .1, any.1).unwrap();
    let e = err_text(mosaic_add(mo, ti as u32, tj as u32, &bytes).unwrap_err());
    assert!(e.contains("skipped"), "{e}");
    free_job(mo).unwrap();
    check_mosaic(job, &task, &tiles, Some(mask));
    free_job(job).unwrap();
    free_job(msa).unwrap();
}

// ---------- handles, boundaries, bundles ----------

#[test]
fn a_wrong_kind_of_handle_is_an_error_naming_both_kinds() {
    let plan = plan_msa(js(fft_records()), js(fft_opts()), None).unwrap();
    let msa = num(&plan, "msa") as u32;
    let e = err_text(compute_tile(msa, 0, 0, None, None, None).unwrap_err());
    assert!(e.contains("is a msa session, not a job"), "{e}");
    let e = err_text(msa_next_merge(msa + 1000, "fft").unwrap_err());
    assert!(e.contains("unknown or freed handle"), "{e}");
    let e = err_text(mosaic_add(msa, 0, 0, b"").unwrap_err());
    assert!(e.contains("not a mosaic"), "{e}");
    free_job(msa).unwrap();
    let e = err_text(compute_tile(msa, 0, 0, None, None, None).unwrap_err());
    assert!(e.contains("unknown or freed handle"), "{e}");
}

#[test]
fn the_diag_boundary_sets_the_corner_below_a_skipped_tile() {
    let plan = plan_msa(js(fft_records()), js(fft_opts()), None).unwrap();
    let msa = num(&plan, "msa") as u32;
    let task = msa_next_merge(msa, "fft").unwrap();
    let job = num(&task, "job") as u32;
    let tiles = drive(job, num(&task, "wavefronts") as u32);
    // A tile that takes a diag boundary (the tile above it is skipped).
    let mut found = None;
    let mut keys: Vec<(u32, u32)> = tiles.borrow().keys().copied().collect();
    keys.sort();
    for &(ti, tj) in &keys {
        let d = tile_deps(job, ti, tj).unwrap();
        if !get(&d, "diag").is_null() {
            assert!(get(&d, "top").is_null());
            found = Some((ti, tj, d));
            break;
        }
    }
    let (ti, tj, deps) = found.expect("some tile sits below a skipped one");
    let at = |k: &str| -> Option<(u32, u32)> {
        let v = get(&deps, k);
        (!v.is_null()).then(|| {
            let a: [u32; 2] = serde_json::from_value(rs(&v)).unwrap();
            (a[0], a[1])
        })
    };
    let right = |k: (u32, u32)| i32s(&get(&tiles.borrow()[&k], "right"));
    let left = at("left").map(right);
    let diag = right(at("diag").unwrap());
    let want = tiles.borrow()[&(ti, tj)].clone();
    let r = compute_tile(job, ti, tj, None, left.clone(), Some(diag.clone())).unwrap();
    assert_eq!(i32s(&get(&r, "bottom")), i32s(&get(&want, "bottom")));
    // The corner is the diag tile's last right cell (h layer at k - 1):
    // changing it changes the tile.
    let mut bent = diag.clone();
    let k = bent.len() / 3;
    bent[k - 1] += 40;
    let r2 = compute_tile(job, ti, tj, None, left.clone(), Some(bent)).unwrap();
    assert_ne!(
        (i32s(&get(&r2, "bottom")), i32s(&get(&r2, "right"))),
        (i32s(&get(&want, "bottom")), i32s(&get(&want, "right")))
    );
    // Leaving it out is an error (not a guess).
    assert!(compute_tile(job, ti, tj, None, left, None).is_err());
    free_job(job).unwrap();
    free_job(msa).unwrap();
}

#[test]
fn msa_bundle_with_merge_tiles_has_a_dp_heatmap_per_merge() {
    let f = fixture("msa");
    let case = &f["cases"][0];
    let (r, kept) = drive_msa_full(&f["records"], &case["opts"], None, false);
    let res = num(&r, "result") as u32;
    let steps = rs(&get(&r, "steps"));
    let mut entries: Vec<(String, Vec<u8>)> = Vec::new();
    let step_runs: Vec<String> = steps
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s["run_id"].as_str().unwrap().to_string())
        .collect();
    for (run, bins) in &kept {
        if !step_runs.contains(run) {
            continue; // a builder that was not chosen
        }
        for ((ti, tj), b) in bins {
            entries.push((format!("tiles/{run}/t_{ti}_{tj}.bin"), b.clone()));
        }
    }
    assert!(!entries.is_empty());
    let refs: Vec<(&str, &[u8])> = entries
        .iter()
        .map(|(k, v)| (k.as_str(), v.as_slice()))
        .collect();
    let req = json!({"kind": "msa", "results": [res], "created_utc": "t",
                     "command": "browser: msa", "input_warnings": []});
    let zip = build_bundle(js(req), &files_map(&refs)).unwrap();
    let ob = open_bundle(&zip).unwrap();
    let files: Vec<String> = serde_json::from_value(rs(&get(&ob, "files"))).unwrap();
    for run in &step_runs {
        let dir = run.replace(['/', ':'], "_");
        for ext in ["svg", "pdf"] {
            assert!(
                files
                    .iter()
                    .any(|p| p.starts_with("plots/dp_heatmap_merge_")
                        && p.contains(&dir)
                        && p.ends_with(ext)),
                "heatmap of {run} ({ext}) in {files:?}"
            );
        }
        assert!(
            files.iter().any(|p| p.starts_with(&format!("dp/{dir}/"))),
            "tiles of {run}"
        );
    }
    let man = rs(&get(&ob, "manifest"));
    let codes: Vec<&str> = man["warnings"]
        .as_array()
        .unwrap()
        .iter()
        .map(|w| w["code"].as_str().unwrap())
        .collect();
    assert!(!codes.contains(&"dp_heatmap_skipped_no_store"), "{codes:?}");
    free_job(res).unwrap();
    free_job(num(&ob, "handle") as u32).unwrap();
}

#[test]
fn every_parse_inputs_warning_reaches_the_manifest() {
    let file = |name: &str, text: &str| {
        let o = js(json!({ "name": name }));
        Reflect::set(&o, &"bytes".into(), &Uint8Array::from(text.as_bytes())).unwrap();
        o
    };
    let check = |man: &Value, parsed: &JsValue| {
        let want = rs(&get(parsed, "warnings"));
        assert!(want.as_array().unwrap().len() >= 2, "{want}");
        let got = man["warnings"].as_array().unwrap();
        for w in want.as_array().unwrap() {
            assert!(
                got.iter()
                    .any(|g| g["code"] == w["code"] && g["message"] == w["message"]),
                "{w} not in {got:?}"
            );
        }
    };

    // Pairwise.
    let files = Array::of2(
        &file("q.fasta", ">q1 x\nacgtacgtacgtnnacgt\n>q1\nACGT\n"),
        &file("t.fasta", ">t1\nACGTACGGACGTTACGT\n"),
    );
    let parsed = parse_inputs(files.into(), "pairwise").unwrap();
    let recs = rs(&get(&parsed, "records"));
    let plan = plan_pairwise(
        js(recs[0].clone()),
        js(recs[2].clone()),
        js(json!({"mode": "global", "tile": 8})),
    )
    .unwrap();
    let job = job_of(&plan);
    let tiles = drive(job, num(&plan, "wavefronts") as u32);
    resume_trace(job, &tiles);
    let r = finish_pairwise(job).unwrap();
    let mut req = json!({"kind": "pairwise", "results": [num(&r, "result")],
                         "created_utc": "t", "command": "browser: align"});
    // input_warnings is required.
    assert!(build_bundle(js(req.clone()), &files_map(&[])).is_err());
    req["input_warnings"] = rs(&get(&parsed, "warnings"));
    let zip = build_bundle(js(req.clone()), &files_map(&[])).unwrap();
    let ob = open_bundle(&zip).unwrap();
    check(&rs(&get(&ob, "manifest")), &parsed);
    // A code core never emits is refused.
    req["input_warnings"] = json!([{"code": "made_up", "message": "x"}]);
    let e = err_text(build_bundle(js(req), &files_map(&[])).unwrap_err());
    assert!(e.contains("made_up"), "{e}");
    for h in [job, num(&r, "result") as u32, num(&ob, "handle") as u32] {
        free_job(h).unwrap();
    }

    // MSA.
    let files = Array::of2(
        &file(
            "a.fasta",
            ">s1\nmktayiakqrqisfvk\n>s2\nMKTAYIAKQRQISFVKSHFSRQ\n",
        ),
        &file(
            "b.fasta",
            ">s1\nMKTAYIAKQRQLSFVKSHF\n>s3\nMKTAHIAKQRQISFVKSHFS\n",
        ),
    );
    let parsed = parse_inputs(files.into(), "msa").unwrap();
    let records = rs(&get(&parsed, "records"));
    let r = drive_msa(
        &records,
        &json!({"gap_open": -6, "gap_extend": -1, "tile": 8, "builders": ["progressive"],
                "refine_rounds": 0}),
        None,
    );
    let res = num(&r, "result") as u32;
    let req = json!({"kind": "msa", "results": [res], "created_utc": "t",
                     "command": "browser: msa", "input_warnings": rs(&get(&parsed, "warnings"))});
    let zip = build_bundle(js(req), &files_map(&[])).unwrap();
    let ob = open_bundle(&zip).unwrap();
    check(&rs(&get(&ob, "manifest")), &parsed);
    free_job(res).unwrap();
    free_job(num(&ob, "handle") as u32).unwrap();
}

#[test]
fn a_merge_whose_path_is_refused_stays_out_and_the_session_continues() {
    let f = fixture("msa");
    let opts = &f["cases"][0]["opts"];
    let plan = plan_msa(js(f["records"].clone()), js(opts.clone()), None).unwrap();
    let msa = num(&plan, "msa") as u32;
    let name = "progressive";
    let task = msa_next_merge(msa, name).unwrap();
    let job = num(&task, "job") as u32;
    // Not traced: refused, the merge stays out.
    let tiles = drive(job, num(&task, "wavefronts") as u32);
    assert!(msa_complete_merge(msa, name, job).is_err());
    assert!(msa_next_merge(msa, name).is_err(), "still out");
    assert!(msa_finish(msa, None).is_err());
    resume_trace(job, &tiles);
    msa_complete_merge(msa, name, job).unwrap();
    free_job(job).unwrap();
    free_job(msa).unwrap();
}

#[test]
fn a_u64_seed_beyond_2_pow_53_survives_the_bundle_round_trip() {
    // The page sends the seed as a BigInt (JS numbers stop at 2^53); the
    // manifest records it exactly and open_bundle hands it back without
    // failing on it.
    let f = fixture("msa");
    let opts = js(f["cases"][0]["opts"].clone());
    Reflect::set(
        &opts,
        &"seed".into(),
        &js_sys::BigInt::from(u64::MAX).into(),
    )
    .unwrap();
    let (r, _) = drive_msa_full_js(&f["records"], opts, None, false);
    let res = num(&r, "result") as u32;
    let req = json!({"kind": "msa", "results": [res], "created_utc": "t",
                     "command": "browser: msa", "input_warnings": []});
    let zip = build_bundle(js(req), &files_map(&[])).unwrap();
    let raw = String::from_utf8(
        alignwave_core::bundle::Bundle::open(&zip)
            .unwrap()
            .read("manifest.json")
            .unwrap(),
    )
    .unwrap();
    assert!(raw.contains("18446744073709551615"), "{raw}");
    let ob = open_bundle(&zip).expect("open_bundle with a u64::MAX seed");
    let man = get(&ob, "manifest");
    assert!(man.is_object());
    free_job(num(&ob, "handle") as u32).unwrap();
}
