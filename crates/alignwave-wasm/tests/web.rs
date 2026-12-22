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
    let plan = plan_msa(js(records.clone()), js(opts.clone()), events.cloned()).unwrap();
    let msa = num(&plan, "msa") as u32;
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
            traceback(job, as_fn(&fetch)).unwrap();
            let done = msa_complete_merge(msa, &name, job).unwrap();
            assert_eq!(num(&done, "completed") as usize, k + 1);
            free_job(job).unwrap();
            k += 1;
        }
        assert_eq!(k, num(&b, "merges") as usize);
    }
    let r = msa_finish(msa, events.cloned()).unwrap();
    free_job(msa).unwrap();
    r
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
    // Long enough that the band (half-width max(50, len / 4)) leaves tiles
    // out at tile 16.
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
    let records = Value::Array(recs);
    let opts = json!({"gap_open": -6, "gap_extend": -1, "tile": 16, "builders": ["fft"], "refine_rounds": 0});
    let plan = plan_msa(js(records.clone()), js(opts.clone()), None).unwrap();
    let msa = num(&plan, "msa") as u32;
    let task = msa_next_merge(msa, "fft").unwrap();
    let grid = get(&task, "grid");
    let all = num(&grid, "tiles_r") * num(&grid, "tiles_c");
    assert!((num(&task, "computed_tiles")) < all, "the band skips tiles");
    free_job(num(&task, "job") as u32).unwrap();
    free_job(msa).unwrap();

    let r = drive_msa(&records, &opts, None);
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
    let out = parse_inputs(files.into()).unwrap();
    let recs = rs(&get(&out, "records"));
    let ids: Vec<&str> = recs
        .as_array()
        .unwrap()
        .iter()
        .map(|r| r["id"].as_str().unwrap())
        .collect();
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
    let e = parse_inputs(js(json!([{"name": "x.fa", "bytes": []}]))).unwrap_err();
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
    let parsed = parse_inputs(js(json!([
        {"name": "small_a.fasta", "bytes": fa}, {"name": "small_b.fasta", "bytes": fb}
    ])))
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
    let req =
        json!({"kind": "msa", "results": [res], "created_utc": "t", "command": "browser: msa"});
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
