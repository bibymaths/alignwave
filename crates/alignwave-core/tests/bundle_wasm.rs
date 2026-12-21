//! In-memory bundle round trip that also runs on wasm32 (under
//! wasm-bindgen-test in Node, as in CI): the browser exports and imports
//! bundles with the same code. The full bundle tests are in
//! `tests/bundle.rs`.

#[cfg(target_arch = "wasm32")]
use wasm_bindgen_test::wasm_bindgen_test as test;

use alignwave_core::bundle::{Bundle, BundleBuilder, InputEntry, Manifest, RunEntry};
use alignwave_core::io::TileMeta;
use alignwave_core::*;

#[test]
fn memory_bundle_round_trips_tiles_and_manifest() {
    let (a, b) = (
        b"ACGTACGTTAGCCGATAGGCTTACG".as_slice(),
        b"ACGTCCGTTAGCGATAGGCTAACG".as_slice(),
    );
    let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    let s = ResidueScorer::new(a, b, &m);
    let p = DpProblem {
        mode: Mode::Global,
        gaps: GapModel::new(-5.0, -1.0).unwrap(),
        scorer: &s,
        kernel: KernelKind::Auto,
    };
    let grid = TileGrid {
        m: a.len(),
        n: b.len(),
        tile: 7,
    };
    let store = MemStore::new();
    let sum = run_forward(&p, grid, &store, &NoProgress).unwrap();
    let path = traceback(&p, &sum, &store).unwrap();

    let mut bb = BundleBuilder::new();
    bb.add("report/note.txt", b"hello").unwrap();
    let meta = TileMeta {
        mode: p.mode,
        gaps: p.gaps,
    };
    bb.add_store("pair-x", &store, grid, meta).unwrap();
    let mut man = Manifest::new("browser", "2026-12-21T00:00:00Z");
    man.inputs
        .push(InputEntry::from_bytes("a.fa", b">a\nACGT\n").unwrap());
    man.runs.push(RunEntry {
        run_id: "pair-x".into(),
        kind: "pair".into(),
        m: a.len(),
        n: b.len(),
        tile: 7,
        mode: "global".into(),
    });
    let bytes = bb.finish(&man, b"<html></html>").unwrap().into_inner();

    let bundle = Bundle::open(&bytes).unwrap();
    assert_eq!(bundle.manifest(), &man);
    // `printf '>a\nACGT\n' | sha256sum`
    assert_eq!(
        bundle.manifest().inputs[0].sha256,
        "ec93753459551ffadb17f616d5e6bd45de641c045083fac84c4fa223987b232b"
    );
    assert_eq!(bundle.manifest().inputs[0].records, 1);
    assert_eq!(bundle.file("report/note.txt").unwrap(), b"hello");
    let bs = bundle.store("pair-x").unwrap();
    bs.set_meta(meta);
    for ti in 0..grid.tiles_r() {
        for tj in 0..grid.tiles_c() {
            assert_eq!(
                recompute_tile(&p, &sum, bs.as_ref(), ti, tj).unwrap(),
                recompute_tile(&p, &sum, &store, ti, tj).unwrap()
            );
        }
    }
    assert_eq!(traceback(&p, &sum, bs.as_ref()).unwrap(), path);
}
