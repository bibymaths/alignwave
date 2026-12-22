//! Native generator of the JSON fixtures that `tests/web.rs` replays in
//! wasm, and the guard that keeps the committed copies current.
//!
//! Each `tests/data/pair_<mode>.json` holds one tiled DP run by native
//! `run_forward` (tile 8 over a 37 x 29 DP, so the tile size divides
//! neither length): every tile's inputs (top, left) and outputs (bottom,
//! right, best, lod) in wavefront order, the summary (internal score, end
//! cell) and the traceback path. `tests/data/msa_small.json` holds native
//! `run_msa` results on four small protein sequences (progressive alone,
//! and all three builders).
//!
//! If a generated fixture differs from the committed file this test fails;
//! regenerate with
//! `ALIGNWAVE_REGEN_FIXTURES=1 cargo test -p alignwave-wasm --test fixtures`
//! (see tests/data/README.md).
#![cfg(not(target_arch = "wasm32"))]

use std::path::PathBuf;

use alignwave_core::msa::{run_msa, Builder, MsaOptions, MsaResult};
use alignwave_core::*;
use serde_json::{json, Value};

const AA: &[u8] = b"ARNDCQEGHILKMFPSTWYV";

fn lcg(seed: u64) -> impl FnMut() -> u64 {
    let mut s = seed;
    move || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        s >> 33
    }
}

fn seq(len: usize, seed: u64) -> Vec<u8> {
    let mut next = lcg(seed);
    (0..len)
        .map(|_| AA[(next() % AA.len() as u64) as usize])
        .collect()
}

/// `n` related protein sequences around an ancestor of `len` residues.
fn family(n: usize, len: usize, seed: u64) -> Vec<(String, String)> {
    let mut next = lcg(seed);
    let anc: Vec<u8> = (0..len)
        .map(|_| AA[(next() % AA.len() as u64) as usize])
        .collect();
    (0..n)
        .map(|k| {
            let mut s = Vec::new();
            for &c in &anc {
                match next() % 40 {
                    0 => {}
                    1 => s.extend([c, AA[(next() % AA.len() as u64) as usize]]),
                    2..=6 => s.push(AA[(next() % AA.len() as u64) as usize]),
                    _ => s.push(c),
                }
            }
            (format!("seq{k}"), String::from_utf8(s).unwrap())
        })
        .collect()
}

fn planar(b: &Boundary) -> Vec<i32> {
    [b.h.as_slice(), &b.e, &b.f].concat()
}

pub fn ops_string(p: &Path) -> String {
    p.ops
        .iter()
        .map(|o| match o {
            Op::Diag => 'D',
            Op::Up => 'U',
            Op::Left => 'L',
        })
        .collect()
}

fn pair_fixture(mode: Mode) -> Value {
    let (a, b) = (seq(37, 3), seq(29, 11));
    let m = SubstMatrix::builtin("BLOSUM62").unwrap();
    let (open, extend) = if mode == Mode::Lcs {
        (0.0, 0.0)
    } else {
        (-5.0, -1.0)
    };
    let gaps = GapModel::new(open, extend).unwrap();
    let rs = ResidueScorer::new(&a, &b, &m);
    let ls = LcsScorer::new(&a, &b);
    let scorer: &dyn CellScorer = if mode == Mode::Lcs { &ls } else { &rs };
    let p = DpProblem {
        mode,
        gaps,
        scorer,
        kernel: KernelKind::Scalar,
    };
    let grid = TileGrid {
        m: a.len(),
        n: b.len(),
        tile: 8,
    };
    let store = MemStore::new();
    let s = run_forward(&p, grid, &store, &NoProgress).unwrap();
    let path = traceback(&p, &s, &store).unwrap();
    let mut tiles = Vec::new();
    for wf in grid.wavefronts() {
        for t in wf {
            let top = top_for(&p, grid, &store, t.ti, t.tj).unwrap();
            let left = left_for(&p, grid, &store, t.ti, t.tj).unwrap();
            let (bs, bi, bj) = store.best(t.ti, t.tj).unwrap();
            tiles.push(json!({
                "ti": t.ti, "tj": t.tj,
                "top": planar(&top),
                "left": planar(&left),
                "bottom": planar(&store.bottom(t.ti, t.tj).unwrap()),
                "right": planar(&store.right(t.ti, t.tj).unwrap()),
                "best": [bs, bi, bj],
                "lod": store.lod(t.ti, t.tj).unwrap(),
            }));
        }
    }
    json!({
        "mode": mode.name(),
        "matrix": "BLOSUM62",
        "gap_open": open,
        "gap_extend": extend,
        "tile": grid.tile,
        "a": String::from_utf8(a).unwrap(),
        "b": String::from_utf8(b).unwrap(),
        "tiles": tiles,
        "score": s.score,
        "end": [s.end.0, s.end.1],
        "path": {
            "start": [path.start.0, path.start.1],
            "end": [path.end.0, path.end.1],
            "ops": ops_string(&path),
        },
    })
}

fn rec(id: &str, s: &str) -> SeqRecord {
    SeqRecord {
        id: id.into(),
        description: String::new(),
        original_header: id.into(),
        seq: s.as_bytes().to_vec(),
        source_file: "fixture".into(),
    }
}

fn msa_json(r: &MsaResult) -> Value {
    json!({
        "rows": r.msa.rows.iter().map(|x| String::from_utf8(x.clone()).unwrap()).collect::<Vec<_>>(),
        "newick": r.newick,
        "chosen": r.chosen.name(),
        "builder_scores": r.builder_scores.iter().map(|(b, s)| json!([b.name(), s])).collect::<Vec<_>>(),
        "refine_trace": r.refine_trace,
        "steps": r.steps.iter().map(|s| json!({
            "index": s.index, "left": s.left, "right": s.right,
            "score": s.score, "run_id": s.run_id, "band": s.band,
            "ops": ops_string(&s.path),
        })).collect::<Vec<_>>(),
        "consensus": String::from_utf8(r.consensus.clone()).unwrap(),
    })
}

fn msa_fixture() -> Value {
    let fam = family(4, 36, 5);
    let seqs: Vec<SeqRecord> = fam.iter().map(|(i, s)| rec(i, s)).collect();
    let mem = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let mut cases = Vec::new();
    for (name, builders) in [
        ("progressive", vec![Builder::Progressive]),
        (
            "all",
            vec![Builder::Progressive, Builder::FftBanded, Builder::Library],
        ),
    ] {
        let mut opts = MsaOptions::new(Alphabet::Protein).unwrap();
        opts.gaps = Some(GapModel::new(-6.0, -1.0).unwrap());
        opts.builders = builders.clone();
        opts.tile = 16;
        let r = run_msa(seqs.clone(), &opts, &mem, &NoProgress).unwrap();
        cases.push(json!({
            "name": name,
            "opts": {
                "gap_open": -6.0, "gap_extend": -1.0, "tile": 16,
                "builders": builders.iter().map(|b| b.name()).collect::<Vec<_>>(),
            },
            "result": msa_json(&r),
        }));
    }
    json!({
        "records": fam.iter().map(|(i, s)| json!({"id": i, "seq": s})).collect::<Vec<_>>(),
        "cases": cases,
    })
}

fn check(name: &str, v: &Value) {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests/data")
        .join(name);
    let text = serde_json::to_string_pretty(v).unwrap() + "\n";
    if std::env::var_os("ALIGNWAVE_REGEN_FIXTURES").is_some() {
        std::fs::write(&path, &text).unwrap();
        return;
    }
    let committed = std::fs::read_to_string(&path).unwrap_or_default();
    assert!(
        committed == text,
        "{} is out of date with the native engine; regenerate it with \
         `ALIGNWAVE_REGEN_FIXTURES=1 cargo test -p alignwave-wasm --test fixtures` \
         (see tests/data/README.md)",
        path.display()
    );
}

#[test]
fn pair_fixtures_are_current() {
    for mode in [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs] {
        check(&format!("pair_{}.json", mode.name()), &pair_fixture(mode));
    }
}

#[test]
fn msa_fixture_is_current() {
    check("msa_small.json", &msa_fixture());
}
