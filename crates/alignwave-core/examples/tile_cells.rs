//! Every cell of one DP tile, computed natively: the reference the web
//! app's Playwright test compares the browser's `recompute_tile` against
//! (`web/tests/e2e.spec.ts`, the 20 kb x 20 kb interior tile).
//!
//! Run: `cargo run --release -p alignwave-core --example tile_cells --
//! A.fasta B.fasta MODE TILE TI TJ`
//!
//! Aligns the first record of `A.fasta` (rows) against the first record of
//! `B.fasta` (columns) with the CLI's `align` defaults for MODE (detected
//! alphabet, its default matrix, gaps −5/−1) at tile side TILE, the full
//! tiled forward pass (no anchoring, as the browser's tile path), then
//! recomputes tile (TI, TJ) from its stored boundaries. Prints one JSON
//! object: `{score, run_id, r0, r1, c0, c1, h, e, f}` (cells row-major,
//! quarter units, as `recompute_tile` returns them; `score` reported
//! units).

use alignwave_core::align::{pairwise_run_id, prepare};
use alignwave_core::*;

fn first(path: &str) -> SeqRecord {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("cannot read {path}: {e}"));
    let name = std::path::Path::new(path)
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let (mut recs, _) = parse_fasta(&bytes, &name).expect("FASTA");
    assert!(!recs.is_empty(), "{path} has no records");
    recs.swap_remove(0)
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() != 6 {
        eprintln!("usage: tile_cells A.fasta B.fasta MODE TILE TI TJ");
        std::process::exit(2);
    }
    let (a, b) = (first(&args[0]), first(&args[1]));
    let mode = match args[2].as_str() {
        "global" => Mode::Global,
        "local" => Mode::Local,
        "semiglobal" => Mode::SemiGlobal,
        "lcs" => Mode::Lcs,
        m => panic!("unknown mode {m}"),
    };
    let tile: usize = args[3].parse().expect("TILE");
    let (ti, tj): (usize, usize) = (args[4].parse().expect("TI"), args[5].parse().expect("TJ"));
    let all: Vec<u8> = a.seq.iter().chain(&b.seq).copied().collect();
    let mut o = PairwiseOptions::defaults(detect_alphabet(&all), mode);
    o.tile = tile;
    o.anchoring = AnchorPolicy::Off;
    let prep = prepare(&a, &b, &o).expect("options");
    let rs = ResidueScorer::new(&a.seq, &b.seq, &o.matrix);
    let ls = LcsScorer::new(&a.seq, &b.seq);
    let scorer: &dyn CellScorer = if mode == Mode::Lcs { &ls } else { &rs };
    let p = DpProblem {
        mode,
        gaps: prep.gaps,
        scorer,
        kernel: prep.kernel,
    };
    let grid = TileGrid {
        m: a.seq.len(),
        n: b.seq.len(),
        tile,
    };
    let store = MemStore::new();
    let s = run_forward(&p, grid, &store, &NoProgress).expect("forward");
    let t = grid.coords(ti, tj);
    let top = top_for(&p, grid, &store, ti, tj).expect("top");
    let left = left_for(&p, grid, &store, ti, tj).expect("left");
    let mut cells = TileCells::default();
    fill_tile(
        p.kernel,
        mode,
        p.gaps,
        scorer,
        t,
        &top,
        &left,
        Some(&mut cells),
    );
    let out = serde_json::json!({
        "score": from_units(s.score as i64),
        "run_id": pairwise_run_id(mode, &a, &b),
        "r0": t.r0, "r1": t.r1, "c0": t.c0, "c1": t.c1,
        "h": cells.h, "e": cells.e, "f": cells.f,
    });
    println!("{out}");
}
