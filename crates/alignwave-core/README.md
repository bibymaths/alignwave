# alignwave-core

The library behind [alignwave](https://github.com/bibymaths/alignwave):
pairwise alignment (global, local with several hits, semi-global, LCS) and
progressive multiple sequence alignment, with affine gaps, explicit SIMD tile
kernels (AVX2, NEON, WebAssembly simd128, scalar reference) chosen at run
time, and a tiled checkpoint-and-recompute DP engine whose result equals the
untiled one exactly. It also reads FASTA (plain or gzip), writes and reads
`.awb` result bundles, and draws plots.

```toml
[dependencies]
alignwave-core = "0.1"
```

```rust
use alignwave_core::{
    align, detect_alphabet, parse_fasta, CheckpointStore, MemStore, Mode, NoProgress,
    PairwiseOptions,
};

fn main() -> alignwave_core::Result<()> {
    let (recs, _warnings) = parse_fasta(b">a\nGATTACA\n>b\nGCATGCT\n", "inline")?;
    let alpha = detect_alphabet(&recs[0].seq);
    let opts = PairwiseOptions::defaults(alpha, Mode::Global); // EDNAFULL, gaps -5 / -1
    let stores = |_: &str| Ok(Box::new(MemStore::new()) as Box<dyn CheckpointStore>);
    let r = align(&recs[0], &recs[1], &opts, &stores, &NoProgress)?;
    println!("score {}", r.score);
    println!("{}", String::from_utf8_lossy(&r.aligned_a));
    println!("{}", String::from_utf8_lossy(&r.aligned_b));
    Ok(())
}
```

This prints `score 2`, `G-ATTACA` and `GCA-TGCT` (the
`readme_align` example of this crate).

Features: `std` and `native` (rayon) are on by default; `wasm` builds for
`wasm32-unknown-unknown` without rayon.

- Command-line tool: [`alignwave-cli`](https://crates.io/crates/alignwave-cli)
- Python package: [`alignwave` on PyPI](https://pypi.org/project/alignwave/)
- Bundle format and the rest of the docs: [docs/](https://github.com/bibymaths/alignwave/blob/main/docs/index.md)
- Benchmarks, with the hardware they ran on: [docs/benchmarks.md](https://github.com/bibymaths/alignwave/blob/main/docs/benchmarks.md)

Licence: MIT.
