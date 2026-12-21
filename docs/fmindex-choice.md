# FM-index crate choice (seed index for anchoring)

Date: 2026-12-21. Decision: **`fm-index` 0.3.1** is the all-targets default (`FmIndexSeed`).
`awry` 0.3.1 is available as `AwrySeed` behind the optional `awry` feature, native targets only.
`sview-fmindex` is not used.

## Setup

- CPU: AMD EPYC 7451. OS kernel Linux 7.0.0-48-generic.
- Toolchain: rustc 1.100.1 (20ddd0171 2026-11-25), cargo 1.100.1.
- Crate versions: `fm-index` 0.3.1 (with `vers-vecs` 1.10.2), `sview-fmindex` 0.1.2, `awry` 0.3.1
  (with `libsufr` 0.6.2), `criterion` 0.5.1.
- The scratch crates lived outside the repo, in the session scratchpad, not in this repository.

## 1. Build check for `wasm32-unknown-unknown`

One empty library crate per index crate, each depending on that crate only:

```sh
cargo build --target x86_64-unknown-linux-gnu
cargo build --target wasm32-unknown-unknown
```

| Crate | native (x86_64) | wasm32-unknown-unknown |
|---|---|---|
| `fm-index` 0.3.1 | builds | **builds** |
| `sview-fmindex` 0.1.2 | builds | builds |
| `awry` 0.3.1 | builds | **fails**: `getrandom` 0.2 needs its `js` feature on wasm32, the `home` crate has no wasm32 implementation (E0425), and the C build scripts of `liblzma-sys`, `bzip2-sys` and `zstd-sys` fail |

`fm-index` builds for wasm32, so it stays the default and no switch to `sview-fmindex` was needed.
In the workspace, `alignwave-wasm` builds with `fm-index` in core:
`RUSTFLAGS="-C target-feature=+simd128" cargo build -p alignwave-wasm --target wasm32-unknown-unknown`.

`awry` is native-only. With `--features awry`, `cargo check --target aarch64-unknown-linux-gnu`
also fails on this machine, because the same `-sys` crates need a C cross compiler. The feature is
off by default, so neither the default builds nor CI are affected.

## 2. Benchmark: build + locate

Release build, criterion 0.5 (`cargo bench --bench fm`). All three indexes were first checked against
naive search: 300 10-mer patterns on a 200 kb random DNA text, 0 mismatches.

Each crate was set up as follows:

- `fm-index`: `FMIndexWithLocate<u8>`, suffix array sampling level 2. The text is remapped to a dense
  alphabet `1..=sigma` with a `0` terminator, as `FmIndexSeed` does.
- `sview-fmindex`: `FmIndexBuilder<u32, Block3<u64>>` for DNA and `Block5<u64>` for protein,
  `EncodingTable::from_symbols_with_wildcard`. Each locate call includes `FmIndex::load` from the blob.
- `awry`: `FmIndex::new` with default arguments (suffix array compression 8, default lookup table).
  Build time includes writing the FASTA input and the intermediate suffix array file to a temporary
  directory, because awry only builds from a file.

### 5 Mb random DNA

The text is 5,000,000 bases from a 64-bit LCG with seed 42. Locate runs 10,000 20-mers taken from the
text. There were 10 samples per benchmark. Each cell is the criterion estimate followed by
[lower bound, upper bound].

| Crate | build | locate (10k 20-mers) |
|---|---|---|
| `fm-index` | 1.300 s [1.249, 1.353] | 52.58 ms [52.52, 52.70] |
| `sview-fmindex` | 1.101 s [1.097, 1.106] | 7.34 ms [7.33, 7.35] |
| `awry` | 1.127 s [1.097, 1.159] | 32.27 ms [31.94, 32.57] |

### P00533 vs P08581

The index is built on P08581 (1390 aa). Locate runs the k-mers of P00533 (1210 aa) the way `seeds()`
does: k = min(8, m/12, n/12) = 8 and step k/2 = 4, which gives 301 k-mers. Each sample covers both
build and all locates. There were 20 samples per benchmark.

| Crate | build + locate |
|---|---|
| `fm-index` | 487.9 µs [487.6, 488.3] |
| `sview-fmindex` | 164.8 µs [164.6, 164.9] |
| `awry` | 83.5 ms [80.6, 87.3] |

Memory use was not measured.

## Conclusion

- `sview-fmindex` locates fastest here, but `fm-index` also builds for wasm32. The brief keeps
  `fm-index` as the default unless it fails on wasm, and it does not. How much the locate speed
  matters for whole anchored runs was not measured.
- `awry` cannot be the default because it does not build for wasm32. Its fixed per-build cost (file
  I/O and the suffix array partitions) dominates on protein-sized texts. It also has these limits:
  - It knows only `ACGT`/`N` and the 20 amino acids/`X`.
  - Its suffix array builder panicked on texts of 1–2 bases.
  - It hung building a 64-byte text made of 1 base and 63 `N`. In release builds it was still
    running when killed by 30 s and 60 s timeouts. In a debug test build (texts of 1–7 bases padded
    with `N` to 64 bytes) it was still running after
    4 minutes of CPU time, when I killed it.

  `AwrySeed` works around these limits:
  - It remaps bytes outside the core alphabet to the ambiguity code.
  - It pads short texts with core symbols.
  - It verifies every hit against the original text.
  - It reports no hits for patterns outside the core alphabet.
