# FM-index crate choice (seed index for anchoring)

Date: 2026-12-21. Decision: **`fm-index` 0.3.1** is the all-targets default (`FmIndexSeed`).
`awry` 0.3.1 is available as `AwrySeed` behind the optional `awry` feature, native targets only.
`sview-fmindex` is not used.

## Setup

- Crate versions: `fm-index` 0.3.1 (with `vers-vecs` 1.10.2), `sview-fmindex` 0.1.2, `awry` 0.3.1
  (with `libsufr` 0.6.2), `criterion` 0.5.1.
- The wasm32 build check in section 1 used one scratch crate per index crate, outside the repo.
  The benchmark in section 2 is in the repo: `crates/alignwave-core/benches/fm.rs`.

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

Run:

- Command: `cargo bench -p alignwave-core --features awry --bench fm` (the bench needs the `awry`
  feature and is native only)
- Commit: run on a checkout of `6a4c6b9` (`6a4c6b9e9d88e4554ef510faa90761fa8cf9a5f5`) with three
  uncommitted additions: `crates/alignwave-core/benches/fm.rs`, its `[[bench]]` entry and the
  `sview-fmindex` dev-dependency in `crates/alignwave-core/Cargo.toml`, and the matching
  `Cargo.lock` entries. Those files were committed unchanged in `aeee672` ("docs: benchmark
  numbers only with recorded runs") and are unchanged since, so the run reproduces at `aeee672`
  or later commits that leave them and the seed index code as they are.
- Date: 2026-12-21
- CPU: AMD EPYC 7451 24-Core Processor (one thread)
- OS: Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic
- Compiler: rustc 1.100.1 (20ddd0171 2026-11-25), release profile (bench defaults)
- Harness: criterion 0.5.1
- Load: no other benchmark or build running; 1-minute load average 3.64 at the start, 6.13 at
  the end

Each crate is set up as follows:

- `fm-index`: through `FmIndexSeed`, the shipped wrapper: `FMIndexWithLocate<u8>`, suffix array
  sampling level 2, the text remapped to a dense alphabet `1..=sigma` with a `0` terminator.
- `awry`: through `AwrySeed`, the shipped wrapper: `FmIndex::new` with default arguments (suffix
  array compression 8, default lookup table). Build time includes writing the FASTA input and the
  intermediate suffix array file to a temporary directory, because awry only builds from a file.
  Locate includes `AwrySeed`'s check of every hit against the text.
- `sview-fmindex` (not used by the library, a dev-dependency of the bench only):
  `FmIndexBuilder<u32, Block3<u64>>` for DNA and `Block5<u64>` for protein,
  `EncodingTable::from_symbols_with_wildcard`. Each locate call includes `FmIndex::load` from the
  blob.

The bench asserts that the three indexes find the same total number of hits for the DNA patterns.
`FmIndexSeed` and `AwrySeed` are also checked against naive search in `tests/anchor.rs`.

Each cell is criterion's point estimate followed by its 95% confidence interval, copied from the
`time:` lines of the run's output.

### 5 Mb random DNA

The text is 5,000,000 bases from a 64-bit LCG with seed 42. Locate runs 10,000 20-mers taken from the
text. 10 samples per benchmark, measurement time 20 s, warm-up 1 s.

| Crate | build | locate (10k 20-mers) |
|---|---|---|
| `fm-index` | 1.2549 s [1.2508, 1.2588] | 54.671 ms [54.653, 54.720] |
| `awry` | 1.1795 s [1.1406, 1.2240] | 33.321 ms [33.087, 33.517] |
| `sview-fmindex` | 1.0486 s [1.0419, 1.0547] | 7.6618 ms [7.6405, 7.6815] |

### P00533 vs P08581

The index is built on P08581 (1390 aa). Locate runs the k-mers of P00533 (1210 aa) the way `seeds()`
does: k = min(8, m/12, n/12) = 8 and step k/2 = 4, which gives 301 k-mers. Each sample covers both
build and all locates. 20 samples per benchmark, criterion's default measurement and warm-up times.

| Crate | build + locate |
|---|---|
| `fm-index` | 508.56 µs [508.33, 508.85] |
| `awry` | 89.246 ms [83.878, 95.658] |
| `sview-fmindex` | 162.68 µs [162.55, 162.82] |

Memory use was not measured.

## Conclusion

- `sview-fmindex` locates fastest here, but `fm-index` also builds for wasm32. The brief keeps
  `fm-index` as the default unless it fails on wasm, and it does not. How much the locate speed
  matters for whole anchored runs was not measured.
- `awry` cannot be the default because it does not build for wasm32. Its fixed per-build cost (file
  I/O and the suffix array partitions) dominates on protein-sized texts. It also has these limits:
  - It knows only `ACGT`/`N` and the 20 amino acids/`X`.
  - Its suffix array builder panicked on texts of 1–2 bases.
  - It hung building a 64-byte text made of 1 base and 63 `N`, and texts of 1–7 bases padded with
    `N` to 64 bytes: in release and debug builds the build never finished and was killed. These
    checks were made in a scratch crate and are not reproduced by a committed harness.

  `AwrySeed` works around these limits:
  - It remaps bytes outside the core alphabet to the ambiguity code.
  - It pads short texts with core symbols.
  - It verifies every hit against the original text.
  - It reports no hits for patterns outside the core alphabet.
