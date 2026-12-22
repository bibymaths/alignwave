# Benchmarks

Every performance number in alignwave's docs comes from a run recorded
here or next to the number, with the exact command, the commit it ran at
and the hardware. Numbers from one machine do not carry over to another.

## Tile kernels

One 256 × 256 DP tile at the matrix origin (65,536 cells), gaps open −5 /
extend −1, deterministic pseudo-random sequences of length 256. Throughput is
DP cells per second (criterion's "elem/s"). Each cell is criterion's point
estimate with its 95% confidence interval in brackets, copied from the
`thrpt:` lines of the run's output.

Run:

- Command: `cargo bench -p alignwave-core --bench kernels`
- Commit: `6a4c6b9` (`6a4c6b9e9d88e4554ef510faa90761fa8cf9a5f5`), clean tree
- Date: 2026-12-21
- CPU: AMD EPYC 7451 24-Core Processor (Zen 1, AVX2; 96 logical CPUs, the bench uses one)
- OS: Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic
- Compiler: rustc 1.100.1 (20ddd0171 2026-11-25), release profile (bench defaults)
- Harness: criterion 0.5.1, warm-up 1 s, measurement 3 s, 50 samples
- Load: no other benchmark or build running; 1-minute load average 0.85 at
  the start of the run, 1.96 at the end

| Scorer | Mode | scalar | avx2 |
|---|---|---|---|
| protein (BLOSUM62) | Global | 103.72 M cells/s [103.68, 103.77] | 505.81 M cells/s [504.58, 506.74] |
| protein (BLOSUM62) | Local | 100.86 M cells/s [100.82, 100.89] | 512.63 M cells/s [512.13, 513.01] |
| DNA (EDNAFULL) | Global | 103.61 M cells/s [103.57, 103.65] | 506.57 M cells/s [506.13, 507.02] |
| DNA (EDNAFULL) | Local | 103.17 M cells/s [103.13, 103.21] | 496.01 M cells/s [495.55, 496.39] |

In this run the AVX2 kernel fills a single tile 4.8–5.1× faster than the
scalar kernel (ratios of the point estimates in the table). This is one tile on one
thread. It is not an end-to-end alignment speed-up, which also depends on
tiling, checkpoint I/O and traceback.

NEON and simd128 were not measured: this host has neither an aarch64 CPU nor
a wasm benchmark harness. Their correctness is tested (NEON on the macOS
arm64 CI runner, simd128 under `wasm-bindgen-test` in Node), but their speed
has not been measured.

The browser cannot use AVX2. WebAssembly SIMD (simd128) is 128 bits wide,
4 × i32 lanes, half of AVX2's 8, so the AVX2 numbers above say nothing
about speed in the browser.

### How the layout was chosen

The shipped AVX2 kernel is row-wise (8 columns of one row per vector, E
solved with an in-register max-plus prefix scan) and bit-exact with scalar.
Other row-wise variants were tried during development (different lane-shift
and scan instruction sequences, and two rows interleaved) and were not
faster; those runs were not recorded, so no numbers are given for them. An
anti-diagonal layout was not built: it would need a gathered score per cell
and scattered stores for the kept cells, boundaries and LOD, while the
row-wise layout reads each score row as one contiguous slice from
`CellScorer::fill_row`.

## Seed indexes

See [fmindex-choice.md](fmindex-choice.md), which records its runs of
`benches/fm.rs` next to the numbers.

## Library builder memory

Peak heap of the Library MSA builder (`build(Builder::Library, ..)`: the
consistency library of all pairwise alignments, its extension and the
merges with the library bonus) against the number of sequences. A
counting global allocator records live heap bytes; the peak is taken
above the bytes live when the build starts (sequences, distance matrix
and tree already built). The build runs on a one-thread rayon pool, as in
the browser. Sequences are 300 residues each: `family` copies residues
1–300 of `tests/data/prot3.fasta` with about 15 % substitutions
(SplitMix64, seed 42), `random` are unrelated uniform random sequences of
the 20 amino acids (same seed). BLOSUM62, gaps −11 / −1, tile 64.

Run:

- Command: `cargo run --release -p alignwave-core --example library_mem`
  (default counts 4 8 16 32 64 128 256)
- Commit: `1850ec2` (`1850ec2c2139e7e57a7e1b7cb5d679ca072c1596`) plus the
  uncommitted working tree of the commit that adds this section
  (`feat(core): library builder memory estimate and threshold`: the
  example itself and `library_memory_estimate`; the measured code is
  unchanged from `1850ec2`)
- Date: 2026-12-22, 01:55–02:04 UTC
- CPU: AMD EPYC 7451 24-Core Processor (96 logical CPUs; the build uses one)
- OS: Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic
- Compiler: rustc 1.100.1 (20ddd0171 2026-11-25), release profile
- Load: shared machine, other users' jobs running; 1-minute load average
  61.4 at the start, 64.3 at the end. The byte counts do not depend on load
  (an earlier run on the same tree gave identical peaks); the times do.

| set | N | total length | peak bytes | peak | `library_memory_estimate` | time (s) |
|---|---|---|---|---|---|---|
| family | 4 | 1,200 | 494,548 | 0.47 MiB | 4,475,104 | 0.01 |
| random | 4 | 1,200 | 559,386 | 0.53 MiB | 4,475,104 | 0.01 |
| family | 8 | 2,400 | 870,060 | 0.83 MiB | 6,176,704 | 0.05 |
| random | 8 | 2,400 | 1,243,388 | 1.19 MiB | 6,176,704 | 0.06 |
| family | 16 | 4,800 | 2,608,520 | 2.49 MiB | 18,450,304 | 0.17 |
| random | 16 | 4,800 | 9,067,966 | 8.65 MiB | 18,450,304 | 0.22 |
| family | 32 | 9,600 | 10,773,000 | 10.3 MiB | 110,735,104 | 0.68 |
| random | 32 | 9,600 | 70,038,318 | 66.8 MiB | 110,735,104 | 1.05 |
| family | 64 | 19,200 | 43,776,776 | 41.7 MiB | 824,303,104 | 2.84 |
| random | 64 | 19,200 | 408,264,625 | 389 MiB | 824,303,104 | 6.26 |
| family | 128 | 38,400 | 176,483,592 | 168 MiB | 6,431,816,704 | 13.51 |
| random | 128 | 38,400 | 2,411,818,842 | 2.25 GiB | 6,431,816,704 | 36.79 |
| family | 256 | 76,800 | 708,708,008 | 676 MiB | 50,883,426,304 | 76.04 |
| random | 256 | 76,800 | 11,801,088,743 | 10.99 GiB | 50,883,426,304 | 261.16 |

Related sequences grow as `n²·L` (36.2 bytes per `(n − 1) · total length`
from n = 16 on); unrelated ones faster, toward `n³·L`, because each residue
gains up to `n − 1` distinct extended partners. `library_memory_estimate`
(`src/msa/library.rs`) is `4 MiB + (n − 1) · total_len · (48 + 10 · (n − 1))`
bytes, fitted above the `random` row at every N (1.58× at N = 32, 2–4.3× at
the other N ≥ 16). `LIBRARY_DEFAULT_MAX_BYTES` is 1 GiB; `library_recommended`
is false above it, which for 300-residue inputs happens from N = 71 on
(estimate 1.04 GiB at N = 71), although related inputs of that size peak
far lower (the bound covers unrelated inputs). The web app uses it to warn
and leave the Library builder out by default.

