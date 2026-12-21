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
