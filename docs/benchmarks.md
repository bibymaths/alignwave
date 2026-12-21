# Benchmarks

Every performance number in alignwave's docs comes from a run recorded
here, with its hardware. Numbers from one machine do not carry over to
another.

## Tile kernels (2026-12-21)

One 256 × 256 DP tile at the matrix origin (65,536 cells), gaps open −5 /
extend −1, deterministic pseudo-random sequences of length 256. Throughput is
DP cells per second (criterion's "elem/s"). The median of criterion's
estimate is shown, with its 95% interval in brackets.

| Scorer | Mode | scalar | avx2 |
|---|---|---|---|
| protein (BLOSUM62) | Global | 103.28 M cells/s [103.23, 103.33] | 507.58 M cells/s [507.26, 507.87] |
| protein (BLOSUM62) | Local | 101.10 M cells/s [101.06, 101.14] | 507.11 M cells/s [506.78, 507.39] |
| DNA (EDNAFULL) | Global | 103.80 M cells/s [103.76, 103.85] | 505.64 M cells/s [505.31, 505.95] |
| DNA (EDNAFULL) | Local | 103.77 M cells/s [103.72, 103.82] | 499.85 M cells/s [499.51, 500.18] |

On this machine the AVX2 kernel fills a single tile 4.8–5.0× faster than the
scalar kernel. This is one tile on one thread. It is not an end-to-end
alignment speed-up, which also depends on tiling, checkpoint I/O and
traceback.

- CPU: AMD EPYC 7451 24-Core Processor (Zen 1, AVX2; 96 logical CPUs, the bench uses one)
- OS: Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic
- Compiler: rustc 1.100.1 (20ddd0171 2026-11-25), release profile (bench defaults)
- Harness: criterion 0.5.1, warm-up 1 s, measurement 3 s, 50 samples
- Command: `cargo bench -p alignwave-core --bench kernels`

NEON and simd128 were not measured: this host has neither an aarch64 CPU nor
a wasm benchmark harness. Their correctness is tested (NEON on the macOS
arm64 CI runner, simd128 under `wasm-bindgen-test` in Node), but their speed
has not been measured.

The browser cannot use AVX2. WebAssembly SIMD (simd128) is 128 bits wide,
4 × i32 lanes, half of AVX2's 8, so the AVX2 numbers above say nothing
about speed in the browser.

### How the layout was chosen

All variants are row-wise (8 columns of one row per vector, E solved with an
in-register max-plus prefix scan) and bit-exact with scalar. Same command,
same machine, protein / DNA × Global / Local:

| AVX2 variant | M cells/s |
|---|---|
| v1: one-lane shifts and scan with `vperm2i128` + `vpalignr` | 470–487 |
| v2 (shipped): scan inside 128-bit halves (`vpalignr` against a fill vector, then one `vinserti128` carry), one-lane shift with `vpermd` + blend | ≈500–508 (499.85–507.58, table above) |
| v3: v2 with two rows interleaved, one vector apart | 470–487 |

The two-row interleave (v3) tested whether the kernel was latency-bound.
It was not faster, so the extra code was dropped. Removing the per-row
bookkeeping (best cell, LOD column maxima, score-range check) as an
experiment raised v2 to 636 M cells/s on protein Global, so that
bookkeeping costs about 20% of the kernel's time. That experiment computes
incomplete results and is not shipped. An anti-diagonal layout was not
built: it would need a gathered score per cell and scattered stores for the
kept cells, boundaries and LOD, while the row-wise layout reads each score
row as one contiguous slice from `CellScorer::fill_row`.
