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
merges with the library bonus, each merge with its private checkpoint
store) against the number and length of sequences. A counting global
allocator records live heap bytes; the peak is taken above the bytes live
when the build starts (sequences, distance matrix and tree already built).
The build runs on a one-thread rayon pool, as in the browser. BLOSUM62,
gaps −11 / −1, tile 64 (`MSA_TILE`). Sets (SplitMix64, seed 42):

- `family`: N copies of residues 1–300 of `tests/data/prot3.fasta`, each
  with about 15 % substitutions;
- `random`: N unrelated uniform random sequences of 300 residues over the
  20 amino acids;
- `long<L>`: N = 2, 3, 4 copies (15 % substitutions) of an L-residue
  ancestor, prot1–prot4 joined end to end and repeated to length L.

Run:

- Command: `cargo run --release -p alignwave-core --example library_mem`
  (default: counts 4 8 16 32 64 128 256 for the short sets, then the long
  set)
- Reproduce at: the commit `fix(core): library estimate bounds merge
  stores; pre-17 minors` (the one that adds the `long` rows)
- Date: 2026-12-22, 02:24–02:33 UTC
- CPU: AMD EPYC 7451 24-Core Processor (96 logical CPUs; the build uses one)
- OS: Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic
- Compiler: rustc 1.100.1 (20ddd0171 2026-11-25), release profile
- Load: shared machine, other users' jobs running; 1-minute load average
  54.6 at the start, 38.9 at the end. The byte counts do not depend on load
  (the short-set peaks are identical to an earlier run); the times do.

| set | N | total length | peak bytes | peak | `library_memory_estimate` | estimate / peak | time (s) |
|---|---|---|---|---|---|---|---|
| family | 4 | 1,200 | 494,548 | 0.472 MiB | 7,275,064 | 14.71 | 0.01 |
| random | 4 | 1,200 | 559,386 | 0.533 MiB | 7,275,064 | 13.01 | 0.02 |
| family | 8 | 2,400 | 870,060 | 0.83 MiB | 19,162,804 | 22.02 | 0.05 |
| random | 8 | 2,400 | 1,243,388 | 1.19 MiB | 19,162,804 | 15.41 | 0.06 |
| family | 16 | 4,800 | 2,608,520 | 2.49 MiB | 106,892,552 | 40.98 | 0.18 |
| random | 16 | 4,800 | 9,067,966 | 8.65 MiB | 106,892,552 | 11.79 | 0.24 |
| family | 32 | 9,600 | 10,773,000 | 10.3 MiB | 795,423,828 | 73.83 | 0.71 |
| random | 32 | 9,600 | 70,038,318 | 66.8 MiB | 795,423,828 | 11.36 | 1.13 |
| family | 64 | 19,200 | 43,776,776 | 41.7 MiB | 6,290,714,184 | 143.70 | 2.97 |
| random | 64 | 19,200 | 408,264,625 | 389 MiB | 6,290,714,184 | 15.41 | 6.14 |
| family | 128 | 38,400 | 176,483,592 | 168 MiB | 50,268,238,608 | 284.83 | 13.57 |
| random | 128 | 38,400 | 2,411,818,842 | 2.25 GiB | 50,268,238,608 | 20.84 | 37.24 |
| family | 256 | 76,800 | 708,708,008 | 676 MiB | 402,291,638,304 | 567.64 | 79.55 |
| random | 256 | 76,800 | 11,801,088,743 | 10.99 GiB | 402,291,638,304 | 34.09 | 243.21 |
| long2000 | 2 | 4,000 | 4,688,596 | 4.47 MiB | 13,353,664 | 2.85 | 0.12 |
| long2000 | 3 | 6,000 | 4,917,134 | 4.69 MiB | 22,042,964 | 4.48 | 0.29 |
| long2000 | 4 | 8,000 | 5,257,720 | 5.01 MiB | 35,230,532 | 6.70 | 0.51 |
| long5000 | 2 | 10,000 | 21,581,008 | 20.6 MiB | 39,438,084 | 1.83 | 0.77 |
| long5000 | 3 | 15,000 | 22,154,690 | 21.1 MiB | 77,252,296 | 3.49 | 1.90 |
| long5000 | 4 | 20,000 | 23,008,420 | 21.9 MiB | 131,773,740 | 5.73 | 3.41 |
| long10000 | 2 | 20,000 | 77,966,912 | 74.4 MiB | 116,013,164 | 1.49 | 3.15 |
| long10000 | 3 | 30,000 | 79,113,786 | 75.4 MiB | 243,477,028 | 3.08 | 7.66 |
| long10000 | 4 | 40,000 | 80,820,708 | 77.1 MiB | 425,089,532 | 5.26 | 14.86 |

Related sequences grow as `n²·L`; unrelated ones faster, toward `n³·L`,
because each residue gains up to `n − 1` distinct extended partners. Long
inputs are dominated by the merges' checkpoint stores, which keep every
tile's boundaries and LOD grid until the merge ends (`long10000`, N = 2:
78 MB for one 10 000 × 10 000 merge, about 0.78 bytes per DP cell).

`library_memory_estimate(n, total_len, tile)` (`src/msa/library.rs`) is a
worst-case bound derived from the data structures, not a fit:

`4 MiB + 32 tile² + (1200 + 10 n) T + 48 n² + (n − 1) T (64 + 80 (n − 1))
+ merge_store_bytes(⌈T/2⌉, ⌈T/2⌉, tile)`, `T = total_len`,

where `merge_store_bytes` counts every tile of the largest possible merge
(`m + n ≤ T`) at its full size (bottom and right H/E/F boundaries, the
16 × 16 LOD grid, the hash-map entry) plus one wavefront. It bounds every
row above: 1.49× at `long10000` N = 2 (the tightest), 11–34× for `random`
and far more for `family` (which never reaches the `n − 1` partners per
residue the bound allows). `LIBRARY_DEFAULT_MAX_BYTES` is 1 GiB;
`library_recommended(seqs, tile)` is false above it, which at tile 64
happens for 300-residue inputs from N = 36 on (estimate 1.05 GiB) and for
two sequences from about 34 200 residues each. The web app uses it to warn
and leave the Library builder out by default.
