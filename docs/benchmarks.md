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

- `family`: N copies of a 300-residue ancestor (residues 1–300 of
  `tests/data/prot3.fasta`; other lengths: prot1–prot4 joined end to end
  and repeated to that length), each with about 15 % substitutions;
- `random`: N unrelated uniform random sequences over the 20 amino acids;
- `long<L>`: N = 2, 3, 4 copies (15 % substitutions) of an L-residue
  ancestor, prot1–prot4 joined end to end and repeated to length L.

Run:

- Commands: `cargo run --release -p alignwave-core --example library_mem`
  (default: counts 4 8 16 32 64 128 256 at 300 residues, then the long
  set), then `... --example library_mem -- --len 100 8 32 64 128` and
  `... --example library_mem -- --len 1000 4 8 16 32 64`
- Commit: the library build code of `28853a5`; reproduce at the commit
  `feat(core): expected-case Library memory estimate` (which adds `--len`
  and the estimate columns; the build itself is unchanged)
- Date: 2026-12-22, 09:40–09:49 UTC
- CPU: AMD EPYC 7451 24-Core Processor (96 logical CPUs; the build uses one)
- OS: Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic
- Compiler: rustc 1.100.1 (20ddd0171 2026-11-25), release profile
- Load: shared machine, other jobs running; 1-minute load average 35.2 at
  the start, 61.1 at the end. The byte counts do not depend on load (the
  `--len 100` and `--len 1000` rows are byte-identical to a first run at
  09:32 UTC); the times do.

The rows at 300 residues replace an earlier run at an older commit (pre-17
fix round), whose peaks differed by up to 15 % (the build changed since).

| set | N | length | total length | peak bytes | peak | `library_memory_estimate` | estimate / peak | `library_memory_worst_case` | worst case / peak | time (s) |
|---|---|---|---|---|---|---|---|---|---|---|
| family | 4 | 300 | 1,200 | 430,188 | 0.41 MiB | 944,590 | 2.20 | 7,275,064 | 16.91 | 0.01 |
| random | 4 | 300 | 1,200 | 495,666 | 0.473 MiB | 944,590 | 1.91 | 7,275,064 | 14.68 | 0.01 |
| family | 8 | 300 | 2,400 | 806,188 | 0.769 MiB | 3,059,192 | 3.79 | 19,162,804 | 23.77 | 0.03 |
| random | 8 | 300 | 2,400 | 1,274,188 | 1.22 MiB | 3,059,192 | 2.40 | 19,162,804 | 15.04 | 0.04 |
| family | 16 | 300 | 4,800 | 2,608,520 | 2.49 MiB | 17,531,510 | 6.72 | 106,892,552 | 40.98 | 0.12 |
| random | 16 | 300 | 4,800 | 9,069,860 | 8.65 MiB | 17,531,510 | 1.93 | 106,892,552 | 11.79 | 0.16 |
| family | 32 | 300 | 9,600 | 10,773,000 | 10.3 MiB | 120,072,124 | 11.15 | 795,423,828 | 73.83 | 0.46 |
| random | 32 | 300 | 9,600 | 70,042,180 | 66.8 MiB | 120,072,124 | 1.71 | 795,423,828 | 11.36 | 0.77 |
| family | 64 | 300 | 19,200 | 43,776,776 | 41.7 MiB | 802,213,466 | 18.33 | 6,290,714,184 | 143.70 | 1.95 |
| random | 64 | 300 | 19,200 | 408,272,423 | 389 MiB | 802,213,466 | 1.96 | 6,290,714,184 | 15.41 | 4.52 |
| family | 128 | 300 | 38,400 | 176,483,592 | 168 MiB | 4,871,769,092 | 27.60 | 50,268,238,608 | 284.83 | 10.10 |
| random | 128 | 300 | 38,400 | 2,411,834,540 | 2.25 GiB | 4,871,769,092 | 2.02 | 50,268,238,608 | 20.84 | 33.21 |
| family | 256 | 300 | 76,800 | 708,708,008 | 676 MiB | 26,304,003,498 | 37.12 | 402,291,638,304 | 567.64 | 51.33 |
| random | 256 | 300 | 76,800 | 11,801,120,313 | 11 GiB | 26,304,003,498 | 2.23 | 402,291,638,304 | 34.09 | 206.10 |
| long2000 | 2 | 2,000 | 4,000 | 4,256,792 | 4.06 MiB | 7,917,916 | 1.86 | 13,353,664 | 3.14 | 0.09 |
| long2000 | 3 | 2,000 | 6,000 | 4,485,452 | 4.28 MiB | 9,016,234 | 2.01 | 22,042,964 | 4.91 | 0.21 |
| long2000 | 4 | 2,000 | 8,000 | 4,826,160 | 4.6 MiB | 10,590,564 | 2.19 | 35,230,532 | 7.30 | 0.38 |
| long5000 | 2 | 5,000 | 10,000 | 20,501,204 | 19.6 MiB | 39,438,084 | 1.92 | 39,438,084 | 1.92 | 0.58 |
| long5000 | 3 | 5,000 | 15,000 | 21,075,008 | 20.1 MiB | 44,325,170 | 2.10 | 77,252,296 | 3.67 | 1.45 |
| long5000 | 4 | 5,000 | 20,000 | 21,928,860 | 20.9 MiB | 48,268,020 | 2.20 | 131,773,740 | 6.01 | 2.62 |
| long10000 | 2 | 10,000 | 20,000 | 75,807,108 | 72.3 MiB | 116,013,164 | 1.53 | 116,013,164 | 1.53 | 2.35 |
| long10000 | 3 | 10,000 | 30,000 | 76,954,104 | 73.4 MiB | 161,255,788 | 2.10 | 243,477,028 | 3.16 | 5.76 |
| long10000 | 4 | 10,000 | 40,000 | 78,661,148 | 75 MiB | 169,147,276 | 2.15 | 425,089,532 | 5.40 | 10.23 |
| family | 8 | 100 | 800 | 295,448 | 0.282 MiB | 1,058,086 | 3.58 | 9,031,844 | 30.57 | 0.01 |
| random | 8 | 100 | 800 | 460,835 | 0.439 MiB | 1,058,086 | 2.30 | 9,031,844 | 19.60 | 0.01 |
| family | 32 | 100 | 3,200 | 3,630,600 | 3.46 MiB | 32,682,202 | 9.00 | 263,797,628 | 72.66 | 0.07 |
| random | 32 | 100 | 3,200 | 16,886,751 | 16.1 MiB | 32,682,202 | 1.94 | 263,797,628 | 15.62 | 0.16 |
| family | 64 | 100 | 6,400 | 14,746,376 | 14.1 MiB | 191,309,952 | 12.97 | 2,082,879,384 | 141.25 | 0.32 |
| random | 64 | 100 | 6,400 | 87,377,650 | 83.3 MiB | 191,309,952 | 2.19 | 2,082,879,384 | 23.84 | 0.91 |
| family | 128 | 100 | 12,800 | 59,440,392 | 56.7 MiB | 1,006,918,890 | 16.94 | 16,691,327,408 | 280.81 | 1.78 |
| random | 128 | 100 | 12,800 | 524,782,688 | 500 MiB | 1,006,918,890 | 1.92 | 16,691,327,408 | 31.81 | 6.38 |
| family | 4 | 1,000 | 4,000 | 1,710,416 | 1.63 MiB | 3,836,846 | 2.24 | 16,506,240 | 9.65 | 0.09 |
| random | 4 | 1,000 | 4,000 | 2,030,433 | 1.94 MiB | 3,836,846 | 1.89 | 16,506,240 | 8.13 | 0.10 |
| family | 8 | 1,000 | 8,000 | 2,953,664 | 2.82 MiB | 11,066,784 | 3.75 | 63,200,836 | 21.40 | 0.33 |
| random | 8 | 1,000 | 8,000 | 4,618,832 | 4.4 MiB | 11,066,784 | 2.40 | 63,200,836 | 13.68 | 0.37 |
| family | 16 | 1,000 | 16,000 | 8,656,520 | 8.26 MiB | 62,354,710 | 7.20 | 383,029,164 | 44.25 | 1.23 |
| random | 16 | 1,000 | 16,000 | 32,787,877 | 31.3 MiB | 62,354,710 | 1.90 | 383,029,164 | 11.68 | 1.39 |
| family | 32 | 1,000 | 32,000 | 35,771,400 | 34.1 MiB | 448,786,818 | 12.55 | 2,790,305,528 | 78.00 | 4.83 |
| random | 32 | 1,000 | 32,000 | 225,217,996 | 215 MiB | 448,786,818 | 1.99 | 2,790,305,528 | 12.39 | 6.07 |
| family | 64 | 1,000 | 64,000 | 145,383,176 | 139 MiB | 3,285,932,554 | 22.60 | 21,554,895,984 | 148.26 | 19.54 |
| random | 64 | 1,000 | 64,000 | 1,697,987,399 | 1.58 GiB | 3,285,932,554 | 1.94 | 21,554,895,984 | 12.69 | 42.60 |

Related sequences grow as `n²·L`; unrelated ones faster, toward `n³·L`,
because each residue gains up to `n − 1` distinct extended partners; for
many sequences that count saturates. Long inputs are dominated by the
merges' checkpoint stores, which keep every tile's boundaries and LOD grid
until the merge ends (`long10000`, N = 2: 76 MB for one 10 000 × 10 000
merge, about 0.76 bytes per DP cell).

### Expected-case model (the threshold's input)

`library_memory_expected(n, total_len, tile)` (`src/msa/library.rs`) is a
model fitted to the `random` and `long` rows above (`random` is the larger
peak at every N; `family` needs less):

`75 000 + 170 T + 7.5 n² L · k κ / (k + κ) + S(⌈L⌉, ⌈L⌉, tile)`,
`κ = 1.9 L^0.75`, `k = n − 1`, `T = total_len`, `L = T / n`,

where the third term is the consistency library (its `k κ / (k + κ)`
partners per residue saturate toward `κ` as `n` grows) and `S` is the
largest merge's checkpoint store, `merge_store_bytes` with two hash-map
slots per tile instead of four, for two profiles of the mean length. It is
within 0.85–1.20× of every `random` and `long` peak. It assumes sequences
of similar length (one long sequence merged with a profile of short ones
needs a larger store) and native 64-bit sizes (wasm32's are smaller).

`library_memory_estimate(n, total_len, tile)` is that model times a 2×
safety margin (`LIBRARY_ESTIMATE_MARGIN`), capped by the worst-case bound
below (the smaller of the two for a few long sequences). It is at least the
peak at every row: the smallest ratio is 1.53 (`long10000`, N = 2, where the
cap applies), 1.71 among uncapped rows (`random`, N = 32, 300 residues).
`LIBRARY_DEFAULT_MAX_BYTES` stays 1 GiB: the data give no reason to move it
(it is a browser tab's budget, not a property of the builder).
`library_recommended(seqs, tile)` is false above it, which at tile 64
happens for 300-residue inputs from N = 72 on (estimate 1.02 GiB; N = 71:
0.99 GiB) and for two sequences above 34 176 residues each. The web app uses
it to warn and leave the Library builder out by default.
`tests/library_estimate.rs` checks the estimate and the bound against every
row of this table and the two flip points.

### Worst-case bound

`library_memory_worst_case(n, total_len, tile)` is a bound derived from the
data structures, not a fit:

`4 MiB + 32 tile² + (1200 + 10 n) T + 48 n² + (n − 1) T (64 + 80 (n − 1))
+ merge_store_bytes(⌈T/2⌉, ⌈T/2⌉, tile)`, `T = total_len`,

where `merge_store_bytes` counts every tile of the largest possible merge
(`m + n ≤ T`) at its full size (bottom and right H/E/F boundaries, the
16 × 16 LOD grid, four hash-map slots) plus one wavefront. It bounds every
row above: 1.53× at `long10000` N = 2 (the tightest), 8–34× for `random`
and far more for `family` (which never reaches the `n − 1` partners per
residue the bound allows). Before the expected-case model it was the
threshold's input, which kept the Library builder off from 36 sequences of
300 residues.
