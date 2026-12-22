# Benchmarks

Every performance number in alignwave's docs comes from a run recorded
here or next to the number, with the exact command, the commit it ran at
and the hardware. Numbers from one machine do not carry over to another.

Sections: tile kernels, seed indexes, Library builder memory, MSA memory, and the
comparison with the C++ tools (written by `bench/compare_cpp.sh`, at the end).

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

<!-- compare_cpp: begin (written by bench/compare_cpp.sh; edit the script, not this section) -->

## MSA memory

Before commit `376e105`, every MSA merge without playback held its whole
tile store in memory (about `2/64 × m × n × 12` bytes at tile 64), and the
gap search runs every grid point in parallel, so the peak grew with
threads × the largest merge. Since then a merge without playback and
without a band mask (Progressive, Library; every gap-search point) runs the
linear-space global DP, which gives the same score and path as the tiled
engine, and the gap search runs at most `GAP_SEARCH_MEMORY_BUDGET` (8 GiB)
over `point_memory_estimate` (1 KiB per input residue + 16 MiB) points at
once. The chosen MSA (`alignment/msa.fasta`) and the gap grid
(`report/gap_grid.tsv`) are byte-identical before and after; the tests
`linear_merges_equal_tiled_*` in `crates/alignwave-core/tests/msa_driver.rs`
check the grid scores and `run_msa` against the tiled path.

Run:

- Input: dna1–dna4, first 5000 bases each (made as in `bench/compare_cpp.sh`; dna2 has 719)
- Commands: `alignwave msa dna1_5000.fasta dna2_5000.fasta dna3_5000.fasta dna4_5000.fasta -q --bundle OUT.awb`, and the same with `--no-playback`
- Before: `81667cc` (MSA code as at `e2a12e2`), one run each; after: `63b7ffb`, three runs each. Both built with `cargo build --release -p alignwave-cli`
- Date: 2026-12-22, 17:40–18:14 CET
- CPU: AMD EPYC 7451 24-Core Processor, 96 logical CPUs (503 GiB RAM); OS Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic; rustc 1.100.1 (20ddd0171 2026-11-25)
- Timing: the Python os.wait4 wrapper of `bench/compare_cpp.sh` (ru_maxrss of the child), 128 GiB address-space cap; median wall time, largest peak RSS
- Threads: rayon default, 96
- Load: shared machine; 1-minute load average 3.50 at the start of the "before" runs, 2.55 at the start of the "after" runs and 46.18 at their end

| command | commit | runs | wall time (s) | peak RSS | SP / alignment |
|---|---|---|---|---|---|
| `msa` | `81667cc` | 1 | 28.660 | 1.76 GiB | same file |
| `msa` | `63b7ffb` | 3 | 34.563 | 449.8 MiB | same file |
| `msa --no-playback` | `81667cc` | 1 | 26.633 | 1.65 GiB | same file |
| `msa --no-playback` | `63b7ffb` | 3 | 36.105 | 437.7 MiB | same file |

The peak RSS drops about 4×; the wall time grows by about a quarter, the
cost of the linear-space DP's recursion (about `log2(m)/2` extra passes
over each merge).

Whole files: `alignwave msa tests/data/dna1.fasta … dna4.fasta -q
--no-playback --bundle OUT.awb` with the merge change (built from
`81667cc` plus the merge and gap-search change of `376e105`, the same MSA
code as `63b7ffb`), started 17:46:53 CET under a 64 GiB address-space cap
and a 10-minute limit (1-minute load average 11.98 at the start, 59.16 at
the end, other work running): stopped at 600.5 s, unfinished, at 2.06 GiB
peak RSS. Before the change, the same input with defaults reached 165 GiB
in 15.5 minutes (see "Reading the comparison").

## Comparison with the C++ tools

Informative only (spec §12): alignwave has no numerical parity requirement
with SequenceAligner or SequenceMSAligner, and this comparison never gates a
merge. It shows score, wall time and peak memory of the same inputs on one
machine; the numbers do not carry over to other hardware.

Run:

- Command: `bench/compare_cpp.sh` (from the repository root)
- alignwave commit: `c5fd1ee59ce1795c52840f036cbf459c1d771942` (clean tree), `alignwave` built with `cargo build --release`
- SequenceAligner: ref `main` = `ea13aeac1bab784446eef47b0726e37411da6866`; CMake Release (cmake -S . -B build -DCMAKE_BUILD_TYPE=Release; cmake --build build)
- SequenceMSAligner: ref `main` = `c56be4d412015a5a757ac110d9f73289ffd975e6`; CMake configure failed (Could not find CLANG_FORMAT_EXE using the following names: clang-format); built with `g++ -std=c++17 -O3 -funroll-loops -mavx2 -mfma -march=native -mtune=native -fopenmp src/main.cpp`, the compile flags its CMakeLists.txt sets for Release on x86_64 (it links OpenMP only)
- Date: 2026-12-22T15:03:31Z to 2026-12-22T15:42:52Z
- CPU: AMD EPYC 7451 24-Core Processor; 2 socket(s) × 24 cores × 2 threads = 96 logical CPUs (503 GiB RAM)
- OS: Ubuntu 26.04.1 LTS, Linux 7.0.0-48-generic
- Compilers: rustc 1.100.1 (20ddd0171 2026-11-25); g++ (Ubuntu 15.2.0-16ubuntu1) 15.2.0; cmake version 4.2.3; Open MPI v5.0.10
- Timing: Python os.wait4 wrapper (ru_maxrss of the child, the counter /usr/bin/time -v reports; GNU time is not installed here); wall time and peak RSS of the whole process; up to 3 runs per row (a row whose first run took over 300 s, or timed out after 1800 s, has one): median wall time, largest peak RSS
- Memory cap: 128 GiB of address space per run (`ulimit -v`)
- Threads: every tool at its default, all 96 logical CPUs (OpenMP in the C++ tools, rayon in alignwave); SequenceAligner as one MPI rank
- Load: shared machine; 1/5/15-minute load average 11.79 39.30 29.76 at the start, 65.73 52.93 29.83 at the end

### Pairwise

Gaps open −5, extend −1 and the alphabet's default matrix (BLOSUM62, EDNAFULL) in both tools; each tool's own score.

| case | tool | command | runs | status | wall time (s) | peak RSS | score | notes |
|---|---|---|---|---|---|---|---|---|
| prot1 × prot2, global | SequenceAligner | `aligner --choice 1` | 3 | ok | 0.566 | 50.8 MiB | 47 |  |
| prot1 × prot2, global | alignwave | `align global` | 3 | ok | 0.211 | 18.4 MiB | 47 |  |
| prot1 × prot2, global | alignwave | `align global --no-playback` | 3 | ok | 0.211 | 18.5 MiB | 47 |  |
| prot1 × prot2, local | SequenceAligner | `aligner --choice 2` | 3 | ok | 0.566 | 50.9 MiB | 53 |  |
| prot1 × prot2, local | alignwave | `align local` | 3 | ok | 0.211 | 18.5 MiB | 53 |  |
| prot1 × prot2, local | alignwave | `align local --no-playback` | 3 | ok | 0.211 | 18.4 MiB | 53 |  |
| prot1 × prot2, lcs | SequenceAligner | `aligner --choice 3` | 3 | ok | 0.581 | 50.1 MiB | 46 |  |
| prot1 × prot2, lcs | alignwave | `align lcs` | 3 | ok | 0.211 | 18.5 MiB | 46 |  |
| prot1 × prot2, lcs | alignwave | `align lcs --no-playback` | 3 | ok | 0.211 | 18.5 MiB | 46 |  |
| P00533 × P08581, global | SequenceAligner | `aligner --choice 1` | 3 | ok | 0.637 | 57.7 MiB | 614 |  |
| P00533 × P08581, global | alignwave | `align global` | 3 | ok | 0.621 | 47.6 MiB | 614 |  |
| P00533 × P08581, global | alignwave | `align global --no-playback` | 3 | ok | 0.626 | 47.5 MiB | 614 |  |
| P00533 × P08581, local | SequenceAligner | `aligner --choice 2` | 3 | ok | 0.743 | 92.9 MiB | 796 |  |
| P00533 × P08581, local | alignwave | `align local` | 3 | ok | 0.606 | 45.2 MiB | 796 |  |
| P00533 × P08581, local | alignwave | `align local --no-playback` | 3 | ok | 0.611 | 44.5 MiB | 796 |  |
| P00533 × P08581, lcs | SequenceAligner | `aligner --choice 3` | 3 | ok | 0.601 | 56.9 MiB | 494 |  |
| P00533 × P08581, lcs | alignwave | `align lcs` | 3 | ok | 0.592 | 45.9 MiB | 494 |  |
| P00533 × P08581, lcs | alignwave | `align lcs --no-playback` | 3 | ok | 0.581 | 46.1 MiB | 494 |  |
| dna1 × dna2, global | SequenceAligner | `aligner --choice 1` | 3 | ok | 0.749 | 80.2 MiB | -4822 |  |
| dna1 × dna2, global | alignwave | `align global` | 3 | ok | 0.459 | 20.7 MiB | -4822 |  |
| dna1 × dna2, global | alignwave | `align global --no-playback` | 3 | ok | 0.409 | 20.6 MiB | -4822 |  |
| dna1 × dna2, local | SequenceAligner | `aligner --choice 2` | 3 | ok | 1.098 | 194.0 MiB | 1718 |  |
| dna1 × dna2, local | alignwave | `align local` | 3 | ok | 0.338 | 20.7 MiB | 1718 |  |
| dna1 × dna2, local | alignwave | `align local --no-playback` | 3 | ok | 0.277 | 19.8 MiB | 1718 |  |
| dna1 × dna2, lcs | SequenceAligner | `aligner --choice 3` | 3 | ok | 0.657 | 80.2 MiB | 719 |  |
| dna1 × dna2, lcs | alignwave | `align lcs` | 3 | ok | 0.424 | 21.5 MiB | 719 |  |
| dna1 × dna2, lcs | alignwave | `align lcs --no-playback` | 3 | ok | 0.338 | 21.3 MiB | 719 |  |
| dna3 × dna4, global | SequenceAligner | `aligner --choice 1` | 3 | ok | 117.459 | 15.97 GiB | 78476 |  |
| dna3 × dna4, global | alignwave | `align global` | 3 | ok | 30.042 | 101.7 MiB | 78476 |  |
| dna3 × dna4, global | alignwave | `align global --no-playback` | 3 | ok | 4.361 | 391.7 MiB | 78476 | re-timed at 63b7ffb, see "Reading the comparison" |
| dna3 × dna4, global | alignwave | `align global --no-playback --anchor off` | 3 | ok | 119.025 | 56.0 MiB | 78476 |  |
| dna3 × dna4, local | SequenceAligner | `aligner --choice 2` | 1 | no result (1/1) | *306.597* | *78.31 GiB* | – | stderr: Error: vector::_M_default_append |
| dna3 × dna4, local | alignwave | `align local` | 3 | ok | 28.572 | 100.3 MiB | 78904 |  |
| dna3 × dna4, local | alignwave | `align local --no-playback` | 3 | ok | 4.390 | 390.6 MiB | 78904 |  |
| dna3 × dna4, lcs | SequenceAligner | `aligner --choice 3` | 3 | ok | 41.229 | 15.97 GiB | 36920 |  |
| dna3 × dna4, lcs | alignwave | `align lcs` | 3 | ok | 27.037 | 98.5 MiB | 36920 |  |
| dna3 × dna4, lcs | alignwave | `align lcs --no-playback` | 3 | ok | 3.799 | 366.4 MiB | 36920 |  |
| dna3 × dna4, lcs | alignwave | `align lcs --no-playback --anchor off` | 3 | ok | 3.813 | 370.4 MiB | 36920 |  |

### MSA

Each tool picks its gaps by its own grid search (listed). Every output alignment is then scored by one yardstick, alignwave's `sp_score` example under the matrix's reference gaps (BLOSUM62 −11/−1, EDNAFULL −10/−0.5), so the SP column compares the alignments, not the tools' internal objectives. Higher is better.

| case | tool | command | runs | status | wall time (s) | peak RSS | SP score (common yardstick) | notes |
|---|---|---|---|---|---|---|---|---|
| prot1-4 | SequenceMSAligner | `msalign --mode protein` | 3 | ok | 0.490 | 28.8 MiB | -1562 | own gaps -6 / -0.25 |
| prot1-4 | alignwave | `msa` | 3 | ok | 0.593 | 58.8 MiB | -381 | own gaps -10 / -3.25 |
| prot1-4 | alignwave | `msa --no-playback` | 3 | ok | 0.614 | 58.0 MiB | -381 | own gaps -10 / -3.25 |
| prot1-4 + P00533 + P08581 | SequenceMSAligner | `msalign --mode protein` | 3 | ok | 2.398 | 302.4 MiB | -8450 / -8470 | own gaps -6 / -0.25 |
| prot1-4 + P00533 + P08581 | alignwave | `msa` | 3 | ok | 2.643 | 199.7 MiB | -10017 | own gaps -12 / -1.5 |
| prot1-4 + P00533 + P08581 | alignwave | `msa --no-playback` | 3 | ok | 2.313 | 202.8 MiB | -10017 | own gaps -12 / -1.5 |
| dna1-4, first 5000 bases each | SequenceMSAligner | `msalign --mode dna` | 3 | ok | 66.538 | 6.68 GiB | -22531.5 | own gaps -5 / -0.25 |
| dna1-4, first 5000 bases each | alignwave | `msa` | 3 | ok | 32.418 | 1.81 GiB | 2060 | own gaps -7 / -0.25 |
| dna1-4, first 5000 bases each | alignwave | `msa --no-playback` | 3 | ok | 25.981 | 1.76 GiB | 2060 | own gaps -7 / -0.25 |

A status other than ok gives the time and peak memory of the failed runs, in italics, up to the point where they stopped.

<!-- compare_cpp: end -->

### Reading the comparison

- The table is one run on a shared machine; the load averages above show
  other work was running. Small cases (well under a second) mostly measure
  process start-up (SequenceAligner also initialises MPI).
- Pairwise scores are equal in every case where both tools finished.
  SequenceAligner's local mode on dna3 × dna4 stopped with
  `Error: vector::_M_default_append` after 307 s at 78 GiB peak RSS, under
  the run's 128 GiB address-space cap. In the first full run, at a 64 GiB
  cap, it printed `Error: std::bad_alloc` at 59.5 GiB. Both times it exited
  with status 0, and the script now records that as "no result".
- alignwave's `--no-playback` global row on dna3 × dna4 was re-timed after
  the run above, at commit `63b7ffb` (2026-12-22, same host, the same
  command through the same os.wait4 measurement, 3 runs: 4.058, 4.361 and
  4.415 s, median 4.361 s, peak RSS at most 391.7 MiB; 1-minute load
  average 36.03 at the start, 33.42 at the end). At `c5fd1ee` the row took
  121.5 s at 55.8 MiB: Global without playback then always ran the
  single-threaded linear-space Hirschberg path. It now runs the parallel
  tiled engine with an in-memory store when that fits 1 GiB
  (`NO_PLAYBACK_STORE_BUDGET`; about 375 MB here) and keeps Hirschberg
  above that. The alignment file in the bundle is byte-identical to the
  one from the `c5fd1ee`-equivalent build. Every other row is still the
  `c5fd1ee` run (`--anchor off` included, which still shows the old path's
  time).
- MSA: SequenceMSAligner's SP score on the six-protein set differed between
  runs of the same command (the table lists the distinct values; the first
  full run also gave −9962). alignwave's is the same in every run (seed 42).
  Under the common yardstick, alignwave scores higher on prot1–4 and on
  the DNA prefixes, and lower on the six-protein set.
- The DNA MSA uses the first 5000 bases of dna1–dna4, not the whole files.
  In trial runs before the scripted one (same host and commits, not
  repeated), an MSA of the whole dna1–dna4 files did not finish in either
  tool. SequenceMSAligner was stopped after 15 minutes. alignwave
  (`alignwave msa` with defaults, at 21f98f1) was stopped after 15.5
  minutes at 165 GiB peak RSS. A whole-file DNA MSA of this size is beyond
  what this comparison can run on a shared machine. After the change in
  "MSA memory" below, the same input stays near 2 GiB (it still did not
  finish in 10 minutes).
