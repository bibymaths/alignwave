# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

The release workflow attaches the section of the tagged version to the
GitHub release, and fails if it is missing.

## [0.1.0] - 2026-12-22

The first release. It covers everything in spec §4.

### Added
- Pairwise alignment: global (Needleman–Wunsch), local (Smith–Waterman, with
  several non-overlapping hits), semi-global and LCS, with affine gaps
  (first gap residue `open`, each further `extend`; default −5 / −1).
  Scores are in quarter units internally. There is FM-index seed-and-chain
  anchoring for long inputs (the `fm-index` crate), with a fallback to full
  DP, and Hirschberg linear-space alignment. A global alignment without
  playback runs the parallel tiled engine with an in-memory store when that
  fits 1 GiB, and Hirschberg above that; both give the same score and path.
- Scoring: EDNAFULL, BLOSUM45/50/62/80/90 and PAM30/40/70/120/200/250 built
  in, and any NCBI-format matrix file. A full DP whose scores could leave
  the 32-bit range is rejected as invalid input.
- Input: FASTA, plain or gzip. A leading UTF-8 byte-order mark is removed
  and lone CR line ends are read as line ends. Every change to the input is
  a warning recorded in `manifest.json`: `lowercase`, `unknown_residue`,
  `gap_in_input`, `invalid_utf8_header`, `duplicate_id`, `utf8_bom`,
  `cr_line_endings`, `u_scored_as_t`, residues the matrix lacks
  (`matrix_fallback`, with each letter's count), sequences that do not fit
  the matrix's alphabet (`matrix_alphabet_mismatch`) and an asymmetric
  matrix (`asymmetric_matrix`).
- Explicit SIMD tile kernels: AVX2 (x86_64), NEON (aarch64), simd128
  (wasm32) and a scalar reference, chosen at run time (`--kernel`). All of
  them give the same result.
- Tiled checkpoint-and-recompute DP engine. Tiled results equal untiled ones
  in every mode and for every tile size, and DP playback has no fixed size
  limit.
- MSA: gap-penalty grid search, distance matrix, UPGMA or neighbour-joining
  guide tree, three builders (progressive, FFT-seeded banded, library
  extension) with the best sum-of-pairs kept, and seeded iterative
  refinement. Every merge step is recorded for playback. Merges without
  playback run in linear space, and the gap search runs only as many grid
  points at once as fit an 8 GiB memory estimate. On the DNA benchmark this
  lowers the peak RSS about 4×, at about a quarter more wall time (see
  `docs/benchmarks.md`).
- Pairwise analyses ported from SequenceAligner's `alignment_tool/`:
  statistics, conserved blocks, substitution profiles, residue support.
- Outputs: aligned FASTA, CLUSTAL, Stockholm, Newick, TSV matrices,
  consensus, submission XML, and the versioned dpbin tile format.
- Plots with charton, as PDF + SVG (+ PNG): DP heatmaps with the path,
  residue support, block and method comparisons, substitution heatmap,
  identity heatmap, dendrogram, conservation, gap grid, builder comparison,
  refinement trace.
- Result bundle `.awb` (zip). The CLI, Python and the browser app write the
  same layout, and each of them opens bundles from the others.
- `alignwave` CLI: `align`, `msa`, `serve`, `view`, with indicatif progress
  bars and `--log-json`. A thread pool that cannot start (`--threads`) is a
  clean error (exit 1), not a panic.
- Browser app: one self-contained HTML page running a Web Worker pool, with
  OPFS tile storage under cross-origin isolation (`alignwave serve`, GitHub
  Pages via `coi-serviceworker`) and a limited mode from `file://`. It makes
  no network requests.
- Python package `alignwave` (PyO3, abi3 wheels for CPython ≥ 3.9) with NumPy
  DP matrices and bundles.
- The web app is embedded in every build that ships: the release binaries
  and wheels, `cargo install alignwave-cli` from crates.io and wheels built
  from the sdist (the release packages the page and the commit hash into
  `alignwave-buildinfo` and the sdist).
- Release pipeline (`.github/workflows/release.yml`): CLI binaries for five
  targets with the web app embedded, wheels and sdist, `cargo publish` of
  `alignwave-buildinfo`, `alignwave-core` and `alignwave-cli`, and
  `alignwave-web-<version>.html`. A dry-run mode (`[release-dry-run]` on a
  `feat/**` push) publishes nothing. The last job of a successful tag
  release deploys the app to GitHub Pages.
- Docs (`docs/`), the benchmark record (`docs/benchmarks.md`) and the
  informative comparison with SequenceAligner and SequenceMSAligner
  (`bench/compare_cpp.sh`).

### Known limitations
- Cross-origin isolation on GitHub Pages through the service-worker shim was
  not tested in Chrome, Firefox and Safari before this release. Where it
  does not take effect, the page runs in limited mode.
- The browser's wasm32 modules address at most 4 GiB each: a bundle above
  about 1 to 1.5 GiB may not open there (the CLI and Python open it; see
  `docs/browser.md`).
- MSA quality has not been measured against reference alignments such as
  BAliBASE.
- NEON and simd128 speed has not been measured (see `docs/benchmarks.md`).
