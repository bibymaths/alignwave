# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

The release workflow attaches the section of the tagged version to the
GitHub release, and fails if it is missing. Before tagging, replace
"unreleased" with the date.

## [0.1.0] - unreleased

The first release. It covers everything in spec §4.

### Added
- Pairwise alignment: global (Needleman–Wunsch), local (Smith–Waterman, with
  several non-overlapping hits), semi-global and LCS, with affine gaps
  (first gap residue `open`, each further `extend`; default −5 / −1).
  Scores are in quarter units internally. There is FM-index seed-and-chain
  anchoring for long inputs (the `fm-index` crate), with a fallback to full
  DP, and Hirschberg linear-space alignment.
- Scoring: EDNAFULL, BLOSUM45/50/62/80/90 and PAM30/70/120/250 built in, and
  any NCBI-format matrix file.
- Explicit SIMD tile kernels: AVX2 (x86_64), NEON (aarch64), simd128
  (wasm32) and a scalar reference, chosen at run time (`--kernel`). All of
  them give the same result.
- Tiled checkpoint-and-recompute DP engine. Tiled results equal untiled ones
  in every mode and for every tile size, and DP playback has no fixed size
  limit.
- MSA: gap-penalty grid search, distance matrix, UPGMA or neighbour-joining
  guide tree, three builders (progressive, FFT-seeded banded, library
  extension) with the best sum-of-pairs kept, and seeded iterative
  refinement. Every merge step is recorded for playback.
- Pairwise analyses ported from `alignment_tool/`: statistics, conserved
  blocks, substitution profiles, residue support.
- Outputs: aligned FASTA, CLUSTAL, Stockholm, Newick, TSV matrices,
  consensus, submission XML, and the versioned dpbin tile format.
- Plots with charton, as PDF + SVG (+ PNG): DP heatmaps with the path,
  residue support, block and method comparisons, substitution heatmap,
  identity heatmap, dendrogram, conservation, gap grid, builder comparison,
  refinement trace.
- Result bundle `.awb` (zip). The CLI, Python and the browser app write the
  same layout, and each of them opens bundles from the others.
- `alignwave` CLI: `align`, `msa`, `serve`, `view`, with indicatif progress
  bars and `--log-json`.
- Browser app: one self-contained HTML page running a Web Worker pool, with
  OPFS tile storage under cross-origin isolation (`alignwave serve`, GitHub
  Pages via `coi-serviceworker`) and a limited mode from `file://`. It makes
  no network requests.
- Python package `alignwave` (PyO3, abi3 wheels for CPython ≥ 3.9) with NumPy
  DP matrices and bundles.
- Release pipeline (`.github/workflows/release.yml`): CLI binaries for five
  targets with the web app embedded, wheels and sdist, `cargo publish` of
  `alignwave-buildinfo`, `alignwave-core` and `alignwave-cli`, and
  `alignwave-web-<version>.html`. A dry-run mode (`[release-dry-run]` on a
  `feat/**` push) publishes nothing. `pages.yml` deploys the app on `v*`
  tags.
- Docs (`docs/`), the benchmark record (`docs/benchmarks.md`) and the
  informative comparison with SequenceAligner and SequenceMSAligner
  (`bench/compare_cpp.sh`).

### Known limitations
- A build without the web app (`cargo install alignwave-cli` from
  crates.io, or a wheel built from the sdist) serves and bundles a "web
  build missing" stub page. The sdist and crates.io builds also record
  `git_hash: "unknown"`. The release binaries and wheels are not affected.
- GitHub Pages isolation through the service-worker shim is untested until
  the first deployment.
- NEON and simd128 speed has not been measured (see `docs/benchmarks.md`).
