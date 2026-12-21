# alignwave — design

Date: 2026-12-21
Status: draft, awaiting approval

## 1. Intent

alignwave replaces two C++ tools by the same author with a single Rust crate:

- **SequenceAligner** (`bibymaths/SequenceAligner`): pairwise global (Needleman–Wunsch), local (Smith–Waterman) and LCS alignment with affine gaps, EDNAFULL / BLOSUM62 scoring, FM-index seed-and-chain anchoring for long inputs, MPI row-partitioned DP, DP/traceback matrix export (text and binary), coloured terminal output, plus a Python post-analysis package (`alignment_tool/`) and an unfinished FastAPI/React web platform.
- **SequenceMSAligner** (`bibymaths/SequenceMSAligner`): progressive MSA — gap-penalty grid search, pairwise distance matrix, UPGMA guide tree, three competing builders (progressive NW profile, FFT-seeded banded, library-extension "COFFEE"-style) chosen by sum-of-pairs score, randomised iterative refinement, outputs in CLUSTAL, FASTA, HTML, Newick, percent-identity matrix, consensus report, metadata JSON and submission XML. AVX2 DP inner loop, OpenMP parallelism, Hirschberg linear-space alignment.

Why: the C++ tools are hard to install (MPI, ASan symlink workarounds, CLion settings), split across two repos, and have no usable GUI. The goal is one tool that is **easy to use**, has **the same or better functionality**, and **makes the DP visible**: anyone can drop FASTA files into a browser page, run an alignment locally, watch the DP matrix fill and trace back, and save the results.

The existing repos are inspiration and a source of ideas, features, test FASTA files and output formats. There is no C++ to port line by line: wherever a well-maintained Rust crate does a job well (FM-index, scoring matrices, FASTA IO, parallelism, CLI, zip), alignwave uses it. **Everything listed in §4 ships in the first release.** Exact numerical parity with the C++ tools is **not** a goal; alignwave should be better, and the C++ tools serve only as a reference to compare against (§12).

## 2. Goals

1. One Rust crate (workspace) `alignwave` with three front doors:
   - **CLI** binary `alignwave`.
   - **Rust library** (`alignwave-core`) with a stable public API.
   - **Python package** `alignwave` built with PyO3 + maturin.
2. **Browser app** shipped with every release: a self-contained HTML page with the WASM build embedded, running computation in a **pool of Web Workers** on the user's own machine. User drops FASTA files, picks options, runs, inspects, exports.
3. **DP playback with no fixed size limit**, via tiled checkpoint-and-recompute (§6). The practical limit is the user's disk and patience, not RAM.
4. **Result bundle**: identical format written by CLI, Python and browser (§7). The browser can open any bundle, including ones the CLI produced.
5. **Explicit SIMD**: AVX2 (x86_64), NEON (aarch64), simd128 (wasm32), scalar reference (§5).
6. **Feature parity or better** with both C++ tools (§4), verified by numerical parity tests (§9).

## 3. Non-goals and anti-goals

Non-goals (v1):
- MPI / multi-node clusters. Single machine; rayon threads natively, Web Workers in the browser.
- GPU kernels.
- Database search (BLAST-like) or read mapping against genomes. FM-index is kept only as an anchoring aid for long pairwise inputs.
- Hosting a server-side compute service. Everything runs locally.
- Reproducing the C++ build system, Doxygen docs or the FastAPI backend.

Anti-goals (failure even if it "works"):
- Results that silently differ from the reference algorithms. Any intended deviation from C++ behaviour must be documented and tested.
- Claims of speed-up without benchmark numbers on stated hardware.
- A browser page that needs the internet, uploads user sequences anywhere, or freezes the tab.
- Silent data alteration: non-alphabet characters, multi-record files, duplicate headers must be reported, never quietly dropped or renamed without a warning in the bundle metadata.
- Non-reproducible output: every randomised step takes an explicit seed recorded in the bundle.

## 4. Functionality (port + upgrades)

### 4.1 Input
- FASTA, multi-record per file (upgrade: the C++ tools read only the first record of each file). Gzip input natively (upgrade).
- Alphabets: DNA, RNA (U→T for scoring, preserved in output), protein. Auto-detect with override `--alphabet`.
- Header canonicalisation and uniqueness checks ported from SequenceMSAligner (`sanitize_header`, `canonicalize_fasta_header`, `validate_headers_unique`), but non-destructive: original headers are kept in metadata.

### 4.2 Scoring
- Built-in matrices: EDNAFULL and BLOSUM62 (the only two in the C++ repos), plus PAM40/120/200/250 and the other BLOSUM matrices, taken from `rust-bio` (`bio::scores`) where it has them and otherwise from the public NCBI matrix files bundled as data. Any NCBI-format matrix file can also be loaded with `--matrix path`.
- Linear and affine gaps (Gotoh). Gap penalties stored as `i32` internally in scaled units; the MSA tool's fractional penalties (e.g. extend −0.5) are supported by scaling (see §15).

### 4.3 Pairwise (`alignwave align`)
- `global`, `local`, `lcs`, `all` (replaces `--choice 1|2|3|4`).
- Upgrades: semi-global / overlap (free end gaps), multiple local hits (non-overlapping, Waterman–Eggert style) as an option.
- Long-input path: FM-index seeds → chain → DP in windows between anchors (port of `generate_raw_seeds`, `find_best_seed_chain`, `perform_sw_in_window`, `align_segment_globally`), with the same documented fallback to full DP when anchoring fails (e.g. distant proteins). The FM-index comes from a crate, not hand-rolled code, behind a small `SeedIndex` trait. Candidates: `fm-index` (ajalab; generic alphabets, pure Rust, most used, maintained), `awry` (bioinformatics-specific, SIMD and multithreaded search, DNA and protein), `sview-fmindex` (zero-copy, index saved and loaded as bytes). Default: `fm-index`, because it should build for both native and wasm32. The builder confirms it compiles to wasm32 and benchmarks it against `awry` natively. If `awry` is clearly faster natively, use it for the CLI and `fm-index` in the browser.
- Linear-space alignment (Hirschberg) when the full matrix is not needed.
- Statistics: length, identity, similarity, gaps, score; conserved blocks and substitution profiles ported from `alignment_tool/` into Rust.

### 4.4 MSA (`alignwave msa`)
Same pipeline as SequenceMSAligner, kept algorithmically intact:
1. Gap-penalty grid search (same grids for DNA/protein as `find_optimal_gap_penalties`), switchable off with explicit `--gap-open/--gap-extend`.
2. Pairwise distance matrix (parallel).
3. Guide tree: UPGMA (port). Upgrade: neighbour-joining option.
4. Three builders run in parallel — progressive NW profile, FFT-seeded banded, library-extension — and the best by sum-of-pairs score is kept (port). Each builder is also selectable alone.
5. Iterative refinement (port of `refine_msa`: rounds and iterations configurable; default 3 × 10 as in C++), with explicit seed.
6. Outputs: CLUSTAL, aligned FASTA, Stockholm (upgrade), Newick, percent-identity matrix, consensus + report, metadata JSON. The submission XML is ported as an optional output.

Every progressive merge is recorded as a step (which two nodes, profile lengths, score) so the browser can replay the merge DP for any step.

### 4.5 Terminal output and progress
Coloured alignment blocks (green match / cyan mismatch / red gap, as in the C++ tools), line width configurable, `--no-color` and auto-detection when piped.

Progress is reported with **`indicatif`**: a multi-progress display with one bar per stage (read inputs, gap-penalty search, distance matrix, guide tree, each builder, refinement rounds, tiled DP wavefront, traceback, plots, bundle write), showing counts, rate and ETA. Bars are hidden when stderr is not a terminal or with `--quiet`; `--log-json` emits the same progress events as JSON lines for scripts. The browser uses the same progress event stream from the WASM core.

### 4.6 Static plots
Plots are rendered with **`charton`** (declarative, SVG/PNG/PDF export, also builds for wasm), so the CLI, Python and browser produce identical figures. Each plot is written as **PDF and SVG** (PNG with `--png`). The plot set covers everything the current repos produce (`alignment_tool/plotting.py`, `plotter/plotDP.sh`) plus MSA plots:

- DP score heatmap per mode (global, local, LCS) with the traceback path overlaid; for large matrices drawn from the tile LOD summaries.
- Residue support panel (DP score, local support, strong block, gap proximity).
- Conserved blocks comparison and alignment-method comparison across global/local/LCS.
- Substitution profile heatmap.
- MSA: percent-identity heatmap ordered by guide tree, guide tree (Newick) dendrogram, per-column conservation and gap fraction, gap-penalty grid-search surface (SP score over open × extend), builder comparison (SP score of each builder), refinement score per round.

If `charton` cannot draw a plot type (e.g. dendrogram), the builder draws that one figure directly as SVG and converts it to PDF with a Rust SVG-to-PDF crate, keeping the same style.

## 5. SIMD

- Inner DP kernels are written with explicit intrinsics behind a small trait, with these implementations:
  - `avx2` (x86_64): `std::arch::x86_64`, `#[target_feature(enable = "avx2")]`.
  - `neon` (aarch64).
  - `simd128` (wasm32): built with `-C target-feature=+simd128`.
  - `scalar`: the reference implementation; every SIMD kernel is tested against it cell-for-cell.
- Native builds use **runtime dispatch** (`is_x86_feature_detected!`) so one release binary runs on any x86_64 machine and uses AVX2 where present. A `-C target-cpu=native` profile is documented for users building for their own machine.
- `--kernel scalar|avx2|neon|auto` CLI flag for testing and benchmarking.
- Note recorded in docs: the browser cannot use AVX2; simd128 is 128-bit.
- Kernel layout (striped/Farrar vs anti-diagonal vs inter-sequence) is left to the builder, chosen by benchmark; the C++ AVX2 row-wise approach is the baseline to beat.

## 6. Tiled checkpoint-and-recompute DP (the core of "no limit")

Chosen approach (way 1 of 3; see §8).

- The DP matrix (all affine layers H, E, F) is split into square tiles (default 256×256, configurable).
- Tiles are computed in **anti-diagonal wavefront order**: all tiles on one tile-anti-diagonal are independent and run in parallel (rayon natively, a Web Worker pool in the browser).
- Only **tile boundaries** are persisted: the bottom row and right column of each tile for every DP layer, plus the max-score cell per tile for local alignment. Storage ≈ 2/T of the full matrix for tile size T (~0.8 % at T=256).
- **Recompute on demand**: any tile can be rebuilt exactly from its top and left boundaries. Used by (a) traceback, which walks tiles backwards, recomputing each tile it passes through, and (b) the viewer, which recomputes tiles the user scrubs to or zooms into.
- **Level-of-detail overview**: during the forward pass, each tile also writes a small summary (e.g. max/mean score down-sampled to 16×16), so the zoomed-out view of a huge matrix is available without recomputation.
- **Playback** = a timeline over the wavefront (tile-anti-diagonal index, and within a tile, cell anti-diagonals), then the traceback path. Controls: play/pause, step, speed, scrub, zoom/pan; current cells and path highlighted.
- Storage backends behind one trait: native → files in the bundle; browser → Origin Private File System (OPFS); in-memory for small runs and tests.
- The same tiled engine is used natively, so the CLI can also produce bundles with playback data for very large inputs.
- Correctness requirement: tiled result must equal untiled result exactly (scores, traceback, tie-breaking) for every mode.

Tie-breaking (e.g. diagonal, then up, then left) is defined once, documented, and shared by every kernel and by the tiled and untiled paths.

## 7. Result bundle

A `.awb` file (zip) — name builder's call, `.awb` proposed — containing:

```
manifest.json        # version, tool version, git hash, command/options, seeds,
                     # input file hashes (sha256), warnings, timings, kernel used
inputs/              # copies of the input FASTA (optional, --no-inputs to omit)
alignment/           # aligned FASTA, CLUSTAL, Stockholm; pairwise: plain + stats TSV
tree/                # Newick (MSA)
matrices/            # percent identity, distances (TSV)
dp/                  # tile boundaries + LOD summaries (binary, little-endian,
                     # documented header), per pairwise run / per MSA merge step;
                     # plus full DP and traceback matrices as TSV/binary for small runs
                     # (same content the C++ tools wrote)
plots/               # every figure of §4.6 as PDF + SVG (+ PNG with --png)
report/              # consensus report, summary.json, stats TSVs, conserved blocks,
                     # substitution profiles, submission XML (MSA)
viewer.html          # the self-contained viewer, so the bundle opens on its own
```

- CLI writes bundles (`--bundle out.awb`) and/or a plain output directory (`--outdir`).
- Browser exports the same bundle and can import one.
- The bundle holds every output the current C++ tools and `alignment_tool/` produce, in standard formats (FASTA, CLUSTAL, Stockholm, Newick, TSV, JSON), plus the plots and the playback data.
- The binary DP format is versioned; readers reject unknown major versions.

## 8. Approaches considered (for the playback limit)

1. **Checkpoint tile boundaries, recompute on demand** — chosen. ~1 % storage, unlimited practical size, exact reproduction. Cost: more engine code, recompute latency (ms per tile).
2. Store every cell on disk (OPFS / files) — simpler, but tens of GB for 100 kb × 100 kb and I/O-bound.
3. wasm memory64, all in RAM — simplest, but not supported in Safari and still capped by RAM.

## 9. Browser app

- One `index.html` per release with the WASM module and JS inlined (base64 or equivalent); no network requests.
- **Serving**: Worker pools with SharedArrayBuffer and OPFS need a secure, cross-origin-isolated context, which `file://` does not give. Therefore:
  - `alignwave serve [bundle.awb]` starts a localhost server with COOP/COEP headers and opens the browser.
  - The same page is published to GitHub Pages; isolation there via a COOP/COEP service-worker shim (builder to verify it works on Pages for Chrome, Firefox, Safari).
  - If opened from `file://`, the page still works in a degraded mode (single worker, in-memory, size warning) rather than failing.
- UI flow: drop zone → detected sequences listed (name, length, alphabet, warnings) → options panel (mode, matrix, gaps, MSA builder, seed, tile size; sensible defaults, advanced section collapsed) → Run (progress per wavefront, cancel) → results: alignment viewer (virtualised, coloured), tree, identity heatmap, DP playback panel → Export bundle / individual files.
- Visual style: colour-blind-safe palette, light and dark themes, consistent residue colouring (nucleotide and Clustal-like protein schemes). Frontend framework is the builder's call; preference for a light build (e.g. Svelte or plain TS + canvas/WebGL for the matrix). Matrix rendering via canvas/WebGL with tiles, never one DOM node per cell.

## 10. Python

- `pip install alignwave` (abi3 wheels via maturin for Linux, macOS, Windows).
- API mirrors the Rust library: `align(a, b, mode=..., matrix=..., gap_open=..., gap_extend=...)`, `msa(seqs, ...)`, `read_bundle(path)`; DP data returned as NumPy arrays (tile-on-demand accessor for large ones). GIL released during compute.
- The analyses of `alignment_tool/` are available from Rust; the Python package exposes them, so `alignment_tool` is retired.

## 11. Repository layout (proposed)

Cargo workspace:

```
crates/alignwave-core     # scoring, kernels, DP engine, tiling, pairwise, MSA, IO, bundle
crates/alignwave-cli      # binary "alignwave" (clap)
crates/alignwave-py       # PyO3 bindings (maturin)
crates/alignwave-wasm     # wasm-bindgen bindings for the worker
web/                      # viewer/app source; build output embedded in releases
tests/parity/             # fixtures + expected outputs generated from the C++ tools
benches/                  # criterion benchmarks
```

Community files: README, LICENSE (MIT, exists), CHANGELOG, CONTRIBUTING, CODE_OF_CONDUCT, CITATION.cff (the C++ repos already have one; SequenceAligner has a Zenodo DOI to reference).

## 12. Verification

- **Correctness against independent references, not the C++ tools**: pairwise scores and alignments checked against a textbook scalar implementation and against `rust-bio`'s pairwise aligner, plus hand-computed small cases. MSA quality measured by sum-of-pairs and column scores on benchmark sets (e.g. BAliBASE-style reference alignments, if licensing allows) and on the FASTA files in `SequenceAligner/files/` (DNA and protein, incl. P00533, P08581).
- **Comparison with the C++ tools** (informative, not gating): run them on the same files and report score, runtime and memory side by side in the docs.
- **Kernel equivalence**: every SIMD kernel equals scalar, property-tested on random sequences.
- **Tiled = untiled** for all modes and tile sizes, including tiles not dividing the sequence length.
- **Browser**: headless (Playwright) run of the release page on a fixture; bundle produced in browser is byte-identical in its data files to the CLI's for the same inputs and options.
- **Benchmarks**: criterion, against the C++ tools on stated hardware; numbers go in the docs only from real runs.
- Passing tests is not claimed as biological validation; docs say what was compared.

## 13. Release

GitHub Actions on tag:
- CLI binaries: Linux x86_64/aarch64, macOS x86_64/arm64, Windows x86_64.
- Python wheels (maturin-action) → PyPI.
- Crate → crates.io.
- `alignwave-web-<version>.html` (self-contained) attached to the release and published to GitHub Pages.

## 14. Decided by the author

- Port both repos into one crate named **alignwave**; repo `bibymaths/alignwave`.
- Everything ships in the first release; no staged milestones for features.
- No numerical parity requirement with the C++ tools; better is the target.
- Use the best Rust libraries rather than porting C++; FM-index from a crate (`fm-index`, `awry` or `sview-fmindex`).
- `charton` for plots, exported as PDF (and SVG).
- `indicatif` for progress monitoring.
- The zipped bundle contains all current outputs, plots and standard formats.
- CLI + Rust library + Python (PyO3/maturin) + per-release HTML with embedded WASM and Web Workers.
- Keep SIMD/AVX explicitly, using Rust target features.
- No fixed playback limit, via a local Web Worker pool; approach 1 (checkpoint-and-recompute).
- Same-or-better features; existing repos are inspiration and component source.
- Bundle saved by both browser and CLI.

## 15. Calls made by Claude (open to correction)

- Runtime SIMD dispatch rather than separate per-CPU binaries.
- rayon replaces OpenMP/MPI.
- `alignwave serve` + GitHub Pages copy to get cross-origin isolation; degraded `file://` mode.
- Bundle = zip with `manifest.json`, extension `.awb`.
- Gap penalties scaled to integers internally (e.g. ×2 so −0.5 is exact); scale recorded in the manifest.
- Multi-record FASTA and gzip input added.
- Stockholm output, neighbour-joining, extra matrices, semi-global mode added as upgrades.
- MSA merge-step playback uses the same tiled engine with a profile-vs-profile scoring kernel; the anchored (FM-index) pairwise path records playback per DP window between anchors, with anchors drawn as fixed diagonal segments.
- Python ≥ 3.9 (abi3 wheels).
- Browser targets: current Chrome, Firefox, Safari. If cross-origin isolation cannot be obtained in a browser, the page falls back to the degraded mode of §9 rather than refusing to run.

## 16. Left to the builder

Remaining crate choices (clap, rayon, zip, serde, needletail or similar for FASTA), the exact SIMD kernel layout, frontend framework, LOD summary format, tile size default after benchmarking, and the order of milestones.
