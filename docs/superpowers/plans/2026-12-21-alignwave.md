# alignwave Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build `alignwave`, a Rust workspace that does pairwise and multiple sequence alignment with SIMD kernels and a tiled checkpoint-and-recompute DP engine. It ships as a CLI, a Rust library, a Python package and a self-contained browser app with unlimited DP playback, and every front end writes the same zipped result bundle.

**Architecture:** All algorithms live in `alignwave-core`. Every DP, whether pairwise, merge step or LCS, runs through one tiled engine: tiles are filled in anti-diagonal wavefronts, only tile boundaries and level-of-detail summaries are stored, and any tile can be recomputed on demand for traceback or viewing. The CLI (`clap` + `indicatif`), the Python bindings (PyO3) and the WASM bindings (`wasm-bindgen`) are thin layers over core. The web app (Vite + Svelte + TypeScript, inlined into one HTML file) drives a pool of Web Workers, each running core WASM on one tile at a time, with an OPFS checkpoint store.

**Tech Stack:** Rust stable (2021 edition), rayon, clap, indicatif, charton (plots), fm-index / awry (FM-index), needletail or flate2 (FASTA/gzip), serde/serde_json, zip, sha2, rustfft (FFT builder), tiny_http (serve), pyo3 + maturin, wasm-bindgen + wasm-pack, Vite + Svelte + TypeScript + vite-plugin-singlefile, Playwright, criterion, proptest, bio (dev-dependency, cross-checks).

**Spec:** `docs/superpowers/specs/2026-12-21-alignwave-design.md`

## Global Constraints

- Everything in the spec's §4 ships in the first release. There are no feature milestones.
- No numerical parity requirement with the C++ tools. They are compared only for score, runtime and memory, and that comparison never gates a merge.
- Use maintained Rust crates instead of porting C++. Never hand-roll an FM-index.
- Explicit SIMD: AVX2 (x86_64), NEON (aarch64), simd128 (wasm32) and a scalar reference. Native builds use runtime dispatch. `--kernel scalar|avx2|neon|auto`.
- Tiled result == untiled result exactly (score, path, tie-breaking) in every mode and for every tile size.
- Tie-breaking order, defined once in `dp/tiebreak.rs`: Diag, then Up, then Left. For LCS, Diag is taken only on a match.
- Gap semantics: the first residue of a gap costs `open` and each further residue costs `extend`. Default pairwise gaps are open −5, extend −1. Default MSA gaps come from the grid search.
- Internal scores are `i32` in quarter units (×4). Penalties and matrix values must be multiples of 0.25, otherwise it's an error. Reported scores are `f64` = internal / 4. The scale is recorded in the manifest.
- Every randomised step takes an explicit `seed: u64`, which is recorded in the manifest. The default seed is 42.
- Input is never altered silently. Every change (case folding, U→T for scoring, unknown character mapping, header rename) produces a `Warning` that lands in `manifest.json`.
- Plots go through `charton` and are exported as PDF + SVG (+ PNG with `--png`). Progress uses `indicatif` in the CLI and the same `ProgressEvent` stream everywhere else.
- The bundle is a zip with the `.awb` extension, laid out as in spec §7, holding every output listed there.
- The browser makes no network requests and never uploads sequences. The UI thread never runs a DP.
- Performance claims in docs appear only alongside a benchmark run with its hardware stated.
- Python ≥ 3.9, abi3 wheels. Current Chrome, Firefox and Safari.

## Review Focus

1. **Degenerate input:** an empty file, a record with zero residues after cleaning, a single sequence passed to `msa`, two identical sequences. Expect a clear error or a valid trivial result, never a panic (tests in Tasks 2, 8, 11, 12, 13).
2. **Matrix dimensions that don't divide the tile size:** 1×1, 1×N, N×1 and lengths of tile±1. Tiled must still equal untiled (tests in Tasks 5 and 6).
3. **Messy residues:** lowercase, `N`/`X`/`*`/`U`, digits and whitespace inside sequences, Windows line endings. These map and warn rather than vanish (tests in Task 2).
4. **Browser page opened from `file://` or without cross-origin isolation:** expect degraded single-worker mode with a visible banner, not a blank page (test in Task 19).
5. **Huge pairwise run on a machine with little disk:** the store write fails. Expect the run to abort with a readable error and no half-written bundle (tests in Tasks 5 and 16).

---

### Task 1: Workspace, CI and community files

**Files:**
- Create: `Cargo.toml` (workspace), `rust-toolchain.toml` (stable), `crates/alignwave-core/{Cargo.toml,src/lib.rs,src/error.rs,src/progress.rs}`, `crates/alignwave-cli/{Cargo.toml,src/main.rs}`, `crates/alignwave-py/{Cargo.toml,pyproject.toml,src/lib.rs}`, `crates/alignwave-wasm/{Cargo.toml,src/lib.rs}`, `.github/workflows/ci.yml`, `CHANGELOG.md`, `CONTRIBUTING.md`, `CODE_OF_CONDUCT.md`, `CITATION.cff`, `tests/data/` (copy `files/*.fasta` from SequenceAligner: dna1–4, prot1–4, P00533, P08581)
- Modify: `README.md`, `.gitignore` (add `web/node_modules`, `web/dist`, `*.awb`, `.venv`)
- Test: `crates/alignwave-core/tests/smoke.rs`

**Interfaces:**
- Produces:
  - `pub enum AwError { Io(std::io::Error), Parse{file:String,line:usize,msg:String}, InvalidInput(String), Store(String), Unsupported(String) }` implementing `std::error::Error`, `pub type Result<T> = std::result::Result<T, AwError>;`
  - `pub struct Warning { pub code: &'static str, pub message: String }`
  - `pub enum ProgressEvent { StageStart{ id: String, label: String, total: u64 }, Advance{ id: String, n: u64 }, StageEnd{ id: String } }`
  - `pub trait ProgressSink: Send + Sync { fn event(&self, e: ProgressEvent); }` and `pub struct NoProgress;` implementing it.

- [ ] **Step 1:** Write `tests/smoke.rs` asserting `alignwave_core::VERSION == env!("CARGO_PKG_VERSION")` and that `NoProgress.event(...)` compiles and runs.
- [ ] **Step 2:** Run `cargo test -p alignwave-core`. Expected: FAIL (crate missing).
- [ ] **Step 3:** Create the workspace and the four crates. Core gets `pub const VERSION: &str`, the error, warning and progress types, and features `std` (default), `native` (rayon) and `wasm`. CI jobs: `fmt --check`, `clippy -D warnings`, `test` on ubuntu/macos(arm64)/windows, `cargo build -p alignwave-core -p alignwave-wasm --target wasm32-unknown-unknown` with `RUSTFLAGS="-C target-feature=+simd128"`.
- [ ] **Step 4:** Run `cargo test --workspace` and the wasm build locally. Expected: PASS, wasm build succeeds.
- [ ] **Step 5:** Commit `chore: workspace, CI, community files`.

### Task 2: Alphabet and FASTA input

**Files:**
- Create: `crates/alignwave-core/src/alphabet.rs`, `src/io/mod.rs`, `src/io/fasta.rs`
- Test: `crates/alignwave-core/tests/fasta.rs`

**Interfaces:**
- Produces:
  - `pub enum Alphabet { Dna, Rna, Protein }`, `pub fn detect_alphabet(seq: &[u8]) -> Alphabet`. A sequence is DNA if ≥ 90 % of its residues are `ACGTN`, RNA if the same holds with `U` replacing `T`, otherwise Protein.
  - `pub struct SeqRecord { pub id: String, pub description: String, pub original_header: String, pub seq: Vec<u8>, pub source_file: String }`
  - `pub fn read_fasta(path: &Path) -> Result<(Vec<SeqRecord>, Vec<Warning>)>`. Gzip is detected by magic bytes.
  - `pub fn parse_fasta(bytes: &[u8], source: &str) -> Result<(Vec<SeqRecord>, Vec<Warning>)>`. The browser path, with no filesystem.
  - `pub fn make_ids_unique(records: &mut [SeqRecord], warnings: &mut Vec<Warning>)`. Duplicates get `_2`, `_3`, …
- Rules: uppercase everything and warn once per record if any lowercase was present. Drop digits and whitespace silently, since they are FASTA formatting. Map any other non-letter except `*` and `-` to `X` (protein) or `N` (nucleotide) with warning code `"unknown_residue"`. Strip `-` with warning `"gap_in_input"`. A record that ends up with 0 residues gives error `InvalidInput` naming the record.

- [ ] **Step 1: Write failing tests**

```rust
#[test] fn multi_record_and_crlf() {
    let (r, w) = parse_fasta(b">a desc\r\nacgt\r\nAC\r\n>b\nMKV*\n", "x.fa").unwrap();
    assert_eq!(r.len(), 2);
    assert_eq!(r[0].id, "a"); assert_eq!(r[0].description, "desc");
    assert_eq!(r[0].seq, b"ACGTAC"); assert_eq!(r[1].seq, b"MKV*");
    assert!(w.iter().any(|w| w.code == "lowercase"));
}
#[test] fn unknown_residue_maps_and_warns() {
    let (r, w) = parse_fasta(b">p\nMK#V\n", "x").unwrap();
    assert_eq!(r[0].seq, b"MKXV");
    assert!(w.iter().any(|w| w.code == "unknown_residue"));
}
#[test] fn empty_record_is_error() {
    assert!(matches!(parse_fasta(b">e\n123\n>f\nAC\n", "x"), Err(AwError::InvalidInput(_))));
}
#[test] fn empty_file_is_error() { assert!(parse_fasta(b"", "x").is_err()); }
#[test] fn gzip_roundtrip() { /* write tests/data/dna1.fasta gzipped to a tempdir; read_fasta equals plain read */ }
#[test] fn detects_alphabets() {
    assert_eq!(detect_alphabet(b"ACGTNACGT"), Alphabet::Dna);
    assert_eq!(detect_alphabet(b"ACGUACGU"), Alphabet::Rna);
    assert_eq!(detect_alphabet(b"MKVLAAGIW"), Alphabet::Protein);
}
#[test] fn duplicate_ids_renamed() { /* ids a,a,a -> a,a_2,a_3 with warning "duplicate_id" */ }
```

- [ ] **Step 2:** `cargo test -p alignwave-core --test fasta`. Expected: FAIL.
- [ ] **Step 3:** Implement with `needletail` if it accepts the CRLF and `*` cases; otherwise use a small hand parser over `flate2::read::MultiGzDecoder`.
- [ ] **Step 4:** Same command. Expected: PASS.
- [ ] **Step 5:** Commit `feat(core): FASTA input with warnings`.

### Task 3: Scoring matrices and gap model

**Files:**
- Create: `src/scoring/mod.rs`, `src/scoring/matrix.rs`, `src/scoring/gaps.rs`, `data/matrices/{EDNAFULL,BLOSUM45,BLOSUM50,BLOSUM62,BLOSUM80,BLOSUM90,PAM30,PAM70,PAM120,PAM250}` (NCBI text format. EDNAFULL comes from `SequenceAligner/src/EDNAFULL.h`, the rest from NCBI `blast/matrices`; if the network blocks NCBI, take them from the `bio` crate source in the cargo registry)
- Test: `tests/scoring.rs`

**Interfaces:**
- Produces:
  - `pub const SCALE: i32 = 4;` and `pub fn to_units(x: f64) -> Result<i32>`, which errors unless `x * 4` is an integer. `pub fn from_units(u: i64) -> f64`.
  - `pub struct SubstMatrix { pub name: String, idx: [u8; 256], size: usize, table: Vec<i32> }`, with:
    - `fn builtin(name: &str) -> Result<SubstMatrix>`, case-insensitive
    - `fn from_ncbi(name: &str, text: &str) -> Result<SubstMatrix>`
    - `fn simple(matches: f64, mismatch: f64, alphabet: &[u8]) -> Result<SubstMatrix>`
    - `#[inline] fn score(&self, a: u8, b: u8) -> i32` in units; unknown residues use the matrix's `*`/`N`/`X` row
    - `fn index(&self, a: u8) -> u8`
    - `fn size(&self) -> usize`
  - `pub fn default_matrix(alpha: Alphabet) -> &'static str` returns `"EDNAFULL"` for Dna/Rna and `"BLOSUM62"` for Protein.
  - `pub struct GapModel { pub open: i32, pub extend: i32 }` (units, ≤ 0), with `fn new(open: f64, extend: f64) -> Result<GapModel>` and `fn linear(g: f64) -> Result<GapModel>`.
  - RNA: `U` is scored as `T` (an index alias, not a change to the sequence).

- [ ] **Step 1: Write failing tests**

```rust
#[test] fn blosum62_values() { let m = SubstMatrix::builtin("blosum62").unwrap();
    assert_eq!(m.score(b'W', b'W'), 11 * 4); assert_eq!(m.score(b'A', b'R'), -1 * 4); }
#[test] fn ednafull_values() { let m = SubstMatrix::builtin("EDNAFULL").unwrap();
    assert_eq!(m.score(b'A', b'A'), 5 * 4); assert_eq!(m.score(b'A', b'T'), -4 * 4);
    assert_eq!(m.score(b'U', b'A'), m.score(b'T', b'A')); }
#[test] fn matches_rust_bio() { // dev-dependency bio
    let m = SubstMatrix::builtin("PAM250").unwrap();
    for a in b"ARNDCQEGHILKMFPSTWYV" { for b in b"ARNDCQEGHILKMFPSTWYV" {
        assert_eq!(m.score(*a, *b), bio::scores::pam250(*a, *b) * 4); } } }
#[test] fn quarter_units() { assert_eq!(GapModel::new(-10.0, -0.5).unwrap().extend, -2);
    assert!(GapModel::new(-10.0, -0.3).is_err()); }
#[test] fn all_builtins_load() { for n in ["EDNAFULL","BLOSUM45","BLOSUM50","BLOSUM62","BLOSUM80","BLOSUM90","PAM30","PAM70","PAM120","PAM250"] { SubstMatrix::builtin(n).unwrap(); } }
```

- [ ] **Step 2:** `cargo test -p alignwave-core --test scoring`. Expected: FAIL.
- [ ] **Step 3:** Implement. Embed the files with `include_str!`.
- [ ] **Step 4:** Same command. Expected: PASS.
- [ ] **Step 5:** Commit `feat(core): substitution matrices and gap model`.

### Task 4: DP types, reference DP and scalar tile kernel

**Files:**
- Create: `src/dp/mod.rs`, `src/dp/types.rs`, `src/dp/tiebreak.rs`, `src/dp/reference.rs` (full-matrix textbook Gotoh, test oracle, `pub(crate)` + `#[cfg(any(test, feature="testing"))]` export), `src/dp/kernel/mod.rs`, `src/dp/kernel/scalar.rs`, `src/dp/scorer.rs`
- Test: `tests/kernel_scalar.rs`

**Interfaces:**
- Produces:
  - `pub enum Mode { Global, Local, SemiGlobal, Lcs }`. SemiGlobal means free leading and trailing gaps on both sequences. Lcs uses scorer match = 1, mismatch = 0, `GapModel{open:0,extend:0}`, and the LCS tie rule.
  - `pub trait CellScorer: Send + Sync { fn rows(&self) -> usize; fn cols(&self) -> usize; fn fill_row(&self, i: usize, j0: usize, out: &mut [i32]); fn is_match(&self, i: usize, j: usize) -> bool; }`. Here `i`, `j` are 0-based residue indices and `out[k]` = score(a[i], b[j0+k]).
  - `pub struct ResidueScorer<'a> { a: &'a [u8], b: &'a [u8], m: &'a SubstMatrix }`, with `new(a, b, m)`, implementing CellScorer. It precomputes a per-row-residue query profile.
  - `pub struct Boundary { pub h: Vec<i32>, pub e: Vec<i32>, pub f: Vec<i32> }`. Top boundaries have length `w + 1` (index 0 = corner). Left boundaries have length `h_rows`.
  - `pub const NEG_INF: i32 = i32::MIN / 4;`
  - `pub struct TileCoords { pub ti: usize, pub tj: usize, pub r0: usize, pub r1: usize, pub c0: usize, pub c1: usize }`. These are half-open DP-cell ranges over rows `1..=m` and cols `1..=n`.
  - `pub struct TileResult { pub bottom: Boundary, pub right: Boundary, pub best: (i32, usize, usize), pub lod: Vec<i32> }`. `lod` is a 16×16 grid of max H, or fewer cells when the tile is smaller.
  - `pub struct TileCells { pub coords: TileCoords, pub h: Vec<i32>, pub e: Vec<i32>, pub f: Vec<i32> }` (row-major `(r1-r0)×(c1-c0)`).
  - `pub fn initial_top(mode: Mode, gaps: GapModel, c0: usize, c1: usize) -> Boundary` and `pub fn initial_left(mode: Mode, gaps: GapModel, r0: usize, r1: usize) -> Boundary`: the DP row 0 and column 0 slices.
  - `pub fn fill_tile_scalar(mode: Mode, gaps: GapModel, scorer: &dyn CellScorer, t: TileCoords, top: &Boundary, left: &Boundary, keep: Option<&mut TileCells>) -> TileResult`
  - `pub mod reference { pub fn full_dp(mode, gaps, scorer) -> (i32 /*score*/, Vec<Op>, (usize,usize) /*start*/, (usize,usize) /*end*/) }`
  - `pub enum Op { Diag, Up /*consumes a only*/, Left /*consumes b only*/ }`
- E is a gap in `a` (moving left) and F is a gap in `b` (moving up). Local mode clamps H at 0, and `best` is the maximum H in the tile, with ties going to the smallest `(i, j)`.

- [ ] **Step 1: Write failing tests** using the classic textbook cases:

```rust
#[test] fn nw_wikipedia() { // match 1, mismatch -1, linear gap -1
    let m = SubstMatrix::simple(1.0, -1.0, b"ACGTU").unwrap();
    let s = ResidueScorer::new(b"GATTACA", b"GCATGCU", &m);
    assert_eq!(reference::full_dp(Mode::Global, GapModel::linear(-1.0).unwrap(), &s).0, 0); }
#[test] fn sw_wikipedia() { // match 3, mismatch -3, linear gap -2 -> 13
    let m = SubstMatrix::simple(3.0, -3.0, b"ACGT").unwrap();
    let s = ResidueScorer::new(b"TGTTACGG", b"GGTTGACTA", &m);
    assert_eq!(reference::full_dp(Mode::Local, GapModel::linear(-2.0).unwrap(), &s).0, 13 * 4); }
#[test] fn lcs_length() { let s = LcsScorer::new(b"ABCBDAB", b"BDCABA");
    assert_eq!(reference::full_dp(Mode::Lcs, GapModel{open:0,extend:0}, &s).0, 4 * 4); }
#[test] fn single_tile_equals_reference() { // proptest: random a,b len 1..=64, every Mode, random affine gaps
    // fill_tile_scalar over one tile covering the whole matrix: bottom-right H == reference score (Global/Lcs),
    // best.0 == reference score (Local); SemiGlobal compared against reference max over last row/col
}
```

Note: the Wikipedia NW case gives 0 in units, and the scale doesn't change 0. `LcsScorer` (in `scorer.rs`) gives `SCALE` on a match and 0 otherwise.
- [ ] **Step 2:** `cargo test -p alignwave-core --test kernel_scalar`. Expected: FAIL.
- [ ] **Step 3:** Implement the reference (O(mn) memory, three matrices, tie rule from `tiebreak.rs`) and the row-wise scalar kernel.
- [ ] **Step 4:** Same command. Expected: PASS.
- [ ] **Step 5:** Commit `feat(core): DP types, reference DP, scalar tile kernel`.

### Task 5: Tile grid, checkpoint stores and forward wavefront

**Files:**
- Create: `src/dp/grid.rs`, `src/dp/store.rs`, `src/dp/engine.rs`
- Test: `tests/engine_forward.rs`

**Interfaces:**
- Consumes: Task 4 types.
- Produces:
  - `pub struct TileGrid { pub m: usize, pub n: usize, pub tile: usize }`, with `fn tiles_r(&self) -> usize`, `fn tiles_c(&self) -> usize`, `fn coords(&self, ti, tj) -> TileCoords` and `fn wavefronts(&self) -> Vec<Vec<TileCoords>>` (each inner vec = one tile anti-diagonal, ordered by `ti`).
  - `pub trait CheckpointStore: Send + Sync { fn put(&self, t: TileCoords, r: &TileResult) -> Result<()>; fn bottom(&self, ti: usize, tj: usize) -> Result<Boundary>; fn right(&self, ti: usize, tj: usize) -> Result<Boundary>; fn lod(&self, ti: usize, tj: usize) -> Result<Vec<i32>>; fn best(&self, ti: usize, tj: usize) -> Result<(i32, usize, usize)>; }`
  - `pub struct MemStore` (DashMap or `Mutex<HashMap>`) and `pub struct DirStore { root: PathBuf }`, which writes `dp/<run>/t_<ti>_<tj>.bin` in the versioned format of Task 14 (in this task, `DirStore` serialises with a private helper that Task 14 replaces).
  - `pub struct DpProblem<'a> { pub mode: Mode, pub gaps: GapModel, pub scorer: &'a dyn CellScorer, pub kernel: KernelKind }`
  - `pub struct ForwardSummary { pub score: i32, pub end: (usize, usize), pub grid: TileGrid }`
  - `pub fn run_forward(p: &DpProblem, grid: TileGrid, store: &dyn CheckpointStore, progress: &dyn ProgressSink) -> Result<ForwardSummary>`. It's native: tiles within a wavefront run in parallel with rayon. Progress stage id `"dp.forward"`, with total = tile count.
  - `pub fn top_for(p, grid, store, ti, tj) -> Result<Boundary>` and `pub fn left_for(...) -> Result<Boundary>`. These pick the initial boundary at the matrix edges, otherwise the stored neighbour's bottom/right. The corner element of top comes from the diagonal neighbour's bottom-right.
- End cell: Global/Lcs `(m, n)`. Local: argmax over tiles' `best`. SemiGlobal: max over the last row and last column (the store keeps them through the bottom/right boundaries of edge tiles).

- [ ] **Step 1: Write failing tests:** proptest with random lengths 1..=300, tile ∈ {1, 2, 7, 64, 256} and every Mode, asserting `run_forward(...).score == reference::full_dp(...).0`. Also `wavefronts()` covers every tile exactly once with `ti + tj` constant inside a wavefront, and `DirStore` with a path in a read-only dir returns `Err(AwError::Store(_))` rather than panicking.
- [ ] **Step 2:** `cargo test -p alignwave-core --test engine_forward`. Expected: FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Same command. Expected: PASS.
- [ ] **Step 5:** Commit `feat(core): tiled forward wavefront with checkpoint stores`.

### Task 6: Recompute and traceback across tiles

**Files:**
- Modify: `src/dp/engine.rs`
- Create: `src/dp/traceback.rs`
- Test: `tests/engine_traceback.rs`

**Interfaces:**
- Produces:
  - `pub fn recompute_tile(p: &DpProblem, grid: TileGrid, store: &dyn CheckpointStore, ti: usize, tj: usize) -> Result<TileCells>`
  - `pub struct Path { pub start: (usize, usize), pub end: (usize, usize), pub ops: Vec<Op> }`, with `fn aligned(&self, a: &[u8], b: &[u8]) -> (Vec<u8>, Vec<u8>)`, using `-` for gaps.
  - `pub fn traceback(p: &DpProblem, s: &ForwardSummary, store: &dyn CheckpointStore) -> Result<Path>`. It walks backwards and recomputes each tile it enters, carrying the current layer (H/E/F) across tile edges. It keeps at most 2 recomputed tiles in memory. Local alignment stops at H == 0. Lcs takes Diag only when `scorer.is_match`.

- [ ] **Step 1: Write failing tests:** a proptest (same generators as Task 5) asserting `traceback` equals `reference::full_dp` ops exactly, including tie-breaking. Also test the edge cases m=1 or n=1, lengths of `tile-1`, `tile`, `tile+1`, and identical sequences giving all-Diag with score = Σ self-scores. Also test that `recompute_tile(...).h` equals the reference H slice for a random interior tile.
- [ ] **Step 2:** `cargo test -p alignwave-core --test engine_traceback`. Expected: FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Same command. Expected: PASS.
- [ ] **Step 5:** Commit `feat(core): tile recompute and cross-tile traceback`.

### Task 7: SIMD kernels and dispatch

**Files:**
- Create: `src/dp/kernel/avx2.rs`, `src/dp/kernel/neon.rs`, `src/dp/kernel/simd128.rs`, `src/dp/kernel/dispatch.rs`, `crates/alignwave-core/benches/kernels.rs`
- Test: `tests/kernel_simd.rs`

**Interfaces:**
- Produces:
  - `pub enum KernelKind { Auto, Scalar, Avx2, Neon, Simd128 }` (already defined in `dp/kernel/mod.rs` by Task 5) with `fn resolve(self) -> Result<KernelKind>`. Auto resolves to Avx2 when `is_x86_feature_detected!("avx2")`, Neon on aarch64, Simd128 on wasm32 built with `+simd128`, and Scalar otherwise; Auto never fails. Requesting a specific kernel that is not available on this machine/build returns `Err(AwError::Unsupported(..))`. The resolved kind is never `Auto`.
  - `pub fn fill_tile(kind: KernelKind, ...same params as fill_tile_scalar...) -> TileResult` is the **single kernel entry point**. It takes an already-resolved kind. `run_forward`, `recompute_tile` and `traceback` all go through it; no other code calls `fill_tile_scalar` or a SIMD kernel directly (replace the Task 5/6 direct calls and the `check_kernel` gate).
  - `ForwardSummary` gains `pub kernel: KernelKind`, the resolved kernel the forward pass used. `recompute_tile` and `traceback` recompute with that same kernel (taken from the summary or passed explicitly), never re-resolving `Auto`, so recomputed cells always come from the kernel that wrote the boundaries.
- Layout is the implementer's choice, decided by benchmark. A baseline is a striped or anti-diagonal i32×8 (AVX2) / i32×4 (NEON, simd128) layout inside the tile. Use `#[target_feature(enable = "avx2")]` with `unsafe` contained in the module.

- [ ] **Step 1: Write failing tests:** a proptest asserting each available kernel's `TileResult` (bottom, right, best, lod) equals scalar's on random tiles 1..=300 for every Mode and both gap models, plus a test that `KernelKind::Auto.resolve()` is never `Scalar` on an x86_64 CI runner with AVX2, a test that resolving an unavailable kind (e.g. `Neon` on x86_64) is `Err(Unsupported)`, a test that `run_forward` records the resolved kernel in `ForwardSummary.kernel`, and the Task 5/6 forward and traceback equivalence tests re-run with every available explicit kernel (not only `Auto`). In CI, run the wasm kernel test under `wasm-bindgen-test` in Node.
- [ ] **Step 2:** `cargo test -p alignwave-core --test kernel_simd`. Expected: FAIL.
- [ ] **Step 3:** Implement the kernels and dispatch. Add criterion benches (cells/second per kernel, tile 256, protein and DNA).
- [ ] **Step 4:** Run the tests. Then `cargo bench -p alignwave-core --bench kernels` and record the numbers with CPU model in `docs/benchmarks.md`.
- [ ] **Step 5:** Commit `feat(core): AVX2/NEON/simd128 kernels with runtime dispatch`.

### Task 8: Pairwise alignment API

**Files:**
- Create: `src/align/mod.rs`, `src/align/pairwise.rs`, `src/align/hirschberg.rs`, `src/align/stats.rs`, `src/align/multi_local.rs`
- Test: `tests/pairwise.rs`

**Interfaces:**
- Produces:
  - `pub struct PairwiseOptions { pub mode: Mode, pub matrix: SubstMatrix, pub gaps: GapModel, pub tile: usize /*default 256*/, pub kernel: KernelKind, pub playback: bool /*keep checkpoints*/, pub anchoring: AnchorPolicy, pub local_hits: usize /*default 1*/ }` and `impl PairwiseOptions { pub fn defaults(alpha: Alphabet, mode: Mode) -> Self }`, where gaps are open −5, extend −1.
  - `pub struct AlignStats { pub length: usize, pub identities: usize, pub similarities: usize /*score > 0*/, pub gaps: usize, pub gap_opens: usize, pub identity_pct: f64, pub similarity_pct: f64 }`
  - `pub struct PairwiseResult { pub mode: Mode, pub score: f64, pub path: Path, pub aligned_a: Vec<u8>, pub aligned_b: Vec<u8>, pub stats: AlignStats, pub hits: Vec<Path> /*extra local hits*/, pub run_id: String }`
  - `pub fn align(a: &SeqRecord, b: &SeqRecord, opts: &PairwiseOptions, store: &dyn CheckpointStore, progress: &dyn ProgressSink) -> Result<PairwiseResult>`. When `playback == false` and Mode is Global, it uses Hirschberg (linear space).
  - `pub fn hirschberg(a: &[u8], b: &[u8], m: &SubstMatrix, g: GapModel) -> (i32, Path)`. Affine Myers–Miller.
  - `multi_local`: after the best local hit, mask its cells and recompute to find the next non-overlapping hit (Waterman–Eggert), up to `local_hits`.

- [ ] **Step 1: Write failing tests:**
  - `align` scores equal `bio::alignment::pairwise::Aligner` (global, local, semiglobal) on prot1–4 and dna1–4 pairs from `tests/data` with BLOSUM62/EDNAFULL and gaps (−5, −1). rust-bio's `gap_open` is the cost added once on top of extend, so convert: bio_open = open − extend.
  - Hirschberg score and path equal tiled global.
  - Identical sequences give identity 100 %.
  - `local_hits = 3` on a sequence with three planted repeats returns three disjoint hits.
  - Empty sequence gives `InvalidInput`.
- [ ] **Step 2:** `cargo test -p alignwave-core --test pairwise`. Expected: FAIL.
- [ ] **Step 3:** Implement.
- [ ] **Step 4:** Same command. Expected: PASS.
- [ ] **Step 5:** Commit `feat(core): pairwise global/local/semiglobal/LCS, Hirschberg, multi-hit`.

### Task 9: FM-index anchoring

**Files:**
- Create: `src/align/anchor.rs`, `src/align/seed_index.rs`, `docs/fmindex-choice.md`
- Test: `tests/anchor.rs`

**Interfaces:**
- Produces:
  - `pub trait SeedIndex: Send + Sync { fn build(text: &[u8], alpha: Alphabet) -> Result<Self> where Self: Sized; fn locate(&self, pattern: &[u8]) -> Vec<usize>; }`
  - `pub struct FmIndexSeed` (crate `fm-index`, available on all targets) and, under `cfg(not(target_arch = "wasm32"))` and feature `awry`, `pub struct AwrySeed`.
  - `pub enum AnchorPolicy { Auto, Off, Force }`. Auto anchors only when `m * n > 50_000_000_000` (5e10 cells) and never in Local mode (or SemiGlobal, which has no anchored path); Local is anchored only with `Force`, because anchored Local is a heuristic that can miss the optimal local hit.
  - Whenever seeding drops k-mers (repeat mask: more than 64 occurrences; ambiguous: contains the alphabet's ambiguity code or `*`), the result carries a `Warning` with code `"seed_kmers_filtered"` giving both counts.
  - `pub struct Seed { pub qpos: usize, pub tpos: usize, pub len: usize }` and `pub fn seeds(index: &dyn SeedIndex, query: &[u8], k: usize) -> Vec<Seed>`. Use non-overlapping k-mers of the query with step k/2.
  - `pub fn best_chain(seeds: &[Seed]) -> Vec<Seed>`, the highest total length co-linear chain (O(s log s)).
  - `pub fn anchored_align(a, b, opts, store, progress) -> Result<Option<PairwiseResult>>`. This runs DP in the windows between chained anchors (each window a separate tiled run, `run_id` suffix `w<k>`) and joins the paths. It returns `None` when the chain covers < 10 % of the shorter sequence, which triggers the full-DP fallback with warning `"anchoring_fallback"`.
  - k-mer defaults (from SequenceAligner): global `min(8, m/12, n/12)`, local `min(11, m/20, n/20)`, LCS `min(10, m/15, n/15)`, each floored at 1.

- [ ] **Step 1:** Write `docs/fmindex-choice.md` after checking: (a) `cargo build --target wasm32-unknown-unknown` with `fm-index`, `sview-fmindex`, `awry`; (b) a criterion bench of build + locate on a 5 Mb random DNA text and P00533 vs P08581. Record the results. If `fm-index` fails on wasm, switch the all-targets default to `sview-fmindex` and note it.
- [ ] **Step 2: Write failing tests:** two sequences built as a shared 2 kb core with random 200 bp insertions: anchored score ≥ unanchored score − 1 % and the path is valid (consumes both sequences fully). Unrelated proteins return `None` (fallback). `locate` agrees with naive substring search on random inputs for both index types.
- [ ] **Step 3:** `cargo test -p alignwave-core --test anchor`. Expected: FAIL.
- [ ] **Step 4:** Implement. Rerun. Expected: PASS.
- [ ] **Step 5:** Commit `feat(core): FM-index seed-and-chain anchoring`.

### Task 10: Pairwise analyses

**Files:**
- Create: `src/analysis/mod.rs`, `src/analysis/blocks.rs`, `src/analysis/substitution.rs`, `src/analysis/support.rs`, `src/analysis/compare.rs`
- Test: `tests/analysis.rs`

**Interfaces:**
- Produces:
  - `pub struct Block { pub a_start: usize, pub b_start: usize, pub len: usize, pub identity: f64 }` and `pub fn conserved_blocks(r: &PairwiseResult, min_len: usize /*default 5*/, min_identity: f64 /*0.8*/) -> Vec<Block>`
  - `pub fn substitution_counts(r: &PairwiseResult) -> Vec<(u8, u8, usize)>`, counting aligned residue pairs, Diag only.
  - `pub struct SupportRow { pub a_pos: usize, pub dp_score: f64, pub local_support: f64, pub in_strong_block: bool, pub gap_distance: usize }` and `pub fn residue_support(r: &PairwiseResult, window: usize /*default 5*/) -> Vec<SupportRow>`, mirroring the four panels in `SequenceAligner/alignment_tool/residue_profiles.py`. Read that file and keep its definitions. `local_support` is exact: the H values in each residue's window are recomputed from the run's tiles along the path (re-running the forward pass into a memory store when the run kept no checkpoints). If the run exceeds 1e9 cells it falls back to the maximum over path cells in the window (a lower bound), and the result carries a `"local_support_approx"` warning; the field docs say so.
  - `pub fn compare_methods(results: &[PairwiseResult]) -> Vec<(String /*mode*/, AlignStats, f64 /*score*/)>`

- [ ] **Step 1: Write failing tests:** with hand-built alignments, check block detection boundaries, substitution counts, and that gap_distance is 0 at a gap-adjacent residue.
- [ ] **Step 2:** Run `cargo test -p alignwave-core --test analysis`. Expected: FAIL.
- [ ] **Step 3:** Implement. Rerun. Expected: PASS.
- [ ] **Step 4:** Commit `feat(core): conserved blocks, substitution, residue support`.

### Task 11: MSA foundations: profiles, distances, trees

**Files:**
- Create: `src/msa/mod.rs`, `src/msa/profile.rs`, `src/msa/distance.rs`, `src/msa/tree.rs`
- Test: `tests/msa_tree.rs`

**Interfaces:**
- Produces:
  - `pub struct Msa { pub ids: Vec<String>, pub rows: Vec<Vec<u8>> }`. All rows have equal length, with `-` for gaps. It has `fn len(&self)`, `fn validate(&self) -> Result<()>` and `fn ungapped(&self, i) -> Vec<u8>`.
  - `pub struct Profile { pub cols: Vec<[f32; 32]> /*residue freq by matrix index, last slot = gap*/, pub nseq: usize }`, with `fn from_msa(&Msa, &SubstMatrix) -> Profile`.
  - `pub struct ProfileScorer<'a>` implementing CellScorer: the average pairwise substitution score between columns, rounded to units. The gap-vs-residue term follows SequenceMSAligner's `calculate_sp_score` cases (residue–residue, residue–gap, gap–gap = 0); read lines ~1290–1380 of its `src/main.cpp` and keep the semantics.
  - `pub fn distance_matrix(seqs: &[SeqRecord], m: &SubstMatrix, g: GapModel, progress) -> Vec<Vec<f64>>`, with distance = 1 − identity of the pairwise global alignment, computed in parallel.
  - `pub enum TreeMethod { Upgma, Nj }`. `pub struct Tree { pub nodes: Vec<TreeNode> }` and `pub struct TreeNode { pub children: Option<(usize, usize)>, pub leaf: Option<usize>, pub branch_len: f64 }`. `pub fn build_tree(d: &[Vec<f64>], method: TreeMethod) -> Tree`, `fn to_newick(&self, ids: &[String]) -> String`, `fn merge_order(&self) -> Vec<usize> /*post-order internal nodes*/`.

- [ ] **Step 1: Write failing tests:**
  - UPGMA on the 4-taxon textbook matrix `[[0,17,21,31],[17,0,30,34],[21,30,0,28],[31,34,28,0]]` gives Newick topology `((((0,1),2),3))`-equivalent: first merge (0,1) at height 8.5.
  - NJ on the Saitou–Nei 5-taxon example gives the known topology.
  - The distance of identical sequences is 0.
  - A single sequence gives `InvalidInput("msa needs at least 2 sequences")`.
- [ ] **Step 2:** Run `cargo test -p alignwave-core --test msa_tree`. Expected: FAIL.
- [ ] **Step 3:** Implement. Rerun. Expected: PASS.
- [ ] **Step 4:** Commit `feat(core): MSA profiles, distances, UPGMA/NJ trees`.

### Task 12: MSA builders and SP score

**Files:**
- Create: `src/msa/sp.rs`, `src/msa/progressive.rs`, `src/msa/fft_banded.rs`, `src/msa/library.rs`, `src/msa/steps.rs`
- Test: `tests/msa_builders.rs`

**Interfaces:**
- Produces:
  - `pub fn sp_score(msa: &Msa, m: &SubstMatrix, g: GapModel) -> i64` (units), with affine gaps per pair, end gaps counted, all-gap pair columns skipped.
  - `pub struct MergeStep { pub index: usize, pub left: usize, pub right: usize /*tree node ids*/, pub left_len: usize, pub right_len: usize, pub score: f64, pub run_id: String }`
  - `pub enum Builder { Progressive, FftBanded, Library }`
  - `pub fn build(builder: Builder, seqs: &[SeqRecord], tree: &Tree, m: &SubstMatrix, g: GapModel, store_for: &dyn Fn(&str) -> Box<dyn CheckpointStore>, playback: bool, progress) -> Result<(Msa, Vec<MergeStep>)>`
  - Progressive: profile-profile alignment through the tiled engine (`ProfileScorer`, Mode::Global) at each merge in `merge_order`.
  - FftBanded: residues encoded as in SequenceMSAligner's `encodeSequence` (hydrophobicity/purine signals, lines ~270–385), cross-correlation with `rustfft` to find the best diagonal offset, then a banded profile alignment with half-width `max(50, max(len)/4)`, as upstream's call site passes to `computeBandedAlignment`. The banded run is a tiled run where tiles fully outside the band are skipped and their boundaries set to NEG_INF.
  - Library: peak memory is measured against sequence count (docs/benchmarks.md) and a public estimate + threshold lets the web app warn and skip this builder by default. The estimate used for the threshold is an expected-case model calibrated on the recorded measurements, times a 2× safety margin; the derived worst-case bound stays documented alongside it.
  - Library: a pair library of pairwise global alignments with a T-Coffee-style consistency extension (`buildPairLib`, `merge_profiles_le` in SequenceMSAligner). The extended library weights are added to the profile scorer as a bonus.
  - `pub fn best_of(results: Vec<(Builder, Msa, Vec<MergeStep>)>, m, g) -> (Builder, Msa, Vec<MergeStep>, Vec<(Builder, i64)>)`. Ties go to Progressive.

- [ ] **Step 1: Write failing tests:**
  - Every builder on prot1–4 and dna1–4 gives an MSA whose ungapped rows equal the inputs.
  - sp_score on a hand-made 3×5 MSA equals a hand-computed value.
  - `best_of` picks the max.
  - `MergeStep` count = nseq − 1.
  - Two identical sequences give an MSA with no gaps.
- [ ] **Step 2:** Run `cargo test -p alignwave-core --test msa_builders`. Expected: FAIL.
- [ ] **Step 3:** Implement the three builders in parallel with rayon `join`. Rerun. Expected: PASS.
- [ ] **Step 4:** Commit `feat(core): progressive, FFT-banded and library MSA builders`.

### Task 13: Refinement, gap search, consensus and the MSA driver

**Files:**
- Create: `src/msa/refine.rs`, `src/msa/gapsearch.rs`, `src/msa/consensus.rs`, `src/msa/driver.rs`
- Test: `tests/msa_driver.rs`

**Interfaces:**
- Produces:
  - `pub fn refine(msa: Msa, rounds: usize /*3*/, iters: usize /*10*/, seed: u64, m, g, progress) -> (Msa, Vec<i64> /*best SP per round*/)`. Random bipartition, realign the two sub-profiles, keep the result if SP improves. Workers in a round use seeds `seed + worker_id` and rayon. Results are deterministic for a given seed and thread count, and also deterministic across thread counts because the number of workers is fixed at 4, independent of the thread pool.
  - `pub struct GapGrid { pub open: Vec<f64>, pub extend: Vec<f64>, pub sp: Vec<Vec<i64>> }` and `pub fn gap_search(seqs, alpha, m, progress) -> (GapModel, GapGrid)`. Protein grid: open −30..=−6 step 2, extend −5..=−0.25 step 0.25. DNA grid: open −25..=−5 step 2, extend −4..=−0.25 step 0.25. Each grid point builds its MSA as in SequenceMSAligner's `find_optimal_gap_penalties`, but every candidate MSA is scored under one fixed reference gap model and the highest reference SP wins (deviation from upstream, which scores each point under its own gaps and therefore always picks the mildest corner). Reference gaps: BLOSUM62 open −11/extend −1, EDNAFULL open −10/extend −0.5, otherwise the matrix's documented default, or an explicit `ref_gaps` (`--ref-gaps`). The full grid (reference SP and self SP per point) is kept in the result, the bundle and the surface plot.
  - `pub fn consensus(msa: &Msa) -> Vec<u8>` (most frequent residue, `-` when gaps are the majority) and `pub fn conservation(msa: &Msa) -> Vec<(f64 /*identity frac*/, f64 /*gap frac*/)>`
  - `pub struct MsaOptions { pub alphabet: Alphabet, pub matrix: SubstMatrix, pub gaps: Option<GapModel> /*None = grid search*/, pub tree: TreeMethod, pub builders: Vec<Builder> /*default all three*/, pub refine_rounds: usize, pub refine_iters: usize, pub seed: u64, pub tile: usize, pub kernel: KernelKind, pub playback: bool }`
  - `pub struct MsaResult { pub msa: Msa, pub tree: Tree, pub newick: String, pub distances: Vec<Vec<f64>>, pub identity: Vec<Vec<f64>>, pub gaps: GapModel, pub grid: Option<GapGrid>, pub builder_scores: Vec<(Builder, i64)>, pub chosen: Builder, pub refine_trace: Vec<i64>, pub steps: Vec<MergeStep>, pub consensus: Vec<u8>, pub conservation: Vec<(f64, f64)>, pub warnings: Vec<Warning> }`
  - `pub fn run_msa(seqs: Vec<SeqRecord>, opts: &MsaOptions, store_for: &dyn Fn(&str) -> Box<dyn CheckpointStore>, progress) -> Result<MsaResult>`

- [ ] **Step 1: Write failing tests:**
  - Same seed gives byte-identical MSA on two runs. Different thread pools (1 vs 4) give an identical MSA.
  - Refinement never lowers SP.
  - Gap search returns a grid of 13×20 for protein and 11×16 for DNA.
  - Consensus of `["AC-","AG-","TC-"]` is `"AC-"`.
  - 2-sequence input works.
- [ ] **Step 2:** Run `cargo test -p alignwave-core --test msa_driver`. Expected: FAIL.
- [ ] **Step 3:** Implement. Rerun. Expected: PASS.
- [ ] **Step 4:** Commit `feat(core): refinement, gap search, consensus, MSA driver`.

### Task 14: Output formats and the DP binary format

**Files:**
- Create: `src/io/formats.rs`, `src/io/dpbin.rs`, `docs/formats.md`
- Modify: `src/dp/store.rs` (DirStore uses dpbin)
- Test: `tests/formats.rs`

**Interfaces:**
- Produces:
  - `pub fn write_fasta_aln(msa: &Msa, w: &mut dyn Write, width: usize /*60*/)`
  - `pub fn write_clustal(msa: &Msa, w, block: usize /*60*/)`, with a conservation line using `*`, `:`, `.` and the Clustal strong/weak groups.
  - `pub fn write_stockholm(msa: &Msa, consensus: &[u8], w)`, with `#=GC seq_cons`.
  - `pub fn write_newick(s: &str, w)`
  - `pub fn write_tsv_matrix(ids: &[String], m: &[Vec<f64>], w)`
  - `pub fn write_pair_plain(r: &PairwiseResult, ids: (&str, &str), w, width: usize)`, the same block layout as SequenceAligner's `savePlainAlignment`.
  - `pub fn write_pair_stats_json(r, w)`
  - `pub fn write_submission_xml(...)` (port the structure of `write_submission_xml` from SequenceMSAligner)
  - `pub fn write_full_matrix_tsv(cells: &TileCells-assembled H, w)`, used only when m·n ≤ 4 000 000, matching the C++ text DP export.
  - `dpbin`: magic `b"AWDP"`, `u16` major = 1, `u16` minor = 0, `u32` header length, a JSON header (mode, gaps, tile coords, layer lengths), then little-endian `i32` arrays. `pub fn write_tile(w, t: &TileCoords, r: &TileResult)` and `pub fn read_tile(r) -> Result<(TileCoords, TileResult)>`. A major version ≠ 1 gives `AwError::Unsupported`.

- [ ] **Step 1: Write failing tests:** golden-file snapshots (`insta`) for each writer on a fixed 3-sequence MSA. Check that `dpbin` round-trips and rejects major 2. Check that the CLUSTAL output parses back via a simple reader to the same rows.
- [ ] **Step 2:** Run `cargo test -p alignwave-core --test formats`. Expected: FAIL.
- [ ] **Step 3:** Implement. Rerun. Expected: PASS.
- [ ] **Step 4:** Commit `feat(core): alignment, tree, matrix and DP binary formats`.

### Task 15: Plots with charton

**Files:**
- Create: `src/plots/mod.rs`, `src/plots/dp.rs`, `src/plots/pair.rs`, `src/plots/msa.rs`, `src/plots/style.rs`
- Test: `tests/plots.rs`

**Interfaces:**
- Produces `pub enum PlotFormat { Pdf, Svg, Png }` and `pub struct PlotSet { pub files: Vec<(String /*relative path*/, Vec<u8>)> }`, plus:
  - `pub fn dp_heatmap(lod: &LodMosaic, path: &Path, title: &str, fmts: &[PlotFormat]) -> Result<PlotSet>`. `LodMosaic` is the assembled tile LOD summaries: `pub struct LodMosaic { pub rows: usize, pub cols: usize, pub values: Vec<f32> }`, built from the store by `pub fn lod_mosaic(store, grid) -> Result<LodMosaic>`. MSA bundles draw one DP heatmap per merge step. Anchored pairwise runs draw one stitched mosaic across all windows in global coordinates, with the anchors drawn as diagonal segments.
  - `pub fn residue_support_panel(rows: &[SupportRow], ...)`, `pub fn blocks_comparison(...)`, `pub fn method_comparison(...)`, `pub fn substitution_heatmap(...)`
  - `pub fn identity_heatmap(r: &MsaResult, ...)`, `pub fn dendrogram(r: &MsaResult, ...)`, `pub fn conservation_track(...)`, `pub fn gap_grid_surface(grid: &GapGrid, ...)`, `pub fn builder_comparison(...)`, `pub fn refine_trace(...)`
  - `style.rs` defines one colour-blind-safe palette (Okabe–Ito for categories, viridis for heatmaps) used by all plots and exported as JSON for the web app.

- [ ] **Step 1:** Read charton 0.10 docs (`cargo doc -p charton --open` offline or docs.rs). List in `src/plots/mod.rs` doc comments which plot types it supports and the feature flags needed for PDF and wasm. For any type it lacks (likely the dendrogram), write SVG directly and convert it with `svg2pdf` + `usvg`.
- [ ] **Step 2: Write failing tests:** each function returns non-empty PDF bytes starting with `%PDF` and SVG bytes containing `<svg`. A 10 000×10 000 LOD mosaic renders in < 5 s in a release build. The plot module builds for wasm32 (CI).
- [ ] **Step 3:** Run `cargo test -p alignwave-core --test plots`. Expected: FAIL.
- [ ] **Step 4:** Implement. Rerun. Expected: PASS.
- [ ] **Step 5:** Commit `feat(core): charton plots (PDF/SVG/PNG)`.

### Task 16: Result bundle

**Files:**
- Create: `src/bundle/mod.rs`, `src/bundle/manifest.rs`, `src/bundle/writer.rs`, `src/bundle/reader.rs`
- Test: `tests/bundle.rs`

**Interfaces:**
- Produces:
  - `pub struct Manifest { pub format_version: u32 /*1*/, pub tool_version: String, pub git_hash: String, pub created_utc: String, pub command: String, pub options: serde_json::Value, pub seeds: Vec<u64>, pub score_scale: i32 /*4*/, pub inputs: Vec<InputEntry{ file: String, sha256: String, records: usize }>, pub warnings: Vec<Warning>, pub timings_ms: BTreeMap<String,u64>, pub kernel: String, pub runs: Vec<RunEntry{ run_id: String, kind: String /*pair|merge|window*/, m: usize, n: usize, tile: usize, mode: String }> }`
  - `pub struct BundleWriter`, with `fn create(path: &Path) -> Result<Self>` (writes to `path.with_extension("awb.part")`, renamed on `finish`), `fn add(&mut self, rel: &str, bytes: &[u8]) -> Result<()>`, `fn add_dir_store(&mut self, run_id: &str, store_root: &Path) -> Result<()>`, `fn finish(self, manifest: &Manifest, viewer_html: &[u8]) -> Result<()>`. Any error deletes the `.part` file.
  - `pub fn write_pairwise_bundle(results: &[PairwiseResult], ...)` and `pub fn write_msa_bundle(r: &MsaResult, ...)`. These assemble every file in spec §7 (alignment/, tree/, matrices/, dp/, plots/, report/, inputs/ unless `no_inputs`, viewer.html).
  - `pub struct Bundle` and `fn open(bytes: &[u8]) -> Result<Bundle>` (in-memory, so the browser can use it too), with `fn manifest(&self) -> &Manifest`, `fn file(&self, rel: &str) -> Option<Vec<u8>>` and `fn store(&self, run_id: &str) -> Box<dyn CheckpointStore>` (read-only).
  - `pub fn write_outdir(...)` writes the same tree unzipped for `--outdir`.

- [ ] **Step 1: Write failing tests:**
  - Writing then opening gives an equal manifest. Every path listed in spec §7 exists for an MSA bundle and for a pairwise `all` bundle.
  - A writer whose target dir disappears mid-write returns `Err` and leaves neither `.awb` nor `.awb.part`.
  - `store(run_id)` from an opened bundle allows `recompute_tile` and gives the same cells as before zipping.
- [ ] **Step 2:** Run `cargo test -p alignwave-core --test bundle`. Expected: FAIL.
- [ ] **Step 3:** Implement with `zip` (deflate; `dp/` entries stored uncompressed for random access). Rerun. Expected: PASS.
- [ ] **Step 4:** Commit `feat(core): .awb result bundle`.

### Task 17: CLI

**Files:**
- Create: `crates/alignwave-cli/src/{main.rs,args.rs,cmd_align.rs,cmd_msa.rs,cmd_serve.rs,cmd_view.rs,progress.rs,color.rs}`
- Test: `crates/alignwave-cli/tests/cli.rs` (`assert_cmd`, `predicates`)

**Interfaces:**
- Consumes: core public API.
- Produces the command line:
  - `alignwave align <global|local|semiglobal|lcs|all> <QUERY> <TARGET> [--alphabet dna|rna|protein] [--matrix NAME|PATH] [--gap-open F] [--gap-extend F] [--hits N] [--anchor auto|off|force] [--tile N] [--kernel auto|scalar|avx2|neon] [--no-playback] [--bundle OUT.awb] [--outdir DIR] [--png] [--no-inputs] [--width N] [--no-color] [--quiet] [--log-json] [--threads N]`
  - QUERY/TARGET may hold several records. Without `--pair-all`, the first record of each file is used and a warning lists the rest. With `--pair-all`, every query × target pair is aligned.
  - `alignwave msa <FASTA>... [--alphabet] [--matrix] [--gap-open F --gap-extend F] [--tree upgma|nj] [--builder progressive|fft|library|all] [--refine-rounds 3] [--refine-iters 10] [--seed 42] [--tile] [--kernel] [--no-playback] [--bundle] [--outdir] [--png] ...`
  - `alignwave serve [BUNDLE.awb] [--port 0] [--no-open]` (Task 19 provides the embedded HTML)
  - `alignwave view BUNDLE.awb` (alias of serve with a bundle)
  - Default when neither `--bundle` nor `--outdir` is given: `--bundle ./alignwave-<UTC timestamp>.awb`.
  - `progress.rs`: `IndicatifSink` implements `ProgressSink` with one `ProgressBar` per stage id in a `MultiProgress`, the template `{spinner} {msg:24} [{bar:40}] {pos}/{len} {per_sec} ETA {eta}`, and draw target hidden when `!stderr.is_terminal()`. `JsonSink` prints one JSON object per event to stderr.
  - `color.rs`: coloured alignment blocks (green identity, cyan mismatch, red gap) via `anstream`/`owo-colors`, auto-disabled when stdout isn't a TTY.
  - `cmd_serve.rs`: `tiny_http` on `127.0.0.1`. Every response sets `Cross-Origin-Opener-Policy: same-origin` and `Cross-Origin-Embedder-Policy: require-corp`. It serves the embedded `index.html` at `/` and the bundle at `/bundle.awb`, and opens the browser with `open` crate unless `--no-open`.

- [ ] **Step 1: Write failing tests:**
  - `align global tests/data/prot1.fasta tests/data/prot2.fasta --bundle t.awb --quiet` exits 0 and the bundle opens.
  - `msa tests/data/dna*.fasta --seed 1 --outdir d` creates `d/alignment/msa.aln` (CLUSTAL).
  - `--gap-extend -0.3` exits 2 with a message containing "multiple of 0.25".
  - A missing file exits 1 with the path in the message.
  - `--log-json` emits parseable JSON lines with `StageStart`.
  - `serve --no-open --port 0` answers `/` with the COOP and COEP headers (spawn, read the printed port, fetch with `ureq`, kill).
- [ ] **Step 2:** Run `cargo test -p alignwave-cli`. Expected: FAIL.
- [ ] **Step 3:** Implement with `clap` derive. Exit codes: 0 success, 1 runtime error, 2 usage error. Rerun. Expected: PASS.
- [ ] **Step 4:** Commit `feat(cli): align, msa, serve, view with indicatif progress`.

### Task 18: WASM bindings and worker protocol

**Files:**
- Create: `crates/alignwave-wasm/src/{lib.rs,job.rs,tile.rs,bundle.rs}`, `docs/worker-protocol.md`
- Test: `crates/alignwave-wasm/tests/web.rs` (`wasm-bindgen-test`, run in Node and headless Chrome)

**Interfaces:**
- Produces JS-visible functions, all taking and returning plain JS objects or `Uint8Array`/`Int32Array`:
  - `parse_inputs(files: Array<{name, bytes}>) -> {records, warnings, alphabet}`
  - `plan_pairwise(recA, recB, opts) -> {run_id, grid:{m,n,tile}, wavefronts: number /*count*/}` and `plan_msa(records, opts) -> {...}`. The MSA is driven by the main worker (orchestrator) through the same tile calls for each merge.
  - `compute_tile(job_handle, ti, tj, top: Int32Array[3*(w+1)], left: Int32Array[3*h]) -> {bottom, right, best, lod}`. This is the per-worker hot call and runs the simd128 kernel.
  - `recompute_tile(job_handle, ti, tj, top, left) -> {h: Int32Array, e, f}`
  - `traceback(job_handle, fetch_tile: Function) -> path`. `fetch_tile(ti,tj)` is a JS callback returning boundaries from OPFS.
  - `build_bundle(results_json, files: Map<string, Uint8Array>) -> Uint8Array` and `open_bundle(bytes) -> handle`
  - `render_plot(kind, data, format) -> Uint8Array` (charton in wasm)
- `docs/worker-protocol.md` fixes the message types (`init`, `compute_tile`, `recompute_tile`, `result`, `error`, `progress`) and the OPFS layout `/<job_id>/<run_id>/t_<ti>_<tj>.bin` (dpbin format of Task 14).

- [ ] **Step 1: Write failing tests:** in wasm, `compute_tile` over a full wavefront schedule equals native `run_forward` (fixtures generated by a native test and committed as JSON). Also, `open_bundle` on a CLI-written bundle returns its manifest.
- [ ] **Step 2:** Run `wasm-pack test --node crates/alignwave-wasm`. Expected: FAIL.
- [ ] **Step 3:** Implement. Build with `wasm-pack build --target web --release` and `RUSTFLAGS="-C target-feature=+simd128"`. Rerun. Expected: PASS.
- [ ] **Step 4:** Commit `feat(wasm): tile-level bindings and worker protocol`.

### Task 19: Web app

**Files:**
- Create: `web/{package.json,vite.config.ts,tsconfig.json,index.html}`, `web/src/{main.ts,App.svelte,theme.css}`, `web/src/lib/{pool.ts,opfs.ts,memstore.ts,scheduler.ts,isolation.ts,bundle.ts,palette.ts}`, `web/src/workers/tile.worker.ts`, `web/src/components/{DropZone,SequenceList,OptionsPanel,RunPanel,AlignmentView,TreeView,IdentityHeatmap,DpPlayback,PlotGallery,ExportBar,Banner}.svelte`, `web/public/coi-serviceworker.js`, `web/tests/e2e.spec.ts` (Playwright)
- Modify: `crates/alignwave-cli/build.rs` (embed `web/dist/index.html`; if missing, embed a stub page saying "web build missing")

**Interfaces:**
- Consumes: Task 18 functions, Task 15 palette JSON.
- Produces:
  - `pool.ts`: `class WorkerPool { constructor(size = navigator.hardwareConcurrency - 1 || 1); run(msg): Promise<Result>; terminate(); }`
  - `scheduler.ts`: `runWavefronts(job, pool, store, onProgress)`. It dispatches all tiles of a wavefront, awaits them, writes to the store and advances. It is cancellable through `AbortSignal`.
  - `isolation.ts`: `capabilities(): {crossOriginIsolated, opfs, workers, simd}`. Without isolation or OPFS it uses `memstore.ts` and one worker and shows a `Banner`: "Limited mode: open with `alignwave serve` for large runs."
  - `DpPlayback.svelte`: a canvas/WebGL view with zoom and pan. Zoomed out it draws the LOD mosaic. Zoomed to cell level it requests `recompute_tile` for visible tiles (LRU of 64 tiles). The timeline has two phases, forward wavefront (tile diagonal, then cell diagonals inside the focused tile) and traceback, with play/pause, step ±1, speed 0.25×–16×, a scrub slider and keyboard shortcuts (space, ←/→). The current cells and the path are highlighted. For MSA, a step selector lists the merge steps.
  - `ExportBar.svelte`: "Download bundle (.awb)" calls `build_bundle` with the same layout as the CLI, plus individual file downloads. Import accepts `.awb`.
  - Visual: palette from Task 15, light/dark theme following `prefers-color-scheme` with a toggle, residue colours (nucleotide scheme, Clustal-like protein scheme). The advanced options section starts collapsed.
  - Build: `vite-plugin-singlefile`, WASM inlined as base64, so the output is one `web/dist/index.html` with no external requests (verified by a test that greps for `http` in `src=`/`href=`).

- [ ] **Step 1: Write failing Playwright tests:**
  - Served by `alignwave serve --no-open`: drop `prot1.fasta` + `prot2.fasta` → Global → Run. The score shown equals the CLI score. Playback step advances the highlighted cell. Exporting a bundle and opening it with the CLI's `Bundle::open` passes, and its `alignment/` files are byte-identical to the CLI's for the same options.
  - Drop 4 DNA files → MSA. The tree view and CLUSTAL appear.
  - Opening `web/dist/index.html` via `file://` shows the limited-mode banner and still aligns prot1/prot2.
  - Zooming into a 20 kb × 20 kb run's interior tile shows cell values equal to native `recompute_tile`.
- [ ] **Step 2:** Run `npm --prefix web run test:e2e`. Expected: FAIL.
- [ ] **Step 3:** Implement. Rerun. Expected: PASS on Chromium, Firefox and WebKit.
- [ ] **Step 4:** Commit `feat(web): drop-in browser app with worker pool and DP playback`.

### Task 20: Python bindings

**Files:**
- Modify: `crates/alignwave-py/src/lib.rs`, `crates/alignwave-py/pyproject.toml`
- Create: `crates/alignwave-py/python/alignwave/{__init__.py,__init__.pyi,py.typed}`, `crates/alignwave-py/tests/test_api.py`

**Interfaces:**
- Produces Python:
  - `align(a: str, b: str, mode="global", matrix=None, gap_open=-5.0, gap_extend=-1.0, alphabet=None, playback=False) -> PairwiseResult`, with attributes `score`, `aligned_a`, `aligned_b`, `stats: dict`, `path: list[tuple[str,int]]` (run-length ops).
  - `read_fasta(path) -> list[Record]`
  - `msa(seqs: list[str] | list[Record], **opts) -> MsaResult`, with `.rows`, `.ids`, `.newick`, `.identity: np.ndarray`, `.chosen_builder`
  - `PairwiseResult.dp(layer="H") -> np.ndarray` for runs with ≤ 25 M cells, otherwise `ValueError` pointing to `.dp_tile(ti, tj)`
  - `write_bundle(result, path)` and `open_bundle(path) -> Bundle`
  - The GIL is released around compute with `py.allow_threads`.
- abi3-py39, built with maturin.

- [ ] **Step 1: Write failing pytest tests:** the NW Wikipedia case scores 0 with `matrix` set via `simple`-equivalent kwargs `match=1, mismatch=-1, gap_open=-1, gap_extend=-1`. The shape of `dp()` is (8, 8) for 7×7. `msa` on dna1–4 returns 4 rows of equal length. The bundle round-trips.
- [ ] **Step 2:** Run `maturin develop -m crates/alignwave-py/Cargo.toml && pytest crates/alignwave-py/tests`. Expected: FAIL.
- [ ] **Step 3:** Implement. Rerun. Expected: PASS.
- [ ] **Step 4:** Commit `feat(py): PyO3 bindings`.

### Task 21: Release pipeline, docs and comparison benchmarks

**Files:**
- Create: `.github/workflows/release.yml`, `.github/workflows/pages.yml`, `docs/{index.md,cli.md,python.md,browser.md,formats.md,benchmarks.md}`, `bench/compare_cpp.sh`
- Modify: `README.md`, `CHANGELOG.md`

**Interfaces:**
- On tag `v*`:
  - CLI binaries for `x86_64-unknown-linux-gnu`, `aarch64-unknown-linux-gnu`, `x86_64-apple-darwin`, `aarch64-apple-darwin` and `x86_64-pc-windows-msvc`, built after `npm --prefix web ci && npm --prefix web run build` so the HTML is embedded.
  - Wheels via `PyO3/maturin-action` → PyPI (trusted publishing).
  - `cargo publish` for core then cli (`CARGO_REGISTRY_TOKEN` secret).
  - `alignwave-web-<version>.html` attached to the release.
  - `pages.yml` deploys `web/dist` with `coi-serviceworker.js`.
- `bench/compare_cpp.sh` builds SequenceAligner and SequenceMSAligner at their current `main` and runs both tools and alignwave on `tests/data`. It writes score, wall time and peak RSS (`/usr/bin/time -v`) to `docs/benchmarks.md` with the CPU model. This is informative only.

- [ ] **Step 1:** Dry-run the release workflow without publishing: a run on `feat/**` triggered by a `[release-dry-run]` commit marker (a `workflow_dispatch` file is not dispatchable until it is on the default branch). Publish steps (crates.io, PyPI, GitHub release, Pages deploy) run only on a `v*` tag and are skipped in the dry run; `cargo publish --dry-run` and `maturin build` still run. No `v*` tag is pushed. Expected: every artifact is produced, and the HTML artifact opens and aligns prot1/prot2.
- [ ] **Step 2:** Run `bench/compare_cpp.sh` and commit the numbers.
- [ ] **Step 3:** Write the docs. README quick start covers CLI, Python, browser and bundle layout, with a "verified against" section saying exactly what was compared (Tasks 4–9 tests, the rust-bio cross-check) and that it isn't a biological validation.
- [ ] **Step 4:** Commit `chore: release pipeline, docs, benchmarks`.
