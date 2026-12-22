# alignwave

Rust workspace for pairwise and multiple sequence alignment: SIMD kernels, a tiled checkpoint-and-recompute DP engine, CLI, Python bindings, WASM browser app, `.awb` result bundles.

- Spec: `docs/superpowers/specs/2026-12-21-alignwave-design.md` (binding authority)
- Plan: `docs/superpowers/plans/2026-12-21-alignwave.md`

## Global constraints

- Everything in the spec's §4 ships in the first release. There are no feature milestones.
- No numerical parity requirement with the C++ tools. They are compared only for score, runtime and memory, and that comparison never gates a merge.
- Use maintained Rust crates instead of porting C++. Never hand-roll an FM-index.
- Explicit SIMD: AVX2 (x86_64), NEON (aarch64), simd128 (wasm32) and a scalar reference. Native builds use runtime dispatch. `--kernel scalar|avx2|neon|auto`.
- Tiled result == untiled result exactly (score, path, tie-breaking) in every mode and for every tile size.
- Tie-breaking order, defined once in `dp/tiebreak.rs`: Diag, then Up, then Left. For LCS, Diag is taken only on a match.
- Gap semantics: the first residue of a gap costs `open` and each further residue costs `extend`. Default pairwise gaps are open −5, extend −1. Default MSA gaps come from the grid search.
- Internal scores are `i32` in quarter units (×4). Penalties and matrix values must be multiples of 0.25, otherwise it's an error. Reported scores are `f64` = internal / 4. The scale is recorded in the manifest.
- Every randomised step takes an explicit `seed: u64`, recorded in the manifest. Default seed 42.
- Input is never altered silently. Every change (case folding, U→T for scoring, unknown character mapping, header rename) produces a `Warning` that lands in `manifest.json`.
- Plots go through `charton`, exported as PDF + SVG (+ PNG with `--png`). Progress uses `indicatif` in the CLI and the same `ProgressEvent` stream everywhere else.
- The bundle is a zip with the `.awb` extension, laid out as in spec §7.
- The browser makes no network requests and never uploads sequences. The UI thread never runs a DP.
- Performance claims in docs appear only alongside a benchmark run with its hardware stated.
- Python ≥ 3.9, abi3 wheels. Current Chrome, Firefox and Safari.

## Workspace layout

```
crates/alignwave-core   # scoring, kernels, DP engine, tiling, pairwise, MSA, IO, bundle, plots
crates/alignwave-cli    # binary `alignwave` (clap, indicatif)
crates/alignwave-buildinfo  # build-time helper shared by the CLI and Python crates (git hash, embedded web page)
crates/alignwave-py     # PyO3 bindings (maturin, abi3-py39)
crates/alignwave-wasm   # wasm-bindgen bindings for the Web Worker
web/                    # Vite + Svelte + TS app, built to one self-contained index.html
tests/data/             # FASTA fixtures from bibymaths/SequenceAligner files/
docs/                   # spec, plan, formats, benchmarks
```

Core features: `std` (default), `native` (rayon, default), `wasm`, `testing` (exposes `dp::reference` to integration tests).

## Test commands

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
cargo test -p alignwave-core --test <name>        # e.g. fasta, scoring, kernel_scalar, engine_forward
RUSTFLAGS="-C target-feature=+simd128" cargo build -p alignwave-wasm --target wasm32-unknown-unknown   # wasm only, as in CI: building core alongside would unify features and pull in rayon
cargo check -p alignwave-core --target aarch64-unknown-linux-gnu --all-targets   # NEON compile check (the tests run on the macos-15 arm64 CI runner)
CARGO_TARGET_WASM32_UNKNOWN_UNKNOWN_RUNNER=wasm-bindgen-test-runner RUSTFLAGS="-C target-feature=+simd128" \
  cargo test -p alignwave-core --target wasm32-unknown-unknown --no-default-features --features std,wasm --test kernel_simd   # simd128 kernel in Node; needs wasm-bindgen-cli at the Cargo.lock version
```

Later tasks add: `wasm-pack test --node crates/alignwave-wasm`, `maturin develop -m crates/alignwave-py/Cargo.toml && pytest crates/alignwave-py/tests`, `npm --prefix web run test:e2e`.
