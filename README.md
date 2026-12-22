# alignwave

Pairwise and multiple sequence alignment in Rust: global, local, semi-global,
LCS and progressive MSA. It has explicit SIMD kernels (AVX2, NEON, WebAssembly
simd128) and a tiled DP engine that can replay the DP matrix of any size. You
can use it as a CLI, from Python, or in a browser page that runs everything
on your machine. All three write the same result bundle (`.awb`).

alignwave replaces [SequenceAligner](https://github.com/bibymaths/SequenceAligner)
and [SequenceMSAligner](https://github.com/bibymaths/SequenceMSAligner).

## Install

Nothing is published yet. Each line below works once the owner has done the
step named in it:

| What | Command | Available after |
|---|---|---|
| CLI binary (Linux x86_64/aarch64, macOS x86_64/arm64, Windows x86_64) | download `alignwave-<version>-<target>.tar.gz` / `.zip` from the GitHub release | the owner pushes the `v0.1.0` tag (`.github/workflows/release.yml` creates the release) |
| Python (CPython ≥ 3.9) | `pip install alignwave` | the tag, and the owner approves the `publish-pypi` job in the `pypi` environment |
| Rust crates | `cargo install alignwave-cli`, or `alignwave-core` as a library | the tag (the `publish-crates` job uses the `CARGO_REGISTRY_TOKEN` secret) |
| Browser app, one file | download `alignwave-web-<version>.html` from the GitHub release | the tag |
| Browser app, hosted | <https://bibymaths.github.io/alignwave/> | the tag, once the `github-pages` environment allows `v*` tags (it allows only `main` now) |

`cargo install alignwave-cli` builds without the web app. Its `serve` shows a
"web build missing" page, and its bundles carry that page as `viewer.html`,
unless you set `ALIGNWAVE_WEB_DIST=/path/to/alignwave-web-<version>.html`
([docs/cli.md](docs/cli.md)). A wheel built from the sdist has the same gap
([docs/python.md](docs/python.md)). The release binaries and wheels embed the
app.

From source, with the web app embedded:

```sh
scripts/build-wasm.sh && npm --prefix web ci && npm --prefix web run build
ALIGNWAVE_WEB_DIST=web/dist cargo build --release -p alignwave-cli   # target/release/alignwave
```

## Quick start

### CLI

```sh
alignwave align global tests/data/prot1.fasta tests/data/prot2.fasta --bundle pair.awb
alignwave align all tests/data/dna1.fasta tests/data/dna2.fasta            # global, local, semiglobal, lcs
alignwave msa tests/data/prot1.fasta tests/data/prot2.fasta tests/data/prot3.fasta tests/data/prot4.fasta --bundle msa.awb
alignwave view msa.awb                                                    # open it in the browser app
```

Gaps: the first residue of a gap costs `--gap-open`, each further residue
`--gap-extend` (pairwise default −5 / −1; for `msa` a grid search chooses
them). See [docs/cli.md](docs/cli.md).

### Python

```python
import alignwave

r = alignwave.align("GATTACA", "GCATGCU", mode="global", match=1, mismatch=-1, gap_open=-1, gap_extend=-1)
print(r.score, r.aligned_a, r.aligned_b)
H = r.dp()                                        # NumPy (m+1) x (n+1) DP matrix

m = alignwave.msa([rec for k in range(1, 5) for rec in alignwave.read_fasta(f"tests/data/prot{k}.fasta")])
alignwave.write_bundle(m, "msa.awb")
```

See [docs/python.md](docs/python.md).

### Browser

Run `alignwave serve` (or open the release's `alignwave-web-<version>.html`).
Drop FASTA files, press **Run**, replay the DP matrix, and download the
bundle. Nothing leaves your machine. Opened from disk
(`file://`), the page runs in a limited mode (one worker, tiles in memory).
See [docs/browser.md](docs/browser.md).

### Bundle layout

A `.awb` is a zip archive. `--outdir` writes the same tree unzipped:

```
manifest.json   tool version, git hash, command and options, seeds, input sha256,
                warnings, timings, kernel, score scale (4), environment
inputs/         copies of the input FASTA (unless --no-inputs)
alignment/      aligned FASTA, CLUSTAL, Stockholm; pairwise: plain alignment + stats
tree/           guide tree (Newick), MSA
matrices/       percent identity and distances (TSV), MSA
dp/             DP tiles (versioned binary .awdp) for playback; full H and traceback TSV for small runs
plots/          every figure as PDF + SVG (+ PNG with --png)
report/         summary.json, consensus, conservation, builder scores, refinement trace,
                support and substitution profiles, conserved blocks, submission XML
viewer.html     the browser app, so the bundle opens on its own
```

Every path and the manifest keys are in [docs/formats.md](docs/formats.md).

## Verified against

What the tests compare alignwave with:

- **A textbook reference DP** (`dp::reference`, a plain full-matrix
  Gotoh implementation in the core crate, Task 4) and hand-computed cases
  (Needleman–Wunsch and Smith–Waterman examples, LCS lengths, every
  tie-breaking rule). The scalar tile kernel equals the reference on random
  sequences and gap models (property tests), alone and stitched from tiles.
- **Tiled = untiled** (Tasks 5–6): the forward wavefront, recompute from
  checkpoints and traceback across tiles give the reference's score, path
  and tie-breaking in every mode and for every tile size. This includes
  tiles that do not divide the sequence length.
- **SIMD = scalar** (Task 7): the AVX2, NEON and simd128 kernels equal the
  scalar kernel bit for bit, property-tested on random sequences. AVX2 is
  tested on x86_64 CI, NEON on the macOS arm64 runner, and simd128 under
  `wasm-bindgen-test` in Node.
- **rust-bio cross-check** (Task 8, `crates/alignwave-core/tests/pairwise.rs`):
  global and local scores equal `bio::alignment::pairwise::Aligner` with the
  same matrix and gaps. The pairs are prot1–prot4 (every pair), dna1 × dna2,
  and the first 2000 bases of dna3 × dna4. Semi-global is checked to be at
  least rust-bio's (its semi-global frees fewer end gaps). The built-in
  BLOSUM62, PAM120 and PAM250 equal `bio::scores`.
- **Anchoring** (Task 9): the FM-index seed search equals a naive search,
  and anchored alignments in every mode consume both sequences and rescore
  to their reported score, with the documented fallback to full DP.

The C++ tools are compared only informatively, for score, runtime and
memory ([docs/benchmarks.md](docs/benchmarks.md)). alignwave has no
numerical parity requirement with them.

**This is not a biological validation.** The tests show that the
algorithms compute what they define, and that they agree with an independent
implementation on the inputs listed. They do not show that the alignments
are biologically right for your data. MSA quality has not been measured
against reference alignments such as BAliBASE.

## Workspace

| Crate | Purpose |
| --- | --- |
| `crates/alignwave-core` | scoring, kernels, DP engine, tiling, pairwise, MSA, IO, bundle, plots |
| `crates/alignwave-cli` | `alignwave` command-line tool |
| `crates/alignwave-buildinfo` | build-script helper: embeds the web app page and the git hash (CLI, Python) |
| `crates/alignwave-py` | Python bindings (PyO3, maturin, abi3) |
| `crates/alignwave-wasm` | WebAssembly bindings for the browser app's workers |
| `web/` | the browser app (Svelte + TypeScript, built to one `index.html`) |

## Development

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
bench/compare_cpp.sh            # the C++ comparison of docs/benchmarks.md
```

Releases: `.github/workflows/release.yml` builds everything on a `v*` tag
and publishes it in order: crates.io, then PyPI (after the owner's approval
in the `pypi` environment), then the GitHub release. A failed step stops the
ones after it. Before tagging, replace "unreleased" in the CHANGELOG heading
with the date; a tag run fails otherwise. A push to a `feat/**` branch whose head commit message
contains `[release-dry-run]` builds and checks the same artifacts and
publishes nothing. `pages.yml` deploys the app to GitHub Pages on `v*` tags.

See [CONTRIBUTING.md](CONTRIBUTING.md) and [docs/index.md](docs/index.md).
Licensed under MIT. To cite, see [CITATION.cff](CITATION.cff).
