# alignwave

[![CI](https://github.com/bibymaths/alignwave/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/bibymaths/alignwave/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/alignwave-cli.svg)](https://crates.io/crates/alignwave-cli)
[![PyPI](https://img.shields.io/pypi/v/alignwave.svg)](https://pypi.org/project/alignwave/)

Pairwise and multiple sequence alignment in Rust: global, local, semi-global,
LCS and progressive MSA. It has explicit SIMD kernels (AVX2, NEON, WebAssembly
simd128) and a tiled DP engine that can replay the DP matrix of any size. You
can use it as a CLI, from Python, or in a browser page that runs everything
on your machine. All three write the same result bundle (`.awb`).

alignwave replaces [SequenceAligner](https://github.com/bibymaths/SequenceAligner)
and [SequenceMSAligner](https://github.com/bibymaths/SequenceMSAligner).

## Features

- Pairwise global (Needleman–Wunsch), local (Smith–Waterman, with several
  non-overlapping hits), semi-global and LCS, with affine gaps.
  FM-index seed-and-chain anchoring for long inputs, and linear-space
  (Hirschberg) alignment for large runs without playback.
- MSA: gap-penalty grid search, UPGMA or neighbour-joining guide tree, three
  builders (progressive, FFT-seeded banded, library extension) with the best
  sum-of-pairs kept, and seeded iterative refinement.
- Built-in matrices EDNAFULL, BLOSUM45/50/62/80/90 and
  PAM30/40/70/120/200/250, or any NCBI-format matrix file.
- AVX2, NEON, simd128 and scalar kernels, chosen at run time. Every kernel,
  and every tile size, gives the same score and path.
- DP playback: the bundle keeps checkpoints, and the viewer recomputes any
  part of the matrix on demand, from tile summaries down to single cells.
- Outputs: aligned FASTA, CLUSTAL, Stockholm, Newick, identity and distance
  matrices, statistics, consensus and conservation, and every plot as PDF
  and SVG (PNG on request).
- Input is never changed silently: case folding, U scored as T, unknown
  residues, renamed headers and the like each produce a warning that is
  recorded in the bundle's `manifest.json`.

## Install

| What | How |
|---|---|
| CLI binary (Linux x86_64 and aarch64, macOS x86_64 and arm64, Windows x86_64) | download `alignwave-0.1.0-<target>.tar.gz` (`.zip` on Windows) from the [GitHub release](https://github.com/bibymaths/alignwave/releases), with its `.sha256` |
| CLI from crates.io (Rust ≥ 1.90) | `cargo install alignwave-cli` |
| Python package (CPython ≥ 3.9) | `pip install alignwave` |
| Rust library | `cargo add alignwave-core` |
| Browser app, hosted | <https://bibymaths.github.io/alignwave/> |
| Browser app, one file | download `alignwave-web-0.1.0.html` from the GitHub release |

The release targets are `x86_64-unknown-linux-gnu`,
`aarch64-unknown-linux-gnu`, `x86_64-apple-darwin`, `aarch64-apple-darwin`
and `x86_64-pc-windows-msvc`. The release binaries, the wheels,
`cargo install alignwave-cli` and a wheel built from the sdist all embed the
browser app, which `alignwave serve` serves and each bundle carries as
`viewer.html`.

## Quick start

The examples use the FASTA files in `tests/data/` of this repository; any
FASTA file (plain or gzip) works the same way.

### CLI

```sh
alignwave align global tests/data/prot1.fasta tests/data/prot2.fasta --bundle pair.awb
alignwave align all tests/data/dna1.fasta tests/data/dna2.fasta            # global, local, semiglobal, lcs
alignwave msa tests/data/prot1.fasta tests/data/prot2.fasta tests/data/prot3.fasta tests/data/prot4.fasta --bundle msa.awb
alignwave view msa.awb                                                    # open it in the browser app
```

Gaps: the first residue of a gap costs `--gap-open`, each further residue
`--gap-extend` (pairwise default −5 / −1; for `msa` a grid search chooses
them). Every option is in [docs/cli.md](docs/cli.md) and in
`alignwave <command> --help`.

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

Open <https://bibymaths.github.io/alignwave/>, run `alignwave serve`, or
open the release's `alignwave-web-0.1.0.html`. Drop FASTA files, press
**Run**, replay the DP matrix, and download the bundle. The page makes no
network requests and never uploads a sequence. Opened from disk
(`file://`), it runs in a limited mode (one worker, tiles in memory).
See [docs/browser.md](docs/browser.md).

### Bundle layout

A `.awb` is a zip archive. `--outdir` writes the same tree unzipped:

```
manifest.json   tool version, git hash, command and options, seeds, input sha256,
                warnings, timings, kernel, score scale (4), environment
inputs/         copies of the input FASTA (unless --no-inputs)
alignment/      aligned FASTA, CLUSTAL, Stockholm; pairwise: aligned FASTA + stats
tree/           guide tree (Newick), MSA
matrices/       percent identity and distances (TSV), MSA
dp/             DP tiles (versioned binary .awdp) for playback; full H and traceback TSV for small runs
plots/          every figure as PDF + SVG (+ PNG with --png)
report/         summary.json, consensus, conservation, builder scores, refinement trace,
                merge steps, gap grid, support and substitution profiles, conserved blocks,
                submission XML
viewer.html     the browser app, so the bundle opens on its own
```

Every path and the manifest keys are in [docs/formats.md](docs/formats.md).

## Documentation

- [docs/cli.md](docs/cli.md): the `alignwave` command, its options, input and scoring rules
- [docs/python.md](docs/python.md): the Python API
- [docs/browser.md](docs/browser.md): the browser app, its modes and memory limits
- [docs/formats.md](docs/formats.md): output formats, the bundle and `manifest.json`
- [docs/benchmarks.md](docs/benchmarks.md): every performance number, with command, commit and hardware
- [docs/index.md](docs/index.md): the full list
- [CHANGELOG.md](CHANGELOG.md): what each release contains

## Performance

From [docs/benchmarks.md](docs/benchmarks.md), measured on one shared
machine: AMD EPYC 7451 (2 × 24 cores, 96 logical CPUs, 503 GiB RAM), Ubuntu
26.04.1, rustc 1.100.1, every tool at its default thread count. Numbers
from one machine do not carry over to another.

- Global alignment of `dna3` × `dna4` (51,473 × 65,794 bases), same score
  (78476) in both tools: SequenceAligner 117.5 s at 15.97 GiB peak RSS;
  alignwave 30.0 s at 101.7 MiB with playback, and 4.4 s at 391.7 MiB with
  `--no-playback` (commits `c5fd1ee` and `63b7ffb`).
- One 256 × 256 DP tile on one thread: the AVX2 kernel is 4.8–5.1× faster
  than the scalar kernel (about 500 M against 100 M cells/s). NEON and
  simd128 speed has not been measured.

## Verified against

What the tests compare alignwave with:

- **A textbook reference DP** (`dp::reference`, a plain full-matrix Gotoh
  implementation in the core crate) and hand-computed cases
  (Needleman–Wunsch and Smith–Waterman examples, LCS lengths, every
  tie-breaking rule). The scalar tile kernel equals the reference on random
  sequences and gap models (property tests), alone and stitched from tiles.
- **Tiled = untiled**: the forward wavefront, recompute from checkpoints and
  traceback across tiles give the reference's score, path and tie-breaking
  in every mode and for every tile size, including tiles that do not divide
  the sequence length.
- **SIMD = scalar**: the AVX2, NEON and simd128 kernels equal the scalar
  kernel bit for bit, property-tested on random sequences. AVX2 is tested on
  x86_64 CI, NEON on the macOS arm64 runner, and simd128 under
  `wasm-bindgen-test` in Node.
- **rust-bio cross-check** (`crates/alignwave-core/tests/pairwise.rs`):
  global and local scores equal `bio::alignment::pairwise::Aligner` with the
  same matrix and gaps. The pairs are prot1–prot4 (every pair), dna1 × dna2,
  and the first 2000 bases of dna3 × dna4. Semi-global is checked to be at
  least rust-bio's (its semi-global frees fewer end gaps). The built-in
  BLOSUM62, PAM40, PAM120, PAM200 and PAM250 equal `bio::scores`.
- **Anchoring**: the FM-index seed search equals a naive search, and
  anchored alignments in every mode consume both sequences and rescore to
  their reported score, with the documented fallback to full DP.

The C++ tools are compared only informatively, for score, runtime and
memory ([docs/benchmarks.md](docs/benchmarks.md)). alignwave has no
numerical parity requirement with them.

**This is not a biological validation.** The tests show that the
algorithms compute what they define, and that they agree with an independent
implementation on the inputs listed. They do not show that the alignments
are biologically right for your data. MSA quality has not been measured
against reference alignments such as BAliBASE.

## Building from source

Needs Rust (`rust-toolchain.toml` pins stable and adds
`wasm32-unknown-unknown`), and for the browser app Node 22, `jq` and
`wasm-bindgen-cli` at the `wasm-bindgen` version in `Cargo.lock`
(`wasm-opt` from binaryen is optional).

```sh
scripts/build-wasm.sh && npm --prefix web ci && npm --prefix web run build   # web/dist/
ALIGNWAVE_WEB_DIST=web/dist cargo build --release -p alignwave-cli           # target/release/alignwave
```

Without the web build, the CLI still aligns, but `alignwave serve` and each
bundle's `viewer.html` show a "web build missing" page. The Python package
builds with maturin ([docs/python.md](docs/python.md)).

| Crate | Purpose |
| --- | --- |
| `crates/alignwave-core` | scoring, kernels, DP engine, tiling, pairwise, MSA, IO, bundle, plots |
| `crates/alignwave-cli` | `alignwave` command-line tool |
| `crates/alignwave-buildinfo` | build-script helper: embeds the web app page and the git hash (CLI, Python) |
| `crates/alignwave-py` | Python bindings (PyO3, maturin, abi3) |
| `crates/alignwave-wasm` | WebAssembly bindings for the browser app's workers |
| `web/` | the browser app (Svelte + TypeScript, built to one `index.html`) |

### Tests

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
maturin develop -m crates/alignwave-py/Cargo.toml && pytest crates/alignwave-py/tests   # in a venv
npm --prefix web run test:e2e   # Playwright, after the web build
bench/compare_cpp.sh            # the C++ comparison of docs/benchmarks.md
```

See [CONTRIBUTING.md](CONTRIBUTING.md) before opening a pull request.

## Releasing

For maintainers. `.github/workflows/release.yml` runs on a pushed `v*` tag:

1. The tag must equal `v<version>` of the workspace (`v0.1.0`), and the
   CHANGELOG heading of that version must carry its date, not
   "unreleased". The section under it becomes the GitHub release notes.
2. Everything is built and checked first: the web app, the CLI for five
   targets, the wheels, the sdist, `cargo publish --dry-run`, and the
   release page opened from `file://` in Chromium and Firefox.
3. Then, in order: crates.io (`alignwave-buildinfo`, then `alignwave-core`,
   then `alignwave-cli`), PyPI (after a reviewer approves the job in the
   `pypi` environment), the GitHub release with every artifact attached,
   and last the GitHub Pages deployment (the `github-pages` environment must
   allow `v*` tags).

A failed step stops every step after it. The crates.io loop does not skip a
crate that is already published, and `cargo publish` fails on a version
that exists, so a rerun after a partial crates.io publish must skip the
crates already published. A push to a `feat/**` branch whose head commit
message contains `[release-dry-run]` builds and checks the same artifacts
and publishes nothing.

## Licence and citation

MIT, see [LICENSE](LICENSE). To cite alignwave, see
[CITATION.cff](CITATION.cff).
