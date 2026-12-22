# alignwave documentation

alignwave does pairwise alignment (global, local, semi-global, LCS) and
progressive multiple sequence alignment in Rust. It has explicit SIMD
kernels (AVX2, NEON, simd128 and a scalar reference) and a tiled
checkpoint-and-recompute DP engine, so the DP matrix of any size can be
replayed. There are three front ends, the CLI, Python and the browser app,
and they write one result bundle format (`.awb`).

| Page | Contents |
|---|---|
| [cli.md](cli.md) | the `alignwave` command: `align`, `msa`, `serve`, `view`, options, input and scoring rules |
| [python.md](python.md) | the Python package: API, wheels, the sdist, building from source |
| [browser.md](browser.md) | the browser app: `alignwave serve`, GitHub Pages, `file://` limited mode, building it |
| [formats.md](formats.md) | every output format, the `.awb` bundle layout and `manifest.json`, the dpbin tile format |
| [benchmarks.md](benchmarks.md) | every performance number, with its command, commit and hardware, and the comparison with the C++ tools |
| [fmindex-choice.md](fmindex-choice.md) | why the seed index is the `fm-index` crate |
| [worker-protocol.md](worker-protocol.md) | messages between the browser page, the orchestrator worker and the tile pool |

The design spec (`superpowers/specs/2026-12-21-alignwave-design.md`) is
the binding description of what alignwave does. The
[README](../README.md) has the install table, the quick start and what the
tests compare against; [CHANGELOG.md](../CHANGELOG.md) lists what each
release contains.
