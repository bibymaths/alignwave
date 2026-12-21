# alignwave
Fast pairwise and multiple sequence alignment in Rust: global, local, LCS and progressive MSA with SIMD (AVX2/NEON/WASM). CLI, Python bindings, and a browser viewer that replays the DP matrix at any size.


## Workspace

| Crate | Purpose |
| --- | --- |
| `crates/alignwave-core` | scoring, kernels, DP engine, IO |
| `crates/alignwave-cli` | `alignwave` command-line tool |
| `crates/alignwave-py` | Python bindings (maturin) |
| `crates/alignwave-wasm` | WebAssembly bindings for the browser app |

## Development

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

See [CONTRIBUTING.md](CONTRIBUTING.md). Licensed under MIT. To cite, see [CITATION.cff](CITATION.cff).
