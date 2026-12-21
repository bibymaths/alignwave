# Contributing

Thanks for your interest in alignwave.

## Setup

Install the stable Rust toolchain (`rust-toolchain.toml` pins the channel and
adds the `wasm32-unknown-unknown` target).

## Before opening a pull request

```sh
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
RUSTFLAGS="-C target-feature=+simd128" cargo build -p alignwave-core -p alignwave-wasm --target wasm32-unknown-unknown
```

## Guidelines

- Write a failing test first, then the implementation.
- A tiled result must equal the untiled result exactly (score, path, tie-breaking).
- Never alter user input silently; emit a `Warning` for every change.
- Performance claims need a benchmark run with the hardware stated.
- Use conventional commit prefixes (`feat:`, `fix:`, `docs:`, `chore:`, `test:`).

## Reporting issues

Open an issue with the command you ran, the input (or a minimal reproducer) and
the output you expected.
