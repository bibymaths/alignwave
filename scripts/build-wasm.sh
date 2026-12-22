#!/usr/bin/env bash
# Build the browser module: alignwave-wasm in release with the simd128
# kernel, then wasm-bindgen's `web` target into web/src/wasm/ (the Svelte
# app imports it from there; Task 19).
#
# Needs the wasm32-unknown-unknown target and wasm-bindgen-cli at the
# Cargo.lock version of wasm-bindgen (CI installs it the same way). wasm-pack
# is not used. wasm-opt is optional: when it is on PATH the module is also
# optimised with -O3 (keeping the simd128 feature).
set -euo pipefail

root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
out="${1:-$root/web/src/wasm}"
cd "$root"

want=$(cargo metadata --format-version 1 --locked \
  | jq -r '.packages[] | select(.name == "wasm-bindgen") | .version' | sort -u)
have=$(wasm-bindgen --version | awk '{print $2}')
if [ "$want" != "$have" ]; then
  echo "wasm-bindgen-cli $have does not match wasm-bindgen $want in Cargo.lock;" >&2
  echo "install it with: cargo install wasm-bindgen-cli --version $want --locked" >&2
  exit 1
fi

# Build the wasm crate alone: adding -p alignwave-core would unify its
# default (native) features and pull in rayon.
RUSTFLAGS="-C target-feature=+simd128" \
  cargo build --release --target wasm32-unknown-unknown -p alignwave-wasm

wasm="$root/target/wasm32-unknown-unknown/release/alignwave_wasm.wasm"
mkdir -p "$out"
wasm-bindgen --target web --out-dir "$out" "$wasm"

if command -v wasm-opt >/dev/null 2>&1; then
  wasm-opt -O3 --enable-simd --enable-bulk-memory --enable-nontrapping-float-to-int \
    --enable-sign-ext --enable-mutable-globals \
    -o "$out/alignwave_wasm_bg.wasm" "$out/alignwave_wasm_bg.wasm"
fi

ls -l "$out"
