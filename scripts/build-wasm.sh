#!/usr/bin/env bash
# Build the browser module: alignwave-wasm in release with the simd128
# kernel, then wasm-bindgen's `web` target into web/src/wasm/ (the Svelte
# app imports it from there; Task 19).
#
# Needs the wasm32-unknown-unknown target and wasm-bindgen-cli at the
# Cargo.lock version of wasm-bindgen (CI installs it the same way). wasm-pack
# is not used. wasm-opt (binaryen) is optional but recommended: when it is on
# PATH the module is also optimised with -O3 (keeping the simd128 feature);
# without it the script warns and ships wasm-bindgen's output.
#
# The workspace release profile strips symbols (`strip = true`); here the
# wasm build keeps everything but debug info instead, because stripping also
# drops the `target_features` section wasm-bindgen reads to see simd128.
# The name and producers sections are removed by wasm-bindgen.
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
RUSTFLAGS="-C target-feature=+simd128" CARGO_PROFILE_RELEASE_STRIP=debuginfo \
  cargo build --release --target wasm32-unknown-unknown -p alignwave-wasm

wasm="$root/target/wasm32-unknown-unknown/release/alignwave_wasm.wasm"
mkdir -p "$out"
wasm-bindgen --target web --remove-name-section --remove-producers-section \
  --out-dir "$out" "$wasm"

if command -v wasm-opt >/dev/null 2>&1; then
  wasm-opt -O3 --enable-simd --enable-bulk-memory --enable-nontrapping-float-to-int \
    --enable-sign-ext --enable-mutable-globals \
    -o "$out/alignwave_wasm_bg.wasm" "$out/alignwave_wasm_bg.wasm"
else
  echo "warning: wasm-opt (binaryen) not found on PATH; the module is not" >&2
  echo "         optimised with -O3 and is larger than a release build should be" >&2
fi

ls -l "$out"
bg="$out/alignwave_wasm_bg.wasm"
echo "alignwave_wasm_bg.wasm: $(wc -c <"$bg") bytes, $(gzip -9 -c "$bg" | wc -c) gzipped"
