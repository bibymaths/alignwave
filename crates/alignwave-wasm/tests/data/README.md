# alignwave-wasm test fixtures

| File | Contents | Made by |
|---|---|---|
| `pair_global.json`, `pair_local.json`, `pair_semiglobal.json`, `pair_lcs.json` | one tiled DP each (37 x 29, tile 8, BLOSUM62, gaps −5/−1; LCS 0/0): every tile's top/left inputs and bottom/right/best/lod outputs in wavefront order, the summary and the path | `tests/fixtures.rs` (native `run_forward`) |
| `msa_small.json` | four protein sequences and native `run_msa` results (gaps −6/−1, tile 16): progressive alone, and all three builders | `tests/fixtures.rs` (native `run_msa`) |
| `small_a.fasta`, `small_b.fasta` | two short DNA records | by hand |
| `small.awb` | the CLI's bundle of `align global small_a.fasta small_b.fasta --tile 8` | the CLI (below) |

`tests/web.rs` (wasm-bindgen-test, Node) replays them.

## Regenerating

JSON fixtures: `tests/fixtures.rs` fails when a committed file differs from
what the native engine produces now. After an intended engine change:

```sh
ALIGNWAVE_REGEN_FIXTURES=1 cargo test -p alignwave-wasm --test fixtures
```

The bundle, from this directory, with the debug CLI on `PATH` so that the
manifest's `command` starts with `alignwave` and holds no local path:

```sh
cargo build -p alignwave-cli
cd crates/alignwave-wasm/tests/data
rm -f small.awb
PATH="$PWD/../../../../target/debug:$PATH" \
  alignwave align global small_a.fasta small_b.fasta --tile 8 --bundle small.awb -q
```

`*.awb` is ignored by git except here (see `.gitignore`).
