# Python: `import alignwave`

PyO3 bindings to the same Rust core as the CLI, built with maturin as abi3
wheels: one wheel per platform for every CPython ≥ 3.9. NumPy ≥ 2.0 is the
only dependency.

```sh
pip install alignwave          # once it is on PyPI (see the README's install section)
```

## Quick start

```python
import alignwave

a, b = alignwave.read_fasta("tests/data/prot1.fasta")[0], alignwave.read_fasta("tests/data/prot2.fasta")[0]
r = alignwave.align(a, b, mode="global")          # str or Record; matrix and gaps as the CLI
print(r.score, r.stats["identity_pct"])
print(r.aligned_a)
print(r.aligned_b)

H = alignwave.align("GATTACA", "GCATGCU", match=1, mismatch=-1, gap_open=-1, gap_extend=-1).dp()
# float64 NumPy array of shape (m+1, n+1), in score units; -inf where unreachable

recs = [alignwave.read_fasta(f"tests/data/prot{k}.fasta")[0] for k in range(1, 5)]
m = alignwave.msa(recs, seed=42)                  # grid search, UPGMA, all builders, refinement
print(m.chosen_builder, m.sp_score, m.gaps)
print("\n".join(m.rows))
print(m.newick)

alignwave.write_bundle(m, "prot.awb")             # the same .awb the CLI and the browser write
bundle = alignwave.read_bundle("prot.awb")
print(bundle.manifest["seeds"], bundle.files[:5])
```

## API

- `align(a, b, mode="global", matrix=None, gap_open=-5.0, gap_extend=-1.0,
  alphabet=None, playback=False, *, match=None, mismatch=None, tile=256,
  kernel="auto", anchoring="auto", local_hits=1) -> PairwiseResult`.
  `mode` is `global`, `local`, `semiglobal` or `lcs`. `matrix` is a built-in
  name or an NCBI matrix file. `match`/`mismatch` build a simple matrix over
  the residues of the two sequences (not together with `matrix`).
- `PairwiseResult`: `score`, `aligned_a`, `aligned_b`, `mode`, `run_id`,
  `id_a`, `id_b`, `gaps`, `kernel`, `playback`, `start`, `end`, `path`
  (run-length `[(op, n)]`, op `D`/`U`/`L`), `hits`, `stats`, `warnings`,
  `tile_grid`, `dp(layer="H")` (whole matrix, at most `DP_MAX_CELLS` =
  25 000 000 cells) and `dp_tile(ti, tj, layer="H")` (one tile, any size).
  Both recompute from the kept checkpoints (`playback=True`) or from one
  forward pass, cached.
- `msa(seqs, *, alphabet=None, matrix=None, gap_open=None, gap_extend=None,
  ref_gaps=None, tree="upgma", builders=None, refine_rounds=3,
  refine_iters=10, seed=None, tile=64, kernel="auto", playback=False) ->
  MsaResult`. Give both gaps or neither; neither runs the grid search.
  `seed=None` means 42.
- `MsaResult`: `rows`, `ids`, `newick`, `identity` and `distances` (NumPy
  arrays), `chosen_builder`, `builder_scores`, `refine_trace`, `sp_score`,
  `gaps`, `seed`, `kernel`, `consensus`, `conservation`, `steps`, `warnings`.
- `read_fasta(path) -> list[Record]` (plain or gzip), `write_bundle(result,
  path, *, png=False, no_inputs=False)`, `read_bundle(path)` (alias
  `open_bundle`) `-> Bundle` (`manifest`, `warnings`, `files`, `path`,
  `read(name)`), `plots(result, outdir, formats=("pdf", "svg"), png=False)`,
  `library_memory_estimate(n_seqs, total_len, tile=64)`.

Compute calls release the GIL and can be interrupted with Ctrl-C. Every
change made to an input is reported as an `AlignwaveWarning` (Python's
`warnings` module) and recorded in the result's `warnings` and in the
bundle's manifest. Type stubs ship with the package (`py.typed`).

## Wheels and the sdist

The release wheels (manylinux x86_64 and aarch64, macOS x86_64 and arm64,
Windows x86_64) are built by `.github/workflows/release.yml` from the
repository after the web app is built. Each one embeds the app as every
bundle's `viewer.html` and the git commit as the manifest's `git_hash`.

**The sdist.** A wheel built from the sdist (`pip install` on a platform
without a wheel, or `pip install --no-binary alignwave`) embeds the same: the
release copies the built page and the commit hash into the sdist
(`crates/alignwave-buildinfo/bundled/`), and the release job builds a wheel
from the sdist to check both. An sdist made from a checkout without the web
build (`maturin sdist` by hand) has neither; its bundles get the "web build
missing" stub page as `viewer.html` and, built outside a git checkout,
`git_hash: "unknown"`. Alignments, scores and every other bundle file are the
same either way.

## Building from the repository

```sh
python -m venv .venv && . .venv/bin/activate
pip install "maturin>=1.5,<2" numpy pytest
maturin develop -m crates/alignwave-py/Cargo.toml          # debug build into the venv
pytest crates/alignwave-py/tests
maturin build --release -m crates/alignwave-py/Cargo.toml  # wheel in target/wheels
```

To embed the web app as in a release, build it first (see
[browser.md](browser.md)) or set `ALIGNWAVE_WEB_DIST` to an
`alignwave-web-<version>.html`.
