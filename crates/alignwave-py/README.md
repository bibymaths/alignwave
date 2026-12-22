# alignwave

Fast pairwise and multiple sequence alignment for Python, from the Rust
library of [alignwave](https://github.com/bibymaths/alignwave): global, local,
semi-global and LCS alignment with affine gaps, progressive MSA with a
gap-penalty grid search, SIMD kernels, DP matrices as NumPy arrays, and `.awb`
result bundles that the CLI and the browser app also read.

```sh
pip install alignwave      # abi3 wheels for CPython >= 3.9; needs numpy >= 2.0
```

```python
import alignwave

r = alignwave.align("GATTACA", "GCATGCU", mode="global", match=1, mismatch=-1, gap_open=-1, gap_extend=-1)
print(r.score, r.aligned_a, r.aligned_b)
H = r.dp()                        # NumPy (m+1) x (n+1) DP matrix

recs = alignwave.read_fasta("proteins.fasta")
m = alignwave.msa(recs, seed=42)  # grid search, guide tree, builders, refinement
print(m.chosen_builder, m.sp_score, m.gaps)
print("\n".join(m.rows))
alignwave.write_bundle(m, "msa.awb")
```

The GIL is released while aligning, and Ctrl-C interrupts a long run. API
reference: [docs/python.md](https://github.com/bibymaths/alignwave/blob/main/docs/python.md).

Licence: MIT.
