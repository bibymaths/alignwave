"""alignwave: pairwise and multiple sequence alignment.

The Python face of the alignwave Rust library (spec section 10). Scores are
computed in quarter units and reported as floats; every randomised step
takes an explicit seed (default 42) recorded in bundle manifests; every
change made to an input is reported as a warning.

Main entry points:

- ``align(a, b, mode="global", ...)`` -> ``PairwiseResult``
- ``msa(seqs, ...)`` -> ``MsaResult``
- ``read_fasta(path)`` -> ``list[Record]``
- ``write_bundle(result, path)`` / ``read_bundle(path)`` (alias
  ``open_bundle``) -> ``Bundle``
- ``plots(result, outdir, formats=("pdf", "svg"), png=False)``

Compute calls release the GIL and can be interrupted with Ctrl-C.
"""

from ._alignwave import (
    DP_MAX_CELLS,
    SCORE_SCALE,
    AlignwaveWarning,
    Bundle,
    MsaResult,
    PairwiseResult,
    Record,
    __version__,
    align,
    library_memory_estimate,
    msa,
    plots,
    read_bundle,
    read_fasta,
    write_bundle,
)

#: Alias of :func:`read_bundle` (the plan's name; spec section 10 says
#: ``read_bundle``).
open_bundle = read_bundle

__all__ = [
    "DP_MAX_CELLS",
    "SCORE_SCALE",
    "AlignwaveWarning",
    "Bundle",
    "MsaResult",
    "PairwiseResult",
    "Record",
    "__version__",
    "align",
    "library_memory_estimate",
    "msa",
    "open_bundle",
    "plots",
    "read_bundle",
    "read_fasta",
    "write_bundle",
]
