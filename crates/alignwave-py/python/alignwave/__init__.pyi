"""Type stubs for alignwave (the native module ``alignwave._alignwave``)."""

import os
from typing import Any, Dict, List, Literal, Optional, Sequence, Tuple, Union

import numpy as np
import numpy.typing as npt

__version__: str
#: Internal score units per reported point (scores are quarter units).
SCORE_SCALE: int
#: Largest ``(m + 1) * (n + 1)`` that ``PairwiseResult.dp()`` returns whole.
DP_MAX_CELLS: int

_Path = Union[str, "os.PathLike[str]"]
_Mode = Literal["global", "local", "semiglobal", "lcs"]
_Layer = Literal["H", "E", "F"]
_Warning = Dict[str, str]

class AlignwaveWarning(UserWarning):
    """An input was changed (case folded, gaps removed, characters mapped,
    ids renamed)."""

class Record:
    """A FASTA record. ``Record(id, seq, description="")`` makes one; its
    sequence is checked and normalised like a FASTA record when used."""

    def __init__(self, id: str, seq: str, description: str = "") -> None: ...
    @property
    def id(self) -> str: ...
    @property
    def seq(self) -> str: ...
    @property
    def description(self) -> str: ...
    @property
    def original_header(self) -> str: ...
    @property
    def source_file(self) -> str: ...
    def __len__(self) -> int: ...

_Seq = Union[str, Record]

class PairwiseResult:
    @property
    def score(self) -> float: ...
    @property
    def aligned_a(self) -> str: ...
    @property
    def aligned_b(self) -> str: ...
    @property
    def mode(self) -> _Mode: ...
    @property
    def run_id(self) -> str: ...
    @property
    def id_a(self) -> str: ...
    @property
    def id_b(self) -> str: ...
    @property
    def gaps(self) -> Tuple[float, float]:
        """``(open, extend)`` that ran."""
    @property
    def kernel(self) -> str: ...
    @property
    def playback(self) -> bool: ...
    @property
    def start(self) -> Tuple[int, int]: ...
    @property
    def end(self) -> Tuple[int, int]: ...
    @property
    def path(self) -> List[Tuple[str, int]]:
        """Run-length ops: ``D`` diagonal, ``U`` residue of a vs gap,
        ``L`` gap vs residue of b."""
    @property
    def hits(self) -> List[Dict[str, Any]]:
        """Extra local hits (``local_hits > 1``): ``start``, ``end``, ``path``."""
    @property
    def stats(self) -> Dict[str, Union[int, float]]:
        """``length``, ``identities``, ``similarities``, ``gaps``,
        ``gap_opens``, ``identity_pct``, ``similarity_pct``."""
    @property
    def warnings(self) -> List[_Warning]: ...
    @property
    def tile_grid(self) -> Optional[Dict[str, int]]:
        """``m``, ``n``, ``tile``, ``tiles_r``, ``tiles_c``; ``None`` when anchored."""
    def dp(self, layer: _Layer = "H") -> npt.NDArray[np.float64]:
        """The whole DP layer, shape ``(m + 1, n + 1)`` (at most
        ``DP_MAX_CELLS`` cells, otherwise ``ValueError``: use ``dp_tile``)."""
    def dp_tile(self, ti: int, tj: int, layer: _Layer = "H") -> npt.NDArray[np.float64]:
        """Tile ``(ti, tj)``: DP rows ``1 + ti*tile ..`` and columns
        ``1 + tj*tile ..``."""

class MsaResult:
    @property
    def rows(self) -> List[str]: ...
    @property
    def ids(self) -> List[str]: ...
    @property
    def newick(self) -> str: ...
    @property
    def identity(self) -> npt.NDArray[np.float64]: ...
    @property
    def distances(self) -> npt.NDArray[np.float64]: ...
    @property
    def chosen_builder(self) -> Literal["progressive", "fft", "library"]: ...
    @property
    def builder_scores(self) -> List[Tuple[str, float]]: ...
    @property
    def refine_trace(self) -> List[float]: ...
    @property
    def sp_score(self) -> Optional[float]: ...
    @property
    def gaps(self) -> Tuple[float, float]: ...
    @property
    def seed(self) -> int: ...
    @property
    def kernel(self) -> str: ...
    @property
    def consensus(self) -> str: ...
    @property
    def conservation(self) -> List[Tuple[float, float]]: ...
    @property
    def steps(self) -> List[Dict[str, Any]]: ...
    @property
    def warnings(self) -> List[_Warning]: ...

class Bundle:
    @property
    def manifest(self) -> Dict[str, Any]: ...
    @property
    def warnings(self) -> List[Dict[str, str]]: ...
    @property
    def files(self) -> List[str]: ...
    @property
    def path(self) -> str: ...
    def read(self, name: str) -> bytes: ...
    def __contains__(self, name: str) -> bool: ...

def align(
    a: _Seq,
    b: _Seq,
    mode: _Mode = "global",
    matrix: Optional[str] = None,
    gap_open: float = -5.0,
    gap_extend: float = -1.0,
    alphabet: Optional[Literal["dna", "rna", "protein"]] = None,
    playback: bool = False,
    *,
    match: Optional[float] = None,
    mismatch: Optional[float] = None,
    tile: int = 256,
    kernel: str = "auto",
    anchoring: Literal["auto", "off", "force"] = "auto",
    local_hits: int = 1,
) -> PairwiseResult: ...
def msa(
    seqs: Sequence[_Seq],
    *,
    alphabet: Optional[Literal["dna", "rna", "protein"]] = None,
    matrix: Optional[str] = None,
    gap_open: Optional[float] = None,
    gap_extend: Optional[float] = None,
    ref_gaps: Optional[Tuple[float, float]] = None,
    tree: Literal["upgma", "nj"] = "upgma",
    builders: Optional[Sequence[Literal["progressive", "fft", "library"]]] = None,
    refine_rounds: int = 3,
    refine_iters: int = 10,
    seed: Optional[int] = None,
    tile: int = 64,
    kernel: str = "auto",
    playback: bool = False,
) -> MsaResult: ...
def read_fasta(path: _Path) -> List[Record]: ...
def write_bundle(
    result: Union[PairwiseResult, MsaResult],
    path: _Path,
    *,
    png: bool = False,
    no_inputs: bool = False,
) -> None: ...
def read_bundle(path: _Path) -> Bundle: ...
def open_bundle(path: _Path) -> Bundle: ...
def plots(
    result: Union[PairwiseResult, MsaResult],
    outdir: _Path,
    formats: Sequence[Literal["pdf", "svg", "png"]] = ("pdf", "svg"),
    png: bool = False,
) -> List[str]: ...
def library_memory_estimate(n_seqs: int, total_len: int, tile: int = 64) -> int: ...
