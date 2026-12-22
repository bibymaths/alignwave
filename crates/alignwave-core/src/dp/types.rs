//! DP types shared by the reference, the kernels and the tiled engine.

use crate::GapModel;

/// "Minus infinity" for the E/F layers. `i32::MIN / 4` leaves headroom so
/// that adding a gap penalty or a matrix score never wraps; every addition
/// goes through [`super::tiebreak::sat_add`], which clamps at `NEG_INF`.
pub const NEG_INF: i32 = i32::MIN / 4;

/// Side length cap of the LOD grid (`min(LOD_MAX, h) x min(LOD_MAX, w)`);
/// shared by the kernels and the dpbin format.
pub const LOD_MAX: usize = 16;

/// Alignment mode.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Mode {
    /// Needleman–Wunsch (Gotoh): end-to-end on both sequences.
    Global,
    /// Smith–Waterman (Gotoh): H is clamped at 0.
    Local,
    /// Free leading and trailing gaps on both sequences.
    SemiGlobal,
    /// Longest common subsequence: use [`super::LcsScorer`] and
    /// `GapModel { open: 0, extend: 0 }`. Diag is taken only on a match.
    Lcs,
}

impl Mode {
    /// Lower-case name: `"global"`, `"local"`, `"semiglobal"` or `"lcs"`.
    pub fn name(self) -> &'static str {
        match self {
            Mode::Global => "global",
            Mode::Local => "local",
            Mode::SemiGlobal => "semiglobal",
            Mode::Lcs => "lcs",
        }
    }
}

/// One alignment column.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Op {
    /// Consumes one residue of `a` and one of `b`.
    Diag,
    /// Consumes `a` only (gap in `b`, F layer).
    Up,
    /// Consumes `b` only (gap in `a`, E layer).
    Left,
}

/// H/E/F values along a tile edge.
///
/// A top boundary has length `w + 1`: index 0 is the corner (row `r0 - 1`,
/// col `c0 - 1`), index `k` is col `c0 - 1 + k`. A left boundary has length
/// `h` (rows `r0..r1` at col `c0 - 1`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Boundary {
    pub h: Vec<i32>,
    pub e: Vec<i32>,
    pub f: Vec<i32>,
}

impl Boundary {
    /// A boundary of `len` cells, all set to `(h, e, f)`.
    pub fn filled(len: usize, h: i32, e: i32, f: i32) -> Boundary {
        Boundary {
            h: vec![h; len],
            e: vec![e; len],
            f: vec![f; len],
        }
    }

    pub fn len(&self) -> usize {
        self.h.len()
    }

    pub fn is_empty(&self) -> bool {
        self.h.is_empty()
    }
}

/// A tile: half-open DP-cell ranges `r0..r1` (within `1..=m`) and `c0..c1`
/// (within `1..=n`). `ti`, `tj` are the tile's grid indices.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct TileCoords {
    pub ti: usize,
    pub tj: usize,
    pub r0: usize,
    pub r1: usize,
    pub c0: usize,
    pub c1: usize,
}

impl TileCoords {
    /// Number of rows.
    pub fn height(&self) -> usize {
        self.r1 - self.r0
    }

    /// Number of columns.
    pub fn width(&self) -> usize {
        self.c1 - self.c0
    }
}

/// Output of filling one tile.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TileResult {
    /// Last row, length `w + 1`. Index 0 is `left[h - 1]` (col `c0 - 1`), so
    /// this is directly the top boundary of the tile below.
    pub bottom: Boundary,
    /// Last column, length `h`: the left boundary of the tile to the right.
    pub right: Boundary,
    /// Max H in the tile as `(score, i, j)` in global DP coordinates, ties
    /// to the smallest `(i, j)` (see [`super::tiebreak::better_end`]).
    pub best: (i32, usize, usize),
    /// Row-major `min(LOD_MAX, h) x min(LOD_MAX, w)` grid of max H. Local row `r` goes
    /// to bin `r * gh / h`, local col `c` to bin `c * gw / w`.
    pub lod: Vec<i32>,
}

/// All H/E/F cells of a tile, row-major `(r1 - r0) x (c1 - c0)`.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct TileCells {
    pub coords: TileCoords,
    pub h: Vec<i32>,
    pub e: Vec<i32>,
    pub f: Vec<i32>,
}

/// Exact cost of a gap of `len >= 1` residues, `open + (len - 1) * extend`,
/// unclamped (the anchored path sums its parts in `i64`).
pub(crate) fn gap_cost_i64(gaps: GapModel, len: usize) -> i64 {
    debug_assert!(len >= 1);
    gaps.open as i64 + (len as i64 - 1) * gaps.extend as i64
}

/// Cost of a gap of `len >= 1` residues, `open + (len - 1) * extend`,
/// clamped at `NEG_INF`. Equal to repeated [`super::tiebreak::sat_add`].
pub(crate) fn gap_cost(gaps: GapModel, len: usize) -> i32 {
    debug_assert!(len >= 1);
    let v = gaps.open as i64 + (len as i64 - 1) * gaps.extend as i64;
    v.max(NEG_INF as i64) as i32
}

/// Row 0 of the DP over cols `c0 - 1 .. c1` (length `c1 - c0 + 1`, index 0
/// is col `c0 - 1`). `c0 >= 1`.
///
/// Global/Lcs: `H[0][0] = 0`; for `j >= 1`, `H = E = open + (j-1)*extend`.
/// Local/SemiGlobal: `H = 0`. `F` is always `NEG_INF`, and so is `E` at col 0
/// and everywhere in Local/SemiGlobal.
pub fn initial_top(mode: Mode, gaps: GapModel, c0: usize, c1: usize) -> Boundary {
    assert!(
        c0 >= 1 && c1 >= c0,
        "initial_top: bad column range {c0}..{c1}"
    );
    edge(mode, gaps, c0 - 1, c1, true)
}

/// Col 0 of the DP over rows `r0 .. r1` (length `r1 - r0`). `r0 >= 1`.
///
/// Global/Lcs: `H = F = open + (i-1)*extend`, `E = NEG_INF`.
/// Local/SemiGlobal: `H = 0`, `E = F = NEG_INF`.
pub fn initial_left(mode: Mode, gaps: GapModel, r0: usize, r1: usize) -> Boundary {
    assert!(
        r0 >= 1 && r1 >= r0,
        "initial_left: bad row range {r0}..{r1}"
    );
    edge(mode, gaps, r0, r1, false)
}

fn edge(mode: Mode, gaps: GapModel, k0: usize, k1: usize, top: bool) -> Boundary {
    let len = k1 - k0;
    let mut b = Boundary::filled(len, 0, NEG_INF, NEG_INF);
    if matches!(mode, Mode::Global | Mode::Lcs) {
        for (x, k) in (k0..k1).enumerate() {
            if k == 0 {
                continue;
            }
            let v = gap_cost(gaps, k);
            b.h[x] = v;
            if top {
                b.e[x] = v;
            } else {
                b.f[x] = v;
            }
        }
    }
    b
}
