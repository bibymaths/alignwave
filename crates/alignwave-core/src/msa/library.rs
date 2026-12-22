//! The consistency library of [`super::Builder::Library`].
//!
//! **Primary library** (upstream SequenceMSAligner `buildPairLib`,
//! `src/main.cpp` at c56be4d, lines 1607–1635): for every pair of inputs
//! `i < k`, the global alignment of `i` with `k` ([`crate::align()`],
//! [`Mode::Global`], the build's matrix and gaps, linear-space without
//! checkpoints, anchoring off), and the set of residue pairs `(x, y)`
//! (ungapped positions) it aligns in one column. Upstream keeps a set, so
//! every primary pair has weight `W(i:x, k:y) = 1`.
//!
//! **Extension** (T-Coffee's library extension; Notredame, Higgins &
//! Heringa 2000): `W'(i:x, k:y) = W(i:x, k:y) + Σ_j min(W(i:x, j:z),
//! W(j:z, k:y))` over the other inputs `j` and their residues `z`. With unit
//! weights, and each primary library a matching, this is 1 for a direct
//! pair plus 1 per intermediate sequence `j` through which `x` and `y` are
//! aligned (`x ~ z` in `i`–`j` and `z ~ y` in `j`–`k`).
//!
//! **Bonus**: merging profile `A` (rows from inputs `I`) with `B` (inputs
//! `K`), cell `(c, d)` gets the mean, over the `|I| · |K|` row pairs, of
//! `W'` of the residues the two rows hold in columns `c` and `d` (0 where
//! either is a gap), converted to quarter units with scale factor
//! [`crate::SCALE`]: one library weight unit is worth one reported score
//! unit, the size of a small substitution score. In quarter units the bonus
//! is `SCALE · Σ W' / (|I| · |K|)`, rounded half away from zero, the rule of
//! [`super::ProfileScorer`] (computed exactly in integers). The cell score
//! is the profile score plus this bonus.
//!
//! Upstream's `merge_profiles_le` (lines 1888–1906) receives the library
//! and both groups' input indices (bookkept as `build_profile_le` and
//! `LENode` do, lines 1915–1979: the left group's indices, then the
//! right's) but does not use them yet ("Reserved for future LE-aware column
//! scoring"; it aligns consensus sequences with plain NW). This module
//! follows its interface and index bookkeeping and supplies the T-Coffee
//! weighting the brief asks for.

use super::profile::div_round;
use super::{Msa, ProfileScorer, GAP};
use crate::progress::{NoProgress, ProgressEvent, ProgressSink};
use crate::{
    align, AnchorPolicy, CellScorer, CheckpointStore, GapModel, KernelKind, MemStore, Mode,
    PairwiseOptions, Result, SeqRecord, SubstMatrix, SCALE,
};

/// Progress stage id of the primary library's pairwise alignments.
pub const STAGE_LIBRARY_PAIRS: &str = "msa.library.pairs";

/// Default memory budget of the Library builder: 1 GiB
/// (`1 << 30` bytes), what a browser tab can usually spend on one worker
/// (a wasm32 heap is capped at 4 GiB, and tabs are often killed well
/// before that). The web app compares [`library_memory_estimate`] with it
/// ([`library_recommended`]) to warn and leave the Library builder out by
/// default.
pub const LIBRARY_DEFAULT_MAX_BYTES: u64 = 1 << 30;

/// Fixed part of [`library_memory_estimate`]: 4 MiB.
const LIBRARY_BASE_BYTES: u64 = 4 << 20;

/// Upper bound on the peak heap bytes of [`super::Builder::Library`]
/// ([`super::build`]) on `n_seqs` sequences of `total_len` residues in
/// all:
///
/// `4 MiB + (n − 1) · total_len · (48 + 10 · (n − 1))` bytes,
///
/// saturating at `u64::MAX`; 4 MiB for `n_seqs < 2`.
///
/// The library holds, per pair of inputs, the residue map of their
/// alignment and the extended weights of every residue: about `36 ·
/// (n − 1) · total_len` bytes when the inputs are related (each residue
/// has about one extended partner), and more, growing with `n`, when they
/// are unrelated (up to `n − 1` distinct partners per residue). The
/// constants are fitted to the peaks measured with
/// `examples/library_mem.rs` (docs/benchmarks.md, "Library builder
/// memory", n = 4 … 256, 300 residues each): per `(n − 1) · total_len`,
/// related families peak at 36.2 bytes from n = 16 on (52–137 below,
/// where fixed costs dominate) and unrelated random sequences at 74–603,
/// rising with `n`. The bound is 1.58× the largest measured peak at
/// n = 32 (random), 2–4.3× at the other n ≥ 16 and 5–9× below.
/// Measured single-threaded (as in the browser); with feature `native`
/// the pairwise alignments run in parallel and add per-thread working
/// memory.
pub fn library_memory_estimate(n_seqs: usize, total_len: usize) -> u64 {
    if n_seqs < 2 {
        return LIBRARY_BASE_BYTES;
    }
    let k = (n_seqs - 1) as u128;
    let per = 48 + 10 * k;
    let bytes = (LIBRARY_BASE_BYTES as u128)
        .saturating_add(k.saturating_mul(total_len as u128).saturating_mul(per));
    u64::try_from(bytes).unwrap_or(u64::MAX)
}

/// Whether the Library builder is expected to fit the default budget:
/// [`library_memory_estimate`] of `seqs` (their count and total length) is
/// at most [`LIBRARY_DEFAULT_MAX_BYTES`].
pub fn library_recommended(seqs: &[SeqRecord]) -> bool {
    let total = seqs
        .iter()
        .fold(0usize, |t, s| t.saturating_add(s.seq.len()));
    library_memory_estimate(seqs.len(), total) <= LIBRARY_DEFAULT_MAX_BYTES
}

/// Extended library: for each pair `i < k` and each position `x` of `i`,
/// the `(y, W')` entries with `y` a position of `k`.
pub(crate) struct PairLibrary {
    n: usize,
    ext: Vec<Vec<Vec<(u32, u32)>>>,
}

/// Per DP row (column of `A`), the non-zero bonuses `(column of B, quarter
/// units)`, sorted by column.
pub(crate) type RowBonus = Vec<Vec<(usize, i32)>>;

impl PairLibrary {
    fn pair_index(&self, i: usize, k: usize) -> usize {
        debug_assert!(i < k && k < self.n);
        i * self.n + k
    }

    /// Primary library by pairwise global alignment, then the extension.
    ///
    /// The pairs run in parallel under feature `native` (results are
    /// collected in pair order, so the library is identical either way).
    pub(crate) fn build(
        seqs: &[SeqRecord],
        m: &SubstMatrix,
        g: GapModel,
        progress: &dyn ProgressSink,
    ) -> Result<PairLibrary> {
        let n = seqs.len();
        let opts = PairwiseOptions {
            mode: Mode::Global,
            matrix: m.clone(),
            gaps: g,
            tile: 256,
            kernel: KernelKind::Auto,
            playback: false,
            anchoring: AnchorPolicy::Off,
            local_hits: 1,
        };
        let pairs: Vec<(usize, usize)> = (0..n)
            .flat_map(|i| (i + 1..n).map(move |k| (i, k)))
            .collect();
        progress.event(ProgressEvent::StageStart {
            id: STAGE_LIBRARY_PAIRS.into(),
            label: "consistency library".into(),
            total: pairs.len() as u64,
        });
        // map[x] = Some(y): residue x of i is aligned with residue y of k.
        let one = |&(i, k): &(usize, usize)| -> Result<Vec<Option<u32>>> {
            let r = primary(&seqs[i], &seqs[k], &opts);
            progress.event(ProgressEvent::Advance {
                id: STAGE_LIBRARY_PAIRS.into(),
                n: 1,
            });
            r
        };
        #[cfg(feature = "native")]
        let maps: Vec<Vec<Option<u32>>> = {
            use rayon::prelude::*;
            pairs.par_iter().map(one).collect::<Result<_>>()?
        };
        #[cfg(not(feature = "native"))]
        let maps: Vec<Vec<Option<u32>>> = pairs.iter().map(one).collect::<Result<_>>()?;
        progress.event(ProgressEvent::StageEnd {
            id: STAGE_LIBRARY_PAIRS.into(),
        });

        // Direct maps for every ordered pair.
        let mut direct: Vec<Vec<Option<u32>>> = vec![Vec::new(); n * n];
        for (&(i, k), fwd) in pairs.iter().zip(maps) {
            let mut back = vec![None; seqs[k].seq.len()];
            for (x, y) in fwd.iter().enumerate() {
                if let Some(y) = *y {
                    back[y as usize] = Some(x as u32);
                }
            }
            direct[i * n + k] = fwd;
            direct[k * n + i] = back;
        }
        let mut ext = vec![Vec::new(); n * n];
        for &(i, k) in &pairs {
            ext[i * n + k] = (0..seqs[i].seq.len())
                .map(|x| {
                    let mut e: Vec<(u32, u32)> = Vec::new();
                    let mut add = |y: u32| match e.iter_mut().find(|(yy, _)| *yy == y) {
                        Some(entry) => entry.1 += 1,
                        None => e.push((y, 1)),
                    };
                    if let Some(y) = direct[i * n + k][x] {
                        add(y);
                    }
                    for j in (0..n).filter(|&j| j != i && j != k) {
                        if let Some(z) = direct[i * n + j][x] {
                            if let Some(y) = direct[j * n + k][z as usize] {
                                add(y);
                            }
                        }
                    }
                    e.sort_unstable();
                    e
                })
                .collect();
        }
        Ok(PairLibrary { n, ext })
    }

    /// Bonus rows for merging `a` (rows from inputs `ta`) with `b` (inputs
    /// `tb`); see the module docs.
    pub(crate) fn bonus(&self, a: &Msa, ta: &[usize], b: &Msa, tb: &[usize]) -> RowBonus {
        let cols_of = |row: &[u8]| -> Vec<usize> {
            row.iter()
                .enumerate()
                .filter(|(_, &c)| c != GAP)
                .map(|(c, _)| c)
                .collect()
        };
        let pa: Vec<Vec<usize>> = a.rows.iter().map(|r| cols_of(r)).collect();
        let pb: Vec<Vec<usize>> = b.rows.iter().map(|r| cols_of(r)).collect();
        let mut sums: Vec<Vec<(usize, i64)>> = vec![Vec::new(); a.len()];
        for (ra, &i) in ta.iter().enumerate() {
            for (rb, &k) in tb.iter().enumerate() {
                // Entries (x of the lower input, y of the higher one).
                let (lo, hi, swap) = if i < k { (i, k, false) } else { (k, i, true) };
                for (x, entries) in self.ext[self.pair_index(lo, hi)].iter().enumerate() {
                    for &(y, w) in entries {
                        let (pos_a, pos_b) = if swap {
                            (y as usize, x)
                        } else {
                            (x, y as usize)
                        };
                        sums[pa[ra][pos_a]].push((pb[rb][pos_b], w as i64));
                    }
                }
            }
        }
        let pairs = (ta.len() * tb.len()).max(1) as i64;
        sums.into_iter()
            .map(|mut row| {
                row.sort_unstable_by_key(|&(c, _)| c);
                let mut out: Vec<(usize, i32)> = Vec::new();
                let mut k = 0;
                while k < row.len() {
                    let c = row[k].0;
                    let mut s = 0i64;
                    while k < row.len() && row[k].0 == c {
                        s += row[k].1;
                        k += 1;
                    }
                    let q = div_round(SCALE as i64 * s, pairs);
                    if q != 0 {
                        out.push((c, q));
                    }
                }
                out
            })
            .collect()
    }
}

/// Primary library of one pair: for each residue of `a`, the residue of `b`
/// it is aligned with (upstream lines 1618–1631). Empty sequences align
/// with nothing.
fn primary(a: &SeqRecord, b: &SeqRecord, opts: &PairwiseOptions) -> Result<Vec<Option<u32>>> {
    let mut map = vec![None; a.seq.len()];
    if a.seq.is_empty() || b.seq.is_empty() {
        return Ok(map);
    }
    // Global with playback off runs linear-space Hirschberg and never asks
    // for a store.
    let store_for = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let r = align(a, b, opts, &store_for, &NoProgress)?;
    let (mut x, mut y) = (0u32, 0u32);
    for (&ca, &cb) in r.aligned_a.iter().zip(&r.aligned_b) {
        let (ga, gb) = (ca == GAP, cb == GAP);
        if !ga && !gb {
            map[x as usize] = Some(y);
        }
        x += !ga as u32;
        y += !gb as u32;
    }
    Ok(map)
}

/// [`ProfileScorer`] plus the library bonus.
pub(crate) struct BonusScorer<'a> {
    inner: ProfileScorer<'a>,
    rows: RowBonus,
}

impl<'a> BonusScorer<'a> {
    pub(crate) fn new(inner: ProfileScorer<'a>, rows: RowBonus) -> BonusScorer<'a> {
        debug_assert_eq!(rows.len(), inner.rows());
        BonusScorer { inner, rows }
    }
}

impl CellScorer for BonusScorer<'_> {
    fn rows(&self) -> usize {
        self.inner.rows()
    }
    fn cols(&self) -> usize {
        self.inner.cols()
    }
    fn fill_row(&self, i: usize, j0: usize, out: &mut [i32]) {
        self.inner.fill_row(i, j0, out);
        let row = &self.rows[i];
        let start = row.partition_point(|&(c, _)| c < j0);
        for &(c, b) in &row[start..] {
            if c >= j0 + out.len() {
                break;
            }
            out[c - j0] += b;
        }
    }
    fn is_match(&self, i: usize, j: usize) -> bool {
        self.inner.is_match(i, j)
    }
}
