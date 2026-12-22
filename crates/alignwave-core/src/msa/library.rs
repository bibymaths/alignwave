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
    AnchorPolicy, CellScorer, CheckpointStore, GapModel, KernelKind, MemStore, Mode,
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

/// Safety margin of [`library_memory_estimate`] over the expected-case
/// model [`library_memory_expected`]: 2.
pub const LIBRARY_ESTIMATE_MARGIN: u64 = 2;

/// Fixed part of [`library_memory_worst_case`]: 4 MiB.
const LIBRARY_BASE_BYTES: u128 = 4 << 20;

/// Fixed part of [`library_memory_expected`] (fitted): 75 000 bytes.
const EXPECTED_BASE_BYTES: f64 = 75_000.0;

/// Upper bound on the heap bytes of one `m x n` merge's private
/// [`MemStore`] at tile side `tile` (a merge keeps every tile's
/// [`TileResult`](crate::TileResult) until it ends), derived from the dp
/// types, not measured:
///
/// - tiles: `ceil(m / tile) · ceil(n / tile)`, each counted as a full
///   `tile x tile` tile;
/// - per tile, heap: the bottom boundary (`tile + 1` cells) and the right
///   boundary (`tile` cells), each three `i32` vectors (H, E, F), and the
///   `min(LOD_MAX, tile)²` `i32` LOD grid: `12 (tile + 1) + 12 tile +
///   4 min(16, tile)²` bytes;
/// - per tile, the store's hash map: `4 · (size_of::<((usize, usize),
///   TileResult)>() + 1)` (a hashbrown table at most 16/7 full buckets per
///   entry, plus the old table while it grows, rounded up to 4);
/// - the forward pass's wavefront, whose results are alive next to their
///   stored copies: `min(ceil(m / tile), ceil(n / tile))` more tiles' heap.
///
/// 0 when `m == 0`, `n == 0` or `tile == 0`. Saturates at `u64::MAX`.
pub fn merge_store_bytes(m: usize, n: usize, tile: usize) -> u64 {
    u64::try_from(store_bytes(m as u128, n as u128, tile as u128, 4)).unwrap_or(u64::MAX)
}

/// [`merge_store_bytes`] with `entries` hash-map slots per tile (4: the
/// bound; 2: the expected case, a table about 8/7 full plus growth).
fn store_bytes(m: u128, n: u128, t: u128, entries: u128) -> u128 {
    if m == 0 || n == 0 || t == 0 {
        return 0;
    }
    let (tr, tc) = (m.div_ceil(t), n.div_ceil(t));
    let lod = t.min(crate::dp::types::LOD_MAX as u128);
    let heap = 12 * (t + 1) + 12 * t + 4 * lod * lod;
    let entry = std::mem::size_of::<((usize, usize), crate::TileResult)>() as u128 + 1;
    let tiles = tr.saturating_mul(tc);
    tiles
        .saturating_mul(heap + entries * entry)
        .saturating_add(tr.min(tc).saturating_mul(heap))
}

/// Expected peak heap bytes of [`super::Builder::Library`]
/// ([`super::build`]) on `n_seqs` sequences of `total_len` residues in
/// all, merge tile side `tile`, one thread: a model fitted to the peaks
/// measured with `examples/library_mem.rs` (docs/benchmarks.md, "Library
/// builder memory"), not a bound. With `n = n_seqs`, `k = n − 1`,
/// `T = total_len`, `L = T / n` (the mean length):
///
/// `75 000 + 170 T + 7.5 n² L · k κ / (k + κ) + S(⌈L⌉, ⌈L⌉, tile)`,
/// `κ = 1.9 L^0.75`,
///
/// where the third term is the consistency library (each residue gains up
/// to `k` extended partners per other sequence; the fit's `k κ / (k + κ)`
/// saturates toward `κ` partners for many sequences) and `S` is the
/// largest merge's checkpoint store, [`merge_store_bytes`] with two hash
/// map slots per tile instead of four, for a merge of two profiles of the
/// mean length. Fitted to the unrelated (`random`) sets, the larger peak
/// at every count, and the long sets: within 0.85–1.20× of each measured
/// peak (docs/benchmarks.md). Related sequences (`family`) need less.
///
/// Assumes sequences of similar length (a merge of one long sequence with
/// a profile of short ones is larger than `S`) and native 64-bit sizes
/// (wasm32's are smaller). 75 000 for `n_seqs < 2`. Saturates at
/// `u64::MAX`.
pub fn library_memory_expected(n_seqs: usize, total_len: usize, tile: usize) -> u64 {
    if n_seqs < 2 {
        return EXPECTED_BASE_BYTES as u64;
    }
    let (n, t) = (n_seqs as f64, total_len as f64);
    let k = n - 1.0;
    let len = t / n;
    // L^0.75 as sqrt(L sqrt(L)): sqrt is correctly rounded everywhere, so
    // native and wasm agree to the byte.
    let kappa = 1.9 * (len * len.sqrt()).sqrt();
    let library = if kappa > 0.0 {
        7.5 * n * n * len * k * kappa / (k + kappa)
    } else {
        0.0
    };
    let side = total_len.div_ceil(n_seqs) as u128;
    let store = store_bytes(side, side, tile as u128, 2) as f64;
    // `as` saturates (and maps NaN to 0, which cannot occur here)
    (EXPECTED_BASE_BYTES + 170.0 * t + library + store) as u64
}

/// Estimated peak heap bytes of [`super::Builder::Library`]: the
/// expected-case model [`library_memory_expected`] times
/// [`LIBRARY_ESTIMATE_MARGIN`] (2), but never above the derived bound
/// [`library_memory_worst_case`] (which is the smaller of the two for a
/// few long sequences). This is the threshold's input
/// ([`library_recommended`]). Every measured peak in docs/benchmarks.md is
/// below it. Saturates at `u64::MAX`.
pub fn library_memory_estimate(n_seqs: usize, total_len: usize, tile: usize) -> u64 {
    library_memory_expected(n_seqs, total_len, tile)
        .saturating_mul(LIBRARY_ESTIMATE_MARGIN)
        .min(library_memory_worst_case(n_seqs, total_len, tile))
}

/// Upper bound on the peak heap bytes of [`super::Builder::Library`]
/// ([`super::build`]) on `n_seqs` sequences of `total_len` residues in
/// all, with merge tile side `tile` ([`super::MsaDp::tile`], default
/// [`super::MSA_TILE`]), one thread. With `n = n_seqs`, `k = n − 1`,
/// `T = total_len`:
///
/// `4 MiB + 32 tile² + (1200 + 10 n) T + 48 n² + k T (64 + 80 k)
///  + merge_store_bytes(ceil(T / 2), ceil(T / 2), tile)`,
///
/// saturating at `u64::MAX`; 4 MiB for `n_seqs < 2`. Each term is a worst
/// case derived from the data structures, not a fit:
///
/// - `k T (64 + 80 k)`, the consistency library. `Σ` over pairs `i < k`
///   of `len(i)` is at most `k T` residue slots. Per slot: the two
///   directed residue maps (`Option<u32>`, 8 bytes each way); the
///   extended entry list, a `Vec<(u32, u32)>` header (24) plus at most
///   `max(4, 2 k)` entries of 8 bytes (at most `k` distinct partners,
///   capacity doubling); and, during one merge, the bonus sums
///   (`(usize, i64)`, 16 bytes, at most one per library entry, capacity
///   doubling: `32 k`) and the bonus rows built from them (`(usize, i32)`,
///   padded to 16 bytes, likewise `32 k`).
/// - `48 n²`: the per-pair vector headers.
/// - `(1200 + 10 n) T`, per merge column (a merge has `m + n <= T`
///   columns): both [`super::Profile`]s (128 bytes per column), the
///   scorer's per-column tables (256 + 536 + 16), the MSAs of the tree
///   nodes alive and the merged one (`2 n` bytes per column), the bonus's
///   residue-to-column maps (`8 n`), the path and the pairwise
///   (Hirschberg) working vectors of the library build, rounded up.
/// - `merge_store_bytes(..)`, the largest merge's checkpoint store
///   ([`merge_store_bytes`]): `m · n` with `m + n <= T` is largest at
///   `m = n = T / 2`.
/// - `32 tile²`: one recomputed tile's H/E/F cells in the traceback plus
///   the boundaries the forward pass reads.
///
/// Assumptions: one thread (as in the browser; with feature `native` the
/// pairwise alignments and the tiles of a wavefront run in parallel and
/// add per-thread working memory); heap bytes as requested from the
/// allocator (no allocator rounding or fragmentation); the input
/// sequences, distance matrix and tree, allocated before the build, are
/// not counted. Every point measured with `examples/library_mem.rs`
/// (docs/benchmarks.md, "Library builder memory") is below the bound; for
/// many short related sequences it is far above the peak, because the
/// worst case allows `k` partners per residue.
pub fn library_memory_worst_case(n_seqs: usize, total_len: usize, tile: usize) -> u64 {
    if n_seqs < 2 {
        return LIBRARY_BASE_BYTES as u64;
    }
    let (n, t, tl) = (n_seqs as u128, total_len as u128, tile as u128);
    let k = n - 1;
    let half = t.div_ceil(2);
    let bytes = LIBRARY_BASE_BYTES
        .saturating_add(tl.saturating_mul(tl).saturating_mul(32))
        .saturating_add(t.saturating_mul(1200 + 10 * n))
        .saturating_add(n.saturating_mul(n).saturating_mul(48))
        .saturating_add(
            k.saturating_mul(t)
                .saturating_mul(k.saturating_mul(80).saturating_add(64)),
        )
        .saturating_add(store_bytes(half, half, tl, 4));
    u64::try_from(bytes).unwrap_or(u64::MAX)
}

/// Whether the Library builder is expected to fit the default budget:
/// [`library_memory_estimate`] of `seqs` (their count and total length)
/// at merge tile side `tile` (pass [`super::MsaOptions::tile`]; the default
/// is [`super::MSA_TILE`]) is at most [`LIBRARY_DEFAULT_MAX_BYTES`]. At
/// tile 64 that is up to 71 sequences of 300 residues, and two sequences
/// up to 34 176 residues each.
pub fn library_recommended(seqs: &[SeqRecord], tile: usize) -> bool {
    let total = seqs
        .iter()
        .fold(0usize, |t, s| t.saturating_add(s.seq.len()));
    library_memory_estimate(seqs.len(), total, tile) <= LIBRARY_DEFAULT_MAX_BYTES
}

/// Extended library: for each pair `i < k` and each position `x` of `i`,
/// the `(y, W')` entries with `y` a position of `k`.
pub(crate) struct PairLibrary {
    n: usize,
    ext: Vec<Vec<Vec<(u32, u32)>>>,
}

/// Per DP row (column of `A`), the non-zero bonuses `(column of B, quarter
/// units)`, sorted by column: the library bonus of one
/// [`super::Builder::Library`] merge ([`super::MergeTask::bonus`]).
pub type RowBonus = Vec<Vec<(usize, i32)>>;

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
    // align_linear: Global without playback on linear-space Hirschberg,
    // which never asks for a store.
    let store_for = |_: &str| -> Result<Box<dyn CheckpointStore>> { Ok(Box::new(MemStore::new())) };
    let r = crate::align::pairwise::align_linear(a, b, opts, &store_for, &NoProgress)?;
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

/// The cell scorer of one profile merge: [`ProfileScorer`] plus, for a
/// [`super::Builder::Library`] merge, the library bonus. Every builder's
/// merges score through it, so a merge driven tile by tile (the browser)
/// scores exactly as [`super::build`] does. It owns all its data.
pub struct MergeScorer {
    inner: ProfileScorer,
    rows: Option<RowBonus>,
}

impl MergeScorer {
    /// Scorer of `a` (DP rows) against `b` (DP columns) under `m` and `g`,
    /// with the optional library `bonus` (one entry per column of `a`,
    /// each sorted by column of `b`, as [`super::MergeTask::bonus`] gives
    /// it).
    ///
    /// Errors ([`crate::AwError::InvalidInput`]): an invalid MSA (see
    /// [`super::Profile::from_msa`]), a matrix with more than 31 slots, or
    /// a bonus with the wrong number of rows, unsorted rows or a column
    /// outside `b`.
    pub fn new(
        a: &Msa,
        b: &Msa,
        m: &SubstMatrix,
        g: GapModel,
        bonus: Option<RowBonus>,
    ) -> Result<MergeScorer> {
        let pa = super::Profile::from_msa(a, m)?;
        let pb = super::Profile::from_msa(b, m)?;
        if let Some(rows) = &bonus {
            let ok = rows.len() == pa.len()
                && rows.iter().all(|r| {
                    r.windows(2).all(|w| w[0].0 < w[1].0) && r.iter().all(|&(c, _)| c < pb.len())
                });
            if !ok {
                return Err(crate::AwError::InvalidInput(format!(
                    "library bonus does not fit a {} x {} merge",
                    pa.len(),
                    pb.len()
                )));
            }
        }
        Ok(MergeScorer {
            inner: ProfileScorer::new(&pa, &pb, m, g),
            rows: bonus,
        })
    }
}

impl CellScorer for MergeScorer {
    fn rows(&self) -> usize {
        self.inner.rows()
    }
    fn cols(&self) -> usize {
        self.inner.cols()
    }
    fn fill_row(&self, i: usize, j0: usize, out: &mut [i32]) {
        self.inner.fill_row(i, j0, out);
        let Some(rows) = &self.rows else {
            return;
        };
        let row = &rows[i];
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
