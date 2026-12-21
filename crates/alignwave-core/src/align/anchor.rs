//! Seed-and-chain anchoring for long pairwise inputs.
//!
//! 1. Index the target `b` ([`FmIndexSeed`]) and look up k-mers of the
//!    query `a` ([`seeds`]).
//! 2. Chain the hits ([`best_chain`]): the co-linear, non-overlapping chain
//!    of maximal total length.
//! 3. If the chain covers less than [`MIN_CHAIN_COVERAGE_PCT`] % of the
//!    shorter sequence, give up ([`anchored_align`] returns `None`; [`align`]
//!    falls back to the full DP with warning `"anchoring_fallback"`).
//! 4. Otherwise run DP only where it is needed:
//!    - Global / Lcs: each anchor is a fixed run of Diag ops and a separate
//!      DP runs in every window between consecutive anchors (plus the
//!      leading window from `(0, 0)` and the trailing one to `(m, n)`). An
//!      empty window contributes nothing; a window with exactly one empty
//!      side is a pure gap run, emitted directly. The joined path is
//!      re-scored with the affine model, which is the reported score.
//!    - Local: one Local DP over the chain's bounding rectangle widened on
//!      each side by `max(k, span / 10)` (per sequence, clamped).
//!    - SemiGlobal: not supported.
//!
//! The result carries warning `"anchored_alignment"`: anchoring is a
//! heuristic and the score may be below the exact optimum. When the seed
//! filter dropped k-mers ([`seeds_with_stats`]), the result also carries
//! warning `"seed_kmers_filtered"` with both counts, whether anchoring
//! succeeded or fell back to the full DP.
//!
//! [`align`]: super::align

use super::hirschberg::{linear_global, LEAF_CELLS};
use super::pairwise::{prepare, run_id, PairwiseOptions, PairwiseResult, Prepared};
use super::seed_index::{FmIndexSeed, SeedIndex};
use super::stats::AlignStats;
use crate::dp::types::gap_cost;
use crate::dp::{
    run_forward, traceback, CellScorer, CheckpointStore, DpProblem, KernelKind, LcsScorer,
    MemStore, Mode, Op, Path, ResidueScorer, TileGrid,
};
use crate::progress::ProgressSink;
use crate::{
    detect_alphabet, from_units, Alphabet, AwError, GapModel, Result, SeqRecord, SubstMatrix,
    Warning,
};

/// An exact match: `a[qpos..qpos + len] == b[tpos..tpos + len]`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Seed {
    pub qpos: usize,
    pub tpos: usize,
    pub len: usize,
}

/// A window DP that ran through the tiled engine during an anchored
/// alignment with playback, with the store it filled (requested as
/// `run_id`). Runs without playback record none.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct WindowRun {
    /// `"<run_id>-w<k>"`, `k` counting from 0, in path order, only the
    /// windows that ran the tiled engine (not empty or pure-gap windows).
    pub run_id: String,
    /// Half-open residue range of `a` the window covers.
    pub a_range: (usize, usize),
    /// Half-open residue range of `b` the window covers.
    pub b_range: (usize, usize),
    /// The grid the window's store was filled with (window-local).
    pub grid: TileGrid,
    /// The kernel the window ran (never `Auto`).
    pub kernel: KernelKind,
}

/// Repeat mask: a query k-mer that occurs more than this many times in the
/// target is skipped entirely by [`seeds`] (checked with
/// [`SeedIndex::count`], before any position is located), so repeats and
/// low-complexity runs cost neither seeds nor locate work.
pub const MAX_HITS_PER_KMER: usize = 64;

/// [`crate::AnchorPolicy::Auto`] anchors Global and Lcs inputs when
/// `m * n` exceeds this (see [`anchor_decision`]).
pub const AUTO_ANCHOR_CELLS: u128 = 50_000_000_000;

/// What [`super::align`] does about anchoring, from [`anchor_decision`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum AnchorDecision {
    /// Try to anchor (SemiGlobal under `Force` is then refused by
    /// [`check_anchorable`]).
    Anchor,
    /// Run the full DP.
    Full,
    /// Run the full DP with warning `"anchoring_unsupported_mode"`.
    FullUnsupportedWarning,
}

/// The anchoring decision of [`super::align`], with `threshold` in place
/// of [`AUTO_ANCHOR_CELLS`] (`m * n` is computed in `u128`, so it cannot
/// overflow for any `usize` inputs):
/// - `Off`: [`AnchorDecision::Full`].
/// - `Force`: [`AnchorDecision::Anchor`], every mode.
/// - `Auto` with `m * n <= threshold`: `Full`, every mode.
/// - `Auto` with `m * n > threshold`: Global and Lcs `Anchor`, Local `Full`
///   (Local anchors only under `Force`), SemiGlobal
///   `FullUnsupportedWarning`.
pub(crate) fn anchor_decision(
    policy: crate::AnchorPolicy,
    mode: Mode,
    m: usize,
    n: usize,
    threshold: u128,
) -> AnchorDecision {
    use crate::AnchorPolicy;
    match policy {
        AnchorPolicy::Off => AnchorDecision::Full,
        AnchorPolicy::Force => AnchorDecision::Anchor,
        AnchorPolicy::Auto if (m as u128) * (n as u128) <= threshold => AnchorDecision::Full,
        AnchorPolicy::Auto => match mode {
            Mode::Global | Mode::Lcs => AnchorDecision::Anchor,
            Mode::Local => AnchorDecision::Full,
            Mode::SemiGlobal => AnchorDecision::FullUnsupportedWarning,
        },
    }
}

/// Anchoring is abandoned when the chain covers less than this percentage
/// of the shorter sequence.
pub const MIN_CHAIN_COVERAGE_PCT: usize = 10;

/// k-mer length for anchoring (the SequenceAligner defaults), floored at 1:
/// Global `min(8, m/12, n/12)`, Local `min(11, m/20, n/20)`, Lcs
/// `min(10, m/15, n/15)`. SemiGlobal (not anchored) uses the Global rule.
pub fn default_kmer(mode: Mode, m: usize, n: usize) -> usize {
    let (k, d) = match mode {
        Mode::Global | Mode::SemiGlobal => (8, 12),
        Mode::Local => (11, 20),
        Mode::Lcs => (10, 15),
    };
    k.min(m / d).min(n / d).max(1)
}

/// What [`seeds_with_stats`] dropped: the number of query k-mers (sampled
/// k-mer start positions, not distinct k-mers) skipped by each filter. A
/// k-mer containing an ambiguous residue is counted as `ambiguous` only (it
/// is never looked up, so it cannot also be a repeat).
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Hash)]
pub struct SeedStats {
    /// K-mers with more than [`MAX_HITS_PER_KMER`] occurrences in the target.
    pub repeat_masked: usize,
    /// K-mers containing the alphabet's ambiguity code or `*`.
    pub ambiguous: usize,
}

impl SeedStats {
    /// Whether any k-mer was dropped.
    pub fn any(&self) -> bool {
        self.repeat_masked > 0 || self.ambiguous > 0
    }
}

/// Seeds of `query` against the indexed text: [`seeds_with_stats`] without
/// the counts.
pub fn seeds(index: &dyn SeedIndex, query: &[u8], k: usize) -> Vec<Seed> {
    seeds_with_stats(index, query, k).0
}

/// Seeds of `query` against the indexed text, with the number of k-mers
/// each filter dropped.
///
/// - The k-mers of `query` start at `0, s, 2s, ...` with step
///   `s = max(1, k / 2)`, so consecutive k-mers overlap by about half.
/// - Skipped: k-mers containing `*` or the ambiguity code of the query's
///   alphabet ([`detect_alphabet`]: `N` for DNA/RNA, `X` for protein),
///   counted in [`SeedStats::ambiguous`], and repeats, i.e. k-mers with more
///   than [`MAX_HITS_PER_KMER`] occurrences ([`SeedIndex::count`]; such a
///   k-mer is dropped entirely, never truncated, so no part of the target is
///   favoured), counted in [`SeedStats::repeat_masked`].
/// - Every other k-mer contributes one seed per [`SeedIndex::locate`] hit.
///
/// Seeds sorted by `(qpos, tpos)`. Empty (and zero counts) when `k == 0` or
/// `k > query.len()`.
pub fn seeds_with_stats(index: &dyn SeedIndex, query: &[u8], k: usize) -> (Vec<Seed>, SeedStats) {
    let mut out = Vec::new();
    let mut stats = SeedStats::default();
    if k == 0 || k > query.len() {
        return (out, stats);
    }
    let amb = ambiguity_code(query);
    let step = (k / 2).max(1);
    let mut q = 0;
    while q + k <= query.len() {
        let kmer = &query[q..q + k];
        if kmer.iter().any(|&c| c == amb || c == b'*') {
            stats.ambiguous += 1;
        } else if index.count(kmer) > MAX_HITS_PER_KMER {
            stats.repeat_masked += 1;
        } else {
            out.extend(index.locate(kmer).into_iter().map(|t| Seed {
                qpos: q,
                tpos: t,
                len: k,
            }));
        }
        q += step;
    }
    (out, stats)
}

/// Warning `"seed_kmers_filtered"` when `stats` dropped any k-mer, with
/// both counts; `amb` is the query's ambiguity code.
pub(crate) fn seed_filter_warning(stats: SeedStats, amb: u8) -> Option<Warning> {
    stats.any().then(|| Warning {
        code: "seed_kmers_filtered",
        message: format!(
            "seeding skipped {} k-mers occurring more than {MAX_HITS_PER_KMER} times and {} \
             k-mers containing ambiguous residues ({} or *)",
            stats.repeat_masked, stats.ambiguous, amb as char
        ),
    })
}

/// The ambiguity code [`seeds_with_stats`] skips in `query`: `N` for
/// DNA/RNA, `X` for protein.
fn ambiguity_code(query: &[u8]) -> u8 {
    match detect_alphabet(query) {
        Alphabet::Dna | Alphabet::Rna => b'N',
        Alphabet::Protein => b'X',
    }
}

/// The co-linear chain of maximal total length.
///
/// A chain is a sequence of seeds in which each next seed starts at or after
/// the end of the previous one in both sequences
/// (`next.qpos >= prev.qpos + prev.len` and likewise for `tpos`), so the
/// seeds are strictly increasing and non-overlapping in both. Among chains of
/// equal total length the one whose seed list sorts first, comparing seeds
/// element-wise by `(qpos, tpos, len)`, wins. Zero-length and duplicate
/// seeds are ignored. Returned in chain order.
///
/// `O(s log s)`: a backward DP ("best total from this seed on"), swept in
/// decreasing end order with a Fenwick tree of suffix maxima over the
/// compressed target positions.
pub fn best_chain(seeds: &[Seed]) -> Vec<Seed> {
    let mut s: Vec<Seed> = seeds.iter().copied().filter(|x| x.len > 0).collect();
    s.sort_unstable();
    s.dedup();
    let n = s.len();
    if n == 0 {
        return Vec::new();
    }
    // Compressed tpos keys; Fenwick position of key rank r is `nk - 1 - r`,
    // so "tpos >= x" (a suffix of keys) is a Fenwick prefix.
    let mut keys: Vec<usize> = s.iter().map(|x| x.tpos).collect();
    keys.sort_unstable();
    keys.dedup();
    let nk = keys.len();
    let mut fen = Fenwick::new(nk);

    let mut by_end: Vec<usize> = (0..n).collect();
    by_end.sort_unstable_by_key(|&i| std::cmp::Reverse(s[i].qpos + s[i].len));
    let mut by_start: Vec<usize> = (0..n).collect();
    by_start.sort_unstable_by_key(|&i| std::cmp::Reverse(s[i].qpos));

    let mut total = vec![0u64; n];
    let mut next = vec![usize::MAX; n];
    let mut ptr = 0;
    for &x in &by_end {
        let qend = s[x].qpos + s[x].len;
        // Every seed starting at or after qend ends after qend, so it was
        // processed (its `total` is final) before x.
        while ptr < n && s[by_start[ptr]].qpos >= qend {
            let y = by_start[ptr];
            let r = keys.binary_search(&s[y].tpos).expect("key present");
            fen.update(nk - 1 - r, (total[y], y));
            ptr += 1;
        }
        let tend = s[x].tpos + s[x].len;
        let r = keys.partition_point(|&t| t < tend);
        let (best, succ) = if r < nk { fen.query(nk - 1 - r) } else { EMPTY };
        total[x] = s[x].len as u64 + best;
        next[x] = succ;
    }
    let mut cur = (0..n)
        .fold(EMPTY, |acc, i| {
            if better((total[i], i), acc) {
                (total[i], i)
            } else {
                acc
            }
        })
        .1;
    let mut chain = Vec::new();
    while cur != usize::MAX {
        chain.push(s[cur]);
        cur = next[cur];
    }
    chain
}

const EMPTY: (u64, usize) = (0, usize::MAX);

/// Higher total wins; equal totals go to the smaller index (seeds are sorted,
/// so the smaller index sorts first).
fn better(a: (u64, usize), b: (u64, usize)) -> bool {
    a.0 > b.0 || (a.0 == b.0 && a.1 < b.1)
}

/// Prefix-maximum Fenwick tree under [`better`].
struct Fenwick(Vec<(u64, usize)>);

impl Fenwick {
    fn new(n: usize) -> Fenwick {
        Fenwick(vec![EMPTY; n + 1])
    }
    fn update(&mut self, pos: usize, v: (u64, usize)) {
        let mut i = pos + 1;
        while i < self.0.len() {
            if better(v, self.0[i]) {
                self.0[i] = v;
            }
            i += i & i.wrapping_neg();
        }
    }
    /// Best over positions `0..=pos`.
    fn query(&self, pos: usize) -> (u64, usize) {
        let mut i = pos + 1;
        let mut acc = EMPTY;
        while i > 0 {
            if better(self.0[i], acc) {
                acc = self.0[i];
            }
            i -= i & i.wrapping_neg();
        }
        acc
    }
}

/// Outcome of an anchoring attempt.
pub(crate) enum Anchored {
    Done(Box<PairwiseResult>),
    /// The chain covers `covered` residues of a shorter sequence of
    /// `shorter`. `seed_warning` is the `"seed_kmers_filtered"` warning, if
    /// seeding dropped k-mers (the full DP's result carries it too).
    Fallback {
        covered: usize,
        shorter: usize,
        seed_warning: Option<Warning>,
    },
}

impl Anchored {
    /// The `"anchoring_fallback"` warning for a fallback.
    pub(crate) fn fallback_warning(covered: usize, shorter: usize) -> Warning {
        Warning {
            code: "anchoring_fallback",
            message: format!(
                "anchoring fell back to the full DP: the best anchor chain covers {:.1}% of \
                 the shorter sequence, below the {MIN_CHAIN_COVERAGE_PCT}% threshold",
                pct(covered, shorter)
            ),
        }
    }
}

fn pct(x: usize, of: usize) -> f64 {
    if of == 0 {
        0.0
    } else {
        100.0 * x as f64 / of as f64
    }
}

/// Anchored alignment of `a` with `b` (see the module docs), whatever
/// `opts.anchoring` says.
///
/// - Validation is [`super::align`]'s. In addition, [`Mode::SemiGlobal`] is
///   [`AwError::Unsupported`] and `local_hits > 1` is
///   [`AwError::InvalidInput`] (multi-hit search needs the full matrix).
/// - `Ok(None)`: the chain covers less than [`MIN_CHAIN_COVERAGE_PCT`] % of
///   the shorter sequence; nothing was run and `store_for` was not called.
///   The seed-filter counts are not reported then; [`super::align`]'s
///   fallback result carries them as warning `"seed_kmers_filtered"`.
/// - A result carries `"seed_kmers_filtered"` (before
///   `"anchored_alignment"`) when seeding dropped k-mers.
/// - With `playback == true`, every window DP runs through the tiled engine,
///   requests its store as `store_for("<run_id>-w<k>")` and is listed in
///   [`PairwiseResult::windows`]. `k` counts, from 0 in path order, only the
///   windows that run the tiled engine: empty windows and pure gap runs need
///   no DP and get no number, so the ids have no holes.
/// - With `playback == false`, `store_for` is never called and `windows`
///   stays empty: Global windows run in linear space, Local and Lcs windows
///   on a private in-memory store dropped after the traceback.
pub fn anchored_align(
    a: &SeqRecord,
    b: &SeqRecord,
    opts: &PairwiseOptions,
    store_for: &dyn Fn(&str) -> Result<Box<dyn CheckpointStore>>,
    progress: &dyn ProgressSink,
) -> Result<Option<PairwiseResult>> {
    let prep = prepare(a, b, opts)?;
    check_anchorable(opts)?;
    Ok(
        match try_anchored(a, b, opts, &prep, store_for, progress)? {
            Anchored::Done(r) => Some(*r),
            Anchored::Fallback { .. } => None,
        },
    )
}

/// Errors for options that cannot be anchored.
pub(crate) fn check_anchorable(opts: &PairwiseOptions) -> Result<()> {
    if opts.mode == Mode::SemiGlobal {
        return Err(AwError::Unsupported(
            "anchoring is not supported in semiglobal mode".into(),
        ));
    }
    if opts.local_hits > 1 {
        return Err(AwError::InvalidInput(format!(
            "local_hits = {} cannot be combined with anchoring (multi-hit search needs the \
             full matrix); set anchoring to off",
            opts.local_hits
        )));
    }
    Ok(())
}

/// Scores straight from the matrix, without [`ResidueScorer`]'s
/// `O(alphabet * n)` profile (too big for the long inputs anchoring is for).
struct DirectScorer<'a> {
    a: &'a [u8],
    b: &'a [u8],
    m: &'a SubstMatrix,
}

impl CellScorer for DirectScorer<'_> {
    fn rows(&self) -> usize {
        self.a.len()
    }
    fn cols(&self) -> usize {
        self.b.len()
    }
    fn fill_row(&self, i: usize, j0: usize, out: &mut [i32]) {
        let x = self.a[i];
        let bs = &self.b[j0..j0 + out.len()];
        for (o, &y) in out.iter_mut().zip(bs) {
            *o = self.m.score(x, y);
        }
    }
    fn is_match(&self, i: usize, j: usize) -> bool {
        self.a[i] == self.b[j]
    }
}

/// Affine score of `path`: Diag adds the substitution score; in each
/// maximal run of Up (or Left) ops the first costs `open`, the rest `extend`.
fn rescore(path: &Path, scorer: &dyn CellScorer, gaps: GapModel) -> i64 {
    let (mut i, mut j) = path.start;
    let mut prev = None;
    let mut s = 0i64;
    let mut x = [0i32; 1];
    for &op in &path.ops {
        match op {
            Op::Diag => {
                scorer.fill_row(i, j, &mut x);
                s += x[0] as i64;
                i += 1;
                j += 1;
            }
            Op::Up | Op::Left => {
                s += if prev == Some(op) {
                    gaps.extend
                } else {
                    gaps.open
                } as i64;
                if op == Op::Up {
                    i += 1;
                } else {
                    j += 1;
                }
            }
        }
        prev = Some(op);
    }
    s
}

/// Everything a window DP needs.
struct Ctx<'a> {
    a: &'a [u8],
    b: &'a [u8],
    opts: &'a PairwiseOptions,
    prep: &'a Prepared,
    run_id: &'a str,
    store_for: &'a dyn Fn(&str) -> Result<Box<dyn CheckpointStore>>,
    progress: &'a dyn ProgressSink,
    windows: Vec<WindowRun>,
}

impl Ctx<'_> {
    /// DP of `a[ra.0..ra.1]` vs `b[rb.0..rb.1]` (both non-empty) in `mode`;
    /// path in window coordinates.
    fn window(
        &mut self,
        mode: Mode,
        ra: (usize, usize),
        rb: (usize, usize),
    ) -> Result<(i32, Path)> {
        let (wa, wb) = (&self.a[ra.0..ra.1], &self.b[rb.0..rb.1]);
        let (rs, ls);
        let scorer: &dyn CellScorer = if mode == Mode::Lcs {
            ls = LcsScorer::new(wa, wb);
            &ls
        } else {
            rs = ResidueScorer::new(wa, wb, &self.opts.matrix);
            &rs
        };
        let (gaps, kernel) = (self.prep.gaps, self.prep.kernel);
        if mode == Mode::Global && !self.opts.playback {
            return Ok(linear_global(
                gaps,
                scorer,
                kernel,
                LEAF_CELLS,
                self.progress,
            ));
        }
        let p = DpProblem {
            mode,
            gaps,
            scorer,
            kernel,
        };
        let grid = TileGrid {
            m: wa.len(),
            n: wb.len(),
            tile: self.opts.tile,
        };
        if !self.opts.playback {
            // No playback: a private store, dropped after the traceback; no
            // store_for call and no WindowRun.
            let store = MemStore::new();
            let s = run_forward(&p, grid, &store, self.progress)?;
            let path = traceback(&p, &s, &store)?;
            return Ok((s.score, path));
        }
        let id = format!("{}-w{}", self.run_id, self.windows.len());
        let store = (self.store_for)(&id)?;
        let s = run_forward(&p, grid, store.as_ref(), self.progress)?;
        let path = traceback(&p, &s, store.as_ref())?;
        self.windows.push(WindowRun {
            run_id: id,
            a_range: ra,
            b_range: rb,
            grid,
            kernel: s.kernel,
        });
        Ok((s.score, path))
    }
}

/// The anchoring attempt behind [`anchored_align`] and [`super::align`].
/// `opts` must already have passed [`prepare`] and [`check_anchorable`].
pub(crate) fn try_anchored(
    a: &SeqRecord,
    b: &SeqRecord,
    opts: &PairwiseOptions,
    prep: &Prepared,
    store_for: &dyn Fn(&str) -> Result<Box<dyn CheckpointStore>>,
    progress: &dyn ProgressSink,
) -> Result<Anchored> {
    let (m, n) = (a.seq.len(), b.seq.len());
    let k = default_kmer(opts.mode, m, n);
    let index = FmIndexSeed::build(&b.seq, detect_alphabet(&b.seq))?;
    let (found, seed_stats) = seeds_with_stats(&index, &a.seq, k);
    let seed_warning = seed_filter_warning(seed_stats, ambiguity_code(&a.seq));
    let chain = best_chain(&found);
    drop((index, found));
    let covered: usize = chain.iter().map(|s| s.len).sum();
    let shorter = m.min(n);
    // u64: usize is 32 bits on wasm32.
    if (covered as u64) * 100 < (MIN_CHAIN_COVERAGE_PCT as u64) * (shorter as u64) {
        return Ok(Anchored::Fallback {
            covered,
            shorter,
            seed_warning,
        });
    }

    let id = run_id(opts.mode, a, b);
    let mut cx = Ctx {
        a: &a.seq,
        b: &b.seq,
        opts,
        prep,
        run_id: &id,
        store_for,
        progress,
        windows: Vec::new(),
    };
    let gaps = prep.gaps;
    let (rs, ls);
    let full: &dyn CellScorer = if opts.mode == Mode::Lcs {
        ls = LcsScorer::new(&a.seq, &b.seq);
        &ls
    } else {
        rs = DirectScorer {
            a: &a.seq,
            b: &b.seq,
            m: &opts.matrix,
        };
        &rs
    };

    let (score, path) = match opts.mode {
        Mode::Global | Mode::Lcs => {
            let mut ops = Vec::with_capacity(m.max(n));
            let mut sum = 0i64;
            let (mut ci, mut cj) = (0usize, 0usize);
            let end = Seed {
                qpos: m,
                tpos: n,
                len: 0,
            };
            for anc in chain.iter().chain(std::iter::once(&end)) {
                let (la, lb) = (anc.qpos - ci, anc.tpos - cj);
                match (la, lb) {
                    (0, 0) => {}
                    (l, 0) => {
                        ops.extend(std::iter::repeat(Op::Up).take(l));
                        sum += gap_cost(gaps, l) as i64;
                    }
                    (0, l) => {
                        ops.extend(std::iter::repeat(Op::Left).take(l));
                        sum += gap_cost(gaps, l) as i64;
                    }
                    _ => {
                        let (s, p) = cx.window(opts.mode, (ci, anc.qpos), (cj, anc.tpos))?;
                        debug_assert_eq!((p.start, p.end), ((0, 0), (la, lb)));
                        ops.extend_from_slice(&p.ops);
                        sum += s as i64;
                    }
                }
                let mut x = [0i32; 1];
                for d in 0..anc.len {
                    full.fill_row(anc.qpos + d, anc.tpos + d, &mut x);
                    sum += x[0] as i64;
                }
                ops.extend(std::iter::repeat(Op::Diag).take(anc.len));
                ci = anc.qpos + anc.len;
                cj = anc.tpos + anc.len;
            }
            let path = Path {
                start: (0, 0),
                end: (m, n),
                ops,
            };
            let score = rescore(&path, full, gaps);
            // Gap runs never merge across an anchor (anchors are non-empty
            // Diag runs), so the joined score is the sum of the parts.
            debug_assert_eq!(score, sum, "re-scored joined path != sum of windows");
            (score, path)
        }
        Mode::Local => {
            let (first, last) = (chain[0], chain[chain.len() - 1]);
            let (q0, q1) = (first.qpos, last.qpos + last.len);
            let (t0, t1) = (first.tpos, last.tpos + last.len);
            let mq = k.max((q1 - q0) / 10);
            let mt = k.max((t1 - t0) / 10);
            let ra = (q0.saturating_sub(mq), (q1 + mq).min(m));
            let rb = (t0.saturating_sub(mt), (t1 + mt).min(n));
            let (s, p) = cx.window(Mode::Local, ra, rb)?;
            let path = Path {
                start: (p.start.0 + ra.0, p.start.1 + rb.0),
                end: (p.end.0 + ra.0, p.end.1 + rb.0),
                ops: p.ops,
            };
            debug_assert_eq!(rescore(&path, full, gaps), s as i64);
            (s as i64, path)
        }
        Mode::SemiGlobal => unreachable!("check_anchorable refuses semiglobal"),
    };
    let score = i32::try_from(score)
        .map_err(|_| AwError::InvalidInput(format!("anchored score {score} overflows i32")))?;

    let windows = cx.windows;
    let (aligned_a, aligned_b) = path.aligned(&a.seq, &b.seq);
    let stats = AlignStats::compute(&path, full);
    let mut warnings: Vec<Warning> = seed_warning.into_iter().collect();
    warnings.push(Warning {
        code: "anchored_alignment",
        message: format!(
            "anchored alignment: DP ran only around {} exact {k}-mer anchors covering {:.1}% \
             of the shorter sequence; this is a heuristic and the score may be below the \
             exact optimum (set anchoring to off for the exact alignment)",
            chain.len(),
            pct(covered, shorter)
        ),
    });
    Ok(Anchored::Done(Box::new(PairwiseResult {
        mode: opts.mode,
        score: from_units(score as i64),
        path,
        aligned_a,
        aligned_b,
        stats,
        hits: Vec::new(),
        run_id: id,
        gaps,
        kernel: prep.kernel,
        warnings,
        windows,
    })))
}

#[cfg(test)]
mod tests {
    use super::AnchorDecision::{Anchor, Full, FullUnsupportedWarning};
    use super::*;
    use crate::AnchorPolicy::{Auto, Force, Off};

    const MODES: [Mode; 4] = [Mode::Global, Mode::Local, Mode::SemiGlobal, Mode::Lcs];

    fn auto(mode: Mode, m: usize, n: usize) -> AnchorDecision {
        anchor_decision(Auto, mode, m, n, AUTO_ANCHOR_CELLS)
    }

    /// What `Auto` does above the threshold in each mode.
    fn above(mode: Mode) -> AnchorDecision {
        match mode {
            Mode::Global | Mode::Lcs => Anchor,
            Mode::Local => Full,
            Mode::SemiGlobal => FullUnsupportedWarning,
        }
    }

    /// At and just above the threshold, for all four modes, via an exact
    /// factorisation: 50_000_000_000 = 200_000 * 250_000.
    #[test]
    fn auto_decision_at_the_threshold() {
        assert_eq!(AUTO_ANCHOR_CELLS, 50_000_000_000);
        for mode in MODES {
            assert_eq!(auto(mode, 200_000, 250_000), Full, "{mode:?} at");
            assert_eq!(auto(mode, 250_000, 200_000), Full, "{mode:?} at");
            assert_eq!(auto(mode, 200_000, 250_001), above(mode), "{mode:?} above");
            assert_eq!(auto(mode, 250_001, 200_000), above(mode), "{mode:?} above");
            assert_eq!(auto(mode, 5_000, 6_000), Full, "{mode:?} 30M");
            assert_eq!(auto(mode, 0, usize::MAX), Full, "{mode:?} empty");
        }
        // Local just above: never anchored under Auto.
        assert_eq!(auto(Mode::Local, 200_000, 250_001), Full);
    }

    #[test]
    fn off_and_force_ignore_size() {
        for mode in MODES {
            for (m, n) in [(1, 1), (200_000, 250_001), (usize::MAX, usize::MAX)] {
                let d = |p| anchor_decision(p, mode, m, n, AUTO_ANCHOR_CELLS);
                assert_eq!(d(Off), Full, "{mode:?}");
                assert_eq!(d(Force), Anchor, "{mode:?}");
            }
        }
    }

    /// `m * n` beyond `usize` (and `u64`) must not wrap. The smallest `n`
    /// with `usize::MAX * n` above the threshold is derived from the
    /// threshold, so this holds for any pointer width.
    #[test]
    fn auto_decision_no_overflow() {
        let n_above = (AUTO_ANCHOR_CELLS / usize::MAX as u128 + 1) as usize;
        let n_at = n_above - 1;
        for mode in MODES {
            assert_eq!(auto(mode, usize::MAX, usize::MAX), above(mode), "{mode:?}");
            assert_eq!(auto(mode, usize::MAX, n_above), above(mode), "{mode:?}");
            if (usize::MAX as u128) * (n_at as u128) <= AUTO_ANCHOR_CELLS {
                assert_eq!(auto(mode, usize::MAX, n_at), Full, "{mode:?}");
            }
            assert_eq!(auto(mode, usize::MAX, 0), Full, "{mode:?}");
        }
    }

    /// The threshold argument is what the test hook overrides.
    #[test]
    fn threshold_argument_is_used() {
        for mode in MODES {
            assert_eq!(anchor_decision(Auto, mode, 10, 10, 99), above(mode));
            assert_eq!(anchor_decision(Auto, mode, 10, 10, 100), Full);
        }
    }
}
