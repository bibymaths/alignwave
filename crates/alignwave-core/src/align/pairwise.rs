//! [`align`]: one pair, any mode.

use super::anchor::{
    anchor_decision, check_anchorable, try_anchored, AnchorDecision, Anchored, WindowRun,
    AUTO_ANCHOR_CELLS,
};
use super::hirschberg::{linear_global, LEAF_CELLS};
use super::multi_local::{extra_hits, MAX_MULTI_HIT_CELLS};
use super::stats::AlignStats;
use super::AnchorPolicy;
use crate::dp::types::LOD_MAX;
use crate::dp::{
    run_forward, traceback, CellScorer, CheckpointStore, DpProblem, KernelKind, LcsScorer,
    MemStore, Mode, Path, ResidueScorer, TileGrid,
};
use crate::progress::ProgressSink;
use crate::{
    default_matrix, from_units, Alphabet, AwError, GapModel, Result, SeqRecord, SubstMatrix,
    Warning,
};

/// Options for [`align`].
#[derive(Debug, Clone)]
pub struct PairwiseOptions {
    pub mode: Mode,
    /// Substitution matrix (ignored in [`Mode::Lcs`], which scores matches).
    pub matrix: SubstMatrix,
    /// Gap penalties, `open <= extend <= 0`. Ignored in [`Mode::Lcs`],
    /// which always uses `{ open: 0, extend: 0 }`.
    pub gaps: GapModel,
    /// Tile side of the tiled engine (default 256).
    pub tile: usize,
    /// Requested kernel; resolved once per [`align`] call.
    pub kernel: KernelKind,
    /// Keep checkpoints (the tiled engine with `store`). `false` in
    /// [`Mode::Global`] runs the tiled engine with a private in-memory store
    /// when it fits [`NO_PLAYBACK_STORE_BUDGET`], and [`super::hirschberg`]
    /// in linear space above it, both with the identical alignment. Other
    /// modes always use the tiled engine with `store`.
    pub playback: bool,
    pub anchoring: AnchorPolicy,
    /// Number of local hits (default 1). Above 1 only in [`Mode::Local`];
    /// see the multi-hit module for the masking rule and memory bound.
    pub local_hits: usize,
}

impl PairwiseOptions {
    /// Defaults: the alphabet's default built-in matrix, gaps open −5 and
    /// extend −1 (`{0, 0}` for [`Mode::Lcs`]), tile 256, kernel `Auto`,
    /// playback on, anchoring `Auto`, one local hit.
    pub fn defaults(alpha: Alphabet, mode: Mode) -> Self {
        let matrix = SubstMatrix::builtin(default_matrix(alpha))
            .expect("built-in matrices are embedded and always parse");
        let gaps = if mode == Mode::Lcs {
            LCS_GAPS
        } else {
            GapModel::new(-5.0, -1.0).expect("valid default gaps")
        };
        PairwiseOptions {
            mode,
            matrix,
            gaps,
            tile: 256,
            kernel: KernelKind::Auto,
            playback: true,
            anchoring: AnchorPolicy::Auto,
            local_hits: 1,
        }
    }
}

const LCS_GAPS: GapModel = GapModel { open: 0, extend: 0 };

/// In-memory checkpoint bytes a [`Mode::Global`] run without playback may
/// hold (1 GiB): up to this [`mem_store_estimate`], [`align`] runs the
/// parallel tiled engine with a private [`MemStore`]; above it the
/// linear-space [`super::hirschberg`] path. Both give the same score and
/// path.
pub const NO_PLAYBACK_STORE_BUDGET: u64 = 1 << 30;

/// Bytes a [`MemStore`] holds after a forward pass over `grid`: per tile
/// its bottom row and right column (`2 * tile + 1` cells of H, E and F, 12
/// bytes each), its LOD grid (at most 16 x 16 `i32`) and 128 bytes of map
/// and vector overhead.
pub fn mem_store_estimate(grid: TileGrid) -> u64 {
    let t = grid.tile as u64;
    let per_tile = (2 * t + 1) * 12 + (LOD_MAX * LOD_MAX * 4) as u64 + 128;
    (grid.tiles_r() as u64)
        .saturating_mul(grid.tiles_c() as u64)
        .saturating_mul(per_tile)
}

/// Result of [`align`].
#[derive(Debug, Clone)]
pub struct PairwiseResult {
    pub mode: Mode,
    /// Reported score, internal units / [`crate::SCALE`]. In Lcs mode this
    /// is the LCS length.
    pub score: f64,
    /// The (first) alignment path.
    pub path: Path,
    /// Gapped rows of the aligned region (see [`Path::aligned`]).
    pub aligned_a: Vec<u8>,
    pub aligned_b: Vec<u8>,
    pub stats: AlignStats,
    /// Extra local hits beyond `path`, best first; empty unless
    /// `local_hits > 1`.
    pub hits: Vec<Path>,
    /// Deterministic id: `pair-<mode>-<a.id>-<b.id>`, ids sanitised to
    /// `[A-Za-z0-9._-]` (anything else becomes `_`).
    pub run_id: String,
    /// The gaps actually used (`{0, 0}` in Lcs mode, whatever the options).
    pub gaps: GapModel,
    /// The resolved kernel that ran (never `Auto`).
    pub kernel: KernelKind,
    /// The matrix warnings of the inputs first (`"matrix_fallback"`,
    /// `"u_scored_as_t"`, `"matrix_alphabet_mismatch"`, `"asymmetric_matrix"`;
    /// see [`crate::matrix_warnings`]; none in Lcs mode), then notes about
    /// how the result was obtained: `"anchored_alignment"`,
    /// `"anchoring_fallback"`, `"anchoring_unsupported_mode"`, and
    /// `"seed_kmers_filtered"` whenever an anchoring attempt's seed filter
    /// dropped k-mers (repeats or ambiguous residues; see
    /// [`super::seeds_with_stats`]), on the anchored and the fallback path.
    pub warnings: Vec<Warning>,
    /// The tiled window DPs of an anchored alignment, in path order (empty
    /// for a full DP). See [`super::anchored_align`].
    pub windows: Vec<WindowRun>,
}

/// Options after validation: the gaps that will run and the resolved kernel.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Prepared {
    pub gaps: GapModel,
    pub kernel: KernelKind,
}

/// Validate `a`, `b` and `opts` and resolve the kernel: the checks
/// [`align`] makes before any DP (its first list item), with the same
/// errors. A caller that runs the full tiled DP itself (the browser's
/// worker pool) uses the returned gaps and kernel, then
/// [`PairwiseResult::from_tiled`].
pub fn prepare(a: &SeqRecord, b: &SeqRecord, opts: &PairwiseOptions) -> Result<Prepared> {
    for r in [a, b] {
        if r.seq.is_empty() {
            return Err(AwError::InvalidInput(format!(
                "sequence '{}' is empty",
                r.id
            )));
        }
    }
    if opts.tile == 0 {
        return Err(AwError::InvalidInput("tile size must be >= 1".into()));
    }
    let (m, n) = (a.seq.len(), b.seq.len());
    match opts.local_hits {
        0 => return Err(AwError::InvalidInput("local_hits must be >= 1".into())),
        1 => {}
        k if opts.mode != Mode::Local => {
            return Err(AwError::InvalidInput(format!(
                "local_hits = {k} needs local mode, not {}",
                mode_name(opts.mode)
            )))
        }
        k if m.saturating_mul(n) > MAX_MULTI_HIT_CELLS => {
            return Err(AwError::InvalidInput(format!(
                "local_hits = {k} needs a full {m} x {n} matrix; the limit is \
                 {MAX_MULTI_HIT_CELLS} cells"
            )))
        }
        _ => {}
    }
    let gaps = if opts.mode == Mode::Lcs {
        LCS_GAPS
    } else {
        let g = opts.gaps;
        if g.open > 0 || g.extend > 0 {
            return Err(AwError::InvalidInput(format!(
                "gap penalties must be <= 0 (open {}, extend {})",
                from_units(g.open as i64),
                from_units(g.extend as i64)
            )));
        }
        if g.open > g.extend {
            return Err(AwError::InvalidInput(format!(
                "gap open ({}) must be at least as negative as gap extend ({})",
                from_units(g.open as i64),
                from_units(g.extend as i64)
            )));
        }
        g
    };
    let kernel = opts.kernel.resolve()?;
    Ok(Prepared { gaps, kernel })
}

/// Align `a` with `b`.
///
/// - Empty sequences, bad gaps (`open <= extend <= 0` is required), a zero
///   tile, `local_hits == 0`, `local_hits > 1` outside Local mode, or
///   `local_hits > 1` with `m * n > MAX_MULTI_HIT_CELLS` are
///   [`AwError::InvalidInput`].
/// - The kernel is resolved once ([`KernelKind::resolve`]).
/// - A full (unanchored) DP whose scores could leave the `i32` range is
///   [`AwError::InvalidInput`] ([`check_full_range`]).
/// - Residues the matrix does not have, `U` scored as `T`, an alphabet
///   that does not match the matrix kind and an asymmetric matrix each give
///   a warning ([`crate::matrix_warnings`]), except in Mode::Lcs.
/// - Mode::Lcs uses [`LcsScorer`] and gaps `{0, 0}` (`opts.gaps` is
///   ignored; [`PairwiseResult::gaps`] records what ran). Other modes use
///   [`ResidueScorer`] over `opts.matrix`.
///
/// Anchoring ([`PairwiseOptions::anchoring`], see [`super::anchored_align`]):
/// - `Off` never anchors.
/// - `Auto` anchors only in Global and Lcs mode, and only when
///   `m * n > 50_000_000_000` ([`super::AUTO_ANCHOR_CELLS`]). Local never
///   anchors under `Auto`: it always runs the full DP. In SemiGlobal mode
///   above the threshold it runs the full DP with warning
///   `"anchoring_unsupported_mode"`.
/// - `Force` always tries to anchor (the only way to anchor Local);
///   SemiGlobal is [`AwError::Unsupported`].
/// - When anchoring applies, `local_hits > 1` is [`AwError::InvalidInput`].
/// - When the anchor chain is too sparse the full DP runs, with warning
///   `"anchoring_fallback"` (also under `Force`).
/// - Whenever an anchoring attempt's seed filter dropped k-mers, the result
///   carries warning `"seed_kmers_filtered"` with the number of
///   repeat-masked and ambiguous k-mers, anchored or not.
///
/// Stores: `store_for(id)` supplies the [`CheckpointStore`] of one tiled DP
/// run (a [`crate::MemStore`] or a [`crate::DirStore`] under
/// `<out>/dp/<id>`, the caller's choice).
/// - A full DP calls it once, with `id` = [`PairwiseResult::run_id`]. The
///   exception is Mode::Global with `playback == false`, which never calls
///   `store_for`: when [`mem_store_estimate`] of its grid is at most
///   [`NO_PLAYBACK_STORE_BUDGET`] it runs the tiled engine (in parallel)
///   with a private [`MemStore`], otherwise [`super::hirschberg`] in linear
///   space (progress stage [`super::STAGE_HIRSCHBERG`]). The alignment is
///   the same either way.
/// - An anchored run with playback calls it once per tiled window, with
///   `id = "<run_id>-w<k>"` (see [`super::WindowRun`]); without playback it
///   never calls it.
pub fn align(
    a: &SeqRecord,
    b: &SeqRecord,
    opts: &PairwiseOptions,
    store_for: &dyn Fn(&str) -> Result<Box<dyn CheckpointStore>>,
    progress: &dyn ProgressSink,
) -> Result<PairwiseResult> {
    align_impl(
        a,
        b,
        opts,
        store_for,
        progress,
        AUTO_ANCHOR_CELLS,
        NO_PLAYBACK_STORE_BUDGET,
    )
}

/// [`align`] with a zero in-memory store budget: Mode::Global without
/// playback always runs linear-space Hirschberg. The MSA's pairwise
/// distances and library pairs use it, since they run many pairs at once
/// (in parallel, and inside parallel gap-search points), where a store per
/// pair would multiply.
pub(crate) fn align_linear(
    a: &SeqRecord,
    b: &SeqRecord,
    opts: &PairwiseOptions,
    store_for: &dyn Fn(&str) -> Result<Box<dyn CheckpointStore>>,
    progress: &dyn ProgressSink,
) -> Result<PairwiseResult> {
    align_impl(a, b, opts, store_for, progress, AUTO_ANCHOR_CELLS, 0)
}

/// [`align`] with `auto_threshold` in place of [`super::AUTO_ANCHOR_CELLS`],
/// so tests can drive the `Auto` decision with small inputs.
#[cfg(any(test, feature = "testing"))]
#[doc(hidden)]
pub fn align_with_auto_threshold(
    a: &SeqRecord,
    b: &SeqRecord,
    opts: &PairwiseOptions,
    store_for: &dyn Fn(&str) -> Result<Box<dyn CheckpointStore>>,
    progress: &dyn ProgressSink,
    auto_threshold: u128,
) -> Result<PairwiseResult> {
    align_impl(
        a,
        b,
        opts,
        store_for,
        progress,
        auto_threshold,
        NO_PLAYBACK_STORE_BUDGET,
    )
}

fn align_impl(
    a: &SeqRecord,
    b: &SeqRecord,
    opts: &PairwiseOptions,
    store_for: &dyn Fn(&str) -> Result<Box<dyn CheckpointStore>>,
    progress: &dyn ProgressSink,
    auto_threshold: u128,
    store_budget: u64,
) -> Result<PairwiseResult> {
    let prep = prepare(a, b, opts)?;
    let (m, n) = (a.seq.len(), b.seq.len());
    let mut warnings = input_warnings(a, b, opts);
    let attempt = match anchor_decision(opts.anchoring, opts.mode, m, n, auto_threshold) {
        AnchorDecision::Anchor => true,
        AnchorDecision::Full => false,
        AnchorDecision::FullUnsupportedWarning => {
            warnings.push(Warning {
                code: "anchoring_unsupported_mode",
                message: format!(
                    "anchoring is not supported in semiglobal mode; the full {m} x {n} DP ran"
                ),
            });
            false
        }
    };
    if attempt {
        check_anchorable(opts)?;
        match try_anchored(a, b, opts, &prep, store_for, progress)? {
            Anchored::Done(mut r) => {
                warnings.append(&mut r.warnings);
                r.warnings = warnings;
                return Ok(*r);
            }
            Anchored::Fallback {
                covered,
                shorter,
                seed_warning,
            } => {
                warnings.extend(seed_warning);
                warnings.push(Anchored::fallback_warning(covered, shorter))
            }
        }
    }
    let Prepared { gaps, kernel } = prep;
    check_full_range(m, n, opts, gaps)?;

    let rs;
    let ls;
    let scorer: &dyn CellScorer = if opts.mode == Mode::Lcs {
        ls = LcsScorer::new(&a.seq, &b.seq);
        &ls
    } else {
        rs = ResidueScorer::new(&a.seq, &b.seq, &opts.matrix);
        &rs
    };

    let id = run_id(opts.mode, a, b);
    let grid = TileGrid {
        m,
        n,
        tile: opts.tile,
    };
    let global_no_playback = opts.mode == Mode::Global && !opts.playback;
    let (score, path) = if global_no_playback && mem_store_estimate(grid) > store_budget {
        linear_global(gaps, scorer, kernel, LEAF_CELLS, progress)
    } else {
        let p = DpProblem {
            mode: opts.mode,
            gaps,
            scorer,
            kernel,
        };
        // Global without playback: a private in-memory store (it fits
        // the budget), never `store_for`.
        let store: Box<dyn CheckpointStore> = if global_no_playback {
            Box::new(MemStore::new())
        } else {
            store_for(&id)?
        };
        let s = run_forward(&p, grid, store.as_ref(), progress)?;
        let path = traceback(&p, &s, store.as_ref())?;
        (s.score, path)
    };

    let hits = if opts.local_hits > 1 {
        extra_hits(scorer, gaps, &path, opts.local_hits - 1)
            .into_iter()
            .map(|(_, p)| p)
            .collect()
    } else {
        Vec::new()
    };

    Ok(assemble(
        a, b, opts.mode, gaps, kernel, score, path, scorer, hits, warnings,
    ))
}

impl PairwiseResult {
    /// The result of a full tiled DP of `a` vs `b` that the caller ran
    /// itself, tile by tile: `prep` from [`prepare`], the internal `score`
    /// and `path` of the forward pass and traceback over
    /// `TileGrid { m: a.len(), n: b.len(), tile: opts.tile }` with
    /// `ResidueScorer` over `opts.matrix` (`LcsScorer` in Lcs mode).
    ///
    /// It equals [`align`]'s result with `anchoring: Off`, `local_hits: 1`
    /// and `playback: true` for the same DP: the same score, path, rows,
    /// stats, run id and warnings (only the matrix warnings of
    /// [`crate::matrix_warnings`]), and no windows.
    pub fn from_tiled(
        a: &SeqRecord,
        b: &SeqRecord,
        opts: &PairwiseOptions,
        prep: Prepared,
        score: i32,
        path: Path,
    ) -> PairwiseResult {
        let rs;
        let ls;
        let scorer: &dyn CellScorer = if opts.mode == Mode::Lcs {
            ls = LcsScorer::new(&a.seq, &b.seq);
            &ls
        } else {
            rs = ResidueScorer::new(&a.seq, &b.seq, &opts.matrix);
            &rs
        };
        assemble(
            a,
            b,
            opts.mode,
            prep.gaps,
            prep.kernel,
            score,
            path,
            scorer,
            Vec::new(),
            input_warnings(a, b, opts),
        )
    }
}

/// The matrix warnings of scoring `a` and `b` with `opts.matrix`
/// ([`crate::matrix_warnings`]); none in Lcs mode, which scores no matrix.
fn input_warnings(a: &SeqRecord, b: &SeqRecord, opts: &PairwiseOptions) -> Vec<Warning> {
    if opts.mode == Mode::Lcs {
        Vec::new()
    } else {
        crate::matrix_warnings(&[a, b], &opts.matrix)
    }
}

/// [`crate::check_score_range`] for a full (unanchored) DP of `m x n`
/// cells under `opts` and the resolved `gaps`: the check [`align`] makes
/// before a full DP. A caller that runs the full tiled DP itself (the
/// browser) makes it after [`prepare`].
pub fn check_full_range(m: usize, n: usize, opts: &PairwiseOptions, gaps: GapModel) -> Result<()> {
    let (lo, hi) = if opts.mode == Mode::Lcs {
        (0, crate::SCALE)
    } else {
        opts.matrix.score_bounds()
    };
    crate::check_score_range(m, n, lo, hi, gaps)
}

/// A full-DP [`PairwiseResult`] from its parts.
#[allow(clippy::too_many_arguments)]
fn assemble(
    a: &SeqRecord,
    b: &SeqRecord,
    mode: Mode,
    gaps: GapModel,
    kernel: KernelKind,
    score: i32,
    path: Path,
    scorer: &dyn CellScorer,
    hits: Vec<Path>,
    warnings: Vec<Warning>,
) -> PairwiseResult {
    let (aligned_a, aligned_b) = path.aligned(&a.seq, &b.seq);
    let stats = AlignStats::compute(&path, scorer);
    PairwiseResult {
        mode,
        score: from_units(score as i64),
        path,
        aligned_a,
        aligned_b,
        stats,
        hits,
        run_id: run_id(mode, a, b),
        gaps,
        kernel,
        warnings,
        windows: Vec::new(),
    }
}

/// [`PairwiseResult::run_id`] of `a` vs `b` in `mode`.
pub fn run_id(mode: Mode, a: &SeqRecord, b: &SeqRecord) -> String {
    format!(
        "pair-{}-{}-{}",
        mode_name(mode),
        sanitise(&a.id),
        sanitise(&b.id)
    )
}

fn mode_name(m: Mode) -> &'static str {
    match m {
        Mode::Global => "global",
        Mode::Local => "local",
        Mode::SemiGlobal => "semiglobal",
        Mode::Lcs => "lcs",
    }
}

fn sanitise(id: &str) -> String {
    id.chars()
        .map(|c| {
            if c.is_ascii_alphanumeric() || matches!(c, '.' | '_' | '-') {
                c
            } else {
                '_'
            }
        })
        .collect()
}
