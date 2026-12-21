//! [`align`]: one pair, any mode.

use super::hirschberg::{linear_global, LEAF_CELLS};
use super::multi_local::{extra_hits, MAX_MULTI_HIT_CELLS};
use super::stats::AlignStats;
use super::AnchorPolicy;
use crate::dp::{
    run_forward, traceback, CellScorer, CheckpointStore, DpProblem, KernelKind, LcsScorer, Mode,
    Path, ResidueScorer, TileGrid,
};
use crate::progress::ProgressSink;
use crate::{
    default_matrix, from_units, Alphabet, AwError, GapModel, Result, SeqRecord, SubstMatrix,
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
    /// [`Mode::Global`] runs [`super::hirschberg`] in linear space instead,
    /// with the identical alignment. Other modes always use the tiled
    /// engine.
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
}

/// Align `a` with `b`.
///
/// - Empty sequences, bad gaps (`open <= extend <= 0` is required), a zero
///   tile, `local_hits == 0`, `local_hits > 1` outside Local mode, or
///   `local_hits > 1` with `m * n > MAX_MULTI_HIT_CELLS` are
///   [`AwError::InvalidInput`]. [`AnchorPolicy::Force`] is
///   [`AwError::Unsupported`]; `Auto` runs as `Off`.
/// - The kernel is resolved once ([`KernelKind::resolve`]).
/// - Mode::Lcs uses [`LcsScorer`] and gaps `{0, 0}` (`opts.gaps` is
///   ignored; [`PairwiseResult::gaps`] records what ran). Other modes use
///   [`ResidueScorer`] over `opts.matrix`.
/// - Mode::Global with `playback == false` runs [`super::hirschberg`] in
///   linear space (`store` is not touched, progress stage
///   [`super::STAGE_HIRSCHBERG`]). Otherwise the tiled engine fills `store`
///   (a [`crate::MemStore`] or [`crate::DirStore`], the caller's choice)
///   with `opts.tile` and the traceback reads it back.
pub fn align(
    a: &SeqRecord,
    b: &SeqRecord,
    opts: &PairwiseOptions,
    store: &dyn CheckpointStore,
    progress: &dyn ProgressSink,
) -> Result<PairwiseResult> {
    for r in [a, b] {
        if r.seq.is_empty() {
            return Err(AwError::InvalidInput(format!(
                "sequence '{}' is empty",
                r.id
            )));
        }
    }
    if opts.anchoring == AnchorPolicy::Force {
        return Err(AwError::Unsupported("anchoring not available yet".into()));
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

    let rs;
    let ls;
    let scorer: &dyn CellScorer = if opts.mode == Mode::Lcs {
        ls = LcsScorer::new(&a.seq, &b.seq);
        &ls
    } else {
        rs = ResidueScorer::new(&a.seq, &b.seq, &opts.matrix);
        &rs
    };

    let (score, path) = if opts.mode == Mode::Global && !opts.playback {
        linear_global(gaps, scorer, kernel, LEAF_CELLS, progress)
    } else {
        let p = DpProblem {
            mode: opts.mode,
            gaps,
            scorer,
            kernel,
        };
        let grid = TileGrid {
            m,
            n,
            tile: opts.tile,
        };
        let s = run_forward(&p, grid, store, progress)?;
        let path = traceback(&p, &s, store)?;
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

    let (aligned_a, aligned_b) = path.aligned(&a.seq, &b.seq);
    let stats = AlignStats::compute(&path, scorer);
    Ok(PairwiseResult {
        mode: opts.mode,
        score: from_units(score as i64),
        path,
        aligned_a,
        aligned_b,
        stats,
        hits,
        run_id: format!(
            "pair-{}-{}-{}",
            mode_name(opts.mode),
            sanitise(&a.id),
            sanitise(&b.id)
        ),
        gaps,
        kernel,
    })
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
