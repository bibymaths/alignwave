//! Profile merges through the tiled engine, and the builder entry points
//! [`build`] and [`build_all`].

use super::fft_banded::{merge_band, signal_alphabet};
use super::library::{BonusScorer, PairLibrary, RowBonus};
use super::steps::merge_run_id;
use super::{Builder, MergeStep, Msa, Profile, ProfileScorer, Tree, GAP, NEED_TWO};
use crate::dp::{
    run_forward_masked, traceback_masked, CellScorer, CheckpointStore, DpProblem, KernelKind,
    MemStore, Mode, Op, Path, TileGrid, TileMask,
};
use crate::progress::{NoProgress, ProgressEvent, ProgressSink};
use crate::{from_units, AwError, GapModel, Result, SeqRecord, SubstMatrix};

/// Default tile side of the profile merges ([`MsaDp::default`]). Unbanded
/// merges give the same result for any tile size; FFT-banded merges skip
/// whole tiles outside the band, so their computed region (a superset of the
/// band), and therefore their output, depends on it.
pub const MSA_TILE: usize = 64;

/// Tiled-engine settings of the profile merges.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct MsaDp {
    /// Tile side (must be > 0). Unbanded merges ([`Builder::Progressive`],
    /// [`Builder::Library`], [`merge_msas`]) give the same result for every
    /// tile size; [`Builder::FftBanded`] output depends on it (see
    /// [`MSA_TILE`]).
    pub tile: usize,
    /// Kernel of the merge DP. Every available kernel gives the same
    /// result; one that cannot run here is [`AwError::Unsupported`].
    pub kernel: KernelKind,
}

impl Default for MsaDp {
    /// Tile [`MSA_TILE`], kernel [`KernelKind::Auto`].
    fn default() -> MsaDp {
        MsaDp {
            tile: MSA_TILE,
            kernel: KernelKind::Auto,
        }
    }
}

/// Align profile `a` (DP rows) with profile `b` (DP columns) in
/// [`Mode::Global`] through the tiled engine (tile and kernel from `dp`) and
/// merge them: the rows of `a`
/// then the rows of `b`, ids likewise.
///
/// Cell scores are [`ProfileScorer`]'s (residue vs gap inside a column
/// costs [`GapModel::extend`]); whole-column gaps cost `g` as in pairwise
/// DP. For two one-row MSAs this is exactly the pairwise Global DP: the same
/// score, path and tie-breaking as [`crate::align()`].
///
/// Returns the merged MSA, the DP path and the DP score in reported units
/// (internal / 4). The forward pass writes its checkpoints to `store`;
/// `progress` receives the engine's [`crate::dp::engine::STAGE_FORWARD`]
/// events.
///
/// Errors: [`AwError::InvalidInput`] for an invalid MSA (see
/// [`Profile::from_msa`]), gaps outside `open <= extend <= 0` or tile 0;
/// [`AwError::Unsupported`] for a kernel that cannot run here; store errors
/// unchanged.
pub fn merge_msas(
    a: &Msa,
    b: &Msa,
    m: &SubstMatrix,
    g: GapModel,
    dp: MsaDp,
    store: &dyn CheckpointStore,
    progress: &dyn ProgressSink,
) -> Result<(Msa, Path, f64)> {
    check_gaps(g)?;
    check_dp(dp)?;
    let (msa, path, score) = merge_core(a, b, m, g, dp, None, None, store, progress)?;
    Ok((msa, path, from_units(score as i64)))
}

/// One merge: optional diagonal band `(lo, hi)` (on `j - i`, profile
/// coordinates) and optional per-cell bonus. Returns the internal score.
#[allow(clippy::too_many_arguments)]
pub(crate) fn merge_core(
    a: &Msa,
    b: &Msa,
    m: &SubstMatrix,
    g: GapModel,
    dp: MsaDp,
    band: Option<(i64, i64)>,
    bonus: Option<RowBonus>,
    store: &dyn CheckpointStore,
    progress: &dyn ProgressSink,
) -> Result<(Msa, Path, i32)> {
    let pa = Profile::from_msa(a, m)?;
    let pb = Profile::from_msa(b, m)?;
    let base = ProfileScorer::new(&pa, &pb, m, g);
    let wrapped;
    let scorer: &dyn CellScorer = match bonus {
        Some(rows) => {
            wrapped = BonusScorer::new(base, rows);
            &wrapped
        }
        None => &base,
    };
    let p = DpProblem {
        mode: Mode::Global,
        gaps: g,
        scorer,
        kernel: dp.kernel,
    };
    let grid = TileGrid {
        m: pa.len(),
        n: pb.len(),
        tile: dp.tile,
    };
    let mask = band.map(|(lo, hi)| TileMask::band(grid, lo, hi));
    let s = run_forward_masked(&p, grid, store, progress, mask.as_ref())?;
    let path = traceback_masked(&p, &s, store, mask.as_ref())?;
    Ok((apply_path(a, b, &path), path, s.score))
}

/// The merged MSA of a Global path over the columns of `a` and `b`.
fn apply_path(a: &Msa, b: &Msa, path: &Path) -> Msa {
    let len = path.ops.len();
    let mut rows: Vec<Vec<u8>> = (0..a.nseq() + b.nseq())
        .map(|_| Vec::with_capacity(len))
        .collect();
    let (mut i, mut j) = (0, 0);
    for op in &path.ops {
        let (ta, tb) = match op {
            Op::Diag => (true, true),
            Op::Up => (true, false),
            Op::Left => (false, true),
        };
        let (ra, rb) = rows.split_at_mut(a.nseq());
        for (out, src) in ra.iter_mut().zip(&a.rows) {
            out.push(if ta { src[i] } else { GAP });
        }
        for (out, src) in rb.iter_mut().zip(&b.rows) {
            out.push(if tb { src[j] } else { GAP });
        }
        i += ta as usize;
        j += tb as usize;
    }
    Msa {
        ids: a.ids.iter().chain(&b.ids).cloned().collect(),
        rows,
    }
}

/// [`AwError::InvalidInput`] for tile 0, [`AwError::Unsupported`] for a
/// kernel that cannot run here.
pub(crate) fn check_dp(dp: MsaDp) -> Result<()> {
    if dp.tile == 0 {
        return Err(AwError::InvalidInput("msa tile must be > 0".into()));
    }
    dp.kernel.resolve().map(|_| ())
}

pub(crate) fn check_gaps(g: GapModel) -> Result<()> {
    if g.open > 0 || g.extend > 0 || g.open > g.extend {
        return Err(AwError::InvalidInput(format!(
            "gap penalties must satisfy open <= extend <= 0 (open {}, extend {})",
            from_units(g.open as i64),
            from_units(g.extend as i64)
        )));
    }
    Ok(())
}

/// `tree` must be a [`super::build_tree`]-shaped tree over `n` taxa:
/// `2n − 1` nodes, every taxon on exactly one leaf, children before parents,
/// every non-root node the child of exactly one node.
fn check_tree(tree: &Tree, n: usize) -> Result<()> {
    let bad = |msg: String| Err(AwError::InvalidInput(format!("guide tree: {msg}")));
    if tree.nodes.len() != 2 * n - 1 {
        return bad(format!(
            "{} nodes for {n} sequences (expected {})",
            tree.nodes.len(),
            2 * n - 1
        ));
    }
    let mut taxon_seen = vec![false; n];
    let mut is_child = vec![false; tree.nodes.len()];
    for (k, node) in tree.nodes.iter().enumerate() {
        match (node.children, node.leaf) {
            (None, Some(t)) if t < n && !taxon_seen[t] => taxon_seen[t] = true,
            (Some((l, r)), None) if l < k && r < k && l != r && !is_child[l] && !is_child[r] => {
                is_child[l] = true;
                is_child[r] = true;
            }
            _ => return bad(format!("node {k} is malformed")),
        }
    }
    if is_child[tree.root()] || is_child.iter().filter(|&&c| !c).count() != 1 {
        return bad("nodes do not form one rooted tree".into());
    }
    Ok(())
}

/// Build an MSA of `seqs` along `tree` with `builder`.
///
/// Every internal node of `tree`, in [`Tree::merge_order`], merges its two
/// children's MSAs with a profile-profile [`Mode::Global`] DP through the
/// tiled engine ([`ProfileScorer`], tile and kernel from `dp`), as in
/// [`merge_msas`]: the left child's rows become DP rows, the right child's
/// DP columns.
///
/// - [`Builder::Progressive`]: the plain profile DP (upstream
///   `build_profile`).
/// - [`Builder::FftBanded`]: the profile DP restricted to tiles touching a
///   diagonal band around the FFT cross-correlation offset of the two
///   profiles' consensus sequences (see [`super::fft_band`]).
/// - [`Builder::Library`]: the profile DP plus a per-cell consistency bonus
///   from a T-Coffee-style extended library of pairwise global alignments
///   (see the `library` module docs for the weights and scale).
///
/// Objective vs SP: the DP maximises the profile objective, in which a
/// residue-vs-gap pair inside a column always costs `extend`, never `open`
/// (see [`ProfileScorer`]); it is not the [`super::sp_score`] of the
/// result. [`super::best_of`] compares SP scores.
///
/// Output: rows in input order (`seqs[k]` is row `k`, id `seqs[k].id`),
/// whatever the merge order; ungapped, each row is its input sequence.
/// One [`MergeStep`] per merge, in merge order; merge `k` has run id
/// `"<builder.name()>-m<k>"`.
///
/// Stores (the pairwise rule): with `playback`, `store_for(run_id)` is called
/// once per merge, in merge order, and supplies that merge's checkpoint
/// store. Without it `store_for` is never called; each merge uses a private
/// [`MemStore`] that is dropped after the merge. Playback does not change the
/// result.
///
/// Progress: stage [`Builder::stage`] with one `Advance { n: 1 }` per merge
/// (the engine runs report nothing). [`Builder::Library`] first reports
/// stage [`super::STAGE_LIBRARY_PAIRS`], one advance per pair.
///
/// Errors ([`AwError::InvalidInput`]): fewer than 2 sequences
/// (`"msa needs at least 2 sequences"`), a tree that is not over
/// `seqs.len()` taxa (see [`super::build_tree`]), gaps outside
/// `open <= extend <= 0`, a matrix with more than 31 slots, tile 0;
/// [`AwError::Unsupported`] for a kernel that cannot run here. `store_for`
/// and store errors propagate.
#[allow(clippy::too_many_arguments)]
pub fn build(
    builder: Builder,
    seqs: &[SeqRecord],
    tree: &Tree,
    m: &SubstMatrix,
    g: GapModel,
    dp: MsaDp,
    store_for: &dyn Fn(&str) -> Result<Box<dyn CheckpointStore>>,
    playback: bool,
    progress: &dyn ProgressSink,
) -> Result<(Msa, Vec<MergeStep>)> {
    let n = seqs.len();
    if n < 2 {
        return Err(AwError::InvalidInput(NEED_TWO.into()));
    }
    check_tree(tree, n)?;
    check_gaps(g)?;
    check_dp(dp)?;
    let library = match builder {
        Builder::Library => Some(PairLibrary::build(seqs, m, g, progress)?),
        _ => None,
    };
    let alphabet = signal_alphabet(seqs);

    // Per node: its MSA and the input index of each row.
    let mut nodes: Vec<Option<(Msa, Vec<usize>)>> = tree
        .nodes
        .iter()
        .map(|node| {
            node.leaf.map(|t| {
                let msa = Msa {
                    ids: vec![seqs[t].id.clone()],
                    rows: vec![seqs[t].seq.clone()],
                };
                (msa, vec![t])
            })
        })
        .collect();
    let order = tree.merge_order();
    progress.event(ProgressEvent::StageStart {
        id: builder.stage().into(),
        label: format!("MSA merges ({})", builder.name()),
        total: order.len() as u64,
    });
    let mut steps = Vec::with_capacity(order.len());
    for (index, &node) in order.iter().enumerate() {
        let (l, r) = tree.nodes[node]
            .children
            .expect("merge_order lists internal nodes");
        let taken = (nodes[l].take(), nodes[r].take());
        let (Some((a, ta)), Some((b, tb))) = taken else {
            return Err(AwError::InvalidInput(format!(
                "guide tree: node {node} merges a child that is not ready"
            )));
        };
        let run_id = merge_run_id(builder, index);
        let band = match builder {
            Builder::FftBanded => Some(merge_band(&a, &b, alphabet)),
            _ => None,
        };
        let bonus = library.as_ref().map(|lib| lib.bonus(&a, &ta, &b, &tb));
        let private;
        let owned;
        let store: &dyn CheckpointStore = if playback {
            owned = store_for(&run_id)?;
            owned.as_ref()
        } else {
            private = MemStore::new();
            &private
        };
        let (merged, path, score) = merge_core(&a, &b, m, g, dp, band, bonus, store, &NoProgress)?;
        steps.push(MergeStep {
            index,
            left: l,
            right: r,
            left_len: a.len(),
            right_len: b.len(),
            score: from_units(score as i64),
            run_id,
            path,
            band,
        });
        nodes[node] = Some((merged, [ta, tb].concat()));
        progress.event(ProgressEvent::Advance {
            id: builder.stage().into(),
            n: 1,
        });
    }
    progress.event(ProgressEvent::StageEnd {
        id: builder.stage().into(),
    });

    let (msa, taxa) = nodes[tree.root()]
        .take()
        .expect("check_tree: the root holds every sequence");
    // Back to input order.
    let mut rows = vec![Vec::new(); n];
    for (row, t) in msa.rows.into_iter().zip(taxa) {
        rows[t] = row;
    }
    let ids = seqs.iter().map(|s| s.id.clone()).collect();
    Ok((Msa { ids, rows }, steps))
}

/// What [`replay_merges`] hands its callback for a wanted step.
pub(crate) enum Replayed<'s> {
    /// The recomputed store and the merge's tile mask (`Some` when banded).
    Store(&'s MemStore, Option<&'s TileMask>),
    /// The recomputed merge's path or score differs from the record (the
    /// step is skipped; later steps still replay from the recorded paths).
    Mismatch,
}

/// The callback of [`replay_merges`].
pub(crate) type MergeVisit<'a> = dyn FnMut(&MergeStep, Replayed<'_>) -> Result<()> + 'a;

/// Recompute the checkpoint stores of chosen merges of a finished
/// [`build`], without the original stores.
///
/// `builder`, `seqs`, `tree`, `m`, `g` and `dp` must be those of the build
/// that produced `steps` (its [`MergeStep`]s, in merge order). Each
/// node's MSA is rebuilt from the leaves by applying the recorded
/// [`MergeStep::path`]s, so the merges themselves are not re-run; a merge
/// for which `want` is true is re-run into a fresh [`MemStore`] (with its
/// recorded band, and for [`Builder::Library`] the library bonus; the
/// library is rebuilt once, only if some merge is wanted) and `visit`
/// receives the step and [`Replayed::Store`] (the store and the merge's
/// tile mask, `Some` for a banded merge), or [`Replayed::Mismatch`] when
/// the recomputed path or score differs from the record.
///
/// Errors: `InvalidInput` when `steps` do not fit `tree` and `seqs`
/// (step count, children, profile lengths or path ends); errors of the DP
/// and of `visit` propagate.
#[allow(clippy::too_many_arguments)]
pub(crate) fn replay_merges(
    builder: Builder,
    seqs: &[SeqRecord],
    tree: &Tree,
    m: &SubstMatrix,
    g: GapModel,
    dp: MsaDp,
    steps: &[MergeStep],
    want: &dyn Fn(&MergeStep) -> bool,
    visit: &mut MergeVisit<'_>,
) -> Result<()> {
    check_tree(tree, seqs.len())?;
    check_gaps(g)?;
    check_dp(dp)?;
    let bad = |msg: String| AwError::InvalidInput(format!("merge replay: {msg}"));
    let library = match builder {
        Builder::Library if steps.iter().any(want) => {
            Some(PairLibrary::build(seqs, m, g, &NoProgress)?)
        }
        _ => None,
    };
    let mut nodes: Vec<Option<(Msa, Vec<usize>)>> = tree
        .nodes
        .iter()
        .map(|node| {
            node.leaf.map(|t| {
                let msa = Msa {
                    ids: vec![seqs[t].id.clone()],
                    rows: vec![seqs[t].seq.clone()],
                };
                (msa, vec![t])
            })
        })
        .collect();
    let order = tree.merge_order();
    if order.len() != steps.len() {
        return Err(bad(format!(
            "{} steps for {} merges",
            steps.len(),
            order.len()
        )));
    }
    for (&node, s) in order.iter().zip(steps) {
        let (l, r) = tree.nodes[node]
            .children
            .expect("merge_order lists internal nodes");
        if (l, r) != (s.left, s.right) {
            return Err(bad(format!(
                "step {} merges {:?}, tree {:?}",
                s.index,
                (s.left, s.right),
                (l, r)
            )));
        }
        let (Some((a, ta)), Some((b, tb))) = (nodes[l].take(), nodes[r].take()) else {
            return Err(bad(format!("step {}: a child is not ready", s.index)));
        };
        if (a.len(), b.len()) != (s.left_len, s.right_len)
            || (s.path.start, s.path.end) != ((0, 0), (a.len(), b.len()))
        {
            return Err(bad(format!("step {} does not fit its profiles", s.index)));
        }
        if want(s) {
            let bonus = library.as_ref().map(|lib| lib.bonus(&a, &ta, &b, &tb));
            let mem = MemStore::new();
            let (_, path, score) = merge_core(&a, &b, m, g, dp, s.band, bonus, &mem, &NoProgress)?;
            if path != s.path || from_units(score as i64) != s.score {
                visit(s, Replayed::Mismatch)?;
            } else {
                let grid = TileGrid {
                    m: a.len(),
                    n: b.len(),
                    tile: dp.tile,
                };
                let mask = s.band.map(|(lo, hi)| TileMask::band(grid, lo, hi));
                visit(s, Replayed::Store(&mem, mask.as_ref()))?;
            }
        }
        nodes[node] = Some((apply_path(&a, &b, &s.path), [ta, tb].concat()));
    }
    Ok(())
}

/// Run all three builders ([`build`]) and return their results in the order
/// Progressive, FftBanded, Library.
///
/// With feature `native` they run concurrently with nested `rayon::join`
/// (Progressive ‖ (FftBanded ‖ Library)); without it, sequentially. Each
/// builder is deterministic and independent, so the result is identical
/// either way. `store_for` must be `Sync` here, as all three builders may
/// call it concurrently (with their distinct run ids). Progress events of
/// the three builders interleave under `native`; their stage ids differ.
///
/// Errors: the first failing builder's error, in the order above.
#[allow(clippy::type_complexity, clippy::too_many_arguments)]
pub fn build_all(
    seqs: &[SeqRecord],
    tree: &Tree,
    m: &SubstMatrix,
    g: GapModel,
    dp: MsaDp,
    store_for: &(dyn Fn(&str) -> Result<Box<dyn CheckpointStore>> + Sync),
    playback: bool,
    progress: &dyn ProgressSink,
) -> Result<Vec<(Builder, Msa, Vec<MergeStep>)>> {
    let run = |b: Builder| {
        build(b, seqs, tree, m, g, dp, store_for, playback, progress).map(|(msa, s)| (b, msa, s))
    };
    #[cfg(feature = "native")]
    let (p, (f, l)) = rayon::join(
        || run(Builder::Progressive),
        || rayon::join(|| run(Builder::FftBanded), || run(Builder::Library)),
    );
    #[cfg(not(feature = "native"))]
    let (p, f, l) = (
        run(Builder::Progressive),
        run(Builder::FftBanded),
        run(Builder::Library),
    );
    Ok(vec![p?, f?, l?])
}
