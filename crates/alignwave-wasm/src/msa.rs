//! The MSA in the browser: the orchestrator plans it ([`plan_msa`]: gap
//! search, distances, guide tree, as whole-job steps with progress), runs
//! each builder's merges as tile jobs ([`msa_next_merge`], the tile calls,
//! [`msa_complete_merge`]) and finishes it ([`msa_finish`]: best builder,
//! refinement, consensus). The result equals native `run_msa` for the same
//! options (core's `prepare_msa`, `StepwiseBuild` and `finish_msa` are the
//! pieces `run_msa` itself is made of).

use std::rc::Rc;

use alignwave_core::msa::{
    finish_msa, prepare_msa, MergeTask, MsaOptions, MsaPrepared, MsaResult, StepwiseBuild,
};
use alignwave_core::{from_units, Builder, Result};
use js_sys::Function;
use serde_json::{json, Value};
use wasm_bindgen::prelude::*;

use crate::convert::{
    err, from_js, gaps_full_json, grid_json, invalid, parse_builder, parse_records, path_json,
    to_js, warnings_json, with_progress, JsProgress, MatrixSpec, MsaOpts,
};
use crate::job::{merge_job, register_job, with_job, GapUnits, JobSpec, MsaIn, ResultEntry};
use crate::registry::{self, Entry};

type JsResult<T> = std::result::Result<T, JsError>;

pub(crate) struct MsaSession {
    opts: MsaOptions,
    matrix: MatrixSpec,
    /// `None` once finished.
    prep: Option<MsaPrepared>,
    builds: Vec<Option<StepwiseBuild>>,
    /// Per build: the merge out as a tile job (task and job handle).
    pending: Vec<Option<(MergeTask, u32)>>,
}

impl MsaSession {
    fn build_index(&self, name: &str) -> Result<usize> {
        let b = parse_builder(name)?;
        let prep = self
            .prep
            .as_ref()
            .ok_or_else(|| invalid("this msa session is already finished"))?;
        prep.builders
            .iter()
            .position(|&x| x == b)
            .ok_or_else(|| invalid(format!("builder '{}' is not in this msa", b.name())))
    }
}

fn build_mut(builds: &mut [Option<StepwiseBuild>], k: usize) -> Result<&mut StepwiseBuild> {
    builds
        .get_mut(k)
        .and_then(Option::as_mut)
        .ok_or_else(|| invalid("this msa session is already finished"))
}

fn session(h: u32) -> Result<Rc<std::cell::RefCell<MsaSession>>> {
    registry::msa(h)
}

/// Plan an MSA of `records` (as `parse_inputs` returns them; ids must be
/// unique) and start its builders.
///
/// `opts`: `{alphabet?, matrix?, gap_open?, gap_extend?, ref_gaps?: {open,
/// extend}, tree?: "upgma"|"nj", builders?: ["progressive", "fft",
/// "library"], refine_rounds?, refine_iters?, seed?, tile?, kernel?,
/// playback?}`, defaults as the CLI's `msa` (gaps by grid search under the
/// matrix's reference gaps, UPGMA, all three builders, 3 x 10 refinement,
/// seed 42, tile 64). Leave out Library when `library_recommended` says
/// so.
///
/// Runs in this worker, reporting to `on_progress(event)`: the gap search
/// when gaps are not given, the distances, the tree and the Library
/// builder's pair library.
///
/// Returns `{msa, gaps, grid, newick, builders: [{name, merges}], kernel,
/// tile, warnings}` (`msa` the session handle, `grid` the gap grid or
/// `null`).
#[wasm_bindgen]
pub fn plan_msa(
    records: JsValue,
    opts: JsValue,
    on_progress: Option<Function>,
) -> JsResult<JsValue> {
    let run = || -> Result<JsValue> {
        let seqs = parse_records(records)?;
        let mo: MsaOpts = from_js(opts, "msa options")?;
        let opts = mo.to_options(&seqs)?;
        let matrix = mo
            .matrix
            .clone()
            .unwrap_or_else(|| MatrixSpec::Builtin(opts.matrix.name.clone()));
        let _guard = with_progress(on_progress);
        let prep = prepare_msa(seqs, &opts, &JsProgress)?;
        let builds = prep
            .builders
            .iter()
            .map(|&b| {
                StepwiseBuild::new(
                    b,
                    &prep.seqs,
                    &prep.tree,
                    &opts.matrix,
                    prep.gaps,
                    prep.dp,
                    &JsProgress,
                )
                .map(Some)
            })
            .collect::<Result<Vec<_>>>()?;
        let ids: Vec<String> = prep.seqs.iter().map(|s| s.id.clone()).collect();
        let v = json!({
            "gaps": gaps_full_json(prep.gaps),
            "grid": prep.grid.as_ref().map(grid_json),
            "newick": prep.tree.to_newick(&ids),
            "builders": builds.iter().flatten().map(|b| json!({
                "name": b.builder().name(), "merges": b.merges(),
            })).collect::<Vec<_>>(),
            "kernel": prep.dp.kernel.name(),
            "tile": prep.dp.tile,
            "warnings": warnings_json(&prep.warnings),
        });
        let n = builds.len();
        let h = registry::insert(Entry::Msa(Rc::new(std::cell::RefCell::new(MsaSession {
            opts,
            matrix,
            prep: Some(prep),
            builds,
            pending: (0..n).map(|_| None).collect(),
        }))));
        let mut v = v;
        v["msa"] = json!(h);
        to_js(&v)
    };
    run().map_err(err)
}

/// The next merge of `builder` (`"progressive"`, `"fft"` or `"library"`)
/// as a new tile job, or `null` when the builder has merged everything.
/// The job scores with native's profile scorer (plus the library bonus) and,
/// for `fft`, computes only the tiles of the FFT band. Drive its tiles as
/// for a pairwise job, trace it ([`crate::traceback_begin`] /
/// [`crate::traceback_step`] or [`crate::traceback`]), then
/// [`msa_complete_merge`]. If the job cannot be set up the merge goes back
/// to the builder (the error is thrown and the session stays usable). One merge per builder is out at a time; the
/// builders are independent and may interleave.
///
/// Returns the job's plan (as `plan_pairwise`) plus `{index, left, right,
/// band}` (`band`: `[lo, hi]` on `j - i`, or `null`).
#[wasm_bindgen]
pub fn msa_next_merge(msa: u32, builder: &str) -> JsResult<JsValue> {
    let run = || -> Result<JsValue> {
        let s = session(msa)?;
        let mut s = s.try_borrow_mut().map_err(|_| registry::busy(msa))?;
        let k = s.build_index(builder)?;
        if s.pending[k].is_some() {
            return Err(invalid(format!(
                "a merge of {builder} is out; complete it first"
            )));
        }
        let (gaps, dp) = match s.prep.as_ref() {
            Some(p) => (p.gaps, p.dp),
            None => return Err(invalid("this msa session is already finished")),
        };
        let matrix = s.matrix.clone();
        let sb = build_mut(&mut s.builds, k)?;
        let Some(task) = sb.next_task()? else {
            return Ok(JsValue::NULL);
        };
        let spec = JobSpec::Merge {
            run_id: task.run_id.clone(),
            a: MsaIn::from_msa(&task.a),
            b: MsaIn::from_msa(&task.b),
            matrix,
            gaps: GapUnits {
                open: gaps.open,
                extend: gaps.extend,
            },
            tile: dp.tile,
            kernel: dp.kernel.name().into(),
            band: task.band,
            bonus: task.bonus.clone(),
        };
        // A merge whose job cannot be set up goes back to the build, so
        // the session stays usable (the same error comes back on retry).
        let (h, mut v) = match merge_job(spec).and_then(register_job) {
            Ok(x) => x,
            Err(e) => {
                sb.cancel(task)?;
                return Err(e);
            }
        };
        v["index"] = json!(task.index);
        v["left"] = json!(task.left);
        v["right"] = json!(task.right);
        v["band"] = json!(task.band.map(|(lo, hi)| [lo, hi]));
        s.pending[k] = Some((task, h));
        to_js(&v)
    };
    run().map_err(err)
}

/// Complete the merge of `builder` whose tile job is `job` (traced with
/// [`crate::traceback`]): records its path and score and builds the merged
/// profile. A job without a path, or with a path that does not span the
/// merge, is refused and the merge stays out. The job stays allocated;
/// free it with `free_job`. Returns
/// `{index, score, completed, merges}`.
#[wasm_bindgen]
pub fn msa_complete_merge(msa: u32, builder: &str, job: u32) -> JsResult<JsValue> {
    let run = || -> Result<JsValue> {
        let s = session(msa)?;
        let mut s = s.try_borrow_mut().map_err(|_| registry::busy(msa))?;
        let k = s.build_index(builder)?;
        match &s.pending[k] {
            Some((_, h)) if *h == job => {}
            Some((_, h)) => {
                return Err(invalid(format!(
                    "the pending merge of {builder} is job {h}, not {job}"
                )))
            }
            None => return Err(invalid(format!("no merge of {builder} is out"))),
        }
        let (score, path) = with_job(job, |j| {
            let sum = j.summary()?;
            let path = j.path.clone().ok_or_else(|| {
                invalid(format!("job {job} has no path yet: run traceback first"))
            })?;
            Ok((sum.score, path))
        })?;
        // Check the path while the task is still pending, so a bad path
        // leaves the merge out (and the session usable).
        if let Some((task, _)) = &s.pending[k] {
            task.check_path(&path)?;
        }
        let Some((task, _)) = s.pending[k].take() else {
            return Err(invalid(format!("no merge of {builder} is out")));
        };
        let index = task.index;
        let sb = build_mut(&mut s.builds, k)?;
        sb.complete(task, path, score)?;
        to_js(&json!({
            "index": index,
            "score": from_units(score as i64),
            "completed": sb.completed(),
            "merges": sb.merges(),
        }))
    };
    run().map_err(err)
}

pub(crate) fn msa_result_json(h: u32, r: &MsaResult) -> Value {
    let rows: Vec<String> = r
        .msa
        .rows
        .iter()
        .map(|x| String::from_utf8_lossy(x).into_owned())
        .collect();
    json!({
        "result": h,
        "msa": {"ids": r.msa.ids, "rows": rows},
        "newick": r.newick,
        "distances": r.distances,
        "identity": r.identity,
        "gaps": gaps_full_json(r.gaps),
        "grid": r.grid.as_ref().map(grid_json),
        "builder_scores": r.builder_scores.iter().map(|(b, s)| json!([b.name(), s])).collect::<Vec<_>>(),
        "chosen": r.chosen.name(),
        "refine_trace": r.refine_trace,
        "steps": r.steps.iter().map(|s| json!({
            "index": s.index, "left": s.left, "right": s.right,
            "left_len": s.left_len, "right_len": s.right_len,
            "score": s.score, "run_id": s.run_id, "band": s.band,
            "ops": path_json(&s.path)["ops"],
        })).collect::<Vec<_>>(),
        "consensus": String::from_utf8_lossy(&r.consensus),
        "conservation": r.conservation.iter().map(|&(a, b)| json!([a, b])).collect::<Vec<_>>(),
        "warnings": warnings_json(&r.warnings),
        "kernel": r.kernel.name(),
    })
}

/// Finish the MSA once every builder has merged everything: the best
/// builder by SP score, refinement (whole-job in this worker, progress to
/// `on_progress`), identity, consensus and conservation. Returns
/// `{result, msa: {ids, rows}, newick, distances, identity, gaps, grid,
/// builder_scores, chosen, refine_trace, steps, consensus, conservation,
/// warnings, kernel}` (SP scores in quarter units, as native's
/// `builder_scores` / `refine_trace`); `result` is a handle for
/// [`crate::build_bundle`] and [`crate::render_plot`]. The session cannot
/// be used afterwards, also when refinement or scoring fails (free it with
/// `free_job`); calls before every merge is complete are refused and leave
/// it as it was.
#[wasm_bindgen]
pub fn msa_finish(msa: u32, on_progress: Option<Function>) -> JsResult<JsValue> {
    let run = || -> Result<JsValue> {
        let s = session(msa)?;
        let mut s = s.try_borrow_mut().map_err(|_| registry::busy(msa))?;
        if s.prep.is_none() {
            return Err(invalid("this msa session is already finished"));
        }
        if s.pending.iter().any(Option::is_some) {
            return Err(invalid("a merge is still out; complete it first"));
        }
        if let Some(sb) = s
            .builds
            .iter()
            .flatten()
            .find(|b| b.completed() < b.merges())
        {
            return Err(invalid(format!(
                "{} of {} merges of {} completed",
                sb.completed(),
                sb.merges(),
                sb.builder().name()
            )));
        }
        // Take the plan and every build together: from here the session is
        // finished, whatever happens.
        let (Some(prep), true) = (s.prep.take(), s.builds.iter().all(Option::is_some)) else {
            return Err(invalid("this msa session is already finished"));
        };
        let results = std::mem::take(&mut s.builds)
            .into_iter()
            .flatten()
            .map(|sb| {
                let builder: Builder = sb.builder();
                sb.finish().map(|(m, st)| (builder, m, st))
            })
            .collect::<Result<Vec<_>>>()?;
        let _guard = with_progress(on_progress);
        let r = finish_msa(prep, results, &s.opts, &JsProgress)?;
        let opts = s.opts.clone();
        let e = Rc::new(ResultEntry::Msa {
            opts: Box::new(opts),
            result: Box::new(r),
        });
        let h = registry::insert(Entry::Result(e.clone()));
        match &*e {
            ResultEntry::Msa { result, .. } => to_js(&msa_result_json(h, result)),
            ResultEntry::Pair { .. } => Err(invalid("not an msa result")),
        }
    };
    run().map_err(err)
}
