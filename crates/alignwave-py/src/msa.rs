//! `msa` and `MsaResult`.

use std::time::Instant;

use alignwave_core::msa::{
    library_memory_estimate as core_library_estimate, run_msa, Builder, MsaOptions, MsaResult,
    TreeMethod, MSA_TILE,
};
use alignwave_core::{from_units, CheckpointStore, GapModel, MemStore, SeqRecord, Warning};
use numpy::ndarray::Array2;
use numpy::{IntoPyArray, PyArray2};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use crate::input::{gather, load_matrix, parse_alphabet, warnings_list, Ids, Inputs, SeqIn};
use crate::pair::parse_kernel;
use crate::run::{call_text, ms_since, obj, py_err, run, value_err};
use crate::store::Kept;

fn parse_builder(s: &str) -> PyResult<Builder> {
    match s.to_ascii_lowercase().as_str() {
        "progressive" => Ok(Builder::Progressive),
        "fft" | "fft_banded" => Ok(Builder::FftBanded),
        "library" => Ok(Builder::Library),
        _ => Err(value_err(format!(
            "unknown builder '{s}' (progressive, fft or library)"
        ))),
    }
}

fn gaps_tuple(g: GapModel) -> (f64, f64) {
    (from_units(g.open as i64), from_units(g.extend as i64))
}

/// A `u64` seed from any Python integer, or `ValueError`.
fn parse_seed(obj: &Bound<'_, PyAny>) -> PyResult<u64> {
    obj.extract::<u64>()
        .map_err(|_| value_err(format!("seed must be an integer in 0..=2**64-1, not {obj}")))
}

fn matrix_np<'py>(py: Python<'py>, m: &[Vec<f64>]) -> PyResult<Bound<'py, PyArray2<f64>>> {
    let n = m.len();
    let flat: Vec<f64> = m.iter().flatten().copied().collect();
    let arr = Array2::from_shape_vec((n, flat.len().checked_div(n).unwrap_or(0)), flat)
        .map_err(|e| value_err(e.to_string()))?;
    Ok(arr.into_pyarray(py))
}

/// The result of [`msa`].
#[pyclass(frozen, name = "MsaResult", module = "alignwave")]
pub struct PyMsaResult {
    pub r: MsaResult,
    pub opts: MsaOptions,
    pub kept: Option<Kept>,
    pub inputs: Inputs,
    pub msa_ms: u64,
    pub command: String,
}

#[pymethods]
impl PyMsaResult {
    /// Aligned rows, in input order (`-` for gaps).
    #[getter]
    fn rows(&self) -> Vec<String> {
        self.r
            .msa
            .rows
            .iter()
            .map(|r| String::from_utf8_lossy(r).into_owned())
            .collect()
    }

    #[getter]
    fn ids(&self) -> Vec<String> {
        self.r.msa.ids.clone()
    }

    /// The guide tree in Newick format.
    #[getter]
    fn newick(&self) -> &str {
        &self.r.newick
    }

    /// Pairwise identity of the final MSA (fraction 0..1, 1 on the
    /// diagonal): identical residue columns / columns where either row has
    /// a residue. Shape `(n, n)`.
    #[getter]
    fn identity<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        matrix_np(py, &self.r.identity)
    }

    /// The guide-tree distance matrix, shape `(n, n)`.
    #[getter]
    fn distances<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyArray2<f64>>> {
        matrix_np(py, &self.r.distances)
    }

    /// `progressive`, `fft` or `library`.
    #[getter]
    fn chosen_builder(&self) -> &'static str {
        self.r.chosen.name()
    }

    /// SP score of each builder's MSA, by builder name.
    #[getter]
    fn builder_scores(&self) -> Vec<(String, f64)> {
        self.r
            .builder_scores
            .iter()
            .map(|(b, s)| (b.name().to_string(), from_units(*s)))
            .collect()
    }

    /// Best SP after each refinement round.
    #[getter]
    fn refine_trace(&self) -> Vec<f64> {
        self.r.refine_trace.iter().map(|s| from_units(*s)).collect()
    }

    /// SP score of the final MSA.
    #[getter]
    fn sp_score(&self) -> Option<f64> {
        self.r
            .refine_trace
            .last()
            .copied()
            .or_else(|| {
                self.r
                    .builder_scores
                    .iter()
                    .find(|(b, _)| *b == self.r.chosen)
                    .map(|(_, s)| *s)
            })
            .map(from_units)
    }

    /// `(open, extend)` used (given or chosen by the grid search).
    #[getter]
    fn gaps(&self) -> (f64, f64) {
        gaps_tuple(self.r.gaps)
    }

    #[getter]
    fn seed(&self) -> u64 {
        self.opts.seed
    }

    #[getter]
    fn kernel(&self) -> &'static str {
        self.r.kernel.name()
    }

    #[getter]
    fn consensus(&self) -> String {
        String::from_utf8_lossy(&self.r.consensus).into_owned()
    }

    /// Per column `(identity, gap fraction)`.
    #[getter]
    fn conservation(&self) -> Vec<(f64, f64)> {
        self.r.conservation.clone()
    }

    /// The chosen builder's merges: dicts with `index`, `run_id`, `left`,
    /// `right`, `left_len`, `right_len`, `score`.
    #[getter]
    fn steps<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let out = PyList::empty(py);
        for s in &self.r.steps {
            let d = PyDict::new(py);
            d.set_item("index", s.index)?;
            d.set_item("run_id", &s.run_id)?;
            d.set_item("left", s.left)?;
            d.set_item("right", s.right)?;
            d.set_item("left_len", s.left_len)?;
            d.set_item("right_len", s.right_len)?;
            d.set_item("score", s.score)?;
            out.append(d)?;
        }
        Ok(out)
    }

    /// Input changes and the driver's notes (`code`, `message`).
    #[getter]
    fn warnings<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let all: Vec<Warning> = self
            .inputs
            .warnings
            .iter()
            .chain(&self.r.warnings)
            .cloned()
            .collect();
        warnings_list(py, &all)
    }

    fn __repr__(&self) -> String {
        format!(
            "MsaResult(sequences={}, columns={}, chosen_builder={:?})",
            self.r.msa.nseq(),
            self.r.msa.len(),
            self.r.chosen.name()
        )
    }
}

/// Multiple sequence alignment of `seqs` (strings and/or `Record`s).
#[pyfunction]
#[pyo3(signature = (
    seqs, *, alphabet = None, matrix = None, gap_open = None, gap_extend = None,
    ref_gaps = None, tree = "upgma", builders = None, refine_rounds = 3, refine_iters = 10,
    seed = None, tile = MSA_TILE, kernel = "auto", playback = false
))]
#[allow(clippy::too_many_arguments)]
pub fn msa(
    py: Python<'_>,
    seqs: &Bound<'_, PyAny>,
    alphabet: Option<String>,
    matrix: Option<String>,
    gap_open: Option<f64>,
    gap_extend: Option<f64>,
    ref_gaps: Option<(f64, f64)>,
    tree: &str,
    builders: Option<Vec<String>>,
    refine_rounds: usize,
    refine_iters: usize,
    seed: Option<Bound<'_, PyAny>>,
    tile: usize,
    kernel: &str,
    playback: bool,
) -> PyResult<PyMsaResult> {
    if seqs.is_instance_of::<pyo3::types::PyString>() {
        return Err(pyo3::exceptions::PyTypeError::new_err(
            "seqs must be a list of sequences (str or Record), not one str",
        ));
    }
    let mut items = Vec::new();
    for (k, obj) in seqs.try_iter()?.enumerate() {
        items.push(SeqIn::extract(&obj?, &format!("seqs[{k}]"))?);
    }
    let inputs = gather(py, items, |k| format!("seq{}", k + 1), Ids::Unique)?;
    let refs: Vec<&SeqRecord> = inputs.records.iter().collect();
    let alpha = parse_alphabet(alphabet.as_deref(), &refs)?;
    let mut opts = MsaOptions::new(alpha).map_err(py_err)?;
    opts.matrix = load_matrix(matrix.as_deref(), alpha)?;
    opts.gaps = match (gap_open, gap_extend) {
        (Some(o), Some(e)) => Some(GapModel::new(o, e).map_err(py_err)?),
        (None, None) => None,
        _ => {
            return Err(value_err(
                "give both gap_open and gap_extend, or neither (grid search)",
            ))
        }
    };
    opts.ref_gaps = ref_gaps
        .map(|(o, e)| GapModel::new(o, e))
        .transpose()
        .map_err(py_err)?;
    opts.tree = match tree.to_ascii_lowercase().as_str() {
        "upgma" => TreeMethod::Upgma,
        "nj" => TreeMethod::Nj,
        x => return Err(value_err(format!("unknown tree '{x}' (upgma or nj)"))),
    };
    if let Some(bs) = &builders {
        opts.builders = bs
            .iter()
            .map(|b| parse_builder(b))
            .collect::<PyResult<_>>()?;
    }
    opts.refine_rounds = refine_rounds;
    opts.refine_iters = refine_iters;
    if let Some(s) = &seed {
        opts.seed = parse_seed(s)?;
    }
    opts.tile = tile;
    opts.kernel = parse_kernel(kernel)?;
    opts.playback = playback;

    let command = call_text(
        "alignwave.msa",
        &format!("<{} sequences>", inputs.records.len()),
        &[],
        &[
            (
                "alphabet",
                obj(py, format!("{alpha:?}").to_ascii_lowercase())?,
            ),
            ("matrix", obj(py, &opts.matrix.name)?),
            ("gap_open", obj(py, gap_open)?),
            ("gap_extend", obj(py, gap_extend)?),
            ("ref_gaps", obj(py, ref_gaps)?),
            ("tree", obj(py, tree.to_ascii_lowercase())?),
            (
                "builders",
                obj(
                    py,
                    opts.builders.iter().map(|b| b.name()).collect::<Vec<_>>(),
                )?,
            ),
            ("refine_rounds", obj(py, refine_rounds)?),
            ("refine_iters", obj(py, refine_iters)?),
            ("seed", obj(py, opts.seed)?),
            ("tile", obj(py, tile)?),
            ("kernel", obj(py, opts.kernel.name())?),
            ("playback", obj(py, playback)?),
        ],
    )?;

    let kept = Kept::default();
    let (seqs2, opts2, k2) = (inputs.records.clone(), opts.clone(), kept.clone());
    let t = Instant::now();
    let r = run(py, move |sink| {
        let store_for = |id: &str| -> alignwave_core::Result<Box<dyn CheckpointStore>> {
            if opts2.playback {
                Ok(Box::new(k2.store_for(id)))
            } else {
                Ok(Box::new(MemStore::new()))
            }
        };
        run_msa(seqs2, &opts2, &store_for, sink)
    })?;
    let msa_ms = ms_since(t);
    Ok(PyMsaResult {
        r,
        kept: opts.playback.then_some(kept),
        opts,
        inputs,
        msa_ms,
        command,
    })
}

/// Estimated peak heap bytes of the Library builder for `n_seqs`
/// sequences of `total_len` residues in all, at merge tile `tile`: the
/// expected case times 2, capped at the derived worst case
/// (docs/benchmarks.md).
#[pyfunction]
#[pyo3(signature = (n_seqs, total_len, tile = MSA_TILE))]
pub fn library_memory_estimate(n_seqs: usize, total_len: usize, tile: usize) -> u64 {
    core_library_estimate(n_seqs, total_len, tile)
}
