//! Sequence records, FASTA reading and turning Python inputs into core
//! records plus the manifest's input files and warnings.
//!
//! Every input goes through core's FASTA parser, so the Python API makes
//! the same changes as the CLI and reports each one as a `Warning`
//! (lowercase folded, gaps removed, unknown characters mapped, ids
//! renamed):
//!
//! - Records from [`read_fasta`] are already parsed. They keep a handle on
//!   their file (name, bytes as read, reading warnings), so a bundle lists
//!   and hashes the real file and its warnings, as the CLI's would.
//! - Plain strings and records made in Python are written as FASTA records
//!   into one synthetic input file, [`PY_INPUT`], which is parsed with
//!   `parse_fasta` and becomes the bundle's input (its bytes are the
//!   sequences exactly as given).

use std::io::Read;
use std::path::PathBuf;
use std::sync::Arc;

use alignwave_core::{
    detect_alphabet, make_ids_unique, parse_fasta, Alphabet, SeqRecord, SubstMatrix, Warning,
};
use pyo3::exceptions::{PyOSError, PyTypeError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

use crate::run::{py_err, value_err};

/// Name of the synthetic input file of strings and Python-made records.
pub const PY_INPUT: &str = "python_input.fasta";

pyo3::create_exception!(
    alignwave,
    AlignwaveWarning,
    pyo3::exceptions::PyUserWarning,
    "An input was changed (case folded, gaps removed, characters mapped, \
     ids renamed). The same warning is in the result's `warnings` and the \
     bundle manifest."
);

/// One input file as read.
#[derive(Debug)]
pub struct Origin {
    pub name: String,
    pub bytes: Vec<u8>,
    pub warnings: Vec<Warning>,
}

/// A FASTA record: `id` (header up to the first whitespace),
/// `description` (the rest of the header), `seq` and the file it came
/// from. `Record(id, seq, description="")` makes one in Python; its
/// sequence is checked and normalised like a FASTA record when it is used.
#[pyclass(frozen, name = "Record", module = "alignwave")]
#[derive(Debug, Clone)]
pub struct PyRecord {
    pub rec: SeqRecord,
    pub origin: Option<Arc<Origin>>,
}

#[pymethods]
impl PyRecord {
    #[new]
    #[pyo3(signature = (id, seq, description = String::new()))]
    fn new(id: String, seq: String, description: String) -> PyRecord {
        let original_header = if description.is_empty() {
            id.clone()
        } else {
            format!("{id} {description}")
        };
        PyRecord {
            rec: SeqRecord {
                id,
                description,
                original_header,
                seq: seq.into_bytes(),
                source_file: String::new(),
            },
            origin: None,
        }
    }

    #[getter]
    fn id(&self) -> &str {
        &self.rec.id
    }

    #[getter]
    fn seq(&self) -> String {
        String::from_utf8_lossy(&self.rec.seq).into_owned()
    }

    #[getter]
    fn description(&self) -> &str {
        &self.rec.description
    }

    #[getter]
    fn original_header(&self) -> &str {
        &self.rec.original_header
    }

    /// The file the record was read from (empty for a record made in
    /// Python).
    #[getter]
    fn source_file(&self) -> &str {
        &self.rec.source_file
    }

    fn __len__(&self) -> usize {
        self.rec.seq.len()
    }

    fn __repr__(&self) -> String {
        format!(
            "Record(id={:?}, len={}, source_file={:?})",
            self.rec.id,
            self.rec.seq.len(),
            self.rec.source_file
        )
    }
}

/// Read a FASTA file (plain or gzip, by magic bytes) into records. Ids are
/// made unique (duplicates get `_2`, `_3`, ...). Every change to the input
/// is reported with `warnings.warn(..., AlignwaveWarning)` and kept for
/// the results and bundles made from these records.
#[pyfunction]
pub fn read_fasta(py: Python<'_>, path: PathBuf) -> PyResult<Vec<PyRecord>> {
    let name = path.display().to_string();
    let fail = |e: &dyn std::fmt::Display| PyOSError::new_err(format!("cannot read '{name}': {e}"));
    let bytes = std::fs::read(&path).map_err(|e| fail(&e))?;
    let parsed = if bytes.starts_with(&[0x1f, 0x8b]) {
        let mut plain = Vec::new();
        flate2::read::MultiGzDecoder::new(&bytes[..])
            .read_to_end(&mut plain)
            .map_err(|e| fail(&e))?;
        parse_fasta(&plain, &name)
    } else {
        parse_fasta(&bytes, &name)
    };
    let (mut records, mut warnings) = parsed.map_err(py_err)?;
    make_ids_unique(&mut records, &mut warnings);
    emit(py, &warnings)?;
    let origin = Arc::new(Origin {
        name,
        bytes,
        warnings,
    });
    Ok(records
        .into_iter()
        .map(|rec| PyRecord {
            rec,
            origin: Some(Arc::clone(&origin)),
        })
        .collect())
}

/// `warnings.warn` each warning as an [`AlignwaveWarning`].
fn emit(py: Python<'_>, ws: &[Warning]) -> PyResult<()> {
    let cat = py.get_type::<AlignwaveWarning>();
    for w in ws {
        let msg = std::ffi::CString::new(format!("{}: {}", w.code, w.message))
            .unwrap_or_else(|_| c"alignwave input warning".to_owned());
        PyErr::warn(py, &cat, &msg, 1)?;
    }
    Ok(())
}

/// One Python sequence argument: a string or a [`PyRecord`].
pub enum SeqIn {
    Str(String),
    Rec(PyRecord),
}

impl SeqIn {
    pub fn extract(obj: &Bound<'_, PyAny>, what: &str) -> PyResult<SeqIn> {
        if let Ok(r) = obj.extract::<PyRef<'_, PyRecord>>() {
            return Ok(SeqIn::Rec(r.clone()));
        }
        if let Ok(s) = obj.extract::<String>() {
            return Ok(SeqIn::Str(s));
        }
        Err(PyTypeError::new_err(format!(
            "{what} must be a str or an alignwave.Record, not {}",
            obj.get_type().name()?
        )))
    }
}

/// Core records for a run, the input files to hash into the manifest and
/// the warnings of every change made to them.
pub struct Inputs {
    pub records: Vec<SeqRecord>,
    pub files: Vec<(String, Vec<u8>)>,
    pub warnings: Vec<Warning>,
}

/// How ids are made unique, as the CLI does for the same inputs.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum Ids {
    /// `align`: each argument stands for its own input file, and the CLI
    /// renames only within a file, so ids are left as they are.
    AsGiven,
    /// `msa`: unique within the synthetic file (as within any FASTA file),
    /// then over all records (the CLI's `msa` does both).
    Unique,
}

/// Turn `items` into [`Inputs`] (see the module docs). `default_id(k)` is
/// the id of the k-th item when it is a plain string. Warnings about the
/// synthetic input and id renames are also emitted as
/// [`AlignwaveWarning`]s (those of files were emitted by [`read_fasta`]).
pub fn gather(
    py: Python<'_>,
    items: Vec<SeqIn>,
    default_id: impl Fn(usize) -> String,
    ids: Ids,
) -> PyResult<Inputs> {
    // Synthetic FASTA of the strings and Python-made records.
    let mut text = String::new();
    let mut synthetic = 0usize;
    // Per item: Ok(record) for file records, Err(index into the parsed
    // synthetic records).
    let mut slots: Vec<std::result::Result<SeqRecord, usize>> = Vec::with_capacity(items.len());
    let mut files: Vec<(String, Vec<u8>)> = Vec::new();
    let mut warnings: Vec<Warning> = Vec::new();
    let mut seen: Vec<*const Origin> = Vec::new();
    let mut py_slot: Option<usize> = None;
    for (k, item) in items.into_iter().enumerate() {
        let (id, desc, seq) = match item {
            SeqIn::Rec(PyRecord {
                rec,
                origin: Some(o),
            }) => {
                if !seen.contains(&Arc::as_ptr(&o)) {
                    seen.push(Arc::as_ptr(&o));
                    files.push((o.name.clone(), o.bytes.clone()));
                    warnings.extend(o.warnings.iter().cloned());
                }
                slots.push(Ok(rec));
                continue;
            }
            SeqIn::Rec(PyRecord { rec, origin: None }) => (
                rec.id,
                rec.description,
                String::from_utf8_lossy(&rec.seq).into_owned(),
            ),
            SeqIn::Str(s) => (default_id(k), String::new(), s),
        };
        if id.is_empty() || id.chars().any(char::is_whitespace) || id.contains('>') {
            return Err(value_err(format!(
                "record id {id:?} must be non-empty, without whitespace or '>'"
            )));
        }
        if desc.contains(['\n', '\r']) {
            return Err(value_err(format!(
                "description of record '{id}' must be one line"
            )));
        }
        if seq.contains('>') {
            return Err(value_err(format!(
                "sequence '{id}' contains '>': pass one sequence per string"
            )));
        }
        text.push('>');
        text.push_str(&id);
        if !desc.is_empty() {
            text.push(' ');
            text.push_str(&desc);
        }
        text.push('\n');
        text.push_str(&seq);
        text.push('\n');
        if py_slot.is_none() {
            py_slot = Some(files.len());
            files.push((PY_INPUT.to_string(), Vec::new()));
        }
        slots.push(Err(synthetic));
        synthetic += 1;
    }
    let mut parsed: Vec<SeqRecord> = Vec::new();
    if let Some(at) = py_slot {
        let (recs, ws) = parse_fasta(text.as_bytes(), PY_INPUT).map_err(py_err)?;
        if recs.len() != synthetic {
            return Err(value_err(format!(
                "expected {synthetic} sequence(s), parsed {}",
                recs.len()
            )));
        }
        let (mut recs, mut ws) = (recs, ws);
        if ids == Ids::Unique {
            make_ids_unique(&mut recs, &mut ws);
        }
        emit(py, &ws)?;
        parsed = recs;
        warnings.extend(ws);
        files[at].1 = text.into_bytes();
    }
    let mut parsed: Vec<Option<SeqRecord>> = parsed.into_iter().map(Some).collect();
    let mut records: Vec<SeqRecord> = slots
        .into_iter()
        .map(|s| match s {
            Ok(r) => r,
            Err(i) => parsed[i]
                .take()
                .expect("each synthetic record is used once"),
        })
        .collect();
    if ids == Ids::Unique {
        // Records of different files may still clash.
        let mut ws = Vec::new();
        make_ids_unique(&mut records, &mut ws);
        emit(py, &ws)?;
        warnings.extend(ws);
    }
    Ok(Inputs {
        records,
        files,
        warnings,
    })
}

pub fn parse_alphabet(s: Option<&str>, seqs: &[&SeqRecord]) -> PyResult<Alphabet> {
    match s.map(str::to_ascii_lowercase).as_deref() {
        None => {
            let all: Vec<u8> = seqs.iter().flat_map(|r| r.seq.iter().copied()).collect();
            Ok(detect_alphabet(&all))
        }
        Some("dna") => Ok(Alphabet::Dna),
        Some("rna") => Ok(Alphabet::Rna),
        Some("protein") => Ok(Alphabet::Protein),
        Some(x) => Err(value_err(format!(
            "unknown alphabet '{x}' (dna, rna or protein)"
        ))),
    }
}

/// `matrix`: a built-in name (case-insensitive), else an NCBI matrix file;
/// none: the alphabet's default. As the CLI's `--matrix`.
pub fn load_matrix(spec: Option<&str>, alpha: Alphabet) -> PyResult<SubstMatrix> {
    let Some(spec) = spec else {
        return SubstMatrix::builtin(alignwave_core::default_matrix(alpha)).map_err(py_err);
    };
    match SubstMatrix::builtin(spec) {
        Ok(m) => Ok(m),
        Err(e) => {
            let p = std::path::Path::new(spec);
            if !p.is_file() {
                return Err(value_err(format!("matrix: {e} (and no file '{spec}')")));
            }
            let text = std::fs::read_to_string(p)
                .map_err(|err| PyOSError::new_err(format!("cannot read '{spec}': {err}")))?;
            let name = p
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| spec.to_string());
            SubstMatrix::from_ncbi(&name, &text).map_err(py_err)
        }
    }
}

/// Warnings as Python dicts `{"code": ..., "message": ...}`.
pub fn warnings_list<'py>(py: Python<'py>, ws: &[Warning]) -> PyResult<Bound<'py, PyList>> {
    let out = PyList::empty(py);
    for w in ws {
        let d = PyDict::new(py);
        d.set_item("code", w.code)?;
        d.set_item("message", &w.message)?;
        out.append(d)?;
    }
    Ok(out)
}
