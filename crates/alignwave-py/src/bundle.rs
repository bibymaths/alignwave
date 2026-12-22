//! Bundles (`write_bundle`, `read_bundle` / `open_bundle`, `Bundle`) and
//! `plots`, through the same core writers as the CLI.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use alignwave_core::bundle::{
    write_msa_bundle, write_pairwise_bundle, Bundle, BundleContents, BundleOptions, Environment,
};
use pyo3::exceptions::{PyKeyError, PyOSError, PyTypeError};
use pyo3::prelude::*;
use pyo3::types::PyList;

use crate::msa::PyMsaResult;
use crate::pair::PyPairwiseResult;
use crate::run::{py_err, utc_now, value_err};
use crate::store::run_stores;

/// The web app page, written as every bundle's `viewer.html` (the CLI's
/// build script: `web/dist/index.html`, or a stub).
const VIEWER_HTML: &[u8] = include_bytes!(concat!(env!("OUT_DIR"), "/index.html"));
/// `git rev-parse --short HEAD` at build time, or `unknown`.
const GIT_HASH: &str = env!("ALIGNWAVE_GIT_HASH");

fn file_name(p: &Path) -> String {
    p.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default()
}

/// The bundle contents of a `PairwiseResult` or `MsaResult`.
fn contents(
    py: Python<'_>,
    result: &Bound<'_, PyAny>,
    png: bool,
    no_inputs: bool,
    bundle_name: String,
) -> PyResult<BundleContents> {
    let created = utc_now(py)?;
    let base = |command: &str, files: &[(String, Vec<u8>)], warnings, timings| BundleOptions {
        png,
        no_inputs,
        created_utc: created.clone(),
        command: command.to_string(),
        input_files: files.to_vec(),
        input_warnings: warnings,
        timings_ms: timings,
        viewer_html: VIEWER_HTML.to_vec(),
        bundle_name: bundle_name.clone(),
        // the rayon pool; `simd` comes from the results' kernels
        environment: Some(Environment::native()),
    };
    let mut c = if let Ok(r) = result.cast::<PyPairwiseResult>() {
        let r = r.get();
        let bo = base(
            &r.command,
            &r.inputs.files,
            r.inputs.warnings.clone(),
            BTreeMap::from([("align".to_string(), r.align_ms)]),
        );
        let snap = r.kept.as_ref().map(|k| k.snapshot()).unwrap_or_default();
        let stores = run_stores(&snap);
        py.detach(|| {
            write_pairwise_bundle(
                std::slice::from_ref(&r.r),
                &r.a,
                &r.b,
                &r.opts,
                &stores,
                &bo,
            )
        })
        .map_err(py_err)?
    } else if let Ok(r) = result.cast::<PyMsaResult>() {
        let r = r.get();
        let bo = base(
            &r.command,
            &r.inputs.files,
            r.inputs.warnings.clone(),
            BTreeMap::from([("msa".to_string(), r.msa_ms)]),
        );
        let snap = r.kept.as_ref().map(|k| k.snapshot()).unwrap_or_default();
        let stores = run_stores(&snap);
        py.detach(|| write_msa_bundle(&r.r, &r.opts, &stores, &bo))
            .map_err(py_err)?
    } else {
        return Err(PyTypeError::new_err(format!(
            "expected a PairwiseResult or MsaResult, not {}",
            result.get_type().name()?
        )));
    };
    c.manifest.git_hash = GIT_HASH.to_string();
    Ok(c)
}

/// Write `result` (a `PairwiseResult` or `MsaResult`) as the `.awb`
/// bundle `path`: the same files as the CLI's `--bundle` (spec §7). The
/// file appears only when complete (written as `<path>.part`, then
/// renamed).
#[pyfunction]
#[pyo3(signature = (result, path, *, png = false, no_inputs = false))]
pub fn write_bundle(
    py: Python<'_>,
    result: &Bound<'_, PyAny>,
    path: PathBuf,
    png: bool,
    no_inputs: bool,
) -> PyResult<()> {
    let c = contents(py, result, png, no_inputs, file_name(&path))?;
    py.detach(|| c.write_bundle(&path)).map_err(py_err)
}

/// Write the figures of `result` (the bundle's `plots/`, drawn with
/// charton exactly as the CLI draws them) into `outdir`, creating it.
/// `formats` picks among `pdf`, `svg` and `png`; `png=True` adds PNG.
/// Returns the paths written.
#[pyfunction]
#[pyo3(signature = (result, outdir, formats = vec!["pdf".to_string(), "svg".to_string()], png = false))]
pub fn plots(
    py: Python<'_>,
    result: &Bound<'_, PyAny>,
    outdir: PathBuf,
    formats: Vec<String>,
    png: bool,
) -> PyResult<Vec<String>> {
    let mut want: Vec<String> = Vec::new();
    for f in formats {
        let f = f.to_ascii_lowercase();
        if !matches!(f.as_str(), "pdf" | "svg" | "png") {
            return Err(value_err(format!(
                "unknown plot format '{f}' (pdf, svg or png)"
            )));
        }
        want.push(f);
    }
    if png {
        want.push("png".into());
    }
    let c = contents(
        py,
        result,
        want.iter().any(|f| f == "png"),
        true,
        String::new(),
    )?;
    py.detach(|| -> PyResult<Vec<String>> {
        let zip = c.to_zip().map_err(py_err)?;
        let b = Bundle::open(&zip).map_err(py_err)?;
        std::fs::create_dir_all(&outdir).map_err(|e| {
            PyOSError::new_err(format!("cannot create '{}': {e}", outdir.display()))
        })?;
        let mut written = Vec::new();
        for rel in b.files() {
            let Some(name) = rel.strip_prefix("plots/") else {
                continue;
            };
            let ext = name.rsplit('.').next().unwrap_or("");
            if !want.iter().any(|w| w == ext) {
                continue;
            }
            let p = outdir.join(name);
            std::fs::write(&p, b.read(rel).map_err(py_err)?)
                .map_err(|e| PyOSError::new_err(format!("cannot write '{}': {e}", p.display())))?;
            written.push(p.display().to_string());
        }
        Ok(written)
    })
}

/// An opened `.awb` bundle: its manifest and files.
#[pyclass(frozen, name = "Bundle", module = "alignwave")]
pub struct PyBundle {
    b: Bundle,
    path: String,
}

fn json_loads<'py>(py: Python<'py>, bytes: &[u8]) -> PyResult<Bound<'py, PyAny>> {
    let s = std::str::from_utf8(bytes).map_err(|e| value_err(e.to_string()))?;
    py.import("json")?.call_method1("loads", (s,))
}

#[pymethods]
impl PyBundle {
    /// `manifest.json` as a dict (docs/formats.md, "Result bundle").
    #[getter]
    fn manifest<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        let bytes = self.b.manifest().to_json().map_err(py_err)?;
        json_loads(py, &bytes)
    }

    /// The manifest's warnings (dicts with `code`, `message` and, for a
    /// run's warning, `run_id`).
    #[getter]
    fn warnings<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        self.manifest(py)?.get_item("warnings")
    }

    /// Every file path, sorted.
    #[getter]
    fn files<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        PyList::new(py, self.b.files())
    }

    #[getter]
    fn path(&self) -> &str {
        &self.path
    }

    /// The bytes of file `name` (`KeyError` if there is none).
    fn read(&self, py: Python<'_>, name: &str) -> PyResult<Vec<u8>> {
        if !self.b.files().any(|f| f == name) {
            return Err(PyKeyError::new_err(name.to_string()));
        }
        py.detach(|| self.b.read(name)).map_err(py_err)
    }

    fn __contains__(&self, name: &str) -> bool {
        self.b.files().any(|f| f == name)
    }

    fn __repr__(&self) -> String {
        format!(
            "Bundle(path={:?}, files={})",
            self.path,
            self.b.files().count()
        )
    }
}

/// Open the `.awb` bundle `path` (any front end's). `ValueError` if it is
/// not a bundle; `OSError` if it cannot be read. `open_bundle` is the same
/// function.
#[pyfunction]
pub fn read_bundle(py: Python<'_>, path: PathBuf) -> PyResult<PyBundle> {
    let name = path.display().to_string();
    let bytes = std::fs::read(&path)
        .map_err(|e| PyOSError::new_err(format!("cannot read '{name}': {e}")))?;
    let b = py
        .detach(|| Bundle::open(&bytes))
        .map_err(|e| value_err(format!("'{name}' is not a readable bundle: {e}")))?;
    Ok(PyBundle { b, path: name })
}
