//! Python bindings for alignwave (spec §10): the native module
//! `alignwave._alignwave`, re-exported by the `alignwave` package
//! (`python/alignwave/__init__.py`; typed in `__init__.pyi`).
//!
//! - Every compute call runs with the GIL released, on a worker thread, and
//!   honours Ctrl-C ([`run`]).
//! - Inputs go through core's FASTA parser, so every change is a warning
//!   on the result and in the manifest ([`input`]).
//! - Bundles and plots come from the same core writers as the CLI
//!   ([`bundle`]); the manifest's `environment` is
//!   `Environment::native()`.

use pyo3::prelude::*;

mod bundle;
mod input;
mod msa;
mod pair;
mod run;
mod store;

#[pymodule(name = "_alignwave")]
fn alignwave_module(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", alignwave_core::VERSION)?;
    m.add("SCORE_SCALE", alignwave_core::SCALE)?;
    m.add("DP_MAX_CELLS", pair::DP_MAX_CELLS)?;
    m.add(
        "AlignwaveWarning",
        m.py().get_type::<input::AlignwaveWarning>(),
    )?;
    m.add_class::<input::PyRecord>()?;
    m.add_class::<pair::PyPairwiseResult>()?;
    m.add_class::<msa::PyMsaResult>()?;
    m.add_class::<bundle::PyBundle>()?;
    m.add_function(wrap_pyfunction!(input::read_fasta, m)?)?;
    m.add_function(wrap_pyfunction!(pair::align, m)?)?;
    m.add_function(wrap_pyfunction!(msa::msa, m)?)?;
    m.add_function(wrap_pyfunction!(msa::library_memory_estimate, m)?)?;
    m.add_function(wrap_pyfunction!(bundle::write_bundle, m)?)?;
    m.add_function(wrap_pyfunction!(bundle::read_bundle, m)?)?;
    m.add_function(wrap_pyfunction!(bundle::plots, m)?)?;
    Ok(())
}
