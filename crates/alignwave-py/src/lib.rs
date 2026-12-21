use pyo3::prelude::*;

/// alignwave Python module.
#[pymodule]
fn alignwave(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("__version__", alignwave_core::VERSION)?;
    Ok(())
}
