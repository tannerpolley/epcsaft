//! Identify the native implementation independently of the installed wheel digest.
use pyo3::prelude::*;

/// Use the package's single implementation of archive and RECORD identity.
#[pyfunction]
fn provenance(py: Python<'_>) -> PyResult<Bound<'_, PyAny>> {
    py.import("epcsaft")?.call_method0("provenance")
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add(
        "__version__",
        include_str!("../../../../VERSION.txt").trim(),
    )?;
    module.add("__backend__", "rust-candidate")?;
    module.add_function(wrap_pyfunction!(provenance, module)?)
}
