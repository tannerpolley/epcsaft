//! Python bindings for the native Engine.
#![forbid(unsafe_code)]
#![cfg(feature = "extension-module")]

use pyo3::prelude::*;

mod diagnostics;
mod errors;

#[pymodule]
fn _core(module: &Bound<'_, PyModule>) -> PyResult<()> {
    errors::register(module)?;
    diagnostics::register(module)
}
