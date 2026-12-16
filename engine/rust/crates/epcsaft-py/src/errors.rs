//! The exception classes shared by all native entry points.
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;

pyo3::create_exception!(epcsaft._core, ParameterError, PyValueError);
pyo3::create_exception!(epcsaft._core, EosError, PyRuntimeError);
pyo3::create_exception!(epcsaft._core, DensityStructureError, EosError);
pyo3::create_exception!(epcsaft._core, ConvergenceError, EosError);
pyo3::create_exception!(epcsaft._core, DeclarationError, ParameterError);
pyo3::create_exception!(epcsaft._core, IonicReferenceBackground, ParameterError);

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    let py = module.py();
    module.add("ParameterError", py.get_type::<ParameterError>())?;
    module.add("EosError", py.get_type::<EosError>())?;
    module.add(
        "DensityStructureError",
        py.get_type::<DensityStructureError>(),
    )?;
    module.add("ConvergenceError", py.get_type::<ConvergenceError>())?;
    module.add("DeclarationError", py.get_type::<DeclarationError>())?;
    module.add(
        "IonicReferenceBackground",
        py.get_type::<IonicReferenceBackground>(),
    )
}
