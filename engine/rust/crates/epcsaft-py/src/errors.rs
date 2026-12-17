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

use crate::View;
use epcsaft_core::{Failure, convergence::Convergence};
use epcsaft_props::density::DensityError;

fn attach(err: PyErr, record: Option<Convergence>, first: Option<Convergence>) -> PyErr {
    Python::attach(|py| {
        let instance = err.value(py);
        let set = || -> PyResult<()> {
            let value = record.view(py)?;
            instance.setattr("record", &value)?;
            if err.is_instance_of::<DensityStructureError>(py) {
                instance.setattr("first_numerical_failure", value)
            } else {
                instance.setattr("first_numerical_failure", first.view(py)?)
            }
        };
        set().err().unwrap_or(err)
    })
}
pub fn native(e: Failure) -> PyErr {
    match e {
        Failure::Declaration(msg, Some(c)) => {
            attach(DeclarationError::new_err(msg), Some(*c), None)
        }
        Failure::Declaration(msg, None) if msg.starts_with("IonicReferenceBackground:") => {
            IonicReferenceBackground::new_err(msg)
        }
        Failure::Declaration(msg, None)
            if msg == "active polar moment and count must be positive" =>
        {
            ParameterError::new_err(
                "polar moment must be positive and polar count must be positive",
            )
        }
        Failure::Declaration(msg, None) if msg == "unconsumed permittivity term" => {
            ParameterError::new_err("permittivity term is not consumed")
        }
        Failure::Declaration(msg, None) if msg == "undeclared or invalid polar pair" => {
            ParameterError::new_err("undeclared or invalid polar pair (k_ij_qq or k_ij_mu_q)")
        }
        Failure::Declaration(msg, None) => ParameterError::new_err(msg),
        Failure::Shape(msg) => ParameterError::new_err(msg),
        Failure::Convergence(c) => attach(
            ConvergenceError::new_err(epcsaft_core::convergence::describe(&c)),
            Some(*c),
            None,
        ),
        _ => EosError::new_err(e.to_string()),
    }
}
pub fn density(e: DensityError) -> PyErr {
    match e {
        DensityError::DensityUnavailable(f) => native(f),
        DensityError::Structure(s) => attach(
            DensityStructureError::new_err(s.message),
            s.first_numerical_failure,
            None,
        ),
    }
}
