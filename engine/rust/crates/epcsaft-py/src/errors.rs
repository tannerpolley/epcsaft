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
        Failure::Declaration(msg, None) => ParameterError::new_err(match msg.as_str() {
            "neutral density-temperature slot" => "dielectric coordinate requires a neutral density-temperature slot".into(),
            "invalid permittivity solvent" => "invalid permittivity neutral solvent".into(),
            "unconsumed ion_solvent_suppression_coefficient" => "unconsumed ion_solvent_suppression_coefficient (alpha)".into(),
            "missing or unconsumed solvent dielectric law" => "missing or unconsumed solvent dielectric law; check solvent membership and solvent_molar_volume".into(),
            "group ion declarations" => "invalid group ion declarations (check charge, molecular ion and msa_diameter)".into(),
            "invalid group pair" => "invalid or excluded group pair".into(),
            "invalid ideal interval sequence or anchor" => "invalid ideal interval sequence or ideal anchor outside its interval".into(),
            "positive neutral solvent required" => {
                "osmotic pressure requires a neutral solvent with positive mole fraction".into()
            }
            "composition tangent" => {
                "direction must preserve composition balance and charge balance".into()
            }
            "neutral combination" => "combination must be charge neutral".into(),
            "factor support or dependent charges" => {
                "thermodynamic factor requires positive support and distinct dependent charges"
                    .into()
            }
            _ => msg,
        }),
        Failure::Shape(msg) => ParameterError::new_err(msg),
        Failure::Domain(msg) if msg.starts_with("ion-pair coupling outside series domain") => {
            ParameterError::new_err(format!("Ebeling b: {msg}"))
        }
        Failure::Domain(msg) => ParameterError::new_err(msg),
        Failure::Convergence(c) if c.cause.starts_with("association_pivot_refusal") => {
            let reason = if c.stop == epcsaft_core::convergence::Stop::Singular {
                "singular"
            } else {
                "ill-conditioned"
            };
            let message = format!(
                "association Jacobian is {reason}; declared association sites: {}",
                c.cause.trim_start_matches("association_pivot_refusal ")
            );
            attach(ConvergenceError::new_err(message), Some(*c), None)
        }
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
