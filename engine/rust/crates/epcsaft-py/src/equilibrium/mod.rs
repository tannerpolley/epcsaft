//! Owned declarations cross the GIL once. All equations and solves stay in epcsaft-eq.
use super::*;
use epcsaft_core::{convergence as cv, numerical_policy as policy};
use epcsaft_eq::{
    self as eq, activities as act, characteristic as ch,
    compile::{self, CompiledModel},
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::{self, DriverLimits},
    layout,
    nlp::PounceBackend,
    problem as q, rows, sensitivity as sens, stability as st,
};
use errors::{EosError, ParameterError};
use model::HelmholtzModel;
use pyo3::exceptions::{PyIndexError, PyTypeError};
use std::collections::BTreeMap;
type Any<'py> = Bound<'py, PyAny>;
type Native<T> = Result<T, q::DeclaredError>;
pub(crate) fn error(e: q::DeclaredError) -> PyErr {
    match e {
        q::DeclaredError::InvalidInput(s) => ParameterError::new_err(s),
        q::DeclaredError::RefusedOperation { detail, .. } => EosError::new_err(detail),
        other => EosError::new_err(format!("{other:?}")),
    }
}
fn run<T: Send>(
    py: Python<'_>,
    name: &'static str,
    body: impl FnOnce() -> Native<T> + Send,
) -> PyResult<T> {
    py.detach(|| props::workspace::with_trace_span(name, || Ok(body())))
        .map_err(errors::native)?
        .map_err(error)
}
fn class<'py>(py: Python<'py>, name: &str) -> PyResult<Any<'py>> {
    py.import("epcsaft._core")?.getattr(name)
}
macro_rules! get {
    ($v:expr,$f:ident) => {
        $v.getattr(stringify!($f))?.extract()?
    };
    ($v:expr,$f:ident,$t:ty) => {
        $v.getattr(stringify!($f))?.extract::<$t>()?
    };
}
macro_rules! output {($py:expr,$name:ident,$($key:ident=$value:expr),* $(,)?)=>{{
 let kw=PyDict::new($py);
 $(kw.set_item(stringify!($key),$value)?;)*
 class($py,stringify!($name))?.call((),Some(&kw)).map(Bound::unbind)
}}}
pub(crate) mod types;
use types::*;
pub(crate) mod solve;
use solve::{CompiledSystem, EquilibriumResult};
mod actions;
mod paths;
mod records;
pub(crate) mod stability;

pub(super) fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add("EOS_STANDARD_STATE_ID", act::EOS_STANDARD_STATE_ID)?;
    m.add(
        "IDEAL_MOLE_FRACTION_STANDARD_STATE_ID",
        act::IDEAL_MOLE_FRACTION_STANDARD_STATE_ID,
    )?;
    m.add(
        "IDEAL_MOLARITY_STANDARD_STATE_ID",
        act::IDEAL_MOLARITY_STANDARD_STATE_ID,
    )?;
    types::register(m)?;
    solve::register(m)?;
    actions::register(m)?;
    records::register(m)?;
    paths::register(m)?;
    stability::register(m)?;
    let source =
        std::ffi::CString::new(include_str!("declarations.py")).expect("binding declarations");
    m.py().run(&source, Some(&m.dict()), None)
}
