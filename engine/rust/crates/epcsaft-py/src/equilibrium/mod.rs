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
        q::DeclaredError::InvalidInput(s) => ParameterError::new_err(match s.as_str() {
            "direction block width" => "solved-state action direction".into(),
            "target direction basis" => {
                "target direction must be finite and use the active target's basis".into()
            }
            "discovery requires free fluid phases at fixed T and P" => {
                "discovery requires explicit unknown fluid topology at fixed positive T/P".into()
            }
            _ => s,
        }),
        q::DeclaredError::RefusedOperation { detail, .. }
            if detail.contains("ion-pair Ebeling b outside") =>
        {
            ParameterError::new_err(detail)
        }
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
#[path = "types.rs"]
mod bindings;
use bindings::*;

/// Only explicit phase declarations and a single critical state may enter a fit.
pub(crate) mod types {
    pub use super::bindings::{Model, inputs, limits, reaction};
    use super::*;

    pub fn topology(m: &Model, p: &Any<'_>) -> PyResult<DeclaredTopology> {
        let top = bindings::topology(m, p)?;
        if !p.getattr("spinodal")?.is_none()
            || !p.getattr("envelope")?.is_none()
            || get!(p, azeotrope, bool)
        {
            return Err(ParameterError::new_err(
                "unsupported fit equilibrium condition",
            ));
        }
        Ok(if let Some(v) = get!(p, critical, Option<Any>) {
            top.with_critical_state(get!(v, density_guess_mol_per_m3), get!(v, mode_guess))
        } else {
            top
        })
    }
}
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
    bindings::register(m)?;
    solve::register(m)?;
    actions::register(m)?;
    records::register(m)?;
    paths::register(m)?;
    stability::register(m)?;
    let source =
        std::ffi::CString::new(include_str!("declarations.py")).expect("binding declarations");
    m.py().run(&source, Some(&m.dict()), None)?;
    m.py().run(
        cr#"CriticalSearch = _record("CriticalSearch", "seeds results added_work scheduled selected budget_exhausted")
_feed_initialize = FeedSpec.__init__
def _feed_init(self):
    _feed_initialize(self)
    self.kind = FeedKind.Amounts
FeedSpec.__init__ = _feed_init
EquilibriumResult.critical_search = property(lambda self: self.__dict__.get("_critical_search"))"#,
        Some(&m.dict()), None,
    )
}
