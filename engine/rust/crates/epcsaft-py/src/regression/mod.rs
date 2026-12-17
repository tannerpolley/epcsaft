//! Owned fit requests. No borrowed Python values reach an evaluator or its workers.
use super::*;
use epcsaft_core::{
    Parameters,
    numerical_policy::{self as policy, SolverOptions},
};
use epcsaft_eq::declared as eq;
use epcsaft_fit::{
    api::{self, NativeFitRequest as Request, NativeFitResult as ResultData},
    bootstrap as boot, coordinates as c, design,
    evaluator::{self, parameter_values},
    fit as driver, fit_measurement as meas, global_search as global, information as info,
    linear::Matrix,
    observations as obs, pareto, profile,
    workers::{Execution, FitError, FitResult as Native},
};
use equilibrium::{stability, types as decl};
use errors::ParameterError;
use std::cell::RefCell;
type Any<'py> = Bound<'py, PyAny>;

fn class<'py>(py: Python<'py>, name: &str) -> PyResult<Any<'py>> {
    py.import("epcsaft._core")?.getattr(name)
}
fn error(e: FitError) -> PyErr {
    let message = match e {
        FitError::Defect(s) => s.replace("unconsumed permittivity term","permittivity term is not consumed"),
        FitError::Invalid("invalid clustering or evolution controls") =>
            "invalid cluster_distance or evolution controls (population, differential_weight, crossover)".into(),
        FitError::Invalid(s) => s.into(),
        FitError::InvalidCoordinate(i) => format!("coordinate {i} needs finite bounds containing its start"),
        FitError::Interrupted => {
            return pyo3::exceptions::PyRuntimeError::new_err(
                "fit interruption has no saved Python exception",
            );
        }
        other => format!("{other:?}"),
    };
    ParameterError::new_err(message)
}
fn kernel(e: epcsaft_fit::Error) -> PyErr {
    error(e.into())
}

/// The poll and saved exception belong to this stack frame. Execution's
/// non-Sync callback cannot reach the worker pool, even under nested calls.
fn run<T: Send>(
    py: Python<'_>,
    name: &'static str,
    body: impl FnOnce(&dyn Fn() -> bool) -> Native<T> + Send,
) -> PyResult<T> {
    run_owned(py, name, move |poll| body(poll.as_ref()))
}
fn run_owned<T: Send>(
    py: Python<'_>,
    name: &'static str,
    body: impl FnOnce(std::rc::Rc<dyn Fn() -> bool>) -> Native<T> + Send,
) -> PyResult<T> {
    let result = py.detach(move || {
        let error_slot = std::rc::Rc::new(RefCell::new(None));
        let saved = error_slot.clone();
        let poll = move || {
            if saved.borrow().is_some() {
                return true;
            }
            if let Err(e) = Python::attach(|py| py.check_signals()) {
                saved.replace(Some(e));
                return true;
            }
            false
        };
        let result = props::workspace::with_trace_span(name, || Ok(body(std::rc::Rc::new(poll))));
        if let Some(e) = error_slot.take() {
            return Err(e);
        }
        result.map_err(errors::native)?.map_err(error)
    });
    // Calls without an internal poll may have received a signal just before return.
    if result.is_ok() {
        py.check_signals()?;
    }
    result
}
fn execution<'a>(r: &Request, poll: &'a dyn Fn() -> bool) -> Native<Execution<'a>> {
    Ok(Execution {
        workers: r
            .controls
            .workers
            .try_into()
            .map_err(|_| FitError::Invalid("negative workers"))?,
        interrupt: poll,
        deadline: None,
    })
}
macro_rules! get {
    ($o:expr,$f:ident) => {
        $o.getattr(stringify!($f))?.extract()?
    };
    ($o:expr,$f:ident,$t:ty) => {
        $o.getattr(stringify!($f))?.extract::<$t>()?
    };
}
macro_rules! read {
 ($o:expr,$m:ident::$t:ident,[$($f:ident),*] $(,$key:ident=$v:expr)* $(,)?)=>{$m::$t{$($f:get!($o,$f),)*$($key:$v,)*}};
}
macro_rules! output {
 ($py:expr,$name:ident,$obj:expr,[$($f:ident),*]$(,$key:ident=$v:expr)* $(,)?)=>{{
 let kw=PyDict::new($py);
 $(kw.set_item(stringify!($f),$obj.$f.view($py)?)?;)*
 $(kw.set_item(stringify!($key),$v)?;)*
 class($py,stringify!($name))?.call((),Some(&kw)).map(Bound::unbind)
 }}
}
macro_rules! projection {
 ($t:ty,$name:ident,[$($f:ident),*])=>{impl View for $t{fn view(&self,py:Python<'_>)->Output{output!(py,$name,self,[$($f),*])}}}
}
mod analysis;
mod enums;
mod inputs;
mod results;
mod solve;
use inputs::*;
use results::*;
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    enums::register(m)?;
    inputs::register(m)?;
    solve::register(m)?;
    analysis::register(m)?;
    classes!(m, FitResult, Prediction, BootstrapRecord, BootstrapResult);
    let source =
        std::ffi::CString::new(include_str!("declarations.py")).expect("binding declarations");
    m.py().run(&source, Some(&m.dict()), None)
}

fn label(value: impl std::fmt::Debug) -> String {
    let mut text = String::new();
    for c in format!("{value:?}").chars() {
        if c.is_uppercase() && !text.is_empty() {
            text.push('_')
        }
        text.push(c.to_ascii_lowercase())
    }
    text
}
