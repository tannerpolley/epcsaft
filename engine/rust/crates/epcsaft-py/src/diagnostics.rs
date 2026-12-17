//! Thread-local native trace capture and numerical-policy records.
use super::*;
use epcsaft_core::{Failure, convergence as c, numerical_policy as policy, trace as t};
use errors::EosError;
use policy::{SolverOption::*, SolverOptions};
use std::{
    sync::Mutex,
    thread::{self, ThreadId},
};

#[pyfunction]
fn provenance(py: Python<'_>) -> PyResult<Bound<'_, PyAny>> {
    py.import("epcsaft")?.call_method0("provenance")
}

const LIMITS: [&str; 8] = [
    "none",
    "deadline",
    "iterations",
    "attempt_iterations",
    "evaluations",
    "hessian_calls",
    "attempts",
    "recovery_path",
];
impl View for c::Stop {
    fn view(&self, py: Python<'_>) -> Output {
        member(py, "Stop", c::stop_name(*self))
    }
}
impl View for c::WorkLimit {
    fn view(&self, py: Python<'_>) -> Output {
        member(py, "WorkLimit", LIMITS[*self as usize])
    }
}
impl View for policy::Category {
    fn view(&self, py: Python<'_>) -> Output {
        member(py, "Category", &format!("{self:?}"))
    }
}

record!(Tolerance,policy::Tolerance,[name,value,category,source,factor]
    #[getter] fn upstream(&self,py:Python<'_>)->Output {
        self.0.upstream.and_then(|name|policy::ENTRIES.iter().find(|e|e.name==name).copied()).view(py)
    }
);
#[pyfunction]
fn tolerances(py: Python<'_>) -> Output {
    policy::ENTRIES.view(py)
}
pub fn site_factor(
    model: &props::HelmholtzModel,
    s: &props::reference::ReferenceState,
) -> PyResult<(c::NumericalRank, f64)> {
    props::with_workspace(model, |ws| {
        // Use the occupied composition support. An absent ion has a separate
        // insertion limit and cannot seed a bulk composition derivative.
        let point = model.evaluate_point(
            ws,
            s.temperature,
            1. / s.density(),
            &s.composition,
            props::DerivativeOrder::PhaseParameterGradient,
        )?;
        let sites = &ws.first.association;
        let factor = sites
            .jacobian
            .as_ref()
            .ok_or(Failure::Arithmetic("missing association factor"))?;
        // The native factor is published only after its full-rank pivot test.
        let n = point.site_fractions.len();
        let mut rank = c::NumericalRank {
            basis: "implicit_site_fractions".into(),
            rank: n,
            dimension: n,
            threshold: policy::ASSOCIATION_JACOBIAN_RANK.value * n as f64,
            ..Default::default()
        };
        let record = &sites.diagnostics.record;
        c::observe_conditioning(
            &mut rank,
            c::ConditioningObservation {
                operation: "association".into(),
                norm: "pivot".into(),
                method: "rank/pivot".into(),
                point_kind: "endpoint".into(),
                cause: String::new(),
                condition: factor.amplification,
                iteration: record.iterations,
                available: true,
                ..Default::default()
            },
            &point.site_fractions,
        );
        Ok((rank, record.residual))
    })
    .map_err(errors::native)
}
record!(ConditioningObservation,c::ConditioningObservation,[operation,basis,norm,method,cause,point_kind,criterion,dimension,rank,precision_bits,iteration,attempt,stage,phase,component,threshold,condition,matrix_norm,error,criterion_value,export_displacement,coordinates,row_scale,column_scale,controls,available]
    fn __repr__(slf:&Bound<'_,Self>)->PyResult<String>{describe(slf.as_any(),"ConditioningObservation",&["operation","basis","rank","dimension","condition","cause","available"])}
);
record!(NumericalRank,c::NumericalRank,[basis,dimension,rank,threshold,observation,first_conditioning_warning]
    fn __repr__(slf:&Bound<'_,Self>)->PyResult<String>{describe(slf.as_any(),"NumericalRank",&["basis","dimension","rank","threshold","first_conditioning_warning"])}
);
record!(Convergence,c::Convergence,[criterion,residual,floor,amplification,contraction,iterations,evaluations,stop,cause,rank,backward_error,limit]
    #[getter] fn residual_over_criterion(&self)->Option<f64>{self.0.criterion.map(|v|self.0.residual/v.value)}
    #[getter] fn residual_over_floor(&self)->Option<f64>{self.0.floor.map(|v|self.0.residual/v)}
    fn __repr__(&self)->String {c::describe(&self.0)}
);
record!(Event, t::Event, [name, span, iteration, values, reason]);
record!(
    DifferenceCheck,
    c::DifferenceCheck,
    [
        label, status, cause, exact, difference, step, roundoff, ratio
    ]
);
record!(Span, t::Span, [name, parent, convergence, wall_us]);
record!(Trace,t::Trace,[spans,events,current,incomplete]
    #[getter] fn ipopt_log_error(&self)->&'static str {""}
);
pub fn scope<T>(name: &'static str, body: impl FnOnce() -> Result<T, Failure>) -> PyResult<T> {
    epcsaft_props::workspace::with_trace_span(name, body).map_err(errors::native)
}
#[pyclass(module = "epcsaft._core")]
struct Capture {
    diagnostics: bool,
    active: Option<Arc<Mutex<t::Trace>>>,
    owner: ThreadId,
    captured: Option<Py<Trace>>,
}
impl Capture {
    fn check_thread(&self) -> PyResult<()> {
        if self.owner != thread::current().id() {
            return Err(EosError::new_err("capture belongs to another thread"));
        }
        Ok(())
    }
    fn field(&self, py: Python<'_>, key: &str) -> Output {
        self.check_thread()?;
        self.captured
            .as_ref()
            .ok_or_else(|| EosError::new_err("trace is not available until the capture closes"))?
            .getattr(py, key)
    }
}
#[pymethods]
impl Capture {
    #[new]
    #[pyo3(signature=(diagnostics=false,ipopt_log="",ipopt_print_level=12))]
    fn new(diagnostics: bool, ipopt_log: &str, ipopt_print_level: i32) -> Self {
        let _ = (ipopt_log, ipopt_print_level); // No Ipopt runs in the property extension.
        Self {
            diagnostics,
            active: None,
            owner: thread::current().id(),
            captured: None,
        }
    }
    fn __enter__(mut slf: PyRefMut<'_, Self>) -> PyResult<PyRefMut<'_, Self>> {
        slf.check_thread()?;
        if slf.active.is_some() {
            return Err(EosError::new_err("capture is already active"));
        }
        let trace = Arc::new(Mutex::new(t::Trace {
            diagnostics: slf.diagnostics,
            ..Default::default()
        }));
        epcsaft_props::workspace::push_trace(Arc::downgrade(&trace));
        slf.active = Some(trace);
        slf.captured = None;
        Ok(slf)
    }
    fn __exit__(
        &mut self,
        py: Python<'_>,
        exc_type: &Bound<'_, PyAny>,
        exc_value: &Bound<'_, PyAny>,
        traceback: &Bound<'_, PyAny>,
    ) -> PyResult<bool> {
        let _ = (exc_type, exc_value, traceback);
        self.check_thread()?;
        let trace = self
            .active
            .take()
            .ok_or_else(|| EosError::new_err("capture is not active"))?;
        epcsaft_props::workspace::pop_trace(&trace);
        self.captured = Some(Py::new(
            py,
            Trace(std::mem::take(&mut *trace.lock().expect("trace lock"))),
        )?);
        Ok(false)
    }
    #[getter]
    fn trace(&self, py: Python<'_>) -> PyResult<Option<Py<Trace>>> {
        self.check_thread()?;
        Ok(self.captured.as_ref().map(|v| v.clone_ref(py)))
    }
    #[getter]
    fn spans(&self, py: Python<'_>) -> Output {
        self.field(py, "spans")
    }
    #[getter]
    fn events(&self, py: Python<'_>) -> Output {
        self.field(py, "events")
    }
}

pub const OPTIONS: [policy::SolverOption; 6] =
    [Association, Density, Row, Function, Gradient, Parameter];
impl View for SolverOptions {
    fn view(&self, py: Python<'_>) -> Output {
        option_rows(py, self, &OPTIONS[..3])
    }
}
pub fn option_rows(
    py: Python<'_>,
    options: &SolverOptions,
    selection: &[policy::SolverOption],
) -> Output {
    let rows = PyList::empty(py);
    for &option in selection {
        let i = option as usize;
        let row = PyDict::new(py);
        row.set_item("name", policy::SOLVER_POLICIES[i].name)?;
        row.set_item("unit", policy::SOLVER_UNITS[i])?;
        row.set_item("value", options.value(option))?;
        row.set_item("default", policy::SOLVER_POLICIES[i].value)?;
        rows.append(row)?;
    }
    Ok(rows.into_any().unbind())
}
pub fn options(mapping: Option<&Bound<'_, PyAny>>) -> PyResult<SolverOptions> {
    scoped_options(mapping, 0b111)
}
pub fn scoped_options(mapping: Option<&Bound<'_, PyAny>>, scope: u8) -> PyResult<SolverOptions> {
    let mut options = SolverOptions::default();
    if let Some(mapping) = mapping {
        let dict = mapping.py().get_type::<PyDict>().call1((mapping,))?;
        for (key, v) in dict.cast::<PyDict>()?.iter() {
            let name = key.extract::<String>()?;
            if v.is_instance_of::<pyo3::types::PyBool>()
                || !(v.is_instance_of::<pyo3::types::PyInt>()
                    || v.is_instance_of::<pyo3::types::PyFloat>())
            {
                return Err(errors::ParameterError::new_err(format!(
                    "{name} requires a number"
                )));
            }
            options
                .set_named(&name, v.extract()?, scope)
                .map_err(errors::native)?;
        }
    }
    Ok(options)
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add(
        "__version__",
        include_str!("../../../../VERSION.txt").trim(),
    )?;
    m.add("__backend__", "rust-candidate")?;
    enumeration(
        m,
        "Stop",
        "converged converged_to_floor stalled budget_exhausted left_domain singular infeasible nonfinite ill_conditioned",
    )?;
    enumeration(m, "WorkLimit", &LIMITS.join(" "))?;
    enumeration(m, "Category", "ThermodynamicConstraint AlgorithmTolerance")?;
    classes!(
        m,
        Tolerance,
        Convergence,
        ConditioningObservation,
        NumericalRank,
        Event,
        DifferenceCheck,
        Span,
        Trace,
        Capture
    );
    functions!(m, tolerances, provenance);
    Ok(())
}
