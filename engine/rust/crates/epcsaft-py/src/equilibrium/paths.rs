#![allow(non_snake_case)] // Public saturation names and keyword arguments.
use super::*;
use eq::{pure_saturation as sat, superancillary as sa};
use std::time::Instant;
#[pyfunction]
fn model_active_parameters(model: &HelmholtzModel) -> Vec<parameters::ActiveParameter> {
    model
        .inner
        .active_parameters()
        .iter()
        .cloned()
        .map(parameters::ActiveParameter)
        .collect()
}
#[pyfunction]
fn pure_critical_temperature(py: Python<'_>, model: &HelmholtzModel) -> PyResult<Option<f64>> {
    run(
        py,
        "pure_critical_temperature",
        || match sat::pure_critical_temperature(
            &mut PounceBackend,
            &model.inner,
            &mut DriverLimits::default(),
        ) {
            Ok(t) => Ok(Some(t)),
            Err(q::DeclaredError::RefusedOperation { .. } | q::DeclaredError::NumericalStop(_)) => {
                Ok(None)
            }
            Err(e) => Err(e),
        },
    )
}
fn saturation(py: Python<'_>, m: &HelmholtzModel, v: f64, order: usize, inverse: bool) -> Output {
    if order > 2 {
        return Err(ParameterError::new_err(
            "saturation derivative order must be 0, 1 or 2",
        ));
    }
    let name = if inverse {
        "pure_saturation_temperature"
    } else {
        "pure_saturation_pressure"
    };
    let value = run(py, name, || {
        let f = if inverse {
            sat::pure_saturation_temperature
        } else {
            sat::pure_saturation_pressure
        };
        f(
            &mut PounceBackend,
            &m.inner,
            v,
            &mut DriverLimits::default(),
        )
    });
    match value {
        Ok(r) => output!(
            py,
            PureSaturationResult,
            available = true,
            status = q::SolvedStateActionStatus::Available.view(py)?,
            message = "",
            temperature_k = r.temperature,
            pressure_pa = r.pressure,
            liquid_density_mol_per_m3 = r.liquid_density,
            vapor_density_mol_per_m3 = r.vapor_density,
            first_derivative = (order >= 1).then(|| r.gradient[0]),
            second_derivative = (order == 2).then(|| r.hessian[0]),
            gradient = if order >= 1 { r.gradient } else { vec![] },
            hessian = if order == 2 { r.hessian } else { vec![] }
        ),
        Err(e) if e.is_instance_of::<EosError>(py) => output!(
            py,
            PureSaturationResult,
            available = false,
            status = q::SolvedStateActionStatus::CentralSolveUnavailable.view(py)?,
            message = e.to_string(),
            temperature_k = f64::NAN,
            pressure_pa = f64::NAN,
            liquid_density_mol_per_m3 = f64::NAN,
            vapor_density_mol_per_m3 = f64::NAN,
            gradient = Vec::<f64>::new(),
            hessian = Vec::<f64>::new()
        ),
        Err(e) => Err(e),
    }
}
#[pyfunction(signature=(model,temperature_k,derivative_order=0))]
fn pure_saturation_pressure(
    py: Python<'_>,
    model: &HelmholtzModel,
    temperature_k: f64,
    derivative_order: usize,
) -> Output {
    saturation(py, model, temperature_k, derivative_order, false)
}
#[pyfunction(signature=(model,pressure_pa,derivative_order=0))]
fn pure_saturation_temperature(
    py: Python<'_>,
    model: &HelmholtzModel,
    pressure_pa: f64,
    derivative_order: usize,
) -> Output {
    saturation(py, model, pressure_pa, derivative_order, true)
}
#[pyclass(module = "epcsaft._core", dict)]
struct Superancillary {
    inner: Option<sa::Superancillary>,
    min: f64,
    max: f64,
    seconds: f64,
    stop: &'static str,
    reason: String,
}
fn query_cause(py: Python<'_>, ok: bool) -> Output {
    member(
        py,
        "SuperancillaryQueryCause",
        if ok {
            "Available"
        } else {
            "OutsideCertifiedDomain"
        },
    )
}
#[pymethods]
impl Superancillary {
    #[getter]
    fn domain_violations(slf: &Bound<'_, Self>) -> Output {
        domains::violations(slf.as_any())
    }
    #[getter]
    fn domain(&self, py: Python<'_>) -> Output {
        let Some(inner) = &self.inner else {
            return Ok(py.None());
        };
        output!(
            py,
            SuperancillaryDomain,
            T_min = self.min,
            T_max = self.max,
            P_min = self.P_sat(self.min),
            P_max = self.P_sat(self.max),
            T_critical = inner.critical_temperature
        )
    }
    #[getter]
    fn observed_errors(&self, py: Python<'_>) -> Output {
        output!(
            py,
            SuperancillaryErrors,
            combined = self.inner.as_ref().map(|v| v.combined.to_vec()),
            discrepancy = self.inner.as_ref().map(|v| v.discrepancy.to_vec()),
            reference_uncertainty = self
                .inner
                .as_ref()
                .map(|v| v.reference_uncertainty.to_vec())
        )
    }
    #[getter]
    fn build_stats(&self, py: Python<'_>) -> Output {
        output!(
            py,
            SuperancillaryStats,
            driver_solves = self.inner.as_ref().map(|v| v.reference_count),
            intervals = self.inner.as_ref().map_or(0, |v| v.interval_count()),
            // One validation node between each pair of degree-16 Lobatto nodes.
            validation_points = self.inner.as_ref().map_or(0, |v| 16 * v.interval_count()),
            build_seconds = self.seconds
        )
    }
    #[getter]
    fn stop(&self, py: Python<'_>) -> Output {
        member(py, "SuperancillaryStop", self.stop)
    }
    #[getter]
    fn stop_reason(&self) -> &str {
        &self.reason
    }
    fn at_temperature(&self, py: Python<'_>, T: f64) -> Output {
        let v = self
            .inner
            .as_ref()
            .and_then(|v| v.at_temperature(T))
            .map(|x| {
                output!(
                    py,
                    SaturationValues,
                    rho_L = x.liquid_density,
                    rho_V = x.vapor_density,
                    P_sat = x.pressure
                )
            })
            .transpose()?;
        output!(
            py,
            SuperancillaryTemperatureQuery,
            cause = query_cause(py, v.is_some())?,
            value = v
        )
    }
    fn temperature_at_pressure(&self, py: Python<'_>, P: f64) -> Output {
        let v = self.T_sat(P);
        output!(
            py,
            SuperancillaryPressureQuery,
            cause = query_cause(py, v.is_some())?,
            value = v
        )
    }
    fn rho_L(&self, T: f64) -> Option<f64> {
        self.inner
            .as_ref()?
            .at_temperature(T)
            .map(|v| v.liquid_density)
    }
    fn rho_V(&self, T: f64) -> Option<f64> {
        self.inner
            .as_ref()?
            .at_temperature(T)
            .map(|v| v.vapor_density)
    }
    fn P_sat(&self, T: f64) -> Option<f64> {
        self.inner.as_ref()?.at_temperature(T).map(|v| v.pressure)
    }
    fn T_sat(&self, P: f64) -> Option<f64> {
        self.inner.as_ref()?.temperature_at_pressure(P)
    }
}
#[pyfunction(signature=(model,T_min,T_max=None,tolerance=None))]
fn build_superancillary(
    py: Python<'_>,
    model: &HelmholtzModel,
    T_min: f64,
    T_max: Option<f64>,
    tolerance: Option<f64>,
) -> Output {
    let start = Instant::now();
    if !T_min.is_finite()
        || T_min <= 0.
        || T_max.is_some_and(|t| !t.is_finite() || t <= T_min)
        || tolerance.is_some_and(|t| !t.is_finite() || t <= 0. || t >= 1.)
    {
        return Err(ParameterError::new_err(
            "require finite 0 < T_min < T_max and 0 < tolerance < 1",
        ));
    }
    let inner = run(
        py,
        "build_superancillary",
        || match sa::build_superancillary(
            &mut PounceBackend,
            &model.inner,
            T_min,
            T_max,
            tolerance,
            &mut DriverLimits::default(),
        ) {
            Ok(v) => Ok(Ok(v)),
            Err(q::DeclaredError::RefusedOperation { detail, .. }) => Ok(Err(detail)),
            Err(e) => Err(e),
        },
    )?;
    let inner = match inner {
        Ok(v) => v,
        Err(detail) => {
            let (stop, reason) = if detail.contains("reference exceeds uncertainty budget") {
                (
                    "UnresolvedReference",
                    format!("reference uncertainty: {detail}"),
                )
            } else if detail.contains("unresolved Chebyshev interval") {
                ("UnresolvedInterval", detail)
            } else {
                ("DriverRefusal", detail)
            };
            return Superancillary {
                inner: None,
                min: T_min,
                max: T_min,
                seconds: start.elapsed().as_secs_f64(),
                stop,
                reason,
            }
            .into_py_any(py);
        }
    };
    let max = T_max
        .unwrap_or(f64::MAX)
        .min(inner.critical_temperature * policy::SUPERANCILLARY_CRITICAL_RATIO.value);
    let stop = if T_max != Some(max) {
        "CriticalLimit"
    } else {
        "RequestedLimit"
    };
    let v = Superancillary {
        inner: Some(inner),
        min: T_min,
        max,
        seconds: start.elapsed().as_secs_f64(),
        stop,
        reason: stop.into(),
    };
    let points = [
        (0, &[1.][..], T_min, v.P_sat(T_min)),
        (1, &[1.][..], max, v.P_sat(max)),
    ];
    domains::report(py, model, v.into_py_any(py)?, points)
}
impl View for ch::ContinuationStop {
    fn view(&self, py: Python<'_>) -> Output {
        use ch::ContinuationStop::*;
        member(
            py,
            "ContinuationStop",
            match self {
                ReachedTarget => "reached_target",
                InitialFailure => "initial_failure",
                InvalidPath => "invalid_path",
                SingularJacobian => "singular_jacobian",
                BranchLost => "branch_lost",
                PhaseDisappeared => "phase_disappeared",
                PhasesCoalesced => "phases_coalesced",
                LeftDomain => "left_domain",
                Infeasible => "infeasible",
                Nonfinite => "nonfinite",
                Stalled => "stalled",
                StepTooSmall => "step_too_small",
                BudgetExhausted => "budget_exhausted",
                CriticalEndpoint => "critical_endpoint",
                TurningPoint => "turning_point",
                SpeciesConstraint => "held_species",
            },
        )
    }
}
record!(
    CharacteristicLevel,
    ch::CharacteristicLevel,
    [
        pressure,
        residual,
        residual_error,
        gradient,
        gradient_error,
        mechanical_slope,
        mechanical_error
    ]
);
record!(
    CharacteristicPoint,
    ch::CharacteristicPoint,
    [temperature, molar_density, level, projected_error]
);
#[pyclass(module = "epcsaft._core", dict)]
struct CharacteristicTrace(
    ch::CharacteristicTrace,
    #[pyo3(get, name = "request")] Object,
);
#[pymethods]
impl CharacteristicTrace {
    #[getter]
    fn domain_violations(slf: &Bound<'_, Self>) -> Output {
        domains::violations(slf.as_any())
    }
    #[getter]
    fn stop(&self, py: Python<'_>) -> Output {
        self.0.stop.view(py)
    }
    #[getter]
    fn cause(&self, py: Python<'_>) -> Output {
        self.0.cause.view(py)
    }
    #[getter]
    fn message(&self, py: Python<'_>) -> Output {
        self.0.message.view(py)
    }
    #[getter]
    fn points(&self, py: Python<'_>) -> Output {
        self.0.points.view(py)
    }
    #[getter]
    fn rejected(&self, py: Python<'_>) -> Output {
        self.0.rejected.view(py)
    }
    #[getter]
    fn last_finite(&self, py: Python<'_>) -> Output {
        self.0.last_finite.view(py)
    }
    #[getter]
    fn invalid_trials(&self, py: Python<'_>) -> Output {
        self.0.invalid_trials.view(py)
    }
    #[getter]
    fn first_numerical_failure(&self, py: Python<'_>) -> Output {
        self.0.first_numerical_failure.view(py)
    }
    #[getter]
    fn brackets(&self, py: Python<'_>) -> Output {
        self.0.brackets.view(py)
    }
    #[getter]
    fn mechanical_bracket(&self, py: Python<'_>) -> Output {
        self.0.mechanical_bracket.view(py)
    }
    #[getter]
    fn first_failure(&self, py: Python<'_>) -> Output {
        self.0.first_failure.view(py)
    }
    #[getter]
    fn first_message(&self, py: Python<'_>) -> Output {
        self.0.first_message.view(py)
    }
    #[getter]
    fn attempts(&self, py: Python<'_>) -> Output {
        self.0.attempts.view(py)
    }
    #[getter]
    fn accepted_steps(&self, py: Python<'_>) -> Output {
        self.0.accepted_steps.view(py)
    }
    #[getter]
    fn retries(&self, py: Python<'_>) -> Output {
        self.0.retries.view(py)
    }
    #[getter]
    fn evaluations(&self, py: Python<'_>) -> Output {
        self.0.evaluations.view(py)
    }
}
#[pyfunction]
fn trace_characteristic(py: Python<'_>, model: &HelmholtzModel, request: &Any<'_>) -> Output {
    use ch::CharacteristicCurve::*;
    let curve = match request
        .getattr("curve")?
        .getattr("name")?
        .extract::<String>()?
        .as_str()
    {
        "Zeno" => Zeno,
        "Boyle" => Boyle,
        "Amagat" => Amagat,
        "Charles" => JouleThomson,
        _ => return Err(ParameterError::new_err("invalid characteristic curve")),
    };
    let r = ch::CharacteristicRequest {
        curve,
        composition: get!(request, composition),
        scales: get!(request, scales),
        lower: get!(request, lower),
        upper: get!(request, upper),
        start: get!(request, start),
        end: get!(request, end),
        direction: get!(request, direction),
        options: options(&request.getattr("options")?)?,
        tolerance: get!(request, tolerance),
    };
    let trace = py
        .detach(|| ch::trace_characteristic(&model.inner, &r))
        .map_err(errors::native)?;
    let points = trace
        .points
        .iter()
        .enumerate()
        .map(|(i, p)| {
            (
                i,
                r.composition.as_slice(),
                p.temperature,
                Some(p.level.pressure),
            )
        })
        .collect::<Vec<_>>();
    domains::report(
        py,
        model,
        CharacteristicTrace(trace, request.clone().unbind()).into_py_any(py)?,
        points,
    )
}
use eq::continuation as arc;
use layout::Coordinate;
output_enum!(
    transitions,
    eq::Transition,
    "Transition",
    FluidAppears,
    FluidDisappears,
    SolidAppears,
    SolidExhausts
);
output_enum!(
    event_statuses,
    eq::EventStatus,
    "EventStatus",
    Located,
    Crossed,
    Grazing,
    InconsistentSide,
    Simultaneous,
    AmbiguousIdentity,
    UnresolvedTrial,
    Unlocated,
    CriticalCandidate
);

macro_rules! evidence {
    ($native:ty,$name:ident,$($field:ident),+) => {
        impl View for $native {
            fn view(&self,py:Python<'_>)->Output{
                output!(py,$name,$($field=self.$field.view(py)?),+)
            }
        }
    }
}
evidence!(
    driver::Work,
    PathWork,
    attempts,
    iterations,
    evaluations,
    hessian_calls
);
evidence!(
    arc::ArcTangent,
    ArcTangent,
    direction,
    metric,
    pivot,
    rank,
    backward_error,
    uncertainty
);
evidence!(
    arc::TurningPoint,
    TurningPoint,
    coordinate,
    sides,
    best,
    derivative,
    extremum,
    last_change,
    location_error,
    width,
    second_derivative,
    simple
);
evidence!(
    arc::ArcAttempt,
    ArcAttempt,
    operation,
    seed,
    coordinate,
    result,
    status,
    scaled_residual,
    failure,
    work,
    factorizations,
    searches,
    trials,
    subsets,
    rank,
    condition,
    active_bounds
);
evidence!(
    eq::Minimum,
    StationaryMinimum,
    lineage,
    trial,
    distance,
    error
);
evidence!(
    eq::ContactBracket,
    ContactBracket,
    lineage,
    bracket,
    slopes,
    errors,
    distance
);
evidence!(
    rows::PhaseEvaluation,
    PathPhase,
    pressure,
    composition,
    amount,
    volume,
    eta
);
evidence!(
    rows::PhasePoint,
    PathCenter,
    point,
    temperature,
    pressure,
    feed,
    feed_total,
    phases,
    present,
    clamped,
    parameter_actions
);
evidence!(
    sens::LimitAction,
    LimitAction,
    actions,
    tangent,
    shadow_distance,
    path_rate,
    slope_errors
);
evidence!(
    sens::SolvedStateActionBatch,
    LimitBatch,
    order,
    results,
    maximum_backward_error,
    rank,
    condition,
    used_adjoint,
    maximum_energy_order,
    linear_solves
);
evidence!(
    sens::SolvedStateActionValue,
    LimitValue,
    observable,
    value,
    action,
    status,
    diagnostic_message
);
evidence!(
    sens::BoundaryActions,
    FluidLimitActions,
    status,
    before,
    after
);
evidence!(
    sens::SolidBoundaryActions,
    SolidLimitActions,
    event,
    before_vertices,
    after_vertices,
    before,
    after
);
evidence!(
    eq::boundary_event::BoundaryActionResult,
    SolidLimitEvent,
    status,
    forcing_h,
    reduced_matrix_m,
    before,
    after
);
evidence!(
    eq::boundary_event::SideBoundaryAction,
    LimitSide,
    incident,
    regular_slopes
);
evidence!(
    eq::solid_lcp::SolidBoundarySide,
    SolidIncident,
    status,
    branches,
    unresolved_amounts,
    families,
    subsets_examined,
    singular_subsets
);
evidence!(
    eq::solid_lcp::SolidBoundaryBranch,
    SolidVertex,
    entering,
    amount_slopes,
    dual_slopes,
    backward_error,
    grazing
);
evidence!(
    eq::solid_family::SolidSolutionFamily,
    SolidFamily,
    vertices,
    rays,
    null_space,
    invariants,
    totals
);
macro_rules! labels{
    ($($t:ty),+) => {$(impl View for $t{
        fn view(&self,py:Python<'_>)->Output{format!("{self:?}").into_py_any(py)}
    })+}
}
labels!(
    arc::Operation,
    arc::ArcLimit,
    eq::nlp::Status,
    q::DeclaredError,
    eq::boundary_event::BoundaryStatus,
    eq::solid_lcp::LcpStatus,
    sens::SolvedStateObservable
);
impl View for eq::math::Matrix {
    fn view(&self, py: Python<'_>) -> Output {
        (0..self.rows())
            .map(|i| self.row(i))
            .collect::<Vec<_>>()
            .into_py_any(py)
    }
}
impl View for Coordinate {
    fn view(&self, py: Python<'_>) -> Output {
        match self {
            Self::Temperature => "temperature".into_py_any(py),
            Self::Pressure => "pressure".into_py_any(py),
            Self::Lever(i) => format!("lever:{i}").into_py_any(py),
            _ => format!("{self:?}").into_py_any(py),
        }
    }
}
impl View for arc::Record {
    fn view(&self, py: Python<'_>) -> Output {
        use arc::Record::*;
        let (kind, index) = match *self {
            Accepted(i) => ("accepted", i),
            Rejected(i) => ("rejected", i),
            Auxiliary(i) => ("auxiliary", i),
            Critical(i) => ("critical", i),
        };
        output!(py, PathRecord, kind = kind, index = index)
    }
}
fn monitor_view(py: Python<'_>, m: eq::MonitorEvidence) -> Output {
    let scans = m
        .scans
        .into_iter()
        .map(|s| {
            output!(
                py,
                MonitorScan,
                state = s.state.view(py)?,
                lineage = s.lineage,
                report = stability::StabilityReport::from(s.report)
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    output!(
        py,
        MonitorEvidence,
        scans = scans,
        retired = m.retired.view(py)?,
        minima = m.minima.view(py)?
    )
}
fn side(py: Python<'_>, s: &eq::EventSide, end: Option<&DeclaredInputs>) -> Output {
    output!(
        py,
        EventSide,
        declaration = declaration(py, &s.declaration, Some(&s.center), end)?,
        tangent = s.tangent.view(py)?,
        center = s.center.view(py)?,
        higher_order = s.higher_order.view(py)?,
        value = s.value,
        slope = s.slope,
        error = s.error
    )
}
#[pyclass(module="epcsaft._core",extends=ContinuationResult)]
pub(super) struct SegmentResult;
#[pymethods]
impl SegmentResult {
    #[getter]
    fn path(slf: &Bound<'_, Self>) -> Object {
        slf.clone().into_any().unbind()
    }
}
#[pyclass(module = "epcsaft._core", dict, subclass)]
pub(super) struct ContinuationResult {
    data: eq::SegmentResult,
    end: Option<DeclaredInputs>,
    work: driver::Work,
    monitor: Object,
}
impl ContinuationResult {
    fn states_view(&self, py: Python<'_>, rs: &[driver::EquilibriumResult]) -> Output {
        rs.iter()
            .map(|r| wrap_state(py, r, self.end.as_ref()))
            .collect::<PyResult<Vec<_>>>()?
            .into_py_any(py)
    }
}
pub(super) fn segment_view(
    py: Python<'_>,
    mut data: eq::SegmentResult,
    work: driver::Work,
    end: Option<DeclaredInputs>,
    domains: &mut Domains<'_>,
    segment: bool,
) -> Output {
    let from = domains.mark();
    if domains.model.bounds.is_some() {
        let path = &data.path;
        for r in path
            .states
            .iter()
            .chain(&path.critical_points)
            .chain(&path.arc.auxiliary)
            .chain(&path.rejected)
        {
            domains.state(r, None)?;
        }
        for event in &data.events {
            domains.point(&event.before.center, None)?;
            domains.point(&event.after.center, None)?;
        }
    }
    let monitor = monitor_view(py, std::mem::take(&mut data.monitor))?;
    let base = ContinuationResult {
        data,
        end,
        work,
        monitor,
    };
    let value = if segment {
        Bound::new(py, (SegmentResult, base))?.into_any().unbind()
    } else {
        base.into_py_any(py)?
    };
    if domains.rows.len() > from.0 {
        value.setattr(py, "_domain_violations", domains.since(py, from)?)?;
    }
    Ok(value)
}
#[pymethods]
impl ContinuationResult {
    #[getter]
    fn domain_violations(slf: &Bound<'_, Self>) -> Output {
        domains::violations(slf.as_any())
    }
    #[getter]
    fn success(&self) -> bool {
        self.data.path.success()
    }
    #[getter]
    fn stop(&self, py: Python<'_>) -> Output {
        self.data.path.stop.view(py)
    }
    #[getter]
    fn message(&self) -> String {
        self.data.path.failure.as_ref().map_or_else(
            || format!("{:?}", self.data.path.stop),
            |v| format!("{v:?}"),
        )
    }
    #[getter]
    fn cause_message(&self) -> String {
        self.data
            .path
            .failure
            .as_ref()
            .map(|v| format!("{v:?}"))
            .unwrap_or_default()
    }
    #[getter]
    fn cause_stop(&self, py: Python<'_>) -> Output {
        self.data.path.cause.view(py)
    }
    #[getter]
    fn path_values(&self) -> Vec<f64> {
        self.data.path.path_values.clone()
    }
    #[getter]
    fn parameter_values(&self) -> Vec<Vec<f64>> {
        self.data
            .path
            .states
            .iter()
            .filter_map(|r| {
                r.compiled
                    .model()
                    .helmholtz()
                    .map(|m| m.active_parameter_values())
            })
            .collect()
    }
    #[getter]
    fn states(&self, py: Python<'_>) -> Output {
        self.states_view(py, &self.data.path.states)
    }
    #[getter]
    fn rejected(&self, py: Python<'_>) -> Output {
        self.states_view(py, &self.data.path.rejected)
    }
    #[getter]
    fn auxiliary(&self, py: Python<'_>) -> Output {
        self.states_view(py, &self.data.path.arc.auxiliary)
    }
    #[getter]
    fn events(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        self.data
            .events
            .iter()
            .map(|e| {
                output!(
                    py,
                    PathEvent,
                    transition = e.transition.view(py)?,
                    ordinal = e.ordinal,
                    lineage = e.lineage,
                    bracket = e.bracket.view(py)?,
                    located = e.located.view(py)?,
                    distance = e.distance,
                    before = side(py, &e.before, self.end.as_ref())?,
                    after = side(py, &e.after, self.end.as_ref())?,
                    status = e.status.view(py)?,
                    restart = e.restart.view(py)?,
                    cause = e.cause.view(py)?,
                    fixed_fluid = e.fixed_fluid.view(py)?,
                    fixed_solid = e.fixed_solid.view(py)?
                )
            })
            .collect()
    }
    #[getter]
    fn monitor(&self, py: Python<'_>) -> Object {
        self.monitor.clone_ref(py)
    }
    #[getter]
    fn distance(&self, py: Python<'_>) -> Output {
        self.data.path.arc.distance.view(py)
    }
    #[getter]
    fn tangents(&self, py: Python<'_>) -> Output {
        self.data.path.arc.tangents.view(py)
    }
    #[getter]
    fn turns(&self, py: Python<'_>) -> Output {
        self.data.path.arc.turns.view(py)
    }
    #[getter]
    fn attempt_log(&self, py: Python<'_>) -> Output {
        self.data.path.arc.log.view(py)
    }
    #[getter]
    fn exhausted(&self, py: Python<'_>) -> Output {
        self.data.path.arc.exhausted.view(py)
    }
    #[getter]
    fn bracket(&self, py: Python<'_>) -> Output {
        self.data.path.arc.bracket.view(py)
    }
    #[getter]
    fn kernel(&self, py: Python<'_>) -> Output {
        self.data.path.arc.kernel.view(py)
    }
    #[getter]
    fn branch_point(&self, py: Python<'_>) -> Output {
        self.data.path.arc.branch_point.view(py)
    }
    #[getter]
    fn lost_minimum(&self, py: Python<'_>) -> Output {
        self.data.path.arc.lost_minimum.view(py)
    }
    #[getter]
    fn unlocated(&self, py: Python<'_>) -> Output {
        self.data.path.arc.unlocated.view(py)
    }
    #[getter]
    fn contacts(&self, py: Python<'_>) -> Output {
        self.data.contacts.view(py)
    }
    #[getter]
    fn metastable(&self, py: Python<'_>) -> Output {
        self.data.metastable.view(py)
    }
    #[getter]
    fn event_status(&self, py: Python<'_>) -> Output {
        self.data.status.view(py)
    }
    #[getter]
    fn competing(&self, py: Python<'_>) -> Output {
        self.data.competing.view(py)
    }
    #[getter]
    fn competing_lineages(&self, py: Python<'_>) -> Output {
        self.data.competing_lineages.view(py)
    }
    #[getter]
    fn incident_slope(&self, py: Python<'_>) -> Output {
        self.data.incident_slope.view(py)
    }
    #[getter]
    fn work(&self, py: Python<'_>) -> Output {
        self.work.view(py)
    }
    #[getter]
    fn last_result(&self, py: Python<'_>) -> Output {
        self.data
            .path
            .rejected
            .last()
            .map_or_else(|| Ok(py.None()), |r| wrap_state(py, r, self.end.as_ref()))
    }
    #[getter]
    fn critical_points(&self, py: Python<'_>) -> Output {
        self.states_view(py, &self.data.path.critical_points)
    }
    #[getter]
    fn critical_seeds(&self, py: Python<'_>) -> Output {
        self.data.path.critical_seeds.view(py)
    }
    #[getter]
    fn reached_path(&self) -> f64 {
        self.data
            .path
            .path_values
            .last()
            .copied()
            .unwrap_or_default()
    }
    #[getter]
    fn attempted_path(&self) -> Option<f64> {
        self.data.path.attempted_path
    }
    #[getter]
    fn attempts(&self) -> usize {
        self.data.path.attempts
    }
    #[getter]
    fn accepted_steps(&self) -> usize {
        self.data.path.states.len().saturating_sub(1)
    }
    #[getter]
    fn retries(&self) -> usize {
        self.data.path.retries
    }
    #[getter]
    fn event_phase(&self) -> Option<usize> {
        self.data
            .path
            .rejected
            .last()
            .and_then(|r| match r.topology_event {
                driver::TopologyEvent::PhaseDisappearance(i) => Some(i),
                _ => None,
            })
    }
    #[getter]
    fn event_pair(&self) -> Option<(usize, usize)> {
        self.data
            .path
            .rejected
            .last()
            .and_then(|r| match r.topology_event {
                driver::TopologyEvent::Coalescence(i, j) => Some((i, j)),
                _ => None,
            })
    }
    #[getter]
    fn conditions(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        self.data
            .path
            .states
            .iter()
            .filter_map(|r| match r.compiled.condition() {
                Some(layout::Condition::Envelope { coordinate, target }) => {
                    Some(envelope(py, *coordinate, *target))
                }
                _ => None,
            })
            .collect()
    }
}
fn invalid(s: &str) -> q::DeclaredError {
    q::DeclaredError::InvalidInput(s.into())
}
pub(super) fn stopped(out: &mut eq::SegmentResult, w: &DriverLimits, e: q::DeclaredError) {
    let path = &mut out.path;
    path.stop = if w.exhausted() || matches!(e, q::DeclaredError::Budget(_)) {
        path.arc
            .exhausted
            .get_or_insert(arc::ArcLimit::Driver(w.work_limit()));
        ch::ContinuationStop::BudgetExhausted
    } else if matches!(e, q::DeclaredError::InvalidInput(_)) {
        ch::ContinuationStop::InvalidPath
    } else if path.states.is_empty() {
        ch::ContinuationStop::InitialFailure
    } else {
        ch::ContinuationStop::Stalled
    };
    path.failure = Some(e);
}

fn trace_path(
    a: &compile::CompiledSystem,
    b: &compile::CompiledSystem,
    initial: Option<&driver::EquilibriumResult>,
    mut req: eq::SegmentRequest,
    segmented: bool,
    w: &mut DriverLimits,
    out: &mut eq::SegmentResult,
) -> Native<()> {
    use Coordinate::*;
    let mut backend = PounceBackend;
    let envelope = matches!(a.condition(), Some(layout::Condition::Envelope { .. }));
    let envelope_cell = |column, value| {
        let mut inputs = a.inputs().clone();
        match column {
            Temperature => inputs.specification.temperature = q::Intensive::Fixed(value),
            Pressure => inputs.specification.pressure = q::Intensive::Fixed(value),
            _ => return Err(invalid("expected an intensive envelope section")),
        }
        compile::compile_declared(
            a.model(),
            &DeclaredProblem::new(a.topology().clone(), inputs)?,
        )
    };
    let physical = match a.condition() {
        Some(layout::Condition::Envelope {
            coordinate: layout::EnvelopeCoordinate::LogTemperature,
            target,
        }) => Some(envelope_cell(Temperature, target.exp())?),
        Some(layout::Condition::Envelope {
            coordinate: layout::EnvelopeCoordinate::LogPressure,
            target,
        }) => Some(envelope_cell(Pressure, target.exp())?),
        _ => None,
    };
    let source = physical.as_ref().unwrap_or(a);
    let solved;
    let initial = if let Some(r) = initial {
        if !r.success
            || !matches!((r.compiled.model().helmholtz(),a.model().helmholtz()),
            (Some(x),Some(y)) if x.parameters()==y.parameters() && x.solver_options()==y.solver_options())
            || r.compiled.n_feed() != a.n_feed()
        {
            return Err(invalid(
                "expected an admitted path start for this model and feed",
            ));
        }
        r
    } else {
        if w.exhausted() {
            return Err(q::DeclaredError::Budget(None));
        }
        let seed = eq::boundary::caloric_start(&mut backend, source, w)?;
        solved = driver::try_solve_compiled(source, &seed, &mut backend, w)?;
        if !solved.success {
            out.path.failure = solved.failure.clone();
            out.path.rejected.push(solved);
            if w.exhausted() {
                return Err(q::DeclaredError::Budget(None));
            }
            return Ok(());
        }
        &solved
    };
    let log_k;
    let source = if envelope && physical.is_none() {
        let point = initial
            .state
            .as_ref()
            .ok_or_else(|| invalid("missing log-K seed"))?;
        log_k = envelope_cell(Pressure, point.pressure)?;
        &log_k
    } else {
        source
    };
    // Release one fixed intensive when it is the only control. Coupled
    // changes and explicit lever paths use the native affine compiler.
    let spec = &source.inputs().specification;
    let mut other = b.inputs().clone();
    let axis = match (spec.temperature, spec.pressure, req.arc.initial_axis) {
        (q::Intensive::Fixed(_), q::Intensive::Free(_), _) if envelope => Temperature,
        (q::Intensive::Free(_), q::Intensive::Fixed(_), _) if envelope => Pressure,
        (_, _, axis) => axis,
    };
    let target = match axis {
        Temperature => std::mem::replace(&mut other.specification.temperature, spec.temperature),
        Pressure => std::mem::replace(&mut other.specification.pressure, spec.pressure),
        _ => q::Intensive::Free(None),
    };
    let release = envelope
        || (source.inputs() == &other
            && source.phases() == b.phases()
            && source.condition() == b.condition()
            && source
                .problem()
                .zip(b.problem())
                .is_none_or(|(x, y)| x.can_refresh_from(y))
            && !target.is_free());
    let mut cell = if release {
        let value = if envelope {
            if axis == Temperature {
                source.seed_temperature()
            } else {
                source.seed_pressure()
            }
        } else {
            target
                .seed()
                .ok_or_else(|| invalid("missing intensive target"))?
        };
        req.arc.target = Some((axis, value));
        req.arc.straddle &= source.phases().len() == 2
            && source.phases()[0].kind != source.phases()[1].kind
            && source
                .phases()
                .iter()
                .any(|p| p.amount == q::AmountKind::Pinned(0.))
            && source.inputs().reactions.is_empty()
            && source.inputs().species.iter().all(|s| s.charge == 0)
            && req.monitor.is_none();
        if req.arc.straddle && req.arc.options.envelope_straddle == 0. {
            req.arc.options.envelope_straddle = 0.01;
        }
        arc::release_intensive(source, axis)?
    } else {
        req.arc.straddle = false;
        req.arc.target = Some((Lever(0), 1.));
        arc::straight_cell(a, b, &[])?
    };
    if !cell.solids().is_empty() {
        cell = cell.with_solid_presence(&initial.active_solids)?;
    }
    let start = arc::path_start(&cell, &initial.compiled, initial.coordinates())?;
    if segmented {
        eq::trace_segments_into(&mut backend, &cell, &start, &req, w, out)
    } else {
        arc::trace_arclength_into(&mut backend, &cell, &start, &req.arc, w, &mut out.path)
    }
}

#[pyfunction]
fn continue_equilibrium(py: Python<'_>, model: &HelmholtzModel, request: &Any<'_>) -> Output {
    let m = Model::eos(model, vec![])?;
    let params = get!(request, parameter_targets, Vec<f64>);
    let o = request.getattr("options")?;
    let parameterization = get!(o, parameterization, String);
    let policy = get!(o, event_policy, Option<Arg<eq::EventPolicy>>).map(|p| p.0);
    let segmented = policy.is_some() || !o.getattr("monitor")?.is_none();
    let limits = work_limits(get!(o, work_limits, Option<Any>).as_ref())?;
    let start = class(py, "_snapshot")?.call1((request.getattr("start_problem")?,))?;
    let target = class(py, "_snapshot")?.call1((request.getattr("target_problem")?,))?;
    let a = compiled(&m, &start)?;
    let is_arc = parameterization == "arclength";
    let spinodal =
        is_arc && (!start.getattr("spinodal")?.is_none() || !target.getattr("spinodal")?.is_none());
    let b = if matches!(a.condition(), Some(layout::Condition::Envelope { .. })) {
        a.clone()
    } else {
        compiled(&m, &target)?
    };
    let mut initial = None;
    let mut req = None;
    let mut natural = None;
    if is_arc {
        initial =
            get!(request, start_result, Option<PyRef<EquilibriumResult>>).map(|r| r.0.clone());
        let default_axis = match a.condition() {
            Some(layout::Condition::Envelope {
                coordinate: layout::EnvelopeCoordinate::LogTemperature,
                ..
            }) => Coordinate::Temperature,
            Some(layout::Condition::Envelope { .. }) => Coordinate::Pressure,
            _ if a.inputs() == b.inputs() => {
                if a.inputs().specification.temperature.is_free() {
                    Coordinate::Pressure
                } else {
                    Coordinate::Temperature
                }
            }
            _ => Coordinate::Lever(0),
        };
        req = Some(eq::SegmentRequest {
            arc: arc_options(&o, default_axis)?,
            policy: policy.unwrap_or(eq::EventPolicy::Stop),
            monitor: monitor(&o, m.species.len())?,
            max_branches: get!(o, max_branches),
            max_subsets: get!(o, max_subsets),
        });
    } else if parameterization == "natural"
        && get!(o, sign, f64) == 1.
        && get!(o, max_refinements, usize) == 32
        && get!(o, max_branches, usize) == 8
        && get!(o, max_subsets, usize) == 16
        && get!(o, straddle, bool)
        && o.getattr("temperature_bounds")?.is_none()
        && o.getattr("pressure_bounds")?.is_none()
        && o.getattr("initial_axis")?.is_none()
        && o.getattr("maximum_step")?.is_none()
        && o.getattr("resolution")?.is_none()
    {
        natural = Some(options(&o)?);
    }
    let (out, work) = run(py, "continue_equilibrium", || {
        let mut w = DriverLimits::new(&limits);
        let mut out = eq::SegmentResult::default();
        if let Some(req) = req {
            if !params.is_empty() || spinodal {
                stopped(
                    &mut out,
                    &w,
                    invalid("arclength excludes parameter and spinodal paths"),
                );
            } else if let Err(e) =
                trace_path(&a, &b, initial.as_ref(), req, segmented, &mut w, &mut out)
            {
                stopped(&mut out, &w, e);
            }
        } else if let Some(options) = natural.filter(|_| !segmented) {
            match arc::continue_equilibrium(&mut PounceBackend, &a, &b, &params, options, &mut w) {
                Ok(p) => out.path = p,
                Err(e @ q::DeclaredError::InvalidInput(_)) => stopped(&mut out, &w, e),
                Err(e) => return Err(e),
            }
        } else {
            stopped(
                &mut out,
                &w,
                invalid(
                    "expected natural or arclength; arclength controls, monitoring and events require arclength",
                ),
            );
        }
        Ok((out, w.budget_spent()))
    })?;
    let end = is_arc.then(|| {
        b.problem()
            .map_or(b.inputs(), DeclaredProblem::inputs)
            .clone()
    });
    let mut domains = Domains::new(model);
    let value = segment_view(py, out, work, end, &mut domains, false)?;
    domains.finish(py, value)
}
#[pyclass(module = "epcsaft._core", dict)]
struct EquilibriumStartsResult(eq::EquilibriumStartsResult, Object);

#[pymethods]
impl EquilibriumStartsResult {
    #[getter]
    fn domain_violations(slf: &Bound<'_, Self>) -> Output {
        domains::violations(slf.as_any())
    }
    #[getter]
    fn results(&self, py: Python<'_>) -> PyResult<Vec<Option<Object>>> {
        self.0
            .results
            .iter()
            .map(|r| {
                r.as_ref()
                    .map(|state| solve::wrap(py, state.clone(), Some(self.1.clone_ref(py))))
                    .transpose()
            })
            .collect()
    }
    #[getter]
    fn selected(&self, py: Python<'_>) -> Output {
        self.0.selected.view(py)
    }
    #[getter]
    fn causes(&self, py: Python<'_>) -> Output {
        self.0.causes.view(py)
    }
    #[getter]
    fn attempt_seconds(&self, py: Python<'_>) -> Output {
        self.0.attempt_seconds.view(py)
    }
    #[getter]
    fn iterations(&self, py: Python<'_>) -> Output {
        self.0.iterations.view(py)
    }
    #[getter]
    fn seconds(&self, py: Python<'_>) -> Output {
        self.0.seconds.view(py)
    }
    #[getter]
    fn overrun_seconds(&self, py: Python<'_>) -> Output {
        self.0.overrun_seconds.view(py)
    }
    #[getter]
    fn budget_exhausted(&self, py: Python<'_>) -> Output {
        self.0.budget_exhausted.view(py)
    }
}
#[pyfunction]
fn solve_equilibrium_starts(
    py: Python<'_>,
    model: &HelmholtzModel,
    problem: &Any<'_>,
    starts: Vec<Any<'_>>,
    limits: &Any<'_>,
) -> Output {
    // Compilation also releases the GIL. Own every caller input first.
    let limits = types::limits(limits)?;
    let starts = starts
        .iter()
        .map(|v| {
            Ok(eq::EquilibriumStart {
                coordinates: get!(v, coordinates),
                amounts: get!(v, amounts),
                compositions: get!(v, compositions),
                packing_fractions: get!(v, packing_fractions),
                temperature: get!(v, temperature),
                pressure: get!(v, pressure),
                previous: get!(v, previous, Option<PyRef<EquilibriumResult>>).map(|r| r.0.clone()),
            })
        })
        .collect::<PyResult<Vec<_>>>()?;
    let declaration = class(py, "_snapshot")?.call1((problem,))?;
    let c = compiled(&Model::eos(model, vec![])?, &declaration)?;
    let v = run(py, "solve_equilibrium_starts", || {
        eq::solve_equilibrium_starts(&mut PounceBackend, &c, &starts, &limits)
    })?;
    let value = Bound::new(py, EquilibriumStartsResult(v, declaration.unbind()))?;
    let r = value.borrow();
    let states =
        r.0.results
            .iter()
            .enumerate()
            .filter_map(|(i, v)| v.as_ref().map(|state| (i, state)));
    let answer = value.clone().into_any().unbind();
    solve::report_states(py, model, &answer, states)?;
    Ok(answer)
}
#[pyfunction]
fn density_pathology_report(
    py: Python<'_>,
    model: &HelmholtzModel,
    temperature_nodes: Vec<f64>,
    pressure: f64,
    density_request: &model::DensityDiagnosticRequest,
    critical_limits: &Any<'_>,
) -> Output {
    let limits = limits(critical_limits)?;
    let request = density_request.native();
    let r = run(py, "density_pathology_report", || {
        eq::density_pathology_report(
            &model.inner,
            &temperature_nodes,
            pressure,
            &request,
            &limits,
        )
    })?;
    let isotherms = r
        .isotherms
        .iter()
        .map(|v| {
            output!(
                py,
                DensityPathologyIsotherm,
                temperature_k = v.temperature_k,
                diagnostics = v.diagnostics.view(py)?,
                loop_pairs = v.loop_pairs().view(py)?
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    let candidates = r
        .critical_candidates
        .into_iter()
        .map(|v| {
            output!(
                py,
                DensityPathologyCriticalCandidate,
                temperature_bracket_k = v.temperature_bracket_k.to_vec(),
                source_fold_indices = v.source_fold_indices.to_vec(),
                result = v.result.view(py)?,
                confirmed = v.confirmed,
                cause = v.cause
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    output!(
        py,
        DensityPathologyReport,
        probe_pressure_pa = r.probe_pressure_pa,
        isotherms = isotherms,
        critical_candidates = candidates,
        additional_dense_loop = r.additional_dense_loop,
        multiple_critical_points = r.multiple_critical_points,
        partial = r.partial,
        stop = r.stop
    )
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    enumeration(m, "EventPolicy", "Stop Cross")?;
    transitions(m)?;
    event_statuses(m)?;
    classes!(
        m,
        SegmentResult,
        Superancillary,
        CharacteristicLevel,
        CharacteristicPoint,
        CharacteristicTrace,
        ContinuationResult,
        EquilibriumStartsResult
    );
    functions!(
        m,
        model_active_parameters,
        pure_saturation_pressure,
        pure_saturation_temperature,
        pure_critical_temperature,
        build_superancillary,
        trace_characteristic,
        continue_equilibrium,
        solve_equilibrium_starts,
        density_pathology_report
    );
    Ok(())
}
