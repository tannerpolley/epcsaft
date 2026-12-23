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
#[pyclass(module = "epcsaft._core", dict)]
struct ContinuationResult(eq::continuation::ContinuationResult, Option<Object>);
#[pymethods]
impl ContinuationResult {
    #[getter]
    fn domain_violations(slf: &Bound<'_, Self>) -> Output {
        domains::violations(slf.as_any())
    }
    #[getter]
    fn success(&self) -> bool {
        self.0.success()
    }
    #[getter]
    fn stop(&self, py: Python<'_>) -> Output {
        self.0.stop.view(py)
    }
    #[getter]
    fn message(&self) -> String {
        self.0
            .failure
            .as_ref()
            .map_or_else(|| format!("{:?}", self.0.stop), |v| format!("{v:?}"))
    }
    #[getter]
    fn cause_message(&self) -> String {
        self.0
            .failure
            .as_ref()
            .map(|v| format!("{v:?}"))
            .unwrap_or_default()
    }
    #[getter]
    fn cause_stop(&self, py: Python<'_>) -> Output {
        self.0.cause.view(py)
    }
    #[getter]
    fn path_values(&self) -> Vec<f64> {
        self.0.path_values.clone()
    }
    #[getter]
    fn parameter_values(&self) -> Vec<Vec<f64>> {
        self.0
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
        let Some(start) = &self.1 else {
            return self.0.states.view(py);
        };
        let list = PyList::empty(py);
        let conditions = self.conditions(py)?;
        for (index, r) in self.0.states.iter().enumerate() {
            let declaration = class(py, "_snapshot")?.call1((start,))?;
            if let Some(condition) = conditions.get(index) {
                declaration.setattr("envelope", condition)?;
            }
            let phases = declaration.getattr("phases")?;
            for (i, phase) in r.compiled.phases().iter().enumerate() {
                phases.get_item(i)?.setattr("kind", phase.kind.view(py)?)?;
            }
            declaration.setattr("phases", phases)?;
            list.append(solve::wrap(py, r.clone(), Some(declaration.unbind()))?)?;
        }
        Ok(list.into_any().unbind())
    }
    #[getter]
    fn last_result(&self, py: Python<'_>) -> Output {
        self.0
            .rejected
            .last()
            .map_or_else(|| Ok(py.None()), |r| r.view(py))
    }
    #[getter]
    fn critical_points(&self, py: Python<'_>) -> Output {
        self.0.critical_points.view(py)
    }
    #[getter]
    fn critical_seeds(&self, py: Python<'_>) -> Output {
        self.0.critical_seeds.view(py)
    }
    #[getter]
    fn reached_path(&self) -> f64 {
        self.0.path_values.last().copied().unwrap_or_default()
    }
    #[getter]
    fn attempted_path(&self) -> Option<f64> {
        self.0.attempted_path
    }
    #[getter]
    fn attempts(&self) -> usize {
        self.0.attempts
    }
    #[getter]
    fn accepted_steps(&self) -> usize {
        self.0.states.len().saturating_sub(1)
    }
    #[getter]
    fn retries(&self) -> usize {
        self.0.retries
    }
    #[getter]
    fn event_phase(&self) -> Option<usize> {
        self.0.rejected.last().and_then(|r| match r.topology_event {
            driver::TopologyEvent::PhaseDisappearance(i) => Some(i),
            _ => None,
        })
    }
    #[getter]
    fn event_pair(&self) -> Option<(usize, usize)> {
        self.0.rejected.last().and_then(|r| match r.topology_event {
            driver::TopologyEvent::Coalescence(i, j) => Some((i, j)),
            _ => None,
        })
    }
    #[getter]
    fn conditions(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
        use layout::EnvelopeCoordinate::*;
        let mut conditions = vec![];
        for r in &self.0.states {
            if let Some(layout::Condition::Envelope { coordinate, target }) = r.compiled.condition()
            {
                let (kind, component) = match coordinate {
                    LogTemperature => ("LogTemperature", 0),
                    LogPressure => ("LogPressure", 0),
                    LogK(i) => ("LogK", *i),
                };
                let v = class(py, "EnvelopeCondition")?.call0()?;
                v.setattr("kind", member(py, "EnvelopeCoordinate", kind)?)?;
                v.setattr("component", component)?;
                v.setattr("target", *target)?;
                conditions.push(v.unbind());
            }
        }
        Ok(conditions)
    }
}
#[pyfunction]
fn continue_equilibrium(py: Python<'_>, model: &HelmholtzModel, request: &Any<'_>) -> Output {
    let m = Model::eos(model, vec![])?;
    let params = get!(request, parameter_targets, Vec<f64>);
    let o = options(&request.getattr("options")?)?;
    let target = class(py, "_snapshot")?.call1((request.getattr("target_problem")?,))?;
    let start = class(py, "_snapshot")?.call1((request.getattr("start_problem")?,))?;
    let a = compiled(&m, &start)?;
    let b = if matches!(a.condition(), Some(layout::Condition::Envelope { .. })) {
        a.clone()
    } else {
        compiled(&m, &target)?
    };
    let result = run(
        py,
        "continue_equilibrium",
        || match eq::continuation::continue_equilibrium(
            &mut PounceBackend,
            &a,
            &b,
            &params,
            o,
            &mut DriverLimits::default(),
        ) {
            Err(e @ q::DeclaredError::InvalidInput(_)) => {
                Ok(eq::continuation::ContinuationResult {
                    stop: ch::ContinuationStop::InvalidPath,
                    failure: Some(e),
                    ..Default::default()
                })
            }
            value => value,
        },
    )?;
    let value = Bound::new(py, ContinuationResult(result, Some(start.unbind())))?;
    let r = value.borrow();
    let states =
        r.0.states
            .iter()
            .chain(&r.0.critical_points)
            .chain(r.0.rejected.last())
            .enumerate();
    let answer = value.clone().into_any().unbind();
    solve::report_states(py, model, &answer, states)?;
    Ok(answer)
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
    classes!(
        m,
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
