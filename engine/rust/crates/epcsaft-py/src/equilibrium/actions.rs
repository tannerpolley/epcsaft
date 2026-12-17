use super::*;
use eq::{math::Matrix, solid_lcp as lcp, solids};
use props::actions::PropertyObservable as Property;
use q::SolvedStateObservableKind as Kind;
use sens::{SolvedStateActionDirection as Direction, SolvedStateObservable as Observable};

#[pyclass(module = "epcsaft._core", from_py_object)]
#[derive(Clone)]
struct SolvedStateObservable(Observable, Option<usize>, Option<usize>);
#[pymethods]
impl SolvedStateObservable {
    #[new]
    #[pyo3(signature=(kind,phase=None,component=None,property=None))]
    fn new(
        kind: Arg<Kind>,
        phase: Option<usize>,
        component: Option<usize>,
        property: Option<Arg<Property>>,
    ) -> PyResult<Self> {
        use Kind::*;
        let kind = kind.0;
        let strict = matches!(
            kind,
            PhaseCompressibilityFactor
                | PhaseIsothermalCompressibility
                | PhaseIsobaricExpansivity
                | PhaseSpeedOfSound
                | PhaseJouleThomsonCoefficient
                | PhaseLogFugacityCoefficient
                | PhaseFraction
                | PhaseEnthalpy
                | SolidEnthalpy
        );
        if strict && property.is_some()
            || phase == Some(usize::MAX)
            || component == Some(usize::MAX)
        {
            return Err(ParameterError::new_err(
                "unexpected solved-state observable selector",
            ));
        }
        let phase = phase.or_else(|| (!strict).then_some(0));
        let component = component.or_else(|| (!strict).then_some(0));
        let property = property
            .map(|v| v.0)
            .or_else(|| (kind == PhaseProperty).then_some(Property::IdealEnthalpy));
        Ok(Self(
            Observable {
                kind,
                phase: phase.unwrap_or_default(),
                component: component.unwrap_or_default(),
                site: None,
                property,
            },
            phase,
            component,
        ))
    }
    #[getter]
    fn kind(&self, py: Python<'_>) -> Output {
        self.0.kind.view(py)
    }
    #[getter]
    fn phase(&self) -> Option<usize> {
        self.1
    }
    #[getter]
    fn component(&self) -> Option<usize> {
        self.2
    }
    #[getter]
    fn property(&self, py: Python<'_>) -> Output {
        self.0.property.view(py)
    }
    fn __repr__(slf: &Bound<'_, Self>) -> PyResult<String> {
        describe(
            slf.as_any(),
            "SolvedStateObservable",
            &["kind", "phase", "component", "property"],
        )
    }
}
fn reads(v: &[SolvedStateObservable]) -> PyResult<Vec<Observable>> {
    v.iter()
        .map(|o| {
            if o.1.is_none() || o.0.kind == Kind::PhaseLogFugacityCoefficient && o.2.is_none() {
                return Err(ParameterError::new_err(
                    "missing solved-state observable selector",
                ));
            }
            Ok(o.0)
        })
        .collect()
}
fn direction(d: &Any<'_>) -> PyResult<Direction> {
    Ok(Direction {
        temperature_k: get!(d, temperature_k),
        pressure_pa: get!(d, pressure_pa),
        feed_amounts_mol: get!(d, feed_amounts_mol),
        active_parameters: get!(d, active_parameters),
        reaction_coefficients: get!(d, reaction_coefficients),
        solid_log_k: get!(d, solid_log_k),
        targets: targets(d, true)?,
    })
}
fn unit(o: Observable) -> &'static str {
    use Kind::*;
    match o.kind {
        Temperature => "K",
        Pressure | PhasePressure => "Pa",
        PhaseAmount | PhaseComponentAmount | SolidAmount => "mol",
        PhaseVolume | SystemVolume => "m^3",
        PhaseMolarDensity => "mol/m^3",
        PhaseGibbsMolarVolume => "m^3/mol",
        SystemEnthalpy | SystemInternalEnergy | SolidEnthalpy | PhaseEnthalpy => "J",
        SystemEntropy => "J/K",
        EquilibriumIsobaricHeatCapacity => "J/(mol*K)",
        PhaseIsothermalCompressibility => "1/Pa",
        PhaseIsobaricExpansivity => "1/K",
        PhaseSpeedOfSound => "m/s",
        PhaseJouleThomsonCoefficient => "K/Pa",
        PhaseProperty => match o.property {
            Some(
                Property::IdealEnthalpy
                | Property::IdealInternalEnergy
                | Property::ResidualEnthalpy
                | Property::ResidualInternalEnergy
                | Property::TotalEnthalpy
                | Property::TotalInternalEnergy
                | Property::TotalGibbs,
            ) => "J/mol",
            Some(Property::LogFugacityCoefficient) => "1",
            _ => "J/(mol*K)",
        },
        _ => "1",
    }
}
fn item(
    py: Python<'_>,
    v: &sens::SolvedStateActionValue,
    order: usize,
    o: SolvedStateObservable,
    unit: &str,
) -> Output {
    output!(
        py,
        SolvedStateActionResult,
        observable = o,
        order = order,
        unit = unit,
        value = v.value,
        action = v.action,
        status = v.status.view(py)?,
        diagnostic_message = (v.status != q::SolvedStateActionStatus::Available)
            .then(|| q::solved_state_status_name(v.status))
    )
}
pub fn system(
    py: Python<'_>,
    r: &EquilibriumResult,
    kind: Kind,
    molar: bool,
    total: Option<f64>,
) -> Output {
    let o = Observable::new(kind);
    let mut v = run(py, "system_property", || {
        sens::solved_state_observable_value(&r.0.action_state(), o)
    })?;
    let mut u = unit(o).to_string();
    if molar {
        v.value = v.value.zip(total).map(|(x, n)| x / n);
        u = if kind == Kind::SystemEntropy {
            "J/(mol*K)".into()
        } else {
            format!("{u}/mol")
        }
    }
    item(py, &v, 0, SolvedStateObservable(o, Some(0), Some(0)), &u)
}
fn batch(
    py: Python<'_>,
    r: &EquilibriumResult,
    b: sens::SolvedStateActionBatch,
    os: &[SolvedStateObservable],
) -> Output {
    let results = b
        .results
        .iter()
        .zip(os)
        .map(|(v, o)| item(py, v, b.order, o.clone(), unit(v.observable)))
        .collect::<PyResult<Vec<_>>>()?;
    let c = &r.0.compiled;
    let diagnostics = output!(
        py,
        SolvedStateActionDiagnostics,
        equation_count = c.layout().rows().len(),
        state_dimension = c.layout().unknown_count(),
        rank = b.rank,
        condition_estimate = b.condition,
        maximum_linear_residual = b.maximum_backward_error,
        central_residual = r.0.residual_norm,
        central_floor = r.0.floor,
        maximum_energy_order = b.maximum_energy_order,
        linear_solves = b.linear_solves,
        state_factorizations = usize::from(b.rank.is_some())
    )?;
    output!(
        py,
        SolvedStateActionBatch,
        results = results,
        diagnostics = diagnostics
    )
}
#[pyfunction]
fn solved_state_actions(
    py: Python<'_>,
    compiled: &CompiledSystem,
    central: &EquilibriumResult,
    request: &Any<'_>,
) -> Output {
    solve::check(compiled, central)?;
    let os = get!(request, observables, Vec<SolvedStateObservable>);
    let reads = reads(&os)?;
    let ds = get!(request, directions, Vec<Any>)
        .iter()
        .map(direction)
        .collect::<PyResult<Vec<_>>>()?;
    let b = run(py, "solved_state_actions", || {
        sens::solved_state_actions(&central.0.action_state(), &reads, &ds)
    })?;
    batch(py, central, b, &os)
}
#[pyfunction]
fn solved_state_first_actions(
    py: Python<'_>,
    compiled: &CompiledSystem,
    central: &EquilibriumResult,
    observables: Vec<SolvedStateObservable>,
    directions: Vec<Any<'_>>,
) -> PyResult<Vec<Object>> {
    solve::check(compiled, central)?;
    let os = reads(&observables)?;
    let ds = directions
        .iter()
        .map(direction)
        .collect::<PyResult<Vec<_>>>()?;
    let batches = run(py, "solved_state_first_actions", || {
        sens::solved_state_first_actions(
            &central.0.action_state(),
            &os,
            &ds,
            &mut Default::default(),
        )
    })?;
    batches
        .into_iter()
        .map(|v| batch(py, central, v, &observables))
        .collect()
}
#[pyfunction]
fn solved_state_difference(
    py: Python<'_>,
    compiled: &CompiledSystem,
    central: &EquilibriumResult,
    observables: Vec<SolvedStateObservable>,
    direction: &Any<'_>,
    step: f64,
    tau: f64,
    kappa: f64,
) -> Output {
    solve::check(compiled, central)?;
    let os = reads(&observables)?;
    let d = self::direction(direction)?;
    run(py, "solved_state_difference", || {
        sens::solved_state_difference(&central.0, &os, &d, step, tau, kappa)
    })?
    .view(py)
}
fn policy(j: &Matrix) -> sens::SensitivityPolicy {
    sens::SensitivityPolicy {
        lu: solve::lu(j),
        action_backward_error: policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
        condition_limit: None,
        polish_correction_limit: policy::EQUILIBRIUM_POLISH_CORRECTION.value,
    }
}
#[pyfunction]
fn sensitivity(
    py: Python<'_>,
    compiled: &CompiledSystem,
    point: Vec<f64>,
    lever: Vec<f64>,
) -> PyResult<Vec<f64>> {
    let c = &compiled.0;
    run(py, "sensitivity", || {
        let at = rows::prepare_point(
            c,
            &point,
            rows::PrepareOptions {
                parameter_actions: true,
                ..Default::default()
            },
        )?;
        let n = c.layout().unknown_count();
        if point.len() != n {
            return Err(q::DeclaredError::InvalidInput(
                "sensitivity point width".into(),
            ));
        }
        let series = rows::evaluate_row_series(c, &at, &[point, vec![0.; n]], &lever)?;
        let Some(partial) = series.rows.get(1) else {
            return Ok(vec![]);
        };
        let j = Matrix::new(n, n, rows::jacobian_at(c, &at, false)?)
            .map_err(|_| q::DeclaredError::InvalidInput("sensitivity dimensions".into()))?;
        Ok(sens::EquilibratedFactor::new(&j, policy(&j))
            .and_then(|f| f.tangent(partial))
            .map(|v| v.value)
            .unwrap_or_default())
    })
}
fn controls(n: usize) -> lcp::LcpControls {
    lcp::LcpControls {
        pivot_tolerance: f64::EPSILON * n as f64,
        action_backward_error: policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
        amount_tolerance: 0.,
        max_subsets: policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize,
    }
}
fn side(
    py: Python<'_>,
    s: lcp::SolidBoundarySide,
    names: &[String],
    actions: Option<Object>,
) -> Output {
    let branches = s
        .branches
        .into_iter()
        .map(|b| {
            let entering_names = b
                .entering
                .iter()
                .filter_map(|&i| names.get(i))
                .collect::<Vec<_>>();
            output!(
                py,
                SolidBoundaryBranch,
                entering = b.entering,
                entering_names = entering_names,
                amount_slopes = b.amount_slopes,
                dual_slopes = b.dual_slopes,
                backward_error = b.backward_error,
                degenerate = b.grazing,
                actions = &actions
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    let families = s
        .families
        .into_iter()
        .map(|f| {
            output!(
                py,
                SolidSolutionFamily,
                vertices = f.vertices,
                null_space = f.null_space,
                invariants = f.invariants,
                totals = f.totals
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    use lcp::LcpStatus::*;
    output!(
        py,
        SolidBoundarySide,
        branches = branches,
        families = families,
        complete = !matches!(s.status, BudgetTruncated | Unresolved(_)),
        degenerate = matches!(s.status, Grazing | Singular),
        nonunique = s.status == Multiple,
        cause = format!("{:?}", s.status)
    )
}
#[pyfunction]
fn solid_lcp(py: Python<'_>, forcing_h: Vec<f64>, reduced_matrix_m: Vec<Vec<f64>>) -> Output {
    let n = forcing_h.len();
    if reduced_matrix_m.len() != n || reduced_matrix_m.iter().any(|r| r.len() != n) {
        return Err(ParameterError::new_err("solid LCP matrix shape"));
    }
    let m = Matrix::from_fn(n, n, |i, j| reduced_matrix_m[i][j]);
    let v = py
        .detach(|| lcp::solid_lcp(&forcing_h, &m, controls(n)))
        .map_err(|e| ParameterError::new_err(format!("{e:?}")))?;
    side(py, v, &[], None)
}
fn status(py: Python<'_>, v: eq::boundary_event::BoundaryStatus) -> Output {
    use eq::boundary_event::BoundaryStatus::*;
    member(
        py,
        "BoundaryStatus",
        match v {
            Transverse => "Transverse",
            GrazingEvent => "GrazingEvent",
            SimultaneousEvents => "SimultaneousEvents",
            InconsistentEventSide => "InconsistentEventSide",
            _ => "Unavailable",
        },
    )
}
#[pyfunction(signature=(compiled,event,observables,location=None))]
fn boundary_actions(
    py: Python<'_>,
    compiled: &CompiledSystem,
    event: &Any<'_>,
    observables: Vec<SolvedStateObservable>,
    location: Option<&Any<'_>>,
) -> Output {
    let r = get!(event, boundary, PyRef<EquilibriumResult>);
    solve::check(compiled, &r)?;
    let os = reads(&observables)?;
    let name = get!(event, name, String);
    let path = event.getattr("path")?;
    let d = direction(&path.getattr("direction")?)?;
    let i = compiled
        .0
        .phases()
        .iter()
        .position(|p| p.name == name)
        .ok_or_else(|| ParameterError::new_err("unknown boundary phase"))?;
    let state = r.0.action_state();
    let v = run(py, "boundary_actions", || {
        sens::boundary_actions(&state, i, &os, &d)
    })?;
    let branch = |key: &str, b: Option<sens::LimitAction>| -> Output {
        let old = event.getattr(key)?;
        let Some(b) = b else { return Ok(old.unbind()) };
        output!(
            py,
            BoundaryBranch,
            declaration = old.getattr("declaration")?,
            actions = batch(py, &r, b.actions, &observables)?
        )
    };
    let kwargs = PyDict::new(py);
    kwargs.set_item("before", branch("before", v.before)?)?;
    kwargs.set_item("after", branch("after", v.after)?)?;
    kwargs.set_item("status", status(py, v.status)?)?;
    let updated = py
        .import("dataclasses")?
        .getattr("replace")?
        .call((event,), Some(&kwargs))?;
    output!(py, BoundaryActions, event = updated, location = location)
}
#[pyfunction(signature=(compiled,boundary,weak_solid_names,path,observables,locators,locator_radii=None))]
fn solid_boundary_actions(
    py: Python<'_>,
    compiled: &CompiledSystem,
    boundary: &Bound<'_, EquilibriumResult>,
    weak_solid_names: Vec<String>,
    path: &Any<'_>,
    observables: Vec<SolvedStateObservable>,
    locators: Vec<Any<'_>>,
    locator_radii: Option<&Any<'_>>,
) -> Output {
    let r = boundary.borrow();
    solve::check(compiled, &r)?;
    let c = &compiled.0;
    let s = r.0.action_state();
    let os = reads(&observables)?;
    let d = direction(&path.getattr("direction")?)?;
    let names = s
        .weak_solids
        .iter()
        .map(|&i| &c.inputs().solids[i].dissolution.name);
    if !names.eq(&weak_solid_names) || locators.len() != weak_solid_names.len() {
        return Err(ParameterError::new_err(
            "inconsistent weak solid list or locators",
        ));
    }
    let amounts = r.solid_amounts();
    let v = run(py, "solid_boundary_actions", || {
        let invalid = |e: solids::SolidError| q::DeclaredError::InvalidInput(format!("{e:?}"));
        let sys =
            solids::admit_solids(c, solids::SolidRequest::PureEquilibrium).map_err(invalid)?;
        let errors = sys
            .gibbs_over_rt()
            .iter()
            .map(|g| g.abs() * f64::EPSILON)
            .collect::<Vec<_>>();
        let mut active = sys
            .initialize(&amounts, &[], &errors, records::simplex(c))
            .map_err(invalid)?;
        let mut center = s.clone();
        center.weak_solids.clear();
        let e = sens::equilibrium_numerical_estimates(&center)
            .map_err(|v| q::DeclaredError::InvalidInput(format!("{v:?}")))?;
        let base = c.layout().primal_size();
        active
            .classify(solids::SolidPoint {
                classified_residual_norm: s.classified_residual_norm,
                amounts_mol: &amounts,
                lambda: &s.point[base..base + c.rank()],
                affinity_errors: &errors,
                defining: solids::DefiningRows {
                    jacobian: &e.jacobian,
                    physical_scale: &e.physical_scale,
                    residual: &e.residual,
                    row_floor: &e.row_floor,
                    policy: policy(&e.jacobian),
                },
                available_mol: None,
                fluid_change: None,
            })
            .map_err(invalid)?;
        sens::solid_boundary_actions(&s, &active, &os, &d, controls(s.weak_solids.len()))
    })?;
    let project = |b: Option<sens::LimitAction>| {
        b.map(|b| batch(py, &r, b.actions, &observables))
            .transpose()
    };
    let before = side(
        py,
        v.event.before.incident,
        &weak_solid_names,
        project(v.before)?,
    )?;
    let after = side(
        py,
        v.event.after.incident,
        &weak_solid_names,
        project(v.after)?,
    )?;
    let m = v.event.reduced_matrix_m;
    output!(
        py,
        SolidBoundaryActions,
        boundary = boundary,
        weak_solid_names = weak_solid_names,
        forcing_h = v.event.forcing_h,
        reduced_matrix_m = (0..m.rows()).map(|i| m.row(i).to_vec()).collect::<Vec<_>>(),
        feed_scale = c.feed_total(),
        center_radii = locator_radii,
        before = before,
        after = after,
        status = status(py, v.event.status)?
    )
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    classes!(m, SolvedStateObservable);
    functions!(
        m,
        solved_state_actions,
        solved_state_first_actions,
        solved_state_difference,
        sensitivity,
        boundary_actions,
        solid_lcp,
        solid_boundary_actions
    );
    Ok(())
}
