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
                | TitrantAmount
                | ConditionValue
                | PressureOffset
                | ConfinedCharge
                | PotentialDifference
        );
        if strict
            && (property.is_some()
                || !matches!(kind, PhaseLogFugacityCoefficient | PotentialDifference)
                    && component.is_some())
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
            if o.1.is_none()
                || matches!(
                    o.0.kind,
                    Kind::PhaseLogFugacityCoefficient | Kind::PotentialDifference
                ) && o.2.is_none()
            {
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
        condition_targets: get!(d, condition_targets),
        pressure_offsets_pa: get!(d, pressure_offsets_pa),
        phase_volumes_m3: get!(d, phase_volumes_m3),
        temperature_k: get!(d, temperature_k),
        pressure_pa: get!(d, pressure_pa),
        feed_amounts_mol: get!(d, feed_amounts_mol),
        active_parameters: get!(d, active_parameters),
        reaction_coefficients: get!(d, reaction_coefficients),
        solid_log_k: get!(d, solid_log_k),
        targets: targets(d, true)?,
    })
}
fn unit(c: &compile::CompiledSystem, o: Observable) -> PyResult<&'static str> {
    use Kind::*;
    Ok(match o.kind {
        Temperature => "K",
        Pressure | PhasePressure | PressureOffset => "Pa",
        TitrantAmount => "mol",
        ConfinedCharge => "mol charge",
        PotentialDifference => "V",
        ConditionValue => match &c
            .topology()
            .titrants()
            .get(o.phase)
            .ok_or_else(|| ParameterError::new_err("invalid condition selector"))?
            .condition
        {
            eq::open::OpenCondition::Fugacity { .. }
            | eq::open::OpenCondition::PartialPressure { .. } => "Pa",
            eq::open::OpenCondition::Redox {
                target: eq::open::RedoxTarget::EhV(_),
                ..
            } => "V",
            eq::open::OpenCondition::LoadingRatio { .. } => "mol/mol",
            _ => "1",
        },
        PhaseAmount | PhaseComponentAmount | SolidAmount => "mol",
        PhaseVolume | SystemVolume => "m^3",
        PhaseMolarDensity => "mol/m^3",
        PhaseGibbsMolarVolume => "m^3/mol",
        SystemEnthalpy | SystemInternalEnergy | SolidEnthalpy | PhaseEnthalpy => "J",
        SystemEntropy => "J/K",
        EquilibriumIsobaricHeatCapacity => "J/(mol-feed K)",
        Loading => "mol/mol",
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
            _ => "J/(mol K)",
        },
        _ => "1",
    })
}
fn item(
    py: Python<'_>,
    v: &sens::SolvedStateActionValue,
    order: usize,
    o: SolvedStateObservable,
    unit: &str,
    detail: Option<String>,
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
        diagnostic_message = (v.status != q::SolvedStateActionStatus::Available).then(|| detail
            .unwrap_or_else(|| v
                .diagnostic_message
                .unwrap_or_else(|| q::solved_state_status_name(v.status))
                .to_owned()))
    )
}
pub fn system(
    py: Python<'_>,
    r: &EquilibriumResult,
    kind: Kind,
    molar: bool,
    total: Option<f64>,
) -> Output {
    if molar && r.solid_amounts().iter().any(|&n| n > 0.) {
        return Err(ParameterError::new_err(
            "the Mole basis counts fluid phases",
        ));
    }
    let o = Observable::new(kind);
    let mut v = if available_center(r) {
        run(py, "system_property", || {
            sens::solved_state_observable_value(&r.0.action_state(), o)
        })?
    } else {
        sens::SolvedStateActionBatch::refused(&[o], 0, unavailable_status(r))
            .results
            .remove(0)
    };
    let mut u = unit(&r.0.compiled, o)?.to_string();
    if molar {
        v.value = v.value.zip(total).map(|(x, n)| x / n);
        u = if kind == Kind::SystemEntropy {
            "J/(mol K)".into()
        } else {
            format!("{u}/mol")
        }
    }
    item(
        py,
        &v,
        0,
        SolvedStateObservable(o, Some(0), Some(0)),
        &u,
        None,
    )
}
fn batch(
    py: Python<'_>,
    r: &EquilibriumResult,
    b: sens::SolvedStateActionBatch,
    os: &[SolvedStateObservable],
    ds: &[Direction],
) -> Output {
    let c = &r.0.compiled;
    let temperature = r.0.state.as_ref().map(|s| s.temperature);
    let results =
        b.results
            .iter()
            .zip(os)
            .map(|(v, o)| {
                use q::SolvedStateActionStatus as Status;
                let detail = match v.status {
                    Status::ReferenceUnavailable if ds.iter().any(|d| {
                        d.reaction_coefficients.iter().zip(&c.inputs().reactions).any(|(a, r)| {
                            matches!(r.law, q::ReactionLaw::SpeciesThermochemistry) && a.iter().any(|&v| v != 0.)
                        })
                    }) => Some("species-derived law has no independent coefficients".into()),
                    Status::ReferenceUnavailable if ds.iter().any(|d| d.solid_log_k.iter().any(|&x| x != 0.)) =>
                        Some("solid ln K direction carries no temperature slope; calorics need d(delta ln K_s)/dT".into()),
                    Status::ReferenceUnavailable if ds.len() == 3 && ds.iter().all(|d| d.active_parameters.iter().any(|&x| x != 0.)) =>
                        Some("third EOS-parameter derivative of the reaction reference unavailable".into()),
                    Status::ThermalBoundary if c.inputs().reactions.iter().any(|r| {
                        matches!(&r.law, q::ReactionLaw::Correlation(p) if temperature == Some(p.temperature_min) || temperature == Some(p.temperature_max))
                    }) => Some("reaction law derivative crosses an interval endpoint".into()),
                    Status::OutsideInterval => temperature.and_then(|t| {
                        c.solid_calorics().iter().zip(&c.inputs().solids).find(|(records, _)| {
                            !records.is_empty() && props::ideal::interval(records, t).is_none()
                        }).map(|(_, solid)| format!("record excludes temperature for solid {}", solid.dissolution.name))
                    }),
                    Status::ReferenceUnavailable
                        if ds.iter().any(|d| {
                            d.reaction_coefficients
                                .as_flattened()
                                .iter()
                                .any(|&x| x != 0.)
                        }) && c
                            .inputs()
                            .specification
                            .targets
                            .iter()
                            .any(|&(k, _)| k == q::TargetKind::Enthalpy) =>
                    {
                        Some("source direction inconsistent with fixed record anchors".into())
                    }
                    Status::ReferenceUnavailable => ds.iter().find_map(|d| missing_slope(c, d)),
                    Status::CentralPropertyUnavailable
                        if o.0.kind == Kind::PhaseSpeedOfSound
                            && c.model().helmholtz().is_some_and(|m| {
                                let mass = &m.parameters().fixed.molar_mass_kg_per_mol;
                                c.phases()[o.0.phase].support.iter().any(|&i| {
                                    mass.get(i).is_none_or(|x| !x.is_finite() || *x <= 0.)
                                })
                            }) =>
                    {
                        Some("phase_property dependency: MissingMolarMass".into())
                    }
                    _ => None,
                };
                item(py, v, b.order, o.clone(), unit(c,v.observable)?, detail)
            })
            .collect::<PyResult<Vec<_>>>()?;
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
// A rejected equilibrium can retain its last point for diagnostics. It
// cannot supply a derivative, even when all of those coordinates are finite.
fn unavailable_status(central: &EquilibriumResult) -> q::SolvedStateActionStatus {
    if central.0.generic_rank.is_some() && central.0.compiled.inputs().specification.flash_pair() {
        q::SolvedStateActionStatus::RankDeficient
    } else {
        q::SolvedStateActionStatus::CentralSolveUnavailable
    }
}
fn available_center(central: &EquilibriumResult) -> bool {
    central.0.success
        && central
            .0
            .state
            .as_ref()
            .is_some_and(|state| state.point.iter().all(|x| x.is_finite()))
}
#[pyfunction]
fn solved_state_actions(
    py: Python<'_>,
    compiled: &CompiledSystem,
    central: &Bound<'_, EquilibriumResult>,
    request: &Any<'_>,
) -> Output {
    let state = central.as_any();
    let central: &EquilibriumResult = &central.borrow();
    let os = get!(request, observables, Vec<SolvedStateObservable>);
    let reads = reads(&os)?;
    let ds = get!(request, directions, Vec<Any>)
        .iter()
        .map(direction)
        .collect::<PyResult<Vec<_>>>()?;
    if ds.len() != 1
        && reads
            .iter()
            .any(|o| o.kind == Kind::EquilibriumIsobaricHeatCapacity)
    {
        return Err(ParameterError::new_err(
            "apparent Cp requires driven T/P or free T with a fixed-P enthalpy target, and first actions only",
        ));
    }
    if reads.is_empty() || ds.is_empty() || ds.len() > 3 {
        return Err(ParameterError::new_err(
            "invalid solved-state observables or action order",
        ));
    }
    if !available_center(central) {
        return batch(
            py,
            central,
            sens::SolvedStateActionBatch::refused(&reads, ds.len(), unavailable_status(central)),
            &os,
            &ds,
        );
    }
    solve::check(compiled, central)?;
    let b = run(py, "solved_state_actions", || {
        if central.0.solid_candidate.is_some() {
            return Ok(sens::classified_solid_actions(&central.0, &reads, &ds, false)?.remove(0));
        }
        let mut state = central.0.action_state();
        state.system = &compiled.0;
        sens::solved_state_actions(&state, &reads, &ds)
    })?;
    with_domains(
        py,
        batch(py, central, b, &os, &ds)?,
        &report_domains(py, state)?,
    )
}
fn with_domains(py: Python<'_>, batch: Object, domains: &Object) -> Output {
    if domains.is_none(py) {
        return Ok(batch);
    }
    let kw = PyDict::new(py);
    kw.set_item("domain_violations", domains)?;
    replace(py, batch.bind(py), &kw)
}
#[pyfunction]
fn solved_state_first_actions(
    py: Python<'_>,
    compiled: &CompiledSystem,
    central: &Bound<'_, EquilibriumResult>,
    observables: Vec<SolvedStateObservable>,
    directions: Vec<Any<'_>>,
) -> PyResult<Vec<Object>> {
    let state = central.as_any();
    let central: &EquilibriumResult = &central.borrow();
    let os = reads(&observables)?;
    if !available_center(central) {
        if os.is_empty() || directions.is_empty() {
            return Err(ParameterError::new_err("empty solved-state request"));
        }
        let refused = sens::SolvedStateActionBatch::refused(&os, 1, unavailable_status(central));
        return directions
            .iter()
            .map(|_| batch(py, central, refused.clone(), &observables, &[]))
            .collect();
    }
    solve::check(compiled, central)?;
    let ds = directions
        .iter()
        .map(direction)
        .collect::<PyResult<Vec<_>>>()?;
    let batches = run(py, "solved_state_first_actions", || {
        if central.0.solid_candidate.is_some() {
            return sens::classified_solid_actions(&central.0, &os, &ds, true);
        }
        let mut state = central.0.action_state();
        state.system = &compiled.0;
        sens::solved_state_first_actions(&state, &os, &ds, &mut Default::default())
    })?;
    let domains = report_domains(py, state)?;
    batches
        .into_iter()
        .zip(&ds)
        .map(|(v, d)| {
            let b = batch(py, central, v, &observables, std::slice::from_ref(d))?;
            with_domains(py, b, &domains)
        })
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
    actions: Vec<(Option<Object>, Option<f64>, Vec<f64>)>,
) -> Output {
    let branches = s
        .branches
        .into_iter()
        .enumerate()
        .map(|(index, b)| {
            let entering_names = b
                .entering
                .iter()
                .filter_map(|&i| names.get(i))
                .collect::<Vec<_>>();
            output!(
                py,
                SolidBoundaryBranch,
                entering = &b.entering,
                entering_names = entering_names,
                amount_slopes = b.amount_slopes,
                dual_slopes = b.dual_slopes,
                backward_error = b.backward_error,
                degenerate = b.grazing,
                path_rate = actions.get(index).and_then(|a| a.1),
                slope_errors = actions.get(index).map(|a| &a.2),
                rank = b.entering.len(),
                cause = "",
                actions = actions.get(index).and_then(|a| a.0.as_ref())
            )
        })
        .collect::<PyResult<Vec<_>>>()?;
    let degenerate = !s.families.is_empty() || branches.is_empty();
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
        degenerate = degenerate || matches!(s.status, Grazing | Singular),
        nonunique = s.status == Multiple,
        cause = match s.status {
            Unique | Multiple | Grazing => String::new(),
            _ => format!("{:?}", s.status),
        }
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
    side(py, v, &[], vec![])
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
fn boundary_controls(q: &Any<'_>) -> PyResult<Direction> {
    Ok(Direction {
        temperature_k: get!(q, temperature_k),
        pressure_pa: get!(q, pressure_pa),
        feed_amounts_mol: get!(q, feed_amounts_mol),
        ..Default::default()
    })
}
fn radii_record(py: Python<'_>, radii: &sens::BoundaryRadii) -> Output {
    let v = &radii.controls;
    output!(
        py,
        BoundaryControls,
        temperature_k = v[0],
        pressure_pa = v[1],
        feed_amounts_mol = v[2..].to_vec()
    )
}
fn missing_slope(c: &compile::CompiledSystem, d: &Direction) -> Option<String> {
    if d.temperature_k == 0. {
        return None;
    }
    let i = c.solids().iter().position(|s| s.log_k_slope.is_none())?;
    Some(format!(
        "solid {} has no admitted ln K temperature slope",
        c.inputs().solids[i].dissolution.name
    ))
}
fn replace(py: Python<'_>, obj: &Any<'_>, kw: &Bound<'_, PyDict>) -> Output {
    dataclasses_module(py)?
        .getattr("replace")?
        .call((obj,), Some(kw))
        .map(Bound::unbind)
}
fn report_domains(py: Python<'_>, state: &Any<'_>) -> Output {
    let rows = state.getattr("domain_violations")?;
    if rows.is_none() {
        return Ok(py.None());
    }
    let mut result = vec![];
    let mut seen = BTreeMap::new();
    for row in rows.try_iter()? {
        let row = row?;
        let quantity = match get!(row, variable, String).as_str() {
            "temperature" => "temperature",
            "pressure" => "pressure",
            _ => {
                result.push(row.unbind());
                continue;
            }
        };
        // T and P are common to all phases, so each offending bound occurs
        // exactly once per phase in the solve's phase-major advisory list.
        let mut violation = props::surface::OutsideDomain {
            packet: get!(row, packet),
            domain_id: get!(row, domain_id),
            quantity,
            sense: if get!(row, side, String) == "above" {
                "above"
            } else {
                "below"
            },
            unit: get!(row, unit),
            solute: get!(row, solute),
            bound: get!(row, bound),
            value: get!(row, value),
            row: get!(row, row),
            phase: 0,
        };
        let count = seen
            .entry((
                violation.packet.clone(),
                violation.domain_id.clone(),
                quantity,
                violation.sense,
                violation.bound.to_bits(),
            ))
            .or_insert(0);
        violation.phase = *count;
        *count += 1;
        result.push(violation.view(py)?);
    }
    let rows = result.into_py_any(py)?;
    parameters_module(py)?.call_method1("_warn_domains", (&rows,))?;
    Ok(rows)
}

#[pyfunction(signature=(compiled,event,observables,location=None))]
fn boundary_actions(
    py: Python<'_>,
    compiled: &CompiledSystem,
    event: &Any<'_>,
    observables: Vec<SolvedStateObservable>,
    location: Option<&Any<'_>>,
) -> Output {
    use q::SolvedStateActionStatus as Status;
    let boundary = event.getattr("boundary")?;
    let r = boundary.extract::<PyRef<EquilibriumResult>>()?;
    let c = &compiled.0;
    let os = reads(&observables)?;
    let state = r.0.action_state();
    let origin = solve::check(compiled, &r).is_ok();
    let kw = PyDict::new(py);
    let finish = |status: &str,
                  cause: &str,
                  radii: Option<&sens::BoundaryRadii>,
                  location: Option<Object>|
     -> Output {
        kw.set_item("status", member(py, "BoundaryStatus", status)?)?;
        kw.set_item("cause", cause)?;
        let updated = replace(py, event, &kw)?;
        if let Some(radii) = radii {
            builtins_module(py)?.getattr("object")?.call_method1(
                "__setattr__",
                (&updated, "center_radii", radii_record(py, radii)?),
            )?;
        }
        output!(
            py,
            BoundaryActions,
            event = updated,
            location = location,
            domain_violations = if origin {
                report_domains(py, &boundary)?
            } else {
                py.None()
            }
        )
    };
    let refuse = |status: &str, cause: &str| {
        finish(status, cause, None, location.map(|l| l.clone().unbind()))
    };
    for key in ["before", "after"] {
        kw.set_item(
            key,
            output!(
                py,
                BoundaryBranch,
                declaration = event.getattr(key)?.getattr("declaration")?
            )?,
        )?;
    }
    let prior = event
        .getattr("status")?
        .getattr("name")?
        .extract::<String>()?;
    if !matches!(prior.as_str(), "Supplied" | "Located" | "Transverse") {
        return refuse(&prior, &get!(event, cause, String));
    }
    if matches!(r.0.topology_event, driver::TopologyEvent::Coalescence(..)) {
        return refuse("CoalescedPhases", "phases_coalesced");
    }
    let Some(at) = r.0.state.as_ref().filter(|_| origin) else {
        return refuse("Unavailable", "central_solve_unavailable");
    };
    let name = get!(event, name, String);
    let kind = event
        .getattr("kind")?
        .getattr("name")?
        .extract::<String>()?;
    let solid = matches!(kind.as_str(), "SolidOnset" | "SolidExhausted");
    let entering = matches!(kind.as_str(), "PhaseAppears" | "SolidOnset");
    let phase = c
        .phases()
        .iter()
        .position(|p| p.name == name && p.amount == q::AmountKind::Pinned(0.));
    let index = if solid {
        let Some(i) = c
            .inputs()
            .solids
            .iter()
            .position(|s| s.dissolution.name == name)
        else {
            return refuse("InconsistentEventSide", "boundary_identity");
        };
        if c.solids()[i].column.is_some() || !state.weak_solids.contains(&i) {
            return refuse("InconsistentEventSide", "solid_not_at_exhaustion");
        }
        i
    } else {
        let Some(i) = phase else {
            return refuse("InconsistentEventSide", "boundary_identity");
        };
        if c.phases().len() > c.rank() {
            return refuse("SingularJacobian", "singular_jacobian");
        }
        i
    };
    if state.weak_solids.len() != usize::from(solid) {
        return refuse("SimultaneousEvents", "simultaneous_events");
    }
    let phase = (!solid).then_some(index);
    let mut declarations = vec![];
    for (key, present) in [("before", !entering), ("after", entering)] {
        let expected = boundary.getattr("declaration")?;
        for (field, value) in [("temperature", at.temperature), ("pressure", at.pressure)] {
            expected.setattr(
                field,
                class(py, "FreeValue")?.call_method1("fixed", (value,))?,
            )?;
        }
        // The Python vector properties return snapshots. Assign the changed
        // list back so the declaration describes the chart used below.
        let field = if solid { "solids" } else { "phases" };
        let phases = expected.getattr(field)?;
        if present {
            phases
                .get_item(index)?
                .setattr("amount", class(py, "AmountSpec")?.call_method0("free")?)?;
        } else if !solid {
            phases.del_item(index)?;
        }
        expected.setattr(field, phases)?;
        let supplied = event.getattr(key)?.getattr("declaration")?;
        if !supplied.is_none() {
            let model = Model {
                kind: c.model().clone(),
                species: c.inputs().species.clone(),
                policy: c.inputs().policy,
            };
            let matches = super::compiled(&model, &expected)
                .and_then(|a| {
                    super::compiled(&model, &supplied)
                        .map(|b| a.inputs() == b.inputs() && a.topology() == b.topology())
                })
                .unwrap_or(false);
            if !matches {
                return refuse("InconsistentEventSide", "inconsistent_event_side");
            }
        }
        declarations.push(if supplied.is_none() {
            expected
        } else {
            supplied
        });
    }
    let path = event.getattr("path")?;
    let d = direction(&path.getattr("direction")?)?;
    let locator = get!(event, locator, Option<Any>)
        .as_ref()
        .map(boundary_controls)
        .transpose()?;
    let supplied = get!(event, locator_radii, Option<Any>)
        .as_ref()
        .map(boundary_controls)
        .transpose()?;
    if solid && locator.is_none() && supplied.is_none() {
        return refuse("Unavailable", "missing_solid_locator");
    }
    let radii = match py.detach(|| {
        sens::boundary_radii(
            &state,
            locator.as_slice(),
            d.temperature_k != 0.,
            supplied.as_ref(),
        )
    }) {
        Ok(r) => r,
        Err("singular_locator" | "singular_jacobian") => {
            return refuse("SingularJacobian", "singular_jacobian");
        }
        Err(cause) => return refuse("Unavailable", cause),
    };
    let evaluate = |present: bool, path: &Any<'_>, normalize: bool| -> PyResult<_> {
        let d = direction(&path.getattr("direction")?)?;
        let uncertainty = get!(path, uncertainty, Option<Any>)
            .as_ref()
            .map(direction)
            .transpose()?;
        let quantity = match (solid, present) {
            (true, true) => "SolidAmountFraction",
            (true, false) => "NegativeSaturationIndex",
            (false, true) => "FluidAmountFraction",
            (false, false) => "StationaryTPD",
        };
        let quantity = member(py, "BoundaryQuantity", quantity)?;

        let result = py.detach(|| {
            sens::boundary_indicator(
                &state,
                phase,
                present,
                normalize.then_some(os.as_slice()),
                &d,
                &radii,
                uncertainty.as_ref(),
            )
        });
        match result {
            Ok(v) => {
                let error = v.error();
                let resolved = v.slope.abs() > error;
                let indicator = output!(
                    py,
                    BoundaryIndicator,
                    quantity = quantity,
                    value = v.value,
                    slope = v.slope,
                    error = error,
                    correction = v.correction,
                    floor = v.floor,
                    defect = v.defect,
                    center = v.center,
                    arithmetic = v.arithmetic,
                    inner = 0.,
                    status = Status::Available.view(py)?,
                    cause = "",
                    resolved = resolved
                )?;
                Ok((indicator, Some(v), String::new()))
            }
            Err(q::DeclaredError::InvalidInput(message)) => Err(ParameterError::new_err(message)),
            Err(e) => {
                let (status, cause) = if let Some(msg) = missing_slope(c, &d) {
                    (Status::ReferenceUnavailable, msg)
                } else if matches!(&e,q::DeclaredError::RefusedOperation{detail,..} if detail.contains("RankDeficient"))
                {
                    (Status::RankDeficient, "singular_jacobian".into())
                } else {
                    (Status::CentralSolveUnavailable, format!("{e:?}"))
                };
                Ok((
                    output!(
                        py,
                        BoundaryIndicator,
                        quantity = quantity,
                        status = status.view(py)?,
                        cause = &cause,
                        resolved = false
                    )?,
                    None,
                    cause,
                ))
            }
        }
    };
    let side = event
        .getattr("side")?
        .getattr("name")?
        .extract::<String>()?;
    let precedence = |s: &str| match s {
        "SingularJacobian" => 4u8,
        "Unavailable" => 3,
        "GrazingEvent" => 2,
        "InconsistentEventSide" => 1,
        _ => 0,
    };
    let mut status = "Transverse";
    let mut cause = String::new();
    let mut record_status = |next_status: &'static str, next_cause: String| {
        if precedence(next_status) > precedence(status) {
            status = next_status;
            cause = next_cause;
        }
    };
    for ((key, present, sign, excluded), decl) in [
        ("before", !entering, -1., "After"),
        ("after", entering, 1., "Before"),
    ]
    .into_iter()
    .zip(declarations)
    {
        let (indicator, v, failure) = evaluate(present, &path, true)?;
        let mut actions = None;
        let mut rate = None;
        if let Some(v) = v {
            rate = v.limit.path_rate;
            if v.slope.abs() <= v.error() {
                record_status("GrazingEvent", "grazing_event".into());
            } else if sign * v.slope < 0. {
                record_status("InconsistentEventSide", "inconsistent_event_side".into());
            } else if side != excluded && !os.is_empty() {
                actions = Some(batch(
                    py,
                    &r,
                    v.limit.actions,
                    &observables,
                    std::slice::from_ref(&d),
                )?);
            }
        } else {
            let next = if failure == "singular_jacobian" {
                "SingularJacobian"
            } else {
                "Unavailable"
            };
            record_status(next, failure);
        }
        kw.set_item(
            key,
            output!(
                py,
                BoundaryBranch,
                declaration = decl,
                indicator = indicator,
                path_rate = rate,
                actions = actions
            )?,
        )?;
    }
    let location = if let Some(l) = location {
        let a = l.getattr("lambda_")?;
        let b = l.getattr("theta")?;
        let (den, v, mut reason) = evaluate(false, &a, false)?;
        let (num, w, other) = evaluate(false, &b, false)?;
        if reason.is_empty() {
            reason = other;
        }
        let mut action = None;
        if let (Some(v), Some(w)) = (v, w) {
            if v.slope.abs() <= v.error() {
                reason = "grazing_location".into();
            } else if status == "Transverse" {
                let ratio = -w.slope / v.slope;
                if ratio.is_finite() {
                    action = Some(ratio)
                } else {
                    reason = "nonfinite_location".into();
                }
            }
        }
        Some(output!(
            py,
            BoundaryLocation,
            coordinate = l.getattr("coordinate")?,
            lambda_ = a,
            theta = b,
            denominator = den,
            numerator = num,
            action = action,
            cause = reason
        )?)
    } else {
        None
    };
    finish(status, &cause, Some(&radii), location)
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
    let refuse = |cause: &str| {
        let status = match cause {
            "singular_locator" | "singular_jacobian" => "SingularJacobian",
            "unlisted_weak_solid" => "SimultaneousEvents",
            _ => "Unavailable",
        };
        output!(
            py,
            SolidBoundaryActions,
            boundary = boundary,
            weak_solid_names = &weak_solid_names,
            feed_scale = c.feed_total(),
            cause = cause,
            status = member(py, "BoundaryStatus", status)?,
            domain_violations = report_domains(py, boundary.as_any())?
        )
    };
    if !names.eq(&weak_solid_names) {
        return refuse("unlisted_weak_solid");
    }
    if weak_solid_names.is_empty() {
        return refuse("invalid_solid_locator");
    }
    let locators = locators
        .iter()
        .map(boundary_controls)
        .collect::<PyResult<Vec<_>>>()?;
    let supplied = locator_radii.map(boundary_controls).transpose()?;
    let radii = match py
        .detach(|| sens::boundary_radii(&s, &locators, d.temperature_k != 0., supplied.as_ref()))
    {
        Ok(v) => v,
        Err(cause) => return refuse(cause),
    };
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
    let project = |vertices: Vec<sens::LimitAction>| {
        vertices
            .into_iter()
            .map(|b| {
                let items = if os.is_empty() {
                    None
                } else {
                    Some(batch(
                        py,
                        &r,
                        b.actions,
                        &observables,
                        std::slice::from_ref(&d),
                    )?)
                };
                Ok((items, b.path_rate, b.slope_errors))
            })
            .collect::<PyResult<Vec<_>>>()
    };
    let before = side(
        py,
        v.event.before.incident,
        &weak_solid_names,
        project(v.before_vertices)?,
    )?;
    let after = side(
        py,
        v.event.after.incident,
        &weak_solid_names,
        project(v.after_vertices)?,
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
        slope_basis = "dn_s = N_feed * du_s; d_s = -ln(10) * SI_s; forward external coordinate",
        center_radii = radii_record(py, &radii)?,
        domain_violations = report_domains(py, boundary.as_any())?,
        cause = match v.event.status {
            eq::boundary_event::BoundaryStatus::Transverse => "",
            eq::boundary_event::BoundaryStatus::SimultaneousEvents =>
                "nonunique_incident_derivatives",
            eq::boundary_event::BoundaryStatus::GrazingEvent => "grazing_event",
            _ => "inconsistent_event_side",
        },
        before = before,
        after = after,
        status = status(py, v.event.status)?
    )
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    // The Python subset has gaps. Keep the ABI ordinals of the full native enum.
    let name = Kind::CLASS;
    let ordinals = PyDict::new(m.py());
    for entry in m.getattr(name)?.try_iter()? {
        let key = entry?.getattr("name")?.extract::<String>()?;
        let kind = Kind::parse(&key)
            .ok_or_else(|| PyTypeError::new_err("unknown solved-state observable"))?;
        ordinals.set_item(key, kind as usize)?;
    }
    let kinds = enum_module(m.py())?
        .getattr("Enum")?
        .call1((name, ordinals))?;
    kinds.setattr("__module__", "epcsaft._core")?;
    m.setattr(name, kinds)?;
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
