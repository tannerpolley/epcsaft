//! Straight paths in physical controls, with the defining Jacobian as predictor.
use crate::{
    boundary::{correct, correct_scanned, densities, refused, scan},
    characteristic::{ContinuationOptions, ContinuationStop as Stop},
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem},
    driver::*,
    layout::{Condition, Coordinate},
    math::Matrix,
    nlp::{NlpBackend, Status},
    problem::*,
    rows::{self, PhasePoint},
    sensitivity::{EquilibratedFactor, SensitivityPolicy},
};
use epcsaft_core::numerical_policy as p;
pub(crate) mod arclength;
mod locate;
pub use arclength::*;
pub(crate) use locate::LocateError;
pub use locate::TurningPoint;
#[derive(Default)]
pub struct ContinuationResult {
    pub stop: Stop,
    pub cause: Option<Stop>,
    /// Last refusal. Segment traces clear it after section acceptance or event
    /// handoff. Other traces keep a refusal that preceded a successful retry.
    pub failure: Option<DeclaredError>,
    pub states: Vec<EquilibriumResult>,
    pub path_values: Vec<f64>,
    pub attempted_path: Option<f64>,
    pub rejected: Vec<EquilibriumResult>,
    pub attempts: usize,
    pub retries: usize,
    pub critical_points: Vec<EquilibriumResult>,
    pub critical_seeds: Vec<[f64; 3]>,
    pub arc: ArcEvidence,
}
fn optimizer_stop(status: Status) -> Stop {
    match status {
        Status::InfeasibleProblemDetected => Stop::Infeasible,
        Status::InvalidNumberDetected => Stop::Nonfinite,
        _ => Stop::Stalled,
    }
}
impl ContinuationResult {
    pub fn success(&self) -> bool {
        matches!(self.stop, Stop::ReachedTarget | Stop::CriticalEndpoint)
    }
    pub(crate) fn accept(&mut self, q: f64, r: EquilibriumResult) {
        self.cause = None;
        self.path_values.push(q);
        self.states.push(r)
    }
    pub(crate) fn reject(&mut self, q: f64, r: Result<EquilibriumResult>) -> Result<Stop> {
        self.attempted_path = Some(q);
        let stop = match r {
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            Err(e) => {
                let stop = match &e {
                    DeclaredError::Budget(_) => Stop::BudgetExhausted,
                    DeclaredError::NumericalStop(o) => optimizer_stop(o.status),
                    _ => Stop::Stalled,
                };
                self.failure = Some(e);
                stop
            }
            Ok(mut r) => {
                if let Some(e @ DeclaredError::DriverDefect(_)) = r.failure.clone() {
                    return Err(e);
                }
                let s = if matches!(r.failure, Some(DeclaredError::Budget(_))) {
                    Stop::BudgetExhausted
                } else if r
                    .generic_rank
                    .is_some_and(|rank| rank < r.compiled.layout().unknown_count())
                    || r.null_mode.as_ref().is_some_and(|mode| {
                        let d = match mode {
                            NullMode::Critical(record) => &record.diagnostics,
                            NullMode::Spinodal(record) => &record.diagnostics,
                        };
                        d.rank < d.dimension
                    })
                {
                    Stop::SingularJacobian
                } else if !r.clamped_species.is_empty() {
                    Stop::SpeciesConstraint
                } else {
                    match r.topology_event {
                        TopologyEvent::Coalescence(..) => Stop::PhasesCoalesced,
                        TopologyEvent::PhaseDisappearance(_) => Stop::PhaseDisappeared,
                        _ if r.converged => Stop::BranchLost,
                        _ => r
                            .optimizer_outcome
                            .as_ref()
                            .map_or(Stop::Stalled, |v| optimizer_stop(v.status)),
                    }
                };
                self.failure = r.failure.clone();
                // The path retains the admission failure. Its last_result
                // reports the independent corrector outcome and no warm dual.
                if r.compiled.path.is_none()
                    && r.compiled.layout().mode_rows().is_empty()
                    && r.branch_refused
                    && r.converged
                {
                    r.success = true;
                    r.failure = None;
                }
                r.dual = None;
                self.rejected.push(r);
                s
            }
        };
        self.cause = Some(stop);
        Ok(stop)
    }
}
pub(crate) fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
pub(crate) fn tangent(
    c: &CompiledSystem,
    at: &PhasePoint,
    control: &[f64],
    orientation: &[f64],
) -> Result<Vec<f64>> {
    let n = at.point.len();
    let mut jac = rows::jacobian_at(c, at, false)?;
    let mut rhs = vec![0.; n];
    if matches!(c.condition(), Some(Condition::Envelope { .. })) {
        let i = c
            .layout()
            .rows()
            .iter()
            .position(|r| r.kind == crate::layout::RowKind::EnvelopeCondition)
            .unwrap();
        rhs[i] = 1.;
        if !orientation.is_empty() {
            let border = &mut jac[i * n..(i + 1) * n];
            border.copy_from_slice(orientation);
            for (coord, value) in [
                (Coordinate::Temperature, at.temperature),
                (Coordinate::Pressure, at.pressure),
            ] {
                border[c.layout().column(coord).unwrap()] /= value * value
            }
        }
    } else {
        let series = rows::evaluate_row_series(c, at, &[at.point.clone(), vec![0.; n]], control)?;
        if let Some((_, e)) = series.unavailable {
            return Err(e);
        }
        rhs = series.rows[1].iter().map(|v| -v).collect();
    }
    solve_linear(jac, &rhs)
}
pub(crate) fn solve_linear(jac: Vec<f64>, rhs: &[f64]) -> Result<Vec<f64>> {
    Ok(factor_linear(jac, rhs.len())?
        .solve(rhs)
        .map_err(refused)?
        .value)
}
fn factor_linear(jac: Vec<f64>, n: usize) -> Result<EquilibratedFactor> {
    let j = Matrix::new(n, n, jac).map_err(refused)?;
    let policy = SensitivityPolicy {
        lu: crate::math::LuControls {
            residual_tolerance: p::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
            ..lu_controls(&j)
        },
        action_backward_error: p::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
        condition_limit: None,
        polish_correction_limit: p::EQUILIBRIUM_POLISH_CORRECTION.value,
    };
    EquilibratedFactor::new(&j, policy).map_err(refused)
}
pub(crate) fn swapped(a: &PhasePoint, b: &PhasePoint) -> bool {
    swapped_pair(a, b).is_some()
}
fn swapped_pair(a: &PhasePoint, b: &PhasePoint) -> Option<(usize, usize)> {
    for i in 0..a.phases.len() {
        for j in i + 1..a.phases.len() {
            let differences = |at: &PhasePoint| {
                let (l, r) = (&at.phases[i], &at.phases[j]);
                let (s, t) = (
                    l.composition.iter().sum::<f64>(),
                    r.composition.iter().sum::<f64>(),
                );
                std::iter::once(l.eta.ln() - r.eta.ln())
                    .chain(
                        l.composition
                            .iter()
                            .zip(&r.composition)
                            .map(|(x, y)| x / s - y / t),
                    )
                    .collect::<Vec<_>>()
            };
            let mut signs = differences(a)
                .into_iter()
                .zip(differences(b))
                .filter(|(x, y)| *x != 0. && *y != 0.)
                .peekable();
            if signs.peek().is_some()
                && signs.all(|(x, y)| x.is_sign_positive() != y.is_sign_positive())
            {
                return Some((i, j));
            }
        }
    }
    None
}
pub(crate) fn declared(c: &CompiledSystem) -> &DeclaredInputs {
    c.problem().map_or(c.inputs(), DeclaredProblem::inputs)
}
pub(crate) fn rebuild(
    c: &CompiledSystem,
    m: &CompiledModel,
    a: DeclaredInputs,
) -> Result<CompiledSystem> {
    if let Some(condition) = c.condition() {
        compile_special(m, c.topology(), &a, condition)
    } else {
        compile_declared(
            m,
            &DeclaredProblem::new(c.problem().unwrap().topology().clone(), a)?,
        )
    }
}
pub(crate) fn compatible(a: &CompiledSystem, b: &CompiledSystem) -> bool {
    a.layout().columns() == b.layout().columns()
        && a.layout().rows() == b.layout().rows()
        && a.declared_supports() == b.declared_supports()
        && a.phases().iter().zip(b.phases()).all(|(x, y)| {
            x.kind == y.kind && x.name == y.name && x.amount == y.amount && x.support == y.support
        })
}
fn interpolate(
    a: &CompiledSystem,
    b: &CompiledSystem,
    q: f64,
    parameters: &[f64],
) -> Result<(CompiledSystem, Vec<f64>)> {
    require(
        compatible(a, b) && a.condition() == b.condition(),
        "path layout or condition differs",
    )?;
    let mut left = declared(a).clone();
    let right = declared(b);
    let mut d = vec![0.; rows::extended_control_width(a)];
    let lerp = |x: f64, y: f64| (1. - q) * x + q * y;
    let mut other = right.clone();
    other.feed = left.feed.clone();
    other.specification = left.specification.clone();
    require(
        other == left
            && left.loading.is_none()
            && left.prescribed_liquid_composition.is_none()
            && a.problem().map(|p| &p.solid_calorics) == b.problem().map(|p| &p.solid_calorics),
        "different path declarations",
    )?;
    left.feed.kind = FeedKind::Amounts;
    left.feed.solvent.clear();
    left.feed.values = a
        .n_feed()
        .iter()
        .zip(b.n_feed())
        .enumerate()
        .map(|(i, (&x, &y))| {
            d[i + 2] = y - x;
            lerp(x, y)
        })
        .collect();
    let s = &mut left.specification;
    let t = &right.specification;
    for (i, x, y) in [
        (0, &mut s.temperature, t.temperature),
        (1, &mut s.pressure, t.pressure),
    ] {
        match (x, y) {
            (Intensive::Fixed(x), Intensive::Fixed(y)) => {
                d[i] = y - *x;
                *x = lerp(*x, y)
            }
            (Intensive::Free(_), Intensive::Free(_)) => {}
            _ => return Err(refused("different fixed intensive")),
        }
    }
    require(s.targets.len() == t.targets.len(), "different targets")?;
    for ((k, x), (l, y)) in s.targets.iter_mut().zip(&t.targets) {
        require(k == l, "target kind")?;
        match (x, y) {
            (TargetValue::Molar(x), TargetValue::Molar(y))
            | (TargetValue::Extensive(x), TargetValue::Extensive(y)) => {
                d[rows::target_control(a, *k)] = *y - *x;
                *x = lerp(*x, *y)
            }
            _ => return Err(refused("target basis")),
        }
    }
    let moving = d.iter().any(|v| *v != 0.);
    require(
        moving == parameters.is_empty(),
        "choose either controls or active parameters",
    )?;
    if matches!(a.condition(), Some(Condition::Spinodal { .. })) {
        require(
            parameters.is_empty() && a.n_feed() == b.n_feed(),
            "spinodal composition must be fixed",
        )?
    }
    let model = match (a.model().helmholtz(), b.model().helmholtz()) {
        (Some(m), Some(end)) => {
            require(
                m.solver_options() == end.solver_options()
                    && m.parameters() == end.parameters()
                    && m.active_parameters() == end.active_parameters(),
                "use explicit parameter targets",
            )?;
            if parameters.is_empty() {
                a.model().clone()
            } else {
                let start = m.active_parameter_values();
                require(
                    start.len() == parameters.len() && start != parameters,
                    "active parameter endpoints",
                )?;
                let values = start
                    .into_iter()
                    .zip(parameters)
                    .enumerate()
                    .map(|(i, (x, &y))| {
                        d[2 + a.n_feed().len() + i] = y - x;
                        lerp(x, y)
                    })
                    .collect::<Vec<_>>();
                CompiledModel::Helmholtz(m.with_active_values(&values).map_err(refused)?)
            }
        }
        _ => return Err(refused("Helmholtz path required")),
    };
    let c = if q == 1. && parameters.is_empty() {
        b.clone()
    } else {
        rebuild(a, &model, left)?
    };
    require(compatible(a, &c), "effective support changed")?;
    Ok((c, d))
}
pub(crate) fn predict(at: &PhasePoint, t: &[f64], delta: f64, anchors: Vec<f64>) -> StartPoint {
    StartPoint {
        anchors,
        ..StartPoint::coordinates(at.point.iter().zip(t).map(|(y, t)| y + t * delta).collect())
    }
}
pub fn continue_equilibrium(
    b: &mut dyn NlpBackend,
    from: &CompiledSystem,
    to: &CompiledSystem,
    parameters: &[f64],
    options: ContinuationOptions,
    w: &mut DriverLimits,
) -> Result<ContinuationResult> {
    require(
        !from.augmented() && !to.augmented() && from.solids().is_empty() && to.solids().is_empty(),
        "natural continuation excludes titrants, compartments and solids",
    )?;
    if matches!(from.condition(), Some(Condition::Envelope { .. })) {
        require(
            parameters.is_empty(),
            "envelopes use fixed model parameters",
        )?;
        return crate::envelope::trace_envelope(b, from, options, w);
    }
    require(
        positive(options.minimum_step)
            && options.initial_step >= options.minimum_step
            && options.initial_step <= 1.
            && options.max_steps > 0,
        "invalid continuation options",
    )?;
    interpolate(from, to, 1., parameters)?;
    let mut start = crate::boundary::caloric_start(b, from, w)?;
    start.origin = crate::driver::SolveOrigin::Coordinate;
    let seed = correct(b, from, &start, w)?;
    trace(b, seed, to, parameters, options, w)
}
pub(crate) fn trace(
    b: &mut dyn NlpBackend,
    seed: EquilibriumResult,
    to: &CompiledSystem,
    parameters: &[f64],
    options: ContinuationOptions,
    w: &mut DriverLimits,
) -> Result<ContinuationResult> {
    require(
        positive(options.initial_step) && positive(options.minimum_step) && options.max_steps > 0,
        "path step controls",
    )?;
    let mut out = ContinuationResult::default();
    let from = seed.compiled.clone();
    let (_, control) = interpolate(&from, to, 1., parameters)?;
    if !seed.success || !seed.clamped_species.is_empty() {
        out.reject(0., Ok(seed))?;
        return Ok(out);
    }
    out.accept(0., seed);
    let mut carried = scan(&from, None)?;
    let mut step = options.initial_step;
    let mut previous = None;
    let mut q = 0.;
    'path: for _ in 0..options.max_steps {
        if w.exhausted() {
            break;
        }
        let current = out.states.last().unwrap();
        let at = current.state.as_ref().unwrap();
        let direction = match tangent(&current.compiled, at, &control, &[]) {
            Ok(t) => t,
            Err(e) => {
                out.failure = Some(e);
                out.stop = Stop::SingularJacobian;
                return Ok(out);
            }
        };
        let weight = 1. / (1. + dot(&direction, &direction));
        let mut first_refused = 1.;
        for retry in 0..=options.max_retries_per_step {
            let mut next = (q + step).min(1.);
            let snap = 64. * f64::EPSILON;
            if 1. - next <= snap {
                next = 1.
            }
            let current = out.states.last().unwrap();
            let at = current.state.as_ref().unwrap();
            let (c, _) = match interpolate(&from, to, next, parameters) {
                Ok(pair) => pair,
                Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
                Err(e) => {
                    out.attempted_path = Some(next);
                    out.stop = Stop::InvalidPath;
                    out.failure = Some(e);
                    return Ok(out);
                }
            };
            let mut start = predict(at, &direction, next - q, densities(at));
            start.warm = current.warm_start().warm;
            if !parameters.is_empty()
                && let Ok(estimated) =
                    rows::prepare_point(&c, &start.coordinates, Default::default())
            {
                start.anchors = densities(&estimated)
            }
            let mut search = None;
            out.attempts += 1;
            let result = (|| {
                if let Some(j) = c.layout().column(Coordinate::Mode(0)) {
                    let anchor = start.anchors[0];
                    start.anchors.clear();
                    if let Some(old) = &carried {
                        search = scan(&c, Some((old, anchor)))?;
                        let selected = search
                            .as_ref()
                            .and_then(|s| s.seed)
                            .ok_or_else(|| refused("lost spinodal bracket"))?;
                        let k = c.layout().phases()[0].volume.unwrap();
                        let packing = c
                            .model()
                            .helmholtz()
                            .unwrap()
                            .packing_fraction_coefficient(
                                c.seed_temperature(),
                                c.feed_composition(),
                            )
                            .map_err(refused)?;
                        start.coordinates[k] = (selected * packing).ln();
                    }
                    crate::spinodal::orient_mode(
                        &mut start.coordinates[j..j + c.rank()],
                        Some(&at.point[j..j + c.rank()]),
                    )
                    .map_err(refused)?;
                }
                correct_scanned(b, &c, &start, w, search.clone())
            })();
            if let Ok(r) = &result
                && r.success
                && r.clamped_species.is_empty()
            {
                if let Some((i, j)) = swapped_pair(at, r.state.as_ref().unwrap()) {
                    let mut candidate = result.unwrap();
                    candidate.topology_event = TopologyEvent::Coalescence(i, j);
                    out.stop = out.reject(next, Ok(candidate))?;
                    out.failure = Some(DeclaredError::RefusedOperation {
                        operation: RefusedOperation::CentralSolve,
                        detail: "phases_coalesced: phases swapped identity between accepted states"
                            .into(),
                    });
                    return Ok(out);
                }
                carried = search;
                previous = Some((q, weight));
                q = next;
                out.accept(q, result.unwrap());
                if q == 1. {
                    out.stop = Stop::ReachedTarget;
                    return Ok(out);
                }
                continue 'path;
            }
            let stop = out.reject(next, result)?;
            if matches!(
                stop,
                Stop::PhaseDisappeared | Stop::Nonfinite | Stop::Infeasible | Stop::BudgetExhausted
            ) {
                out.stop = stop;
                return Ok(out);
            }
            if retry == 0 {
                first_refused = next
            }
            step = (next - q) / 2.;
            if step < options.minimum_step || retry == options.max_retries_per_step {
                out.stop = if previous.is_some_and(|(pq, pw)| {
                    pw > weight && q + (q - pq) * weight / (pw - weight) <= first_refused
                }) {
                    Stop::TurningPoint
                } else if stop == Stop::SpeciesConstraint {
                    stop
                } else if step < options.minimum_step {
                    Stop::StepTooSmall
                } else {
                    Stop::BudgetExhausted
                };
                return Ok(out);
            }
            out.retries += 1;
        }
    }
    out.stop = Stop::BudgetExhausted;
    Ok(out)
}
