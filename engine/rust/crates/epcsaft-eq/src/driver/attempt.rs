use super::*;
use epcsaft_core::convergence::Convergence;
use epcsaft_props::density::{DensityBranch, DensityError, DensityRequest};
use nlp::{NlpProblem, Trial};
use std::{cell::RefCell, rc::Rc};

pub(super) fn branch(kind: PhaseKind) -> DensityBranch {
    match kind {
        PhaseKind::Vapor => DensityBranch::Vapor,
        PhaseKind::Liquid => DensityBranch::Liquid,
    }
}
/// Lift declared guesses to the physical chart. Unspecified densities come
/// from the property owner's branch search at the seed T and P.
pub fn cold_start(c: &CompiledSystem) -> Result<Vec<f64>> {
    seed_from(c, None, &mut None)
}
// For a reactive liquid/vapor split the feed alone puts every product
// on the logarithmic lower bound. As in phase_start, use fugacity ratios
// for the feed components and an interior seed for other participants.
fn reactive_split_seed(
    c: &CompiledSystem,
    first: &mut Option<Convergence>,
) -> Result<Option<Vec<f64>>> {
    let [a, b] = c.phases() else { return Ok(None) };
    if a.kind == b.kind
        || a.amount != AmountKind::Free
        || b.amount != AmountKind::Free
        || !a.composition_guess.is_empty()
        || !b.composition_guess.is_empty()
        || c.inputs().reactions.is_empty()
        || c.inputs().specification.pressure.is_free()
        || c.inputs().specification.temperature.is_free()
    {
        return Ok(None);
    }
    // The speciated-parent split below starts from the original feed,
    // as in phase_start. Do not pre-partition it by feed fugacity ratios.
    let (liquid, vapor) = if a.kind == PhaseKind::Liquid {
        (a, b)
    } else {
        (b, a)
    };
    if !c.layout().feasibility() && vapor.support.iter().all(|i| liquid.support.contains(i)) {
        return Ok(None);
    }
    let Some(m) = c.model().helmholtz() else {
        return Ok(None);
    };
    let state = |branch| {
        m.state_at_pressure(
            c.seed_temperature(),
            c.seed_pressure(),
            c.feed_composition(),
            branch,
            None,
            false,
            false,
            Default::default(),
        )
        .map_err(refusal)
    };
    let l = state(DensityBranch::Liquid)?;
    let v = state(DensityBranch::Vapor)?;
    *first = l
        .first_numerical_failure
        .clone()
        .or_else(|| v.first_numerical_failure.clone());
    let phi = |s: &epcsaft_props::State, i: usize| {
        s.log_fugacity_coefficient
            .as_ref()
            .and_then(|a| a[i])
            .ok_or_else(|| refusal("missing feed fugacity"))
    };
    let mut k = vec![1.; c.n_feed().len()];
    for (i, &z) in c.feed_composition().iter().enumerate() {
        if z > 0. {
            let gas = if v.stable_root_count.unwrap_or_default() > 1 {
                phi(&v, i)?
            } else {
                0.
            };
            k[i] = (phi(&l, i)? - gas).exp();
        }
    }
    Ok(Some(k))
}
fn retain_density_failure(first: &mut Option<Convergence>, e: &DensityError) {
    if first.is_none() {
        *first = match e {
            DensityError::Structure(s) => s.first_numerical_failure.clone(),
            DensityError::DensityUnavailable(epcsaft_core::Failure::Convergence(record)) => {
                Some(*record.clone())
            }
            _ => None,
        };
    }
}

// One bubble-pressure correction after solving the present liquid.
// A single dense vapor root must first be moved onto the vapor side.
fn bubble_seed(
    c: &CompiledSystem,
    x: &mut [Vec<f64>],
    v: usize,
    first: &mut Option<Convergence>,
    limits: Option<&DriverLimits>,
) -> Result<f64> {
    use epcsaft_props::density::DensitySide;
    let Some(m) = c.model().helmholtz() else {
        return Ok(c.seed_pressure());
    };
    let mut pressure = c.seed_pressure();
    let mut state = |p, phase: usize| {
        if limits.is_some_and(DriverLimits::expired) {
            return Err(DeclaredError::Budget(None));
        }
        let s = m
            .state_at_pressure(
                c.seed_temperature(),
                p,
                &x[phase],
                branch(c.phases()[phase].kind),
                None,
                false,
                false,
                Default::default(),
            )
            .inspect_err(|e| retain_density_failure(first, e))
            .map_err(refusal)?;
        if first.is_none() {
            *first = s.first_numerical_failure.clone();
        }
        Ok(s)
    };
    let mut reduced = false;
    let trial = (|| -> Result<_> {
        let mut gas = state(pressure, v)?;
        if gas.stable_root_count == Some(1) && gas.density_side() == DensitySide::Liquid {
            reduced = true;
            for _ in 0..policy::EQUILIBRIUM_START_PRESSURE_PASSES.value as usize {
                if gas.density_side() != DensitySide::Liquid {
                    break;
                }
                pressure *= 0.5;
                gas = state(pressure, v)?;
            }
            if gas.density_side() != DensitySide::Vapor {
                return Err(refusal(
                    "dense vapor start: no vapor side at reduced pressure",
                ));
            }
        }
        let liquid = state(pressure, 1 - v)?;
        let mut next = vec![0.; x[v].len()];
        let mut sum = 0.;
        for &i in &c.phases()[v].support {
            let phi = |s: &epcsaft_props::State| {
                s.log_fugacity_coefficient
                    .as_ref()
                    .and_then(|f| f[i])
                    .ok_or_else(|| refusal("missing bubble fugacity"))
            };
            next[i] = x[1 - v][i] * (phi(&liquid)? - phi(&gas)?).exp();
            sum += next[i];
        }
        Ok((next, sum))
    })();
    match trial {
        Ok((mut next, sum)) if positive(pressure * sum) => {
            let support = &c.phases()[v].support;
            for &i in support {
                next[i] = if next[i] > 0. {
                    next[i] / sum
                } else {
                    1. / support.len() as f64
                };
            }
            let total = support.iter().map(|&i| next[i]).sum::<f64>();
            for &i in support {
                next[i] /= total;
            }
            x[v] = next;
            Ok(pressure * sum)
        }
        Err(e) if reduced || matches!(e, DeclaredError::Budget(_)) => Err(e),
        _ => Ok(c.seed_pressure()),
    }
}

pub(super) fn seed_from(
    c: &CompiledSystem,
    present: Option<&PhasePoint>,
    first: &mut Option<Convergence>,
) -> Result<Vec<f64>> {
    seed_with_limits(c, present, first, None)
}
pub(super) fn seed_with_limits(
    c: &CompiledSystem,
    present: Option<&PhasePoint>,
    first: &mut Option<Convergence>,
    limits: Option<&DriverLimits>,
) -> Result<Vec<f64>> {
    let mut y = c.generic_point()?;
    if c.inputs().model.is_ideal_solution() {
        return Ok(y);
    }
    let free = c.layout().free_amounts().count();
    let pinned = c
        .phases()
        .iter()
        .map(|p| match p.amount {
            AmountKind::Saturated => unreachable!("validated fluid"),
            AmountKind::Free => 0.,
            AmountKind::Pinned(x) => x,
        })
        .sum::<f64>();
    let ratios = if c.topology().compartments.is_empty() {
        reactive_split_seed(c, first)?
    } else {
        None
    };
    let declared_pair = present.is_none()
        && !c.inputs().reactions.is_empty()
        && (!c.layout().feasibility() || !c.inputs().specification.targets.is_empty())
        && matches!(c.phases(), [a, b] if a.kind != b.kind)
        && c.phases()
            .iter()
            .all(|p| p.amount == AmountKind::Free && !p.composition_guess.is_empty());
    let mut compositions = Vec::new();
    let mut source_index = 0;
    for (p, (spec, b)) in c.phases().iter().zip(c.layout().phases()).enumerate() {
        let incipient = spec.amount == AmountKind::Pinned(0.);
        let source =
            present.and_then(|state| state.phases.get(if incipient { 0 } else { source_index }));
        source_index += usize::from(!incipient);
        let mut x = vec![0.; c.inputs().species.len()];
        let split = ratios.as_ref().map(|ratios| {
            let mut w = c
                .feed_composition()
                .iter()
                .zip(ratios)
                .map(|(z, k)| {
                    if spec.kind == PhaseKind::Liquid {
                        z / k
                    } else {
                        z * k
                    }
                })
                .collect::<Vec<_>>();
            let total = w.iter().sum::<f64>();
            for v in &mut w {
                *v /= total;
            }
            w
        });
        for (k, &i) in spec.support.iter().enumerate() {
            let guess = if p == 0 && c.inputs().prescribed_liquid_composition.is_some() {
                c.inputs().prescribed_liquid_composition.as_ref().unwrap()[i]
            } else if let Some(f) = source
                && (!incipient || spec.composition_guess.is_empty())
            {
                f.composition[i]
            } else if let Some(w) = &split {
                if w[i] > 0. {
                    w[i]
                } else {
                    1. / spec.support.len() as f64
                }
            } else if !spec.composition_guess.is_empty() {
                spec.composition_guess[k]
            } else {
                c.feed_composition().get(i).copied().unwrap_or_default()
            };
            // The first ideal-speciation sweep starts from the same
            // floored fractions for density and chemical potentials.
            x[i] = if c.phases().len() == 1
                && !c.inputs().reactions.is_empty()
                && b.amount.is_some()
            {
                guess.max(policy::EQUILIBRIUM_COMPOSITION_BOX.value)
            } else if guess > 0. {
                guess
            } else {
                policy::EQUILIBRIUM_COMPOSITION_BOX.value
            };
        }
        // The declared reactive pair starts each phase at the feed amount.
        // Lift traces into the interior without exceeding trace inventories.
        let trace = policy::EQUILIBRIUM_TRACE_MOIETY_FRACTION.value;
        if declared_pair {
            for &i in &spec.support {
                x[i] = x[i].max(trace);
            }
        }
        let sum = x.iter().sum::<f64>();
        let mut clipped = 0.;
        let mut recipients = 0.;
        for &i in &spec.support {
            x[i] /= sum;
            if !declared_pair {
                continue;
            }
            let cap = c.inventory_upper_bounds()[i];
            if cap > 0. && cap < trace {
                clipped += x[i] - x[i].min(cap);
                x[i] = x[i].min(cap);
            } else {
                recipients += x[i];
            }
        }
        for (j, &i) in b.composition.clone().zip(&spec.support) {
            if clipped > 0. && recipients > 0. && c.inventory_upper_bounds()[i] >= trace {
                x[i] *= 1. + clipped / recipients;
            }
            y[j] = x[i].ln()
        }
        if let Some(j) = b.amount {
            y[j] = if declared_pair || split.is_some() || supplied_liquid_split(c) {
                c.feed_total()
            } else {
                c.feed_total() * (1. - pinned) / free as f64
            }
        }
        compositions.push(x);
    }
    let mut pressure = c.seed_pressure();
    if present.is_some()
        && let [a, b] = c.phases()
        && a.kind != b.kind
        && c.inputs().specification.pressure.is_free()
        && !c.inputs().specification.temperature.is_free()
        && let Some(j) = c.layout().column(Coordinate::Pressure)
    {
        let v = usize::from(b.kind == PhaseKind::Vapor);
        if c.phases()[v].amount == AmountKind::Pinned(0.) {
            pressure = bubble_seed(c, &mut compositions, v, first, limits)?;
            y[j] = pressure;
            for (i, &k) in c.layout().phases()[v]
                .composition
                .clone()
                .zip(&c.phases()[v].support)
            {
                y[i] = compositions[v][k].ln();
            }
        }
    }
    for (p, ((spec, b), x)) in c
        .phases()
        .iter()
        .zip(c.layout().phases())
        .zip(compositions)
        .enumerate()
    {
        if let Some(j) = b.volume
            && let Some(m) = c.model().helmholtz()
            && !m.parameters().fixed.ideal_gas
        {
            let eta = if let Some(guess) = spec.packing_guess {
                guess
            } else {
                let root = m
                    .density_root(
                        c.seed_temperature(),
                        if c.augmented() {
                            c.phase_seed_pressure(p)
                        } else {
                            pressure
                        },
                        &x,
                        DensityRequest {
                            branch: branch(spec.kind),
                            ..Default::default()
                        },
                    )
                    .inspect_err(|e| retain_density_failure(first, e))
                    .map_err(|e| {
                        let stage = if present.is_none()
                            && spec.composition_guess.is_empty()
                            && (p != 0 || c.inputs().prescribed_liquid_composition.is_none())
                            && ratios.is_none()
                        {
                            "parent feed"
                        } else {
                            "initial seed"
                        };
                        crate::boundary::seed_density_refusal(stage, spec, e)
                    })?;
                if first.is_none() {
                    *first = root.first_numerical_failure;
                }
                root.molar_density
                    * m.packing_fraction_coefficient(c.seed_temperature(), &x)
                        .map_err(refusal)?
            };
            y[j] = eta.ln();
        }
    }
    if present.is_none() && c.topology().compartments.is_empty() {
        crate::boundary::reacting_split(c, &mut y, first)?;
    }
    Ok(y)
}
pub(super) fn supplied_liquid_split(c: &CompiledSystem) -> bool {
    let a = c.inputs();
    let [first, second] = c.phases() else {
        return false;
    };
    c.problem().is_some()
        && !c.layout().feasibility()
        && c.layout().unknown_count() == c.layout().rows().len()
        && a.species.iter().any(|s| s.charge != 0)
        && a.reactions.is_empty()
        && !a.specification.temperature.is_free()
        && !a.specification.pressure.is_free()
        && a.specification.targets.is_empty()
        && a.source_reference.is_none()
        && a.prescribed_liquid_composition.is_none()
        && a.loading.is_none()
        && c.solids().is_empty()
        && first.support == second.support
        && c.phases().iter().all(|p| {
            p.kind == PhaseKind::Liquid
                && p.amount == AmountKind::Free
                && !p.composition_guess.is_empty()
        })
        && c.n_feed()
            .iter()
            .enumerate()
            .all(|(i, x)| (*x > 0.) == first.support.contains(&i))
}
pub fn newton_eligible(c: &CompiledSystem) -> bool {
    eligible(c, false)
}
pub(super) fn eligible(c: &CompiledSystem, discovery: bool) -> bool {
    let (a, b) = match c.phases() {
        [a, b] => (a, b),
        [a] if discovery && !c.layout().feasibility() => (a, a),
        _ => return false,
    };
    let s = &c.inputs().specification;
    if c.path.is_some()
        || c.condition().is_some()
        || c.model().helmholtz().is_none()
        || !c.inputs().reactions.is_empty()
        || !c.solids().is_empty()
        || !s.targets.is_empty()
        || c.inputs().species.iter().any(|s| s.charge != 0)
        || c.layout().unknown_count() != c.layout().rows().len()
    {
        return false;
    }
    use AmountKind::*;
    if c.layout().feasibility() {
        return a.kind != b.kind
            && s.temperature.is_free() != s.pressure.is_free()
            && matches!(
                (a.amount, b.amount),
                (Free, Pinned(0.)) | (Pinned(0.), Free)
            );
    }
    !s.temperature.is_free()
        && !s.pressure.is_free()
        && c.inputs().source_reference.is_none()
        && a.amount == Free
        && b.amount == Free
        && a.support == b.support
        && (c.phases().len() == 1
            || (a.support.len() >= 2 && (a.kind != PhaseKind::Vapor || b.kind != PhaseKind::Vapor)))
        && c.n_feed()
            .iter()
            .enumerate()
            .all(|(i, x)| (*x > 0.) == a.support.contains(&i))
}
pub(super) fn multipliers(c: &CompiledSystem, point: &mut Vec<f64>) -> Result<()> {
    let l = c.layout();
    let n = l.primal_size();
    if point.len() != n || l.unknown_count() == n {
        return Ok(());
    }
    point.resize(l.unknown_count(), 0.);
    let at = rows::prepare_point(c, point, Default::default())?;
    let values = rows::evaluate_at(c, &at)?.values;
    let mut rhs = vec![];
    let mut a = vec![];
    for (r, row) in l.rows().iter().enumerate() {
        if row.kind != RowKind::Chemical {
            continue;
        }
        let p = row.phase;
        let i = row.index;
        let f = &at.phases[p];
        let w = f.amount * f.composition[i] / at.feed_total;
        rhs.push(w * values[r]);
        for j in n..point.len() {
            let coefficient = if j < n + c.rank() {
                c.b()[(j - n, i)]
            } else if l.phases()[p].charge_dual == Some(j) {
                c.inputs().species[i].charge as f64
            } else {
                0.
            };
            a.push(w * coefficient)
        }
    }
    let a = Matrix::new(rhs.len(), point.len() - n, a).map_err(refusal)?;
    let fit = PivotedQr::factor(&a, lu_controls(&a))
        .and_then(|qr| qr.minimum_norm(&rhs))
        .map_err(refusal)?;
    point[n..].copy_from_slice(&fit);
    Ok(())
}

// Limit the actual callbacks, including line searches and restoration. The
// backend checks work before every evaluation, even between observations.
struct BoundedView {
    view: EquilibriumNlpView,
    first: Option<Convergence>,
    cap: Work,
    deadline: Option<Instant>,
}
impl NlpProblem for BoundedView {
    fn layout(&self) -> nlp::Layout {
        self.view.layout()
    }
    fn f(&mut self, x: &[f64]) -> Trial<f64> {
        self.view.f(x)
    }
    fn grad_f(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.view.grad_f(x, out)
    }
    fn g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.view.g(x, out)
    }
    fn jac_g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.view.jac_g(x, out)
    }
    fn h(&mut self, x: &[f64], factor: f64, lambda: &[f64], out: &mut [f64]) -> Trial {
        self.view.h(x, factor, lambda, out)
    }
    fn check_work(&mut self) -> std::result::Result<Option<Stop>, nlp::DriverDefect> {
        if self.first.is_none()
            && let Some(at) = self.view.last_prepared()
        {
            self.first = at
                .phases
                .iter()
                .find_map(|p| p.derivative.first_numerical_failure.clone());
        }
        let w = &self.view.work;
        if w.evaluations[0] >= self.cap.evaluations
            || w.evaluations[4] >= self.cap.hessian_calls
            || self.deadline.is_some_and(|d| Instant::now() >= d)
        {
            return Ok(Some(Stop::WorkLimit));
        }
        self.view.check_work()
    }
    fn observe(
        &mut self,
        it: nlp::IterationObservation<'_>,
    ) -> std::result::Result<Option<Stop>, nlp::DriverDefect> {
        self.view.observe(it)
    }
}
pub(super) fn correct(status: Status) -> bool {
    use Status::*;
    matches!(
        status,
        SolveSucceeded
            | SolvedToAcceptableLevel
            | SearchDirectionBecomesTooSmall
            | FeasiblePointFound
            | RestorationFailed
            | MaximumIterationsExceeded
            | MaximumCpuTimeExceeded
            | MaximumWallTimeExceeded
    )
}

pub(super) fn run(
    c: &CompiledSystem,
    seed: &[f64],
    start: &StartPoint,
    kind: AttemptKind,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    let before = limits.consumed;
    // A feasibility chart needs the S6 face before Pounce evaluates its
    // first constraint. Preserve the face of a closed or warm seed.
    let mut seeded;
    let c = if c.path.is_none() && c.layout().feasibility() && !c.solids().is_empty() {
        seeded = c.clone();
        seeded.seed_solid_face(seed);
        &seeded
    } else {
        c
    };
    let remaining = limits.remaining.iterations;
    let deadline = limits.deadline;
    if let Some(local) = c
        .inputs()
        .limits
        .attempt_seconds
        .and_then(|t| Duration::try_from_secs_f64(t).ok())
        .and_then(|t| Instant::now().checked_add(t))
    {
        limits.deadline = Some(deadline.map_or(local, |end| end.min(local)));
    }
    limits.charge(Work {
        attempts: 1,
        ..Default::default()
    });
    let mut result = EquilibriumResult::empty(c);
    result.raw_point = seed.to_vec();
    let outcome = (|| {
        let mut view = EquilibriumNlpView::new(c, seed, kind == AttemptKind::PhysicalAmounts)?;
        // Coordinate correctors follow a supplied branch. Preserve the labelled
        // summation used by the continuation and saturation searches.
        view.contract_phases = start.origin != SolveOrigin::Coordinate;
        let mut bounds = view.physical_bounds();
        for &(phase, lower) in &start.log_packing_lower_bounds {
            let col = view.restrict_packing(phase, lower)?;
            bounds[col].0 = bounds[col].0.max(lower);
        }
        let newton = kind == AttemptKind::Newton;
        let mut can_correct = true;
        if !newton {
            let warm = start.warm.as_ref().filter(|_| kind == AttemptKind::Warm);
            let initial = view.start(seed, warm)?;
            let mut options = view.options();
            options.positive_liquid_restart =
                start.positive_liquid_restart && kind != AttemptKind::PhysicalAmounts;
            if let Some(cap) = limits.attempt_iterations {
                let requested = c
                    .inputs()
                    .limits
                    .attempt_iterations
                    .map_or(cap, |n| n.min(cap));
                options.max_iter = i32::try_from(requested).unwrap_or(i32::MAX);
            }
            options.max_iter = options
                .max_iter
                .min(i32::try_from(limits.remaining.iterations).unwrap_or(i32::MAX));
            if kind == AttemptKind::LiquidSplit {
                options.max_iter = options.max_iter.min(3);
            }
            if let Some(deadline) = limits.deadline {
                let seconds = deadline
                    .saturating_duration_since(Instant::now())
                    .as_secs_f64();
                if seconds <= 0. {
                    return Err(DeclaredError::Budget(None));
                }
                options.seconds = Some(options.seconds.map_or(seconds, |s| s.min(seconds)));
            }
            // Pounce 0.20's default cold bound_push. Options installs the
            // matching warm settings and both amount watchdog safeguards.
            result.solver_settings = Some(SolverSettings {
                options: options.clone(),
                bound_push: if warm.is_some() {
                    policy::EQUILIBRIUM_WARM_PUSH.value
                } else {
                    1e-2
                },
                warm_mu: warm.map(|_| policy::EQUILIBRIUM_WARM_MU.value),
            });
            let cell = Rc::new(RefCell::new(BoundedView {
                view,
                first: None,
                cap: limits.remaining,
                deadline: limits.deadline,
            }));
            let solved = backend.solve(cell.clone(), &initial, &options);
            let ev = match &solved {
                Ok(out) => &out.evidence,
                Err(e) => &e.evidence,
            };
            let current = cell.borrow();
            result.first_numerical_failure = current.first.clone();
            let v = &current.view;
            limits.charge(Work {
                iterations: v
                    .work
                    .iterations
                    .max(ev.iterations.last().map_or(0, |i| i.iter.max(0) as usize)),
                evaluations: ev.evals[0].max(v.work.evaluations[0]),
                hessian_calls: ev.evals[4].max(v.work.evaluations[4]),
                attempts: 0,
            });
            let out = solved.map_err(|e| {
                DeclaredError::DriverDefect(limits.first_defect.get_or_insert(e).clone())
            })?;
            // An iteration cap can stop the callback before the solver
            // reports MaximumIterationsExceeded. The endpoint may still
            // pass the same physical corrector and admission checks.
            let iteration_cap = out.stop == Some(Stop::WorkLimit)
                && out.status == Status::UserRequestedStop
                && v.work.iterations
                    == result.solver_settings.as_ref().unwrap().options.max_iter as usize;
            // An initial S10 feasibility chart can hold solids absent. A
            // positive affinity can require another S6 face even if the
            // absent-face targets cannot be reached within the dose box.
            let provisional_face = c.layout().feasibility()
                && !c.solids().is_empty()
                && out.status == Status::InfeasibleProblemDetected;
            can_correct =
                ((correct(out.status) || provisional_face) && out.stop.is_none()) || iteration_cap;
            if let (Some(at), Some(rows)) = (v.last_prepared(), v.last_rows()) {
                result.raw_residuals = rows.values.clone();
                result.numerical_residuals = rows::numerical_rows(c, at, &rows.values, 1);
                result.classified_residuals = rows::classified_residuals(c, at, &rows.values);
                result.residual_norm = norm(&result.classified_residuals);
                result.floor = rows.floor;
                result.objective = rows.objective;
            }
            result.optimizer_outcome = Some(out);
            if let Some(end) = &result.optimizer_outcome.as_ref().unwrap().evidence.endpoint {
                if end.x.len() != c.layout().optimizer_size()
                    || end.dual.z_l.len() != end.x.len()
                    || end.dual.z_u.len() != end.x.len()
                    || end.dual.lambda.len() != v.constraint_rows().len()
                {
                    let defect = nlp::DriverDefect {
                        cause: nlp::Cause::Callback("equilibrium endpoint dimensions".into()),
                        evidence: Box::new(
                            result.optimizer_outcome.as_ref().unwrap().evidence.clone(),
                        ),
                    };
                    return Err(DeclaredError::DriverDefect(
                        limits.first_defect.get_or_insert(defect).clone(),
                    ));
                }
                result.raw_point = v.physical_point(&end.x)?;
                result.dual = Some(v.persisted_dual(&end.dual)?);
            } else {
                can_correct = false;
                if let Some(last) = v.last_prepared() {
                    result.raw_point = last.point.clone()
                }
            }
        }
        if limits.expired()
            || limits.remaining.evaluations == 0
            || limits.remaining.hessian_calls == 0
        {
            return Err(DeclaredError::Budget(
                result.optimizer_outcome.clone().map(Box::new),
            ));
        }
        let mut full = result.raw_point.clone();
        if !c.layout().feasibility() {
            full.truncate(c.layout().primal_size());
            multipliers(c, &mut full)?;
        }
        let event = check_topology(c, &full)?;
        result.topology_event = event;
        if c.augmented()
            && let TopologyEvent::PhaseDisappearance(i) = event
        {
            let at = rows::prepare_point(c, &full, Default::default())?;
            let f = &at.phases[i];
            result.vanished_phase = Some((i, f.amount, f.composition.clone()));
            result.state = Some(at);
            return Err(refusal(event));
        }
        if newton && event != TopologyEvent::None {
            return Err(refusal(event));
        }
        let spec = &c.inputs().specification;
        let vanished = !c.inputs().reactions.is_empty()
            && c.phases().len() > 1
            && !spec.temperature.is_free()
            && !spec.pressure.is_free()
            && matches!(event, TopologyEvent::PhaseDisappearance(_));
        limits.evaluate()?;
        let mut point = polish::Point::new(c, full, PrepareOptions::default())?;
        if can_correct && !vanished {
            let corrected = polish::correct(
                c,
                &mut point,
                kind,
                start.trial,
                &bounds,
                &mut result,
                limits,
            );
            if let Err(error) = corrected {
                endpoint::retain(c, &point, &mut result);
                if matches!(error, DeclaredError::Budget(_)) && newton {
                    // An interrupted Newton step has no endpoint residual.
                    // Retain the intermediate rows for diagnostics.
                    result.residual_norm = f64::NAN;
                }
                return Err(error);
            }
        }
        let qualified = endpoint::qualify(c, point, start, can_correct, limits, &mut result);
        if !result.success
            && kind == AttemptKind::Warm
            && result
                .optimizer_outcome
                .as_ref()
                .is_some_and(|o| o.status == Status::MaximumIterationsExceeded)
            && !spec.temperature.is_free()
            && !spec.pressure.is_free()
            && let Some(at) = &result.state
        {
            for (i, f) in at.phases.iter().enumerate() {
                if crate::stability::reservoir_applicable(c, i)
                    && f.amount <= c.feed_total() * result.residual_norm
                {
                    result.vanished_phase = Some((i, f.amount, f.composition.clone()));
                }
            }
        }
        qualified
    })();
    let timed_out = limits.expired();
    if result.state.is_none()
        && (timed_out
            || result
                .optimizer_outcome
                .as_ref()
                .is_some_and(|o| o.stop == Some(Stop::WorkLimit) && o.evidence.endpoint.is_none()))
    {
        result.residual_norm = f64::NAN;
    }
    limits.deadline = deadline;
    if let Err(error) = outcome {
        if matches!(error, DeclaredError::DriverDefect(_)) {
            return Err(error);
        }
        result.first_failure = Some(error.clone());
        result.failure = Some(error)
    }
    result.work_consumed = limits.consumed.since(before);
    let status = result.optimizer_outcome.as_ref().map(|o| o.status);
    let cap = result
        .solver_settings
        .as_ref()
        .map(|s| s.options.max_iter as usize);
    let limit = if timed_out
        || matches!(
            status,
            Some(Status::MaximumCpuTimeExceeded | Status::MaximumWallTimeExceeded)
        ) {
        WorkLimit::Deadline
    } else if limits.remaining.evaluations == 0 {
        WorkLimit::Evaluations
    } else if limits.remaining.hessian_calls == 0 {
        WorkLimit::HessianCalls
    } else if status == Some(Status::MaximumIterationsExceeded)
        || result
            .optimizer_outcome
            .as_ref()
            .is_some_and(|o| o.stop == Some(Stop::WorkLimit))
        || (kind == AttemptKind::Newton && matches!(result.failure, Some(DeclaredError::Budget(_))))
    {
        if cap == Some(remaining) || limits.remaining.iterations == 0 {
            WorkLimit::Iterations
        } else {
            WorkLimit::AttemptIterations
        }
    } else {
        WorkLimit::None
    };
    result.attempts.push(Attempt {
        limit,
        solver_settings: result.solver_settings.clone(),
        kind,
        origin: start.origin,
        work: result.work_consumed,
        status,
        topology_event: result.topology_event,
        residual_norm: result.residual_norm,
        failure: result.failure.clone(),
    });
    Ok(result)
}
