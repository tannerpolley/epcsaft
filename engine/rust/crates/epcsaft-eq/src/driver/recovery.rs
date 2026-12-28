use super::*;
/// The source search receives the failed candidate (including its topology)
/// and the same backend and bounded work ledger. None means no source.
pub type SourceRecovery<'a> = dyn FnMut(
        &CompiledSystem,
        &EquilibriumResult,
        &mut dyn NlpBackend,
        &mut DriverLimits,
    ) -> Result<Option<EquilibriumResult>>
    + 'a;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Retry {
    None,
    Physical,
    Source,
    LiquidBranch,
}
fn retry(c: &CompiledSystem, r: &EquilibriumResult) -> Retry {
    use Status::*;
    let Some(last) = r.attempts.last() else {
        return Retry::None;
    };
    let Some(out) = &r.optimizer_outcome else {
        return Retry::None;
    };
    if r.success
        || c.path.is_some()
        || c.augmented()
        || matches!(
            last.kind,
            AttemptKind::Newton | AttemptKind::PhysicalAmounts
        )
        || out.stop == Some(Stop::Cancelled)
    {
        return Retry::None;
    }
    let status = out.status;
    let event = r.topology_event;
    let none = event == TopologyEvent::None;
    let disappeared = matches!(event, TopologyEvent::PhaseDisappearance(_));
    let coalesced = matches!(event, TopologyEvent::Coalescence(..));
    let step = status == ErrorInStepComputation;
    let local = matches!(
        status,
        MaximumIterationsExceeded | MaximumCpuTimeExceeded | MaximumWallTimeExceeded
    ) || out.stop == Some(Stop::WorkLimit);
    let stalled = !r.converged && !r.converged_to_floor && !local;
    let s = &c.inputs().specification;
    let off_branch = matches!(&r.failure, Some(DeclaredError::InvalidInput(s))
        if s == "density outside anchored branch");
    if !c.inputs().reactions.is_empty() {
        if status == InfeasibleProblemDetected && none {
            return Retry::Source;
        }
        if c.layout().feasibility() || !c.solids().is_empty() {
            return Retry::None;
        }
        let extra = step
            && stalled
            && none
            && last.origin == SolveOrigin::Declaration
            && last.kind == AttemptKind::Cold
            && c.problem().is_some()
            && !s.temperature.is_free()
            && !s.pressure.is_free()
            && c.phases().len() == 2
            && c.layout().free_amounts().count() == 2;
        if (attempt::correct(status)
            && ((status == RestorationFailed && stalled) || local || disappeared))
            || (local && status == UserRequestedStop)
            || (step && disappeared)
            || extra
        {
            return Retry::Physical;
        }
        if off_branch && fixed_tp(c) && c.phases().len() > 1 {
            return Retry::LiquidBranch;
        }
    } else if !disappeared {
        let pinned = !s.temperature.is_free()
            && s.pressure.is_free()
            && c.phases()
                .iter()
                .any(|p| p.kind == PhaseKind::Vapor && p.amount == AmountKind::Pinned(0.));
        let branch = off_branch
            || matches!(&r.failure, Some(DeclaredError::InvalidInput(s))
                if s.ends_with("swapped phase labels") || s.contains("branch not admitted"));
        if pinned && (branch || (stalled && attempt::correct(status)))
            || matches!(
                status,
                InfeasibleProblemDetected | MaximumIterationsExceeded
            )
            || (step && (coalesced || (none && stalled && pinned)))
            || (matches!(
                status,
                SolveSucceeded | SolvedToAcceptableLevel | FeasiblePointFound
            ) && (coalesced || r.unstable))
        {
            return Retry::Source;
        }
    }
    Retry::None
}
fn source_eligible(c: &CompiledSystem) -> bool {
    if two_density::eligible(c) || !c.inputs().reactions.is_empty() {
        return true;
    }
    c.n_feed().len() > 1
        && newton_eligible(c)
        && c.phases()[0].kind != c.phases()[1].kind
        && c.inputs().source_reference.is_none()
        && c.model()
            .helmholtz()
            .is_some_and(|m| m.parameters().fixed.site_component.is_empty())
        && c.phases()
            .iter()
            .all(|p| p.support.len() == c.n_feed().len())
        && c.n_feed().iter().copied().all(positive)
}
pub(super) fn combine(
    mut first: EquilibriumResult,
    mut selected: EquilibriumResult,
) -> EquilibriumResult {
    if selected.recovery_stability.is_none() {
        selected.recovery_stability = first.recovery_stability.take();
    }
    selected.first_numerical_failure = first
        .first_numerical_failure
        .or(selected.first_numerical_failure);
    selected.first_failure = first
        .first_failure
        .or(first.failure)
        .or(selected.first_failure);
    first.attempts.append(&mut selected.attempts);
    selected.attempts = first.attempts;
    if selected.vanished_phase.is_none() {
        selected.vanished_phase = first.vanished_phase
    }
    selected
}
fn recovery_limits(global: &DriverLimits) -> DriverLimits {
    let cap = policy::EQUILIBRIUM_RECOVERY_WORK.value as usize;
    let remaining = Work {
        attempts: global.remaining.attempts.min(cap),
        iterations: global.remaining.iterations.min(cap),
        evaluations: global
            .remaining
            .evaluations
            .min(policy::EQUILIBRIUM_RECOVERY_EVALUATIONS.value as usize),
        hessian_calls: global
            .remaining
            .hessian_calls
            .min(policy::EQUILIBRIUM_RECOVERY_HESSIAN_CALLS.value as usize),
    };
    DriverLimits {
        recovering: true,
        deadline: global.deadline,
        remaining,
        ..Default::default()
    }
}
fn recover(
    c: &CompiledSystem,
    mut primary: EquilibriumResult,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
    hook: &mut SourceRecovery<'_>,
) -> Result<EquilibriumResult> {
    let saved = limits.remaining;
    let prior_replays = limits.publication_replays;
    let before = limits.consumed;
    let work = policy::EQUILIBRIUM_RECOVERY_WORK.value as usize;
    limits.remaining = Work {
        attempts: saved.attempts.min(work),
        iterations: saved.iterations.min(work),
        evaluations: saved
            .evaluations
            .min(policy::EQUILIBRIUM_RECOVERY_EVALUATIONS.value as usize),
        hessian_calls: saved
            .hessian_calls
            .min(policy::EQUILIBRIUM_RECOVERY_HESSIAN_CALLS.value as usize),
    };
    limits.recovering = true;
    let outcome = (|| {
        if matches!(primary.topology_event, TopologyEvent::Coalescence(..)) && fixed_tp(c) {
            let report = crate::stability::recovery_stability(backend, c, limits)?;
            let clear = report.no_descent_in_trial_set;
            primary.recovery_stability = Some(Arc::new(report));
            if clear {
                primary.message_suffix.push_str("; recovery not run");
                return Ok(None);
            }
        }
        hook(c, &primary, backend, limits)
    })();
    limits.recovering = false;
    let delta = limits.consumed.since(before);
    limits.remaining = saved;
    limits.consumed = before;
    limits.charge(delta);
    limits.remaining.evaluations = limits
        .remaining
        .evaluations
        .saturating_sub(limits.publication_replays - prior_replays);
    if let Some(d) = &limits.first_defect {
        return Err(DeclaredError::DriverDefect(d.clone()));
    }
    let outcome = outcome.map_err(|err| match err {
        DeclaredError::DriverDefect(d) => {
            DeclaredError::DriverDefect(limits.first_defect.get_or_insert(d).clone())
        }
        other => other,
    })?;
    match outcome {
        Some(mut next) if next.success => {
            if let Some(err) = &primary.failure {
                next.message_suffix
                    .push_str(&format!("; recovered after: {}", description(err)));
            }
            Ok(combine(primary, next))
        }
        Some(next) => {
            let mut r = primary;
            if let Some(err) = &next.failure {
                r.message_suffix
                    .push_str(&format!("; recovery: {}", description(err)));
            }
            r.attempts.extend(next.attempts);
            Ok(r)
        }
        None => Ok(primary),
    }
}
fn fixed_tp(c: &CompiledSystem) -> bool {
    let spec = &c.inputs().specification;
    !spec.temperature.is_free()
        && !spec.pressure.is_free()
        && c.solids().is_empty()
        && c.model().kind() == ModelKind::Helmholtz
}
/// Restart of a cold declared solve whose charged liquid ended on the vapor side
/// of its own density loop. Every charged liquid is bounded at its seed composition.
/// None when no bounded liquid crossed, which leaves the refusal as it is.
fn liquid_branch_start(
    c: &CompiledSystem,
    seed: &[f64],
    start: &StartPoint,
    refused: &EquilibriumResult,
) -> Option<StartPoint> {
    let m = c.model().helmholtz()?;
    let at = refused.state.as_ref()?;
    let mut bounds = vec![];
    for (p, (spec, b)) in c.phases().iter().zip(c.layout().phases()).enumerate() {
        let mut x = vec![0.; c.inputs().species.len()];
        for (j, &i) in b.composition.clone().zip(&spec.support) {
            x[i] = seed[j].exp();
        }
        let sum = x.iter().sum::<f64>();
        x.iter_mut().for_each(|v| *v /= sum);
        // An unresolved seed root gives no bound; the refusal stays the outcome.
        if let Ok(Some(lower)) = crate::stability::liquid_packing_bound(
            m,
            spec,
            c.seed_temperature(),
            c.seed_pressure(),
            &x,
        ) {
            bounds.push((p, lower));
        }
    }
    bounds
        .iter()
        .any(|&(p, lower)| at.phases[p].eta.ln() < lower)
        .then(|| StartPoint {
            origin: SolveOrigin::Recovery,
            log_packing_lower_bounds: bounds,
            ..start.clone()
        })
}
pub fn solve_compiled_with_recovery(
    c: &CompiledSystem,
    start: &StartPoint,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
    source: Option<&mut SourceRecovery<'_>>,
) -> Result<EquilibriumResult> {
    let recover = !start.trial && start.origin != SolveOrigin::Discovery;
    // An injected optimizer owns this cold solve, including its defect
    // propagation. A free-amount vapor-liquid flash needs optimizer duals
    // for warm continuation. Keep Newton for distinct liquid split seeds.
    let injected;
    let start = if start.origin == SolveOrigin::Declaration
        && start.coordinates.is_empty()
        && newton_eligible(c)
        && !two_density::eligible(c)
        && (!backend.is_default()
            || (!c.layout().feasibility() && matches!(c.phases(), [a, b] if a.kind != b.kind)))
    {
        injected = StartPoint {
            origin: SolveOrigin::Backend,
            ..start.clone()
        };
        &injected
    } else {
        start
    };
    solve_policy(c, start, backend, limits, source, recover, true)
}
pub(crate) fn structural_refusal(c: &CompiledSystem) -> Option<EquilibriumResult> {
    // The response must be judged at the returned inventory.
    if !c.topology().titrants.is_empty() {
        return None;
    }
    if let Ok(point) = c.generic_point()
        && let Ok(at) = rows::prepare_point(c, &point, Default::default())
        && let Ok(jac) = rows::jacobian_at(c, &at, false)
        && let Ok(mut j) = Matrix::new(c.layout().rows().len(), point.len(), jac)
    {
        for col in 0..j.cols() {
            let scale = (0..j.rows())
                .map(|row| j[(row, col)].abs())
                .fold(0., f64::max);
            if scale > 0. {
                for row in 0..j.rows() {
                    j[(row, col)] /= scale;
                }
            }
        }
        if let Ok(lu) = FullPivLU::factor(&j, lu_controls(&j))
            && lu.rank() < point.len()
        {
            let mut r = EquilibriumResult::empty(c);
            r.generic_rank = Some(lu.rank());
            r.failure = Some(DeclaredError::InvalidInput(
                "rank-deficient declared equations; nonlinear solve not run".into(),
            ));
            return Some(r);
        }
    }
    None
}
fn classify_hydrate(
    c: &CompiledSystem,
    i: usize,
    mut absent: EquilibriumResult,
    supplied: Option<&StartPoint>,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
    select_endpoint: bool,
) -> Result<EquilibriumResult> {
    if !absent.success {
        return Ok(absent);
    }
    let at = absent.state.as_ref().unwrap();
    let tol = c.inputs().policy.tolerances.row;
    if rows::solid_affinity(&absent.compiled, at, i)? <= tol {
        return Ok(absent);
    }
    let solid = &c.inputs().solids[i];
    let name = &solid.dissolution.name;
    if c.layout().free_amounts().count() + 1 > c.layout().amount_rank() {
        let fluids = c
            .phases()
            .iter()
            .filter(|p| p.amount == AmountKind::Free)
            .map(|p| p.name.as_str())
            .collect::<Vec<_>>();
        absent.success = false;
        absent.failure = Some(DeclaredError::RefusedOperation {
            operation: RefusedOperation::ExcessHydratePhase,
            detail: format!(
                "excess cage hydrate phase {name} with free fluids {}",
                fluids.join(", ")
            ),
        });
        return Ok(absent);
    }
    let incipient = rows::cage_occupancy(&absent.compiled, at, i)?.unwrap();
    let water = c
        .inputs()
        .source_reference
        .as_ref()
        .unwrap()
        .solvent_index
        .unwrap();
    let mut cap = c.n_feed()[water];
    let mut inventory = vec![0.; c.n_feed().len()];
    inventory[water] = 1.;
    for (guest, &uptake) in solid.cage.as_ref().unwrap().cages[0]
        .guests
        .iter()
        .zip(&incipient.trapped_guest_moles_per_water)
    {
        if uptake > 0. {
            inventory[guest.species_index] = uptake;
            cap = cap.min(c.n_feed()[guest.species_index] / uptake);
        }
    }
    let lift = |fluid: &EquilibriumResult, amount: f64| {
        c.layout()
            .columns()
            .iter()
            .map(|&col| match col {
                Coordinate::SolidAmount(_) => Ok(amount),
                Coordinate::LogCageFraction(_, m, slot) => {
                    let site = &incipient.cages[m];
                    let theta = if slot == 0 {
                        site.empty_fraction
                    } else {
                        site.guest_occupancies[slot - 1]
                    };
                    Ok(theta.max(f64::MIN_POSITIVE).ln())
                }
                _ => fluid
                    .compiled
                    .layout()
                    .column(col)
                    .map(|j| fluid.coordinates()[j])
                    .ok_or_else(|| refusal("changed hydrate support")),
            })
            .collect::<Result<Vec<_>>>()
            .map(StartPoint::coordinates)
    };
    if limits.exhausted() {
        absent.success = false;
        absent.failure = Some(DeclaredError::Budget(None));
        return Ok(absent);
    }
    // A complete branch seed is already near the defining manifold. Follow
    // it with the bounded driver corrector: a fresh barrier initialization
    // can collapse a small hydrocarbon liquid into the vapor.
    let correct = |seed: &StartPoint, backend: &mut dyn NlpBackend, limits: &mut DriverLimits| {
        attempt::run(
            c,
            &seed.coordinates,
            seed,
            AttemptKind::Newton,
            backend,
            limits,
        )
    };
    let mut present = if let Some(start) = supplied {
        correct(start, backend, limits)?
    } else {
        let seed = lift(
            &absent,
            cap * policy::EQUILIBRIUM_BOX_INVENTORY_FRACTION.value,
        )?;
        local(c, &seed, backend, limits, false, select_endpoint)?
    };
    let j = c.solids()[i].column.unwrap();
    let vanished = |r: &EquilibriumResult| {
        r.requested_tolerance_met
            && r.topology_event == TopologyEvent::None
            && r.state.as_ref().is_some_and(|p| {
                p.point[j].abs() <= p.feed_total * c.inputs().policy.phase_disappearance_amount
            })
    };
    if supplied.is_none()
        && !present.success
        && !vanished(&present)
        && !limits.exhausted()
        && present
            .optimizer_outcome
            .as_ref()
            .is_none_or(|o| o.stop != Some(Stop::Cancelled))
        && let Some((net, h)) = cage::net_inventory(&absent.compiled, at, water, &inventory, cap)?
    {
        let nested = StartPoint {
            origin: SolveOrigin::Nested,
            ..Default::default()
        };
        let mut fluid = continue_compiled(&net, &nested, backend, limits)?;
        if fluid.success && !limits.exhausted() {
            let retry = correct(&lift(&fluid, h)?, backend, limits)?;
            present = combine(combine(present, fluid), retry);
        } else {
            present.attempts.append(&mut fluid.attempts);
            present.first_numerical_failure = present
                .first_numerical_failure
                .or(fluid.first_numerical_failure);
        }
    }
    if !vanished(&present) {
        return Ok(combine(absent, present));
    }
    if limits.exhausted() {
        absent.success = false;
        absent.failure = Some(DeclaredError::Budget(None));
        absent.vanished_hydrate = Some(Box::new(present.clone()));
        return Ok(combine(present, absent));
    }
    let mut checked = local(
        &absent.compiled,
        &StartPoint::coordinates(at.point.clone()),
        backend,
        limits,
        false,
        select_endpoint,
    )?;
    if checked.success
        && rows::solid_affinity(&checked.compiled, checked.state.as_ref().unwrap(), i)? > tol
    {
        checked.success = false;
        checked.failure = Some(DeclaredError::RefusedOperation {
            operation: RefusedOperation::HydrateClassification,
            detail: format!(
                "vanished cage hydrate {name} retains positive affinity after absent recheck"
            ),
        });
    }
    checked.vanished_hydrate = Some(Box::new(present.clone()));
    Ok(combine(combine(absent, present), checked))
}

pub fn solve_policy(
    c: &CompiledSystem,
    start: &StartPoint,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
    source: Option<&mut SourceRecovery<'_>>,
    recover_sources: bool,
    select_endpoint: bool,
) -> Result<EquilibriumResult> {
    let before = limits.consumed;
    if let Some(i) = c.inputs().free_cage() {
        let mut inputs = c.inputs().clone();
        inputs.solids[i].amount = AmountKind::Pinned(0.);
        let absent = crate::compile::compile_declared(
            c.model(),
            &DeclaredProblem::new(
                c.problem().map_or(c.topology(), |p| p.topology()).clone(),
                inputs,
            )?
            .with_solid_calorics(c.solid_calorics().to_vec())?,
        )?;
        // A complete present state may have a different liquid branch from
        // the zero pin. Use its coordinates only on the matching chart.
        let supplied = (start.coordinates.len() == c.layout().unknown_count()).then_some(start);
        let mut initial = start.clone();
        initial.warm = None;
        if supplied.is_some() {
            initial.coordinates.clear();
        }
        let mut candidate = solve_policy(
            &absent,
            &initial,
            backend,
            limits,
            source,
            recover_sources,
            select_endpoint,
        )?;
        candidate.compiled.free_cage_declaration = Some(i);
        let mut result =
            classify_hydrate(c, i, candidate, supplied, backend, limits, select_endpoint)?;
        result.work_consumed = limits.consumed.since(before);
        return Ok(result);
    }
    if c.condition().is_none()
        && !start.trial
        && !limits.recovering
        && c.problem().is_some()
        && let Some(r) = structural_refusal(c)
    {
        return Ok(r);
    }
    if c.layout().column(Coordinate::Mode(0)).is_some() {
        let initial = (|| {
            let seed = if start.coordinates.is_empty() {
                crate::boundary::boundary_start(c)?
            } else {
                start.clone()
            };
            crate::boundary::correct(backend, c, &seed, limits)
        })();
        let original = match initial {
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            Err(e) => {
                let mut r = EquilibriumResult::empty(c);
                r.failure = Some(e);
                r
            }
            Ok(r) => r,
        };
        if !original.success
            && recover_sources
            && start.coordinates.is_empty()
            && c.n_feed().len() == 1
            && let Some(crate::layout::Condition::Critical { density_guess, .. }) = c.condition()
        {
            return recover_critical(c, *density_guess, original, backend, limits);
        }
        return Ok(original);
    }
    let mut result = local(
        c,
        start,
        backend,
        limits,
        recover_sources && !limits.recovering,
        select_endpoint,
    )?;
    if result.vanished_phase_stability.is_some() {
        return Ok(result);
    }
    if let Some(source) = source
        && !c.augmented()
        && !limits.exhausted()
        && !limits.recovering
        && recover_sources
        && !result.success
        && (retry(c, &result) == Retry::Source || two_density::eligible(c))
        && source_eligible(c)
    {
        result = recover(c, result, backend, limits, source)?;
    }
    if let Err(e) = polish::refine_bubble(c, start, &mut result, limits) {
        if matches!(e, DeclaredError::DriverDefect(_)) {
            return Err(e);
        }
        result.estimate_failure = Some(e);
    }
    result.work_consumed = limits.consumed.since(before);
    Ok(result)
}
// At fixed T, the present phases at the pressure seed give the
// reactive boundary composition. This is a genuine nested solve with the
// same budget, including all failed work and the first callback defect.
pub(super) fn speciate(
    c: &CompiledSystem,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
) -> Result<Option<EquilibriumResult>> {
    if !c.topology().titrants.is_empty() && !c.solids().is_empty() {
        // The all-absent chart can be infeasible throughout the box.
        // Classify the seed inventory with the ordinary S6 solve first.
        let fixed = endpoint::closed_system(c, c.n_feed())?;
        return continue_compiled(
            &fixed,
            &StartPoint {
                origin: SolveOrigin::Nested,
                ..Default::default()
            },
            backend,
            limits,
        )
        .map(Some);
    }
    let a = c.inputs();
    if a.cage_onset().is_some() {
        let mut inputs = a.clone();
        inputs.freeze_saturation();
        inputs.specification.temperature = Intensive::Fixed(c.seed_temperature());
        inputs.specification.pressure = Intensive::Fixed(c.seed_pressure());
        let fixed = crate::compile::compile_declared(
            c.model(),
            &DeclaredProblem::new(c.topology().clone(), inputs)?,
        )?;
        let start = StartPoint {
            origin: SolveOrigin::Nested,
            ..Default::default()
        };
        return continue_compiled(&fixed, &start, backend, limits).map(Some);
    }
    if a.reactions.is_empty()
        || a.specification.temperature.is_free()
        || !a.specification.pressure.is_free()
        || a.loading.is_some()
        || c.condition().is_some()
        || a.prescribed_liquid_composition.is_some()
    {
        return Ok(None);
    }
    let mut phases = c
        .phases()
        .iter()
        .filter(|p| p.amount != AmountKind::Pinned(0.))
        .cloned()
        .collect::<Vec<_>>();
    if phases.is_empty() || phases.len() == c.phases().len() {
        return Ok(None);
    }
    let topology = crate::declared::DeclaredTopology::new(phases.remove(0), phases)?;
    let mut inputs = a.clone();
    inputs.specification.pressure = Intensive::Fixed(c.seed_pressure());
    let declaration = crate::declared::DeclaredProblem::new(topology, inputs)?;
    let present = crate::compile::compile_declared(c.model(), &declaration)?;
    let nested = StartPoint {
        origin: SolveOrigin::Nested,
        ..Default::default()
    };
    continue_compiled(&present, &nested, backend, limits).map(Some)
}
/// Run the local driver, including a single warm fallback and any eligible
/// physical-amount restart. Source searches are dispatched by the caller.
pub fn continue_compiled(
    c: &CompiledSystem,
    start: &StartPoint,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    if c.inputs().free_cage().is_some() {
        // Ordered starts use the same absent-first classification.
        return solve_policy(c, start, backend, limits, None, false, false);
    }
    local(c, start, backend, limits, false, false)
}
fn local(
    c: &CompiledSystem,
    start: &StartPoint,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
    recover_sources: bool,
    select_endpoint: bool,
) -> Result<EquilibriumResult> {
    if let Some(error) = &limits.first_defect {
        return Err(DeclaredError::DriverDefect(error.clone()));
    }
    // Tighten an injected ledger to the declaration, preserving any work
    // already charged by ordered starts, nested solves and source searches.
    let declared = DriverLimits::new(&c.inputs().limits);
    limits.remaining.attempts = limits.remaining.attempts.min(
        declared
            .remaining
            .attempts
            .saturating_sub(limits.consumed.attempts),
    );
    limits.remaining.iterations = limits.remaining.iterations.min(
        declared
            .remaining
            .iterations
            .saturating_sub(limits.consumed.iterations),
    );
    if let Some(end) = declared.deadline {
        limits.deadline = Some(limits.deadline.map_or(end, |d| d.min(end)))
    }
    // An explicitly requested zero-iteration fixed-TP endpoint may still
    // qualify at the initial iterate. Exhaustion alone never starts a solve.
    let initial_only = limits.attempt_iterations == Some(0)
        && limits.remaining.iterations == 0
        && limits.remaining.attempts > 0
        && limits.remaining.evaluations > 0
        && limits.remaining.hessian_calls > 0
        && !limits.expired()
        && !c.inputs().specification.temperature.is_free()
        && !c.inputs().specification.pressure.is_free();
    if limits.exhausted() && !initial_only {
        return Err(DeclaredError::Budget(None));
    }
    let before = limits.consumed;
    let default_cap = policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize;
    let prior_iterations = (start.warm.is_some()
        && c.inputs().limits.iterations.is_none()
        && limits.remaining.iterations > default_cap)
        .then_some(limits.remaining.iterations);
    if prior_iterations.is_some() {
        // The native warm/cold pair shares one default iteration allowance.
        limits.remaining.iterations = default_cap;
    }
    let outcome = (|| -> Result<EquilibriumResult> {
        let nested = if start.coordinates.is_empty() && start.warm.is_none() {
            match speciate(c, backend, limits) {
                Ok(candidate) => candidate,
                Err(e @ (DeclaredError::DriverDefect(_) | DeclaredError::Budget(_))) => {
                    return Err(e);
                }
                Err(e) => {
                    let mut refused = EquilibriumResult::empty(c);
                    refused.failure = Some(e);
                    Some(refused)
                }
            }
        } else {
            None
        };
        if c.inputs().cage_onset().is_some() && nested.as_ref().is_some_and(|r| !r.success) {
            return Ok(nested.unwrap());
        }
        if limits.exhausted() && !initial_only {
            let mut result = EquilibriumResult::empty(c);
            result.failure = Some(DeclaredError::Budget(None));
            if let Some(nested) = nested {
                result.attempts = nested.attempts
            }
            result.work_consumed = limits.consumed.since(before);
            return Ok(result);
        }
        let mut seed_failure = None;
        let associating_pressure = c.inputs().specification.pressure.is_free()
            && c.n_feed().len() > 1
            && c.model()
                .helmholtz()
                .is_some_and(|m| !m.parameters().fixed.site_component.is_empty());
        let unseeded = start.coordinates.is_empty();
        let seed = if (unseeded && !c.topology().titrants.is_empty() && !c.solids().is_empty())
            || (nested.is_some() && c.inputs().cage_onset().is_some())
        {
            if let Some(initial) = nested.as_ref().filter(|r| r.success) {
                initial.lift_closed(c, &c.extent_seed)?
            } else {
                cold_start(c)?
            }
        } else if unseeded && !c.inputs().specification.targets.is_empty() {
            crate::boundary::caloric_start(backend, c, limits)?.coordinates
        } else if unseeded
            && (initial_only
                || (nested.is_none()
                    && c.phases().len() == 2
                    && !start.trial
                    && !associating_pressure)
                || c.inputs().specification.temperature.is_free() && newton_eligible(c)
                || c.phases().len() == 1
                    && !c.inputs().reactions.is_empty()
                    && c.phases()[0].amount == AmountKind::Free
                    && c.inputs().specification.targets.is_empty()
                    && !c.inputs().specification.temperature.is_free()
                    && !c.inputs().specification.pressure.is_free())
        {
            match crate::boundary::boundary_start_with_failure(c, &mut seed_failure) {
                Ok(s) => s.coordinates,
                Err(e) if seed_failure.is_some() => {
                    let mut result = EquilibriumResult::empty(c);
                    result.failure = Some(e);
                    result.first_numerical_failure = seed_failure;
                    if let Some(previous) = nested {
                        result = combine(previous, result);
                    }
                    result.work_consumed = limits.consumed.since(before);
                    return Ok(result);
                }
                Err(e) => return Err(e),
            }
        } else if unseeded {
            match attempt::seed_with_limits(
                c,
                nested
                    .as_ref()
                    .filter(|s| s.success)
                    .and_then(|s| s.state.as_ref()),
                &mut seed_failure,
                Some(limits),
            )
            .and_then(|mut y| {
                if associating_pressure
                    && !start.trial
                    && crate::boundary::can_partition_boundary(c)
                {
                    // As in phase_start, partition an automatic bubble seed even
                    // with distinct feed roots. Preserve a seed that encountered
                    // a numerical failure unless coincidence precludes Newton.
                    let automatic_bubble = seed_failure.is_none()
                        && c.phases().iter().all(|f| f.packing_guess.is_none())
                        && c.phases().iter().any(|f| {
                            f.kind == PhaseKind::Vapor && f.amount == AmountKind::Pinned(0.)
                        });
                    if automatic_bubble
                        || matches!(check_topology(c, &y)?, TopologyEvent::Coalescence(..))
                    {
                        crate::boundary::feed_partition(c, &mut y, &mut seed_failure)?;
                    }
                }
                Ok(y)
            }) {
                Ok(y) => y,
                Err(e) if seed_failure.is_some() => {
                    let mut result = EquilibriumResult::empty(c);
                    result.failure = Some(e);
                    result.first_numerical_failure = seed_failure;
                    if let Some(previous) = nested {
                        result = combine(previous, result);
                    }
                    result.work_consumed = limits.consumed.since(before);
                    return Ok(result);
                }
                Err(e) => return Err(e),
            }
        } else {
            start.coordinates.clone()
        };
        require(
            (seed.len() == c.layout().unknown_count() || seed.len() == c.layout().optimizer_size())
                && seed.iter().all(|v| v.is_finite()),
            "start layout",
        )?;
        if limits.expired() {
            return Err(DeclaredError::Budget(None));
        }
        let warm = start.warm.is_some();
        let fast = if c.path.is_none()
            && !warm
            && select_endpoint
            && recover_sources
            && start.origin == SolveOrigin::Declaration
            && start.coordinates.is_empty()
            && !limits.recovering
            && nested.is_none()
            && attempt::supplied_liquid_split(c)
            && limits.remaining.iterations > 3
            && limits.remaining.attempts > 1
            && c.inputs().limits.attempt_iterations.is_none()
            && limits.deadline.is_none()
        {
            let r = attempt::run(c, &seed, start, AttemptKind::LiquidSplit, backend, limits)?;
            if r.success && r.requested_tolerance_met || limits.exhausted() {
                return Ok(r);
            }
            Some(r)
        } else if c.path.is_none()
            && !warm
            && (start.origin == SolveOrigin::Declaration
                || start.origin == SolveOrigin::Discovery
                // A temperature source is an ordinary boundary solve. Keep
                // injected optimizers and coordinate correctors on their own path.
                || (start.origin == SolveOrigin::Recovery && c.layout().feasibility() && backend.is_default())
                || c.inputs().loading.is_some())
            && attempt::eligible(c, start.origin == SolveOrigin::Discovery)
        {
            let mut result = if two_density::eligible(c) {
                two_density::run(c, &StartPoint::coordinates(seed.clone()), false, limits)?
            } else {
                attempt::run(c, &seed, start, AttemptKind::Newton, backend, limits)?
            };
            result.first_numerical_failure = seed_failure.take().or(result.first_numerical_failure);
            if result.success || limits.exhausted() {
                return Ok(result);
            }
            Some(result)
        } else {
            None
        };
        let kind = if warm {
            AttemptKind::Warm
        } else {
            AttemptKind::Cold
        };
        let mut result = attempt::run(c, &seed, start, kind, backend, limits)?;
        result.first_numerical_failure = seed_failure.or(result.first_numerical_failure);
        if let Some(previous) = nested {
            let preferred = previous.success;
            result = combine(previous, result);
            // An unpartitioned feed restart can leave the fluid branch and
            // overwrite a cage-onset refusal at the limiting guest interval.
            if preferred
                && c.inputs().cage_onset().is_none()
                && !result.success
                && !limits.exhausted()
            {
                result = combine(
                    result,
                    attempt::run(
                        c,
                        &cold_start(c)?,
                        start,
                        AttemptKind::Cold,
                        backend,
                        limits,
                    )?,
                )
            }
        }
        if let Some(fast) = fast {
            result = combine(fast, result);
            // An infeasibility stop inside the row roundoff bound is inconclusive.
            // Recheck an associating boundary from the partitioned feed, keeping
            // the original attempts and any site-solve failure they encountered.
            if associating_pressure
                && unseeded
                && !start.trial
                && !limits.exhausted()
                && result.optimizer_outcome.as_ref().is_some_and(|o| {
                    o.status == Status::InfeasibleProblemDetected && o.stop.is_none()
                })
                && result.floor.is_finite()
                && result.residual_norm <= policy::FLOOR_MARGIN.value * result.floor
            {
                match crate::boundary::boundary_start_with_failure(
                    c,
                    &mut result.first_numerical_failure,
                ) {
                    Ok(boundary) if boundary.coordinates != seed => {
                        let retry = attempt::run(
                            c,
                            &boundary.coordinates,
                            start,
                            AttemptKind::Cold,
                            backend,
                            limits,
                        )?;
                        result = combine(result, retry);
                    }
                    Err(e @ (DeclaredError::DriverDefect(_) | DeclaredError::Budget(_))) => {
                        return Err(e);
                    }
                    _ => {}
                }
            }
        }
        if warm
            && !result.success
            && !limits.exhausted()
            && result
                .optimizer_outcome
                .as_ref()
                .is_none_or(|o| o.stop != Some(Stop::Cancelled))
        {
            let cold = StartPoint {
                origin: SolveOrigin::WarmFallback,
                warm: None,
                ..start.clone()
            };
            result = combine(
                result,
                attempt::run(c, &seed, &cold, AttemptKind::Cold, backend, limits)?,
            )
        }
        // The implicit warm/cold allowance ends with this pair. Physical
        // amount recovery draws from the caller's remaining work.
        if let Some(prior) = prior_iterations {
            limits.remaining.iterations =
                prior.saturating_sub(limits.consumed.iterations - before.iterations);
        }
        let next = if limits.exhausted() {
            Retry::None
        } else {
            retry(c, &result)
        };
        if next == Retry::LiquidBranch
            && start.origin == SolveOrigin::Declaration
            && unseeded
            && !warm
            && !start.trial
            && !c.reaction_relaxed_split()
            && !limits.recovering
            && let Some(bounded) = liquid_branch_start(c, &seed, start, &result)
        {
            result = recover(c, result, backend, limits, &mut |c, _, backend, limits| {
                attempt::run(c, &seed, &bounded, AttemptKind::Cold, backend, limits).map(Some)
            })?;
        }
        let physical = next == Retry::Physical;
        let disappeared = |r: &EquilibriumResult| match r.topology_event {
            TopologyEvent::PhaseDisappearance(i) => Some(i),
            _ => None,
        };
        let initial = disappeared(&result);
        let primary = (physical && initial.is_some()).then(|| result.clone());
        let mut vanished = result.vanished_phase.as_ref().map(|(_, _, x)| x.clone());
        let supplied = !start.coordinates.is_empty() && select_endpoint;
        let warm_disappearance = result.success && supplied && vanished.is_some();
        if physical {
            let retry_seed = if warm {
                crate::boundary::boundary_start_with_failure(
                    c,
                    &mut result.first_numerical_failure,
                )?
                .coordinates
            } else {
                seed
            };
            result = combine(
                result,
                attempt::run(
                    c,
                    &retry_seed,
                    start,
                    AttemptKind::PhysicalAmounts,
                    backend,
                    limits,
                )?,
            )
        }
        // Preserve an observed disappearance even when the physical-mol
        // retry itself finds a positive split. Verify it against the vapor
        // using the same independent transfer as a warm fallback.
        let recovered_liquid = physical
            && select_endpoint
            && recover_sources
            && initial.is_some_and(|i| crate::stability::reservoir_applicable(c, i));
        if (!result.success || warm_disappearance || recovered_liquid)
            && !c.augmented()
            && c.path.is_none()
            && fixed_tp(c)
            && c.phases().len() > 1
            && !limits.recovering
        {
            let retry_phase = disappeared(&result);
            let can_test = |i| {
                recover_sources
                    || physical && supplied && crate::stability::reservoir_applicable(c, i)
            };
            let mut phase = initial.filter(|&i| can_test(i)).or(retry_phase);
            let unresolved = physical
                && recover_sources
                && !result.success
                && matches!(result.failure, Some(DeclaredError::Budget(_)));
            if phase.is_none()
                && (unresolved || warm_disappearance)
                && let Some(at) = &result.state
            {
                for (i, f) in at.phases.iter().enumerate() {
                    if crate::stability::reservoir_applicable(c, i)
                        && (!unresolved || f.amount <= c.feed_total() * result.residual_norm)
                    {
                        phase = Some(i);
                        if unresolved {
                            vanished = Some(f.composition.clone());
                        }
                        break;
                    }
                }
            }
            while let Some(i) = phase.filter(|&i| can_test(i) || result.success) {
                let mut probe = recovery_limits(limits);
                let first = vanished
                    .as_deref()
                    .filter(|_| initial.is_none_or(|p| p == i));
                let outcome = crate::stability::vanished_phase_stability_from(
                    backend, &result, i, first, &mut probe,
                );
                limits.charge(probe.consumed);
                limits.charge_publications(probe.publication_replays);
                let (report, restart) = outcome?;
                if let Some(next) = restart {
                    result = combine(result, next);
                }
                let restore = !result.success
                    && primary.is_some()
                    && initial == Some(i)
                    && retry_phase != Some(i)
                    && report.no_descent_in_trial_set;
                if restore {
                    let mut original = primary.clone().unwrap();
                    original.attempts = result.attempts;
                    original.first_numerical_failure = result.first_numerical_failure;
                    if let Some(err) = result.failure {
                        original.message_suffix =
                            format!("; physical-mol retry: {}", description(&err));
                    }
                    result = original;
                }
                if result.success || restore || retry_phase.is_none_or(|j| j == i) {
                    result.vanished_phase_stability = Some(Arc::new(report));
                    break;
                }
                result.message_suffix.push_str(&format!(
                    "; trial search for {}: {}",
                    c.phases()[i].name,
                    report.message
                ));
                phase = retry_phase;
            }
        }
        result.work_consumed = limits.consumed.since(before);
        Ok(result)
    })();
    if let Some(prior) = prior_iterations {
        let used = limits.consumed.iterations.saturating_sub(before.iterations);
        limits.remaining.iterations = prior.saturating_sub(used);
    }
    outcome
}

fn critical_seed_scales(m: &epcsaft_props::HelmholtzModel) -> Vec<[f64; 2]> {
    let p = m.parameters();
    let theta = p.dispersion_energy_over_k[0];
    let base = theta * (1. + 0.35 * p.segment_count[0]);
    let energy = p
        .fixed
        .association_active
        .iter()
        .zip(&p.association_volume)
        .zip(&p.association_energy_over_k)
        .filter_map(|((&active, &volume), &e)| (active != 0 && volume > 0.).then_some(e))
        .fold(0., f64::max);
    let mut seeds = vec![
        [4. * theta, 0.025],
        [3. * theta, 0.04],
        [base, 0.12],
        [1.5 * base, 0.072],
    ];
    if energy > 0. {
        let associated = base.max(energy / 4.);
        seeds.extend([[associated, 0.025], [associated, 0.12]]);
    }
    seeds
}
fn critical_estimates(r: &EquilibriumResult) -> Option<[(f64, crate::NumericalEstimate); 3]> {
    let a = r.state.as_ref()?;
    let e = sensitivity::equilibrium_numerical_estimates(&r.action_state()).ok()?;
    let c = &r.compiled;
    let mut gradient = Matrix::from_fn(1, a.point.len(), |_, _| 0.);
    let mut y = [a.point.clone(), vec![0.; a.point.len()]];
    let control = vec![0.; rows::extended_control_width(c)];
    for j in 0..a.point.len() {
        y[1][j] = 1.;
        let series = rows::evaluate_row_series(c, a, &y, &control).ok()?;
        let d = &series.phase.get(1)?[0];
        gradient[(0, j)] = d[2] / a.phases[0].composition[0] - d[1] / a.phases[0].volume;
        y[1][j] = 0.;
    }
    let density = crate::boundary::densities(a)[0];
    let radius = sensitivity::project_numerical_estimate(&e, &gradient)
        .ok()?
        .radius[0];
    let linear = |col, value: f64| {
        let radius = e.coordinates.radius[c.layout().column(col)?] + f64::EPSILON * value.abs();
        Some((
            value,
            crate::NumericalEstimate {
                absolute: radius,
                chart: radius,
                available: true,
                resolved: radius.is_finite(),
                cause: String::new(),
            },
        ))
    };
    let chart = radius + f64::EPSILON;
    let absolute = density * chart.exp_m1();
    Some([
        linear(Coordinate::Temperature, a.temperature)?,
        linear(Coordinate::Pressure, a.pressure)?,
        (
            density,
            crate::NumericalEstimate {
                absolute,
                chart,
                available: true,
                resolved: absolute.is_finite(),
                cause: String::new(),
            },
        ),
    ])
}
fn recover_critical(
    c: &CompiledSystem,
    rho: f64,
    original: EquilibriumResult,
    backend: &mut dyn NlpBackend,
    global: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    use crate::{ComparisonMode, Quantity, compare_equilibrium_quantity};
    let m = c.model().helmholtz().unwrap();
    let seeds = critical_seed_scales(m);
    let mut search = CriticalSearch {
        seeds: vec![[c.seed_temperature(), rho]],
        results: vec![original.clone()],
        added_work: vec![(0, 0, 0)],
        scheduled: seeds.len(),
        ..Default::default()
    };
    let mut w = recovery_limits(global);
    let mut reference: Option<[(f64, crate::NumericalEstimate); 3]> = None;
    for [t, eta] in seeds {
        if w.exhausted() {
            break;
        }
        let mut density_guess = f64::NAN;
        let attempt = (|| {
            density_guess = eta
                / m.packing_fraction_coefficient(t, c.feed_composition())
                    .map_err(refusal)?;
            let mut inputs = c.inputs().clone();
            inputs.specification.temperature = Intensive::Free(Some(t));
            let condition = crate::layout::Condition::Critical {
                density_guess,
                mode_guess: vec![],
            };
            let cell =
                crate::compile::compile_special(c.model(), c.topology(), &inputs, &condition)?;
            let seed = crate::boundary::boundary_start(&cell)?;
            crate::boundary::correct(backend, &cell, &seed, &mut w)
        })();
        let r = match attempt {
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            Err(e) => {
                let mut r = EquilibriumResult::empty(c);
                r.failure = Some(e);
                r
            }
            Ok(r) => r,
        };
        let success = r.success;
        let estimates = if success && w.evaluate().is_ok() {
            critical_estimates(&r)
        } else {
            None
        };
        search.results.push(r);
        search.seeds.push([t, density_guess]);
        search.added_work.push((
            w.consumed.iterations,
            w.consumed.evaluations,
            w.consumed.hessian_calls,
        ));
        if !success {
            continue;
        }
        let Some(values) = estimates.filter(|v| v.iter().all(|(_, e)| e.resolved)) else {
            search.selected = None;
            break;
        };
        if let Some(first) = &reference {
            if first
                .iter()
                .zip(&values)
                .enumerate()
                .any(|(i, ((a, ea), (b, eb)))| {
                    compare_equilibrium_quantity(
                        if i == 2 {
                            Quantity::Positive
                        } else {
                            Quantity::Linear
                        },
                        *a,
                        *b,
                        0.,
                        ea,
                        eb,
                        Default::default(),
                        ComparisonMode::EstimatedError,
                    )
                    .judgment
                        == "failed"
                })
            {
                search.selected = None;
                break;
            }
        } else {
            search.selected = Some(search.results.len() - 1);
            reference = Some(values);
        }
    }
    search.budget_exhausted = w.exhausted();
    global.charge(w.consumed);
    global.charge_publications(w.publication_replays);
    let mut selected = if let Some(index) = search.selected {
        let mut r = combine(original, search.results[index].clone());
        r.message_suffix.push_str("; finite critical start search");
        r
    } else {
        let mut r = original;
        r.message_suffix
            .push_str("; critical starts unresolved or no admitted candidate");
        r
    };
    selected.critical_search = Some(search);
    selected.work_consumed = global.consumed;
    Ok(selected)
}
