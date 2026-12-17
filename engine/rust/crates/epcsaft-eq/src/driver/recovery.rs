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
    } else if !disappeared {
        let pinned = !s.temperature.is_free()
            && s.pressure.is_free()
            && c.phases()
                .iter()
                .any(|p| p.kind == PhaseKind::Vapor && p.amount == AmountKind::Pinned(0.));
        let branch = matches!(&r.failure, Some(DeclaredError::InvalidInput(s))
            if matches!(s.as_str(), "swapped phase labels" | "density side mismatch" | "density outside anchored branch"));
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
    if !c.inputs().reactions.is_empty() {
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
fn recover(
    c: &CompiledSystem,
    primary: EquilibriumResult,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
    hook: &mut SourceRecovery<'_>,
) -> Result<EquilibriumResult> {
    let saved = limits.remaining;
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
    let outcome = hook(c, &primary, backend, limits);
    limits.recovering = false;
    let delta = limits.consumed.since(before);
    limits.remaining = saved;
    limits.consumed = before;
    limits.charge(delta);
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
        Some(next) if next.success => Ok(combine(primary, next)),
        Some(next) => {
            let mut r = primary;
            r.attempts.extend(next.attempts);
            Ok(r)
        }
        None => Ok(primary),
    }
}
pub fn solve_compiled_with_recovery(
    c: &CompiledSystem,
    start: &StartPoint,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
    source: Option<&mut SourceRecovery<'_>>,
) -> Result<EquilibriumResult> {
    let before = limits.consumed;
    let mut result = continue_compiled(c, start, backend, limits)?;
    if let Some(source) = source
        && !limits.exhausted()
        && !limits.recovering
        && retry(c, &result) == Retry::Source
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
    let a = c.inputs();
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
        let seed = if start.coordinates.is_empty()
            && (initial_only
                || c.inputs().specification.temperature.is_free() && newton_eligible(c)
                || c.phases().len() == 1
                    && !c.inputs().reactions.is_empty()
                    && c.phases()[0].amount == AmountKind::Free
                    && c.inputs().specification.targets.is_empty()
                    && !c.inputs().specification.temperature.is_free()
                    && !c.inputs().specification.pressure.is_free())
        {
            crate::boundary::boundary_start(c)?.coordinates
        } else if start.coordinates.is_empty() {
            match attempt::seed_with_limits(
                c,
                nested
                    .as_ref()
                    .filter(|s| s.success)
                    .and_then(|s| s.state.as_ref()),
                &mut seed_failure,
                Some(limits),
            ) {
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
        let fast = if !warm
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
        } else if !warm
            && (start.origin == SolveOrigin::Declaration
                || start.origin == SolveOrigin::Discovery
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
            if preferred && !result.success && !limits.exhausted() {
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
            result = combine(fast, result)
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
        if !limits.exhausted() && retry(c, &result) == Retry::Physical {
            result = combine(
                result,
                attempt::run(
                    c,
                    &seed,
                    start,
                    AttemptKind::PhysicalAmounts,
                    backend,
                    limits,
                )?,
            )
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
