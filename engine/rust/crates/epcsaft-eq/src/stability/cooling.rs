//! Finite liquid trial search from the vapor side of a fixed-pressure dew.
use super::{StabilityOptions, StabilityReport, stability_test, trials};
use crate::{
    compile::{CompiledSystem, compile_declared, refresh_compiled},
    declared::{DeclaredProblem, DeclaredTopology},
    driver::*,
    nlp::{NlpBackend, Status},
    problem::*,
};
use epcsaft_props::density::{DensityBranch, DensitySide};

// Native cooling_onset schedule (phase_stability.cpp).
const HEATING_SAMPLES: usize = 16;
const COOLING_SAMPLES: usize = 64;
const HEATING_FACTOR: f64 = 1.01;
const COOLING_INCREMENT: f64 = 0.005;
const BRACKET_SLACK: f64 = 1e-10;

fn unavailable(message: impl Into<String>) -> DeclaredError {
    DeclaredError::RefusedOperation {
        operation: RefusedOperation::CentralSolve,
        detail: message.into(),
    }
}
struct Search<'a> {
    c: &'a CompiledSystem,
    template: CompiledSystem,
    options: StabilityOptions,
    reports: Vec<StabilityReport>,
    composition: Vec<f64>,
    work: Work,
}
impl Search<'_> {
    fn sample(&mut self, b: &mut dyn NlpBackend, t: f64) -> Result<f64> {
        let c = self.c;
        let root = trials::counted_root(
            trials::model(c)?,
            t,
            c.seed_pressure(),
            c.feed_composition(),
            PhaseKind::Vapor,
            &mut self.work.evaluations,
        )?;
        let mut a = self.template.inputs().clone();
        a.specification.temperature = Intensive::Fixed(t);
        let reference = refresh_compiled(
            &self.template,
            &DeclaredProblem::new(self.template.topology().clone(), a)?,
        )?;
        let mut ledger = DriverLimits::new(&reference.inputs().limits);
        ledger.remaining.iterations = ledger
            .remaining
            .iterations
            .min(epcsaft_core::numerical_policy::EQUILIBRIUM_MAX_ITERATIONS.value as usize);
        let central = try_solve_compiled(&reference, &StartPoint::default(), b, &mut ledger);
        self.work.add(ledger.consumed);
        let central = central?;
        if !central.success
            || (root.stable_root_count.unwrap_or_default() < 2
                && !(root.density_loop.outer(DensityBranch::Vapor).is_some()
                    && root.density_side() == DensitySide::Vapor))
        {
            let why = central
                .failure
                .as_ref()
                .map(description)
                .unwrap_or_else(|| "sole density root not below a negative-slope sample".into());
            return Err(unavailable(format!("vapor reference unavailable: {why}")));
        }
        let mut trials = DriverLimits::default();
        let report = stability_test(b, &reference, &central, &self.options, &mut trials);
        self.work.add(trials.consumed);
        self.reports.push(report?);
        let report = self.reports.last().unwrap();
        if !report.completed || report.trials.is_empty() {
            return Err(unavailable(format!(
                "incomplete liquid trial family: {}",
                report.message
            )));
        }
        let mut best = f64::INFINITY;
        for trial in &report.trials {
            let Some(&distance) = trial.quantities.get("tpd_over_rt").filter(|x| {
                x.is_finite() && trial.quantities.get("optimizer_success") == Some(&1.)
            }) else {
                return Err(unavailable(format!(
                    "liquid trial unavailable: {}",
                    trial.message
                )));
            };
            if distance < best {
                best = distance;
                self.composition.clone_from(&trial.composition)
            }
        }
        Ok(best)
    }
    fn competing(&mut self, b: &mut dyn NlpBackend, t: f64) -> Result<bool> {
        self.sample(b, t)?;
        Ok(self.reports.last().unwrap().descent() == StabilityDescent::ResolvedDescent)
    }
    fn recover(
        &mut self,
        b: &mut dyn NlpBackend,
        initial: &EquilibriumResult,
        l: usize,
    ) -> Result<Option<EquilibriumResult>> {
        if initial.success && !self.competing(b, initial.state.as_ref().unwrap().temperature)? {
            return Ok(None);
        }
        let mut upper = self.c.seed_temperature();
        for step in 1..=HEATING_SAMPLES {
            if self.sample(b, upper)? > 0. {
                break;
            }
            if step == HEATING_SAMPLES {
                return Err(unavailable(
                    "no vapor-side upper bound in 16 heating samples",
                ));
            }
            upper *= HEATING_FACTOR;
        }
        let increment = COOLING_INCREMENT * upper;
        let mut lower = upper - increment;
        for step in 1..=COOLING_SAMPLES {
            if self.sample(b, lower)? <= 0. {
                break;
            }
            if step == COOLING_SAMPLES {
                return Err(unavailable("no cooling onset in 64 downward samples"));
            }
            upper = lower;
            lower = upper - increment;
        }
        let mut boundary = self.c.inputs().clone();
        boundary.specification.temperature = Intensive::Free(Some(0.5 * (upper + lower)));
        let mut phases = self.c.phases().to_vec();
        phases[l].composition_guess.clone_from(&self.composition);
        phases[1 - l].composition_guess = self.c.feed_composition().to_vec();
        let problem =
            DeclaredProblem::new(DeclaredTopology::new(phases.remove(0), phases)?, boundary)?;
        let compiled = compile_declared(self.c.model(), &problem)?;
        let mut attempt = solve_equilibrium_starts(
            b,
            &compiled,
            &[EquilibriumStart::default()],
            &Default::default(),
        )?;
        let recovered = attempt.results[0]
            .take()
            .ok_or_else(|| unavailable(attempt.causes[0].clone()))?;
        self.work.add(recovered.work_consumed);
        if !recovered.success {
            return Err(unavailable(format!(
                "boundary corrector unavailable: {}",
                attempt.causes[0]
            )));
        }
        let t = recovered.state.as_ref().unwrap().temperature;
        if t < lower - BRACKET_SLACK * upper || t > upper + BRACKET_SLACK * upper {
            return Err(unavailable("boundary corrector left cooling-onset bracket"));
        }
        if self.competing(b, t)? {
            return Err(unavailable("competing liquid descent at corrected dew"));
        }
        Ok(Some(recovered))
    }
}
impl Work {
    fn add(&mut self, w: Self) {
        self.attempts += w.attempts;
        self.iterations += w.iterations;
        self.evaluations += w.evaluations;
        self.hessian_calls += w.hessian_calls;
    }
}
pub fn cooling_onset(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
) -> Result<(EquilibriumResult, Vec<StabilityReport>)> {
    let m = c
        .model()
        .helmholtz()
        .ok_or_else(|| DeclaredError::InvalidInput("ideal cooling onset unavailable".into()))?;
    require(
        !m.parameters().fixed.ideal_gas,
        "ideal-gas cooling onset is deferred",
    )?;
    let a = c.inputs();
    let spec = &a.specification;
    require(
        a.reactions.is_empty()
            && a.species.iter().all(|s| s.charge == 0)
            && c.condition().is_none()
            && !spec
                .targets
                .iter()
                .any(|(k, _)| matches!(k, TargetKind::Enthalpy | TargetKind::Entropy))
            && spec.temperature.is_free()
            && !spec.pressure.is_free()
            && c.phases().len() == 2
            && c.feed_composition().len() >= 2,
        "cooling onset requires a neutral fixed-pressure dew declaration",
    )?;
    let l = usize::from(c.phases()[0].kind != PhaseKind::Liquid);
    let (liquid, vapor) = (&c.phases()[l], &c.phases()[1 - l]);
    require(
        liquid.kind == PhaseKind::Liquid
            && vapor.kind == PhaseKind::Vapor
            && liquid.amount == AmountKind::Pinned(0.)
            && vapor.amount == AmountKind::Free
            && c.phases().iter().all(|p| {
                p.composition_guess.is_empty()
                    && p.packing_guess.is_none()
                    && p.support.len() == c.feed_composition().len()
            })
            && c.feed_composition().iter().copied().all(positive),
        "cooling onset requires full supports and generated phase starts",
    )?;
    let mut first = solve_compiled_with_recovery(
        c,
        &StartPoint::default(),
        b,
        &mut DriverLimits::new(&a.limits),
        Some(&mut crate::source::source_recovery),
    )?;
    if !(first.success
        || first.unstable
        || first.topology_event == TopologyEvent::None
            && first
                .optimizer_outcome
                .as_ref()
                .is_some_and(|o| o.status == Status::InfeasibleProblemDetected))
    {
        if matches!(first.failure, Some(DeclaredError::Budget(_)))
            && first.topology_event == TopologyEvent::None
        {
            match trials::counted_root(
                m,
                c.seed_temperature(),
                c.seed_pressure(),
                c.feed_composition(),
                PhaseKind::Vapor,
                &mut first.work_consumed.evaluations,
            ) {
                Ok(root) => {
                    if let Some(cause) = root.density_loop.density_reference_refusal(
                        root.branch,
                        root.molar_density,
                        DensityBranch::Vapor,
                    ) {
                        first.failure = Some(unavailable(format!(
                            "work budget exhausted; vapor reference at the temperature seed: {cause}"
                        )))
                    }
                }
                Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
                Err(e) => {
                    first.first_failure.get_or_insert(e);
                }
            }
        }
        return Ok((first, vec![]));
    }
    let mut reference = a.clone();
    reference.specification.temperature = Intensive::Fixed(c.seed_temperature());
    let problem = DeclaredProblem::new(DeclaredTopology::new(vapor.clone(), vec![])?, reference)?;
    let mut search = Search {
        c,
        template: compile_declared(c.model(), &problem)?,
        options: StabilityOptions {
            trials: Some(vec![liquid.clone()]),
            trial_budget: Some(a.species.len() + 1),
            ..Default::default()
        },
        reports: vec![],
        composition: vec![],
        work: first.work_consumed,
    };
    let mut chosen = match search.recover(b, &first, l) {
        Ok(Some(r)) => r,
        Ok(None) => first,
        Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
        Err(e) => {
            let base = first
                .failure
                .as_ref()
                .map(description)
                .unwrap_or_else(|| "ordinary dew unconfirmed".into());
            first.success = false;
            first.failure = Some(unavailable(format!(
                "{base}; cooling onset refused: {}",
                description(&e)
            )));
            first
        }
    };
    chosen.work_consumed = search.work;
    Ok((chosen, search.reports))
}
