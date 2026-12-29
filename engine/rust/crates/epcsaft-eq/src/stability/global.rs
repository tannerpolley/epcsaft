//! Finite pole-deflated restarts. Deflation supplies starts only. The
//! original objective and the conserving split own all reported witnesses.
use super::{grid, trials::*};
use crate::{
    compile::CompiledSystem,
    driver::{DriverLimits, EquilibriumResult, Work},
    nlp::NlpBackend,
    problem::*,
};
use epcsaft_core::numerical_policy::{EQUILIBRIUM_MAX_ITERATIONS, EQUILIBRIUM_ROW_RESIDUAL};

/// Limits on additional work after the ordinary Full bank. Each escape
/// evaluation and original minimizer iteration charges the shared limits.
pub struct GlobalStabilityOptions {
    pub full: StabilityOptions,
    pub restarts: usize,
    pub iterations: usize,
    pub evaluations: usize,
}
#[derive(Debug)]
pub struct GlobalStabilityReport {
    /// The raw Full evidence is preserved, including unresolved trials.
    pub full: StabilityReport,
    pub(super) optimizers: TrialSolves,
    pub additional_witnesses: Vec<StabilityTrial>,
    pub restarts: usize,
    pub iterations: usize,
    pub evaluations: usize,
    pub unresolved: usize,
    pub exhausted: bool,
}

impl GlobalStabilityReport {
    pub fn additional_witness_optimizer(&self, witness: usize) -> Option<&EquilibriumResult> {
        self.optimizers.get(witness)
    }

    fn push_witness(&mut self, trial: StabilityTrial, optimizer: Option<EquilibriumResult>) {
        if let Some(solve) = optimizer {
            self.optimizers
                .insert(self.additional_witnesses.len(), solve);
        }
        self.additional_witnesses.push(trial);
    }
}

fn stationary(t: &StabilityTrial) -> bool {
    t.quantities.get("optimizer_success") == Some(&1.)
        && t.quantities
            .get("reconstructed_stationarity_residual")
            .is_some_and(|&v| v <= EQUILIBRIUM_ROW_RESIDUAL.value)
        && t.quantities.contains_key("tpd_over_rt")
        && t.quantities.contains_key("volume_m3_per_mol")
}

// Other stalled driver endpoints (including ionic and reacting trials)
// remain ineligible even when they carry local finite-split evidence.
fn retained_descent(t: &StabilityTrial) -> bool {
    retained(t) && t.resolved_descent && t.quantities["tpd_over_rt"] < 0.
}

pub fn stability_test_global(
    backend: &mut dyn NlpBackend,
    c: &CompiledSystem,
    result: &EquilibriumResult,
    options: &GlobalStabilityOptions,
    work: &mut DriverLimits,
) -> Result<GlobalStabilityReport> {
    require(
        options.full.mode == StabilitySearchMode::Full && options.full.grid.is_none(),
        "global search requires Full starts",
    )?;
    let full = stability_test(backend, c, result, &options.full, work)?;
    let closed;
    let (c, result) = if c.topology().titrants().is_empty() {
        (c, result)
    } else {
        closed = result.closed_inventory()?;
        (&closed.compiled, &closed)
    };
    let z = &model(c)?.parameters().fixed.charge_number;
    let mut report = GlobalStabilityReport {
        full,
        optimizers: TrialSolves::default(),
        additional_witnesses: vec![],
        restarts: 0,
        iterations: 0,
        evaluations: 0,
        unresolved: 0,
        exhausted: false,
    };
    let mut poles = Vec::<StabilityTrial>::new();
    for trial in report.full.trials.iter().filter(|t| stationary(t)) {
        if !poles.iter().any(|p| coincident(p, trial)) {
            poles.push(trial.clone());
        }
    }
    let mut best = poles
        .iter()
        .map(|t| t.quantities["tpd_over_rt"])
        .fold(0., f64::min);
    let mut at = 0;
    while at < poles.len() {
        let pole = poles[at].clone();
        at += 1;
        let phase = &pole.phase;
        let targets = grid::vertices(z, &phase.support).map_err(invalid)?;
        if targets.len() < 2 {
            continue;
        }
        for target in targets {
            if report.restarts >= options.restarts || work.exhausted() {
                report.exhausted = true;
                return Ok(report);
            }
            report.restarts += 1;
            // Search a ray toward each charge-neutral simplex vertex.
            // A fourth-order pole survives a quadratic stationary zero.
            // Compare log((TPD-best)/product_j ||x-x_j||⁴) to avoid
            // overflow at a pole. Only downhill deflated steps advance.
            let mut previous = f64::INFINITY;
            let mut fraction: f64 = 1. / 16.;
            let mut escaped = None;
            while fraction < 1. {
                if report.iterations >= options.iterations
                    || report.evaluations >= options.evaluations
                    || work.exhausted()
                {
                    report.exhausted = true;
                    return Ok(report);
                }
                let mut x: Vec<_> = pole
                    .composition
                    .iter()
                    .map(|v| v * (1. - fraction))
                    .collect();
                let left = target.left as f64 / target.denominator as f64;
                x[target.i] += fraction * left;
                x[target.j] += fraction * (1. - left);
                let mut candidate = phase.clone();
                candidate.composition_guess = x;
                candidate.packing_guess = None;
                let bank = StabilityOptions {
                    mode: StabilitySearchMode::Supplied,
                    trials: Some(vec![candidate]),
                    standard_uncertainty_over_rt: options.full.standard_uncertainty_over_rt.clone(),
                    ..Default::default()
                };
                let sample = stability_test(backend, c, result, &bank, work)?;
                work.charge(Work {
                    iterations: 1,
                    evaluations: 1,
                    ..Default::default()
                });
                report.iterations += 1;
                report.evaluations += 1;
                if !sample.supplied_available(1) {
                    break;
                }
                let point = &sample.trials[0];
                let tpd = point.quantities["tpd_over_rt"];
                if tpd <= best {
                    escaped = Some(point.composition.clone());
                    break;
                }
                let mut value = (tpd - best).ln();
                for known in poles
                    .iter()
                    .filter(|v| v.phase.kind == phase.kind && v.phase.support == phase.support)
                {
                    let distance = point
                        .composition
                        .iter()
                        .zip(&known.composition)
                        .map(|(u, v)| (u - v).powi(2))
                        .sum::<f64>();
                    value -= 2. * distance.ln();
                }
                if !value.is_finite() || value >= previous {
                    break;
                }
                previous = value;
                // Double the distance from the pole, then halve the
                // remaining distance to the vertex on each step.
                fraction = (2. * fraction).min(fraction.midpoint(1.));
            }
            let Some(seed) = escaped else {
                report.unresolved += 1;
                continue;
            };
            // The neutral minimizer charges at return. Reserve its fixed
            // worst case before calling it. Cap the shared driver as well,
            // including any fallback after a failed original trial.
            let cap = EQUILIBRIUM_MAX_ITERATIONS.value as usize;
            let remaining = work.remaining;
            let iterations = (options.iterations - report.iterations).min(remaining.iterations);
            let evaluations = (options.evaluations - report.evaluations).min(remaining.evaluations);
            if iterations < cap
                || evaluations < 2 * cap + 1
                || remaining.hessian_calls < cap
                || work.expired()
            {
                report.exhausted = true;
                return Ok(report);
            }
            work.remaining.iterations = iterations;
            work.remaining.evaluations = evaluations;
            let before = work.consumed;
            // The existing removed-phase seam schedules the supplied start
            // first. Run exactly this one original optimization and split.
            let bank = StabilityOptions {
                trials: Some(vec![phase.clone()]),
                trial_budget: Some(1),
                ..options.full.clone()
            };
            let restarted = run(
                backend,
                c,
                result,
                &bank,
                work,
                Some(&[(phase.clone(), seed)]),
                None,
            );
            let exhausted = work.exhausted();
            let used_iterations = work.consumed.iterations - before.iterations;
            let used_evaluations = work.consumed.evaluations - before.evaluations;
            work.remaining.iterations += remaining.iterations - iterations;
            work.remaining.evaluations += remaining.evaluations - evaluations;
            report.iterations += used_iterations;
            report.evaluations += used_evaluations;
            let mut restarted = restarted?;
            let optimizer = restarted.optimizers.take(0);
            match restarted.trials.into_iter().next() {
                Some(mut trial) if stationary(&trial) => {
                    best = best.min(trial.quantities["tpd_over_rt"]);
                    if !poles.iter().any(|p| coincident(p, &trial)) {
                        trial.seed = "pole-deflated".into();
                        poles.push(trial.clone());
                        if trial.resolved_descent && trial.quantities["tpd_over_rt"] < 0. {
                            report.push_witness(trial, optimizer);
                        }
                    }
                }
                other => {
                    report.unresolved += 1;
                    if let Some(mut trial) = other.filter(retained_descent)
                        && !report
                            .full
                            .witnesses()
                            .chain(&report.additional_witnesses)
                            .any(|w| coincident(w, &trial))
                    {
                        trial.seed = "pole-deflated".into();
                        report.push_witness(trial, optimizer);
                    }
                }
            }
            if exhausted {
                report.exhausted = true;
                return Ok(report);
            }
        }
    }
    Ok(report)
}

#[test]
fn stalled_driver_split_is_not_a_retained_restart() {
    let mut trial = blank(
        phase(PhaseKind::Liquid, vec![0, 1, 2], "L"),
        "removed-phase".into(),
    );
    trial.resolved_descent = true;
    trial.quantities.insert("optimizer_success".into(), 0.);
    trial.quantities.insert("tpd_over_rt".into(), -1.);
    assert!(!stationary(&trial) && !retained_descent(&trial));
}
