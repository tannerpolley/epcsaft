//! Bounded temperature sources. The caller owns the driver ledger.
use crate::{
    boundary::{boundary_start, correct, refused},
    characteristic::ContinuationOptions,
    compile::CompiledSystem,
    continuation::{declared, rebuild, trace},
    driver::*,
    layout::Coordinate,
    nlp::NlpBackend,
    problem::*,
};
use epcsaft_core::numerical_policy as p;

pub fn source_temperatures(target: &CompiledSystem) -> Vec<f64> {
    let cooling = p::COOLING_RATIO.value;
    let t = target.seed_temperature();
    if target.n_feed().len() == 1 {
        return [cooling, 1. / cooling, 1.25, 1.5].map(|v| t * v).to_vec();
    }
    let reactive = !target.inputs().reactions.is_empty();
    let count = if reactive {
        2
    } else {
        p::EQUILIBRIUM_RECOVERY_SOURCES.value as usize
    };
    (0..count)
        .map(|i| t * cooling.powf(i as f64 + if reactive { -0.5 } else { 1. }))
        .collect()
}
pub fn source_recovery(
    c: &CompiledSystem,
    _failed: &EquilibriumResult,
    b: &mut dyn NlpBackend,
    w: &mut DriverLimits,
) -> Result<Option<EquilibriumResult>> {
    recover_from_source(b, c, w)
}
pub fn recover_from_source(
    b: &mut dyn NlpBackend,
    target: &CompiledSystem,
    w: &mut DriverLimits,
) -> Result<Option<EquilibriumResult>> {
    if let Some(d) = &w.first_defect {
        return Err(DeclaredError::DriverDefect(d.clone()));
    }
    let before = w.consumed;
    let a = declared(target);
    require(
        target.condition().is_none() && a.loading.is_none(),
        "unsupported temperature source",
    )?;
    let mut phases = target.topology().phases().to_vec();
    for phase in &mut phases {
        phase.composition_guess.clear();
        phase.packing_guess = None;
    }
    let topology = crate::declared::DeclaredTopology::new(phases.remove(0), phases)?;
    let mut attempts = vec![];
    let mut last = None;
    let mut first = None;
    for t in source_temperatures(target) {
        if w.exhausted() {
            break;
        }
        let mut source = a.clone();
        source.specification.temperature = Intensive::Fixed(t);
        if a.specification.temperature.is_free() || a.specification.pressure.is_free() {
            // The pressure at a temperature source is an unknown. A
            // declared target guess can put the vapor on a dense root.
            source.specification.pressure = Intensive::Free(None);
        }
        let candidate = (|| {
            let c = crate::compile::compile_declared(
                target.model(),
                &crate::declared::DeclaredProblem::new(topology.clone(), source)?,
            )?;
            let mut start = boundary_start(&c)?;
            start.origin = SolveOrigin::Recovery;
            if two_density::eligible(&c) {
                two_density::run(&c, &start, false, w)
            } else {
                correct(b, &c, &start, w)
            }
        })();
        let mut r = match candidate {
            Ok(v) => v,
            Err(e @ DeclaredError::DriverDefect(_)) => return Err(e),
            Err(e @ DeclaredError::Budget(_)) => return Err(e),
            Err(e) => {
                first.get_or_insert(e);
                continue;
            }
        };
        attempts.append(&mut r.attempts);
        if !r.success {
            if first.is_none() {
                first = r.failure.clone()
            }
            last = Some(r);
            continue;
        }
        if a.specification.temperature.is_free() {
            let at = r.state.as_ref().unwrap();
            let mut inputs = a.clone();
            inputs.specification.pressure = Intensive::Fixed(at.pressure);
            let changed = rebuild(target, target.model(), inputs)?;
            let mut y = at.point.clone();
            y[changed.layout().column(Coordinate::Temperature).unwrap()] = at.temperature;
            let mut mapped = correct(b, &changed, &StartPoint::coordinates(y), w)?;
            attempts.append(&mut mapped.attempts);
            if !mapped.success {
                last = Some(mapped);
                break;
            }
            let next = mapped.state.as_ref().unwrap();
            let mut drift = (next.temperature / at.temperature - 1.).abs();
            for (x, y) in at.phases.iter().zip(&next.phases) {
                drift = drift
                    .max((x.volume / y.volume - 1.).abs())
                    .max((x.amount - y.amount).abs() / target.feed_total());
                for (v, u) in x.composition.iter().zip(&y.composition) {
                    drift = drift.max((v - u).abs())
                }
            }
            require(
                drift <= a.policy.tolerances.row,
                "temperature source chart drift",
            )?;
            r = mapped;
        }
        if target.n_feed().len() == 1 {
            let start = StartPoint::coordinates(r.coordinates().to_vec());
            let mut endpoint = if two_density::eligible(target) {
                two_density::run(target, &start, false, w)?
            } else {
                continue_compiled(target, &start, b, w)?
            };
            attempts.append(&mut endpoint.attempts);
            let success = endpoint.success;
            last = Some(endpoint);
            if success {
                break;
            }
            continue;
        }
        let options = ContinuationOptions {
            initial_step: 0.05,
            minimum_step: 1e-6,
            max_steps: p::EQUILIBRIUM_RECOVERY_WORK.value as usize,
            max_retries_per_step: 10,
            ..Default::default()
        };
        let mut path = trace(b, r, target, &[], options, w)?;
        for step in path.states.iter_mut().chain(&mut path.rejected) {
            attempts.append(&mut step.attempts)
        }
        if path.success() {
            last = path.states.pop()
        } else {
            let mut failed = path.rejected.pop().or_else(|| path.states.pop()).unwrap();
            failed.success = false;
            failed.failure = Some(path.failure.unwrap_or_else(|| refused(path.stop)));
            last = Some(failed)
        }
        break;
    }
    if let Some(r) = &mut last {
        r.work_consumed = Work {
            attempts: w.consumed.attempts - before.attempts,
            iterations: w.consumed.iterations - before.iterations,
            evaluations: w.consumed.evaluations - before.evaluations,
            hessian_calls: w.consumed.hessian_calls - before.hessian_calls,
        };
        r.attempts = attempts;
        r.first_failure = first.or(r.first_failure.take());
    }
    if last.is_none() && w.exhausted() {
        return Err(DeclaredError::Budget(None));
    }
    Ok(last)
}
