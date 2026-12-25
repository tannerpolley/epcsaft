//! Zero-pinned envelope with a moving logarithmic coordinate.
use crate::{
    boundary::{boundary_start, correct, densities, refused},
    characteristic::{ContinuationOptions, ContinuationStop as Stop},
    compile::*,
    continuation::{ContinuationResult, dot, predict, swapped, tangent},
    declared::{DeclaredProblem, DeclaredTopology},
    driver::{DriverLimits, EquilibriumResult, StartPoint},
    layout::{Condition, Coordinate, EnvelopeCoordinate as Axis},
    nlp::NlpBackend,
    problem::*,
    rows::{self, PhasePoint},
};
use epcsaft_core::numerical_policy::DENSITY_ANCHOR_LOG_WINDOW;
const WINDOW: f64 = DENSITY_ANCHOR_LOG_WINDOW.value;
type Pair = [f64; 2];
fn pin(c: &CompiledSystem) -> usize {
    usize::from(c.phases()[0].amount == AmountKind::Free)
}
fn chart(c: &CompiledSystem, at: &PhasePoint, d: &[f64]) -> Result<Vec<Pair>> {
    let s = rows::evaluate_row_series(
        c,
        at,
        &[at.point.clone(), d.to_vec()],
        &vec![0.; rows::control_width(c)],
    )?;
    if let Some((_, e)) = s.unavailable {
        return Err(e);
    }
    let mut chart = vec![
        [at.temperature.ln(), s.temperature[1] / at.temperature],
        [at.pressure.ln(), s.pressure[1] / at.pressure],
    ];
    for (i, f) in at.phases.iter().enumerate() {
        let total = f.composition.iter().sum::<f64>();
        let dx = s.phase[1][i][2..2 + f.composition.len()]
            .iter()
            .sum::<f64>();
        chart.push([
            (total / f.volume).ln(),
            dx / total - s.phase[1][i][1] / f.volume,
        ])
    }
    let p = pin(c);
    let phases = c.layout().phases();
    for (i, j) in phases[p]
        .composition
        .clone()
        .zip(phases[1 - p].composition.clone())
    {
        chart.push([at.point[i] - at.point[j], d[i] - d[j]])
    }
    Ok(chart)
}
fn hermite(l: f64, r: f64, a: Pair, b: Pair) -> f64 {
    let h = r - l;
    let t = -l / h;
    (2. * t * t * t - 3. * t * t + 1.) * a[0]
        + (t * t * t - 2. * t * t + t) * h * a[1]
        + (-2. * t * t * t + 3. * t * t) * b[0]
        + (t * t * t - t * t) * h * b[1]
}
fn critical(
    b: &mut dyn NlpBackend,
    r: &EquilibriumResult,
    seed: [f64; 3],
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    let c = &r.compiled;
    let at = r.state.as_ref().unwrap();
    let p = pin(c);
    let rho = densities(at);
    let mode_guess = c
        .feed_composition()
        .iter()
        .enumerate()
        .map(|(i, x)| {
            (rho[p] * at.phases[p].composition[i] - rho[1 - p] * at.phases[1 - p].composition[i])
                / x.sqrt()
        })
        .collect();
    let topology = DeclaredTopology::new(c.phases()[1 - p].clone(), vec![])?;
    let mut a = c.inputs().clone();
    a.specification.temperature = Intensive::Free(Some(seed[0].exp()));
    a.specification.pressure = Intensive::Free(Some(seed[1].exp()));
    let cell = compile_special(
        c.model(),
        &topology,
        &a,
        &Condition::Critical {
            density_guess: seed[2].exp(),
            mode_guess,
        },
    )?;
    correct(b, &cell, &boundary_start(&cell)?, w)
}
fn initialize(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    axis: Axis,
    target: f64,
    w: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    let mut a = c.inputs().clone();
    match axis {
        Axis::LogTemperature => a.specification.temperature = Intensive::Fixed(target.exp()),
        Axis::LogPressure => a.specification.pressure = Intensive::Fixed(target.exp()),
        Axis::LogK(_) => return correct(b, c, &boundary_start(c)?, w),
    }
    let fixed = compile_declared(c.model(), &DeclaredProblem::new(c.topology().clone(), a)?)?;
    let start = boundary_start(&fixed)?;
    let coordinate = if axis == Axis::LogTemperature {
        Coordinate::Temperature
    } else {
        Coordinate::Pressure
    };
    let mut y = start.coordinates;
    y.insert(c.layout().column(coordinate).unwrap(), target.exp());
    correct(b, c, &StartPoint::coordinates(y), w)
}
fn condition(c: &CompiledSystem) -> Result<(Axis, f64)> {
    match c.condition() {
        Some(Condition::Envelope { coordinate, target }) => Ok((*coordinate, *target)),
        _ => Err(refused("envelope declaration required")),
    }
}
pub fn trace_envelope(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    o: ContinuationOptions,
    w: &mut DriverLimits,
) -> Result<ContinuationResult> {
    let mut out = ContinuationResult::default();
    trace_envelope_into(b, c, o, w, &mut out)?;
    Ok(out)
}

/// Preserve accepted states even if a subsequent corrector returns an error.
pub fn trace_envelope_into(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    o: ContinuationOptions,
    w: &mut DriverLimits,
    out: &mut ContinuationResult,
) -> Result<()> {
    *out = ContinuationResult::default();
    let (first, q) = condition(c)?;
    let passage_width = 2. * o.envelope_straddle;
    require(
        positive(o.minimum_step)
            && positive(o.envelope_max_log_step)
            && positive(o.envelope_straddle)
            && passage_width <= o.envelope_max_log_step
            && o.max_steps > 0,
        "envelope controls",
    )?;
    let initial = initialize(b, c, first, q, w)?;
    if !initial.success || !initial.clamped_species.is_empty() {
        out.reject(q, Ok(initial))?;
        return Ok(());
    }
    let closure = initial.state.as_ref().unwrap().pressure.ln();
    out.accept(q, initial);
    let mut heading = vec![];
    let mut orientation = vec![];
    let mut passage_tangent = None;
    let mut step = 0.;
    let mut closing = false;
    let mut passed = false;
    let pure = c.n_feed().len() == 1;
    'path: for _ in 0..o.max_steps {
        if w.exhausted() {
            break;
        }
        let r = out.states.last().unwrap();
        let c = &r.compiled;
        let at = r.state.as_ref().unwrap();
        let limit = 4. * WINDOW;
        let rho = densities(at);
        if pure && (rho[0] / rho[1]).ln().abs() <= limit {
            let seed = [
                at.temperature.ln(),
                at.pressure.ln(),
                (rho[0].ln() + rho[1].ln()) / 2.,
            ];
            out.critical_seeds.push(seed);
            let candidate = critical(b, r, seed, w)?;
            out.stop = if candidate.success {
                Stop::CriticalEndpoint
            } else {
                Stop::Stalled
            };
            out.critical_points.push(candidate);
            return Ok(());
        }
        let d = match passage_tangent
            .take()
            .map_or_else(|| tangent(c, at, &[], &orientation), Ok)
        {
            Ok(v) => v,
            Err(e) => {
                out.failure = Some(e);
                out.stop = Stop::SingularJacobian;
                return Ok(());
            }
        };
        let mut z = chart(c, at, &d)?;
        let mut forward = vec![];
        let mut axis = 1;
        for (i, v) in z.iter().enumerate() {
            if !matches!(i, 2 | 3) {
                forward.push(v[1]);
                if !closing && v[1].abs() > z[axis][1].abs() {
                    axis = i
                }
            }
        }
        if dot(&heading, &forward) < 0. {
            for v in &mut forward {
                *v = -*v
            }
        }
        let scale = z[axis][1];
        if scale == 0. {
            out.stop = Stop::SingularJacobian;
            return Ok(());
        }
        let sign = forward[if axis < 2 { axis } else { axis - 2 }].signum();
        let prediction = d.iter().map(|x| x / scale).collect::<Vec<_>>();
        for v in &mut z {
            v[1] /= scale
        }
        let coordinate = match axis {
            0 => Axis::LogTemperature,
            1 => Axis::LogPressure,
            _ => Axis::LogK(c.phases()[0].support[axis - 4]),
        };
        let (accepted, previous) = condition(c)?;
        let from = if accepted == coordinate {
            previous
        } else {
            z[axis][0]
        };
        let gap = z[2][0] - z[3][0];
        let approaching = axis >= 4 && !passed && from * sign < 0.;
        let straddle = approaching && from.abs() <= o.envelope_straddle;
        if step == 0. {
            step = o
                .envelope_max_log_step
                .min(0.9 * WINDOW / z[2][1].abs().max(z[3][1].abs()))
        }
        if pure {
            step = step.min(0.375 * (gap / (z[2][1] - z[3][1])).abs())
        }
        for retry in 0..=o.max_retries_per_step {
            let r = out.states.last().unwrap();
            let c = &r.compiled;
            let at = r.state.as_ref().unwrap();
            let mut to = if closing {
                closure
            } else if straddle {
                -from
            } else {
                from + sign * step
            };
            if approaching && !straddle && (to.abs() < o.envelope_straddle || to * from <= 0.) {
                to = o.envelope_straddle.copysign(from)
            }
            let mut phases = c.phases().to_vec();
            if straddle {
                for f in &mut phases {
                    f.kind = match f.kind {
                        PhaseKind::Liquid => PhaseKind::Vapor,
                        PhaseKind::Vapor => PhaseKind::Liquid,
                    }
                }
            }
            let topology = DeclaredTopology::new(phases.remove(0), phases)?;
            let next = compile_special(
                c.model(),
                &topology,
                c.inputs(),
                &Condition::Envelope {
                    coordinate,
                    target: to,
                },
            )?;
            let delta = to - from;
            let anchors = z[2..4]
                .iter()
                .map(|v| (v[0] + delta * v[1]).exp())
                .collect();
            let start = predict(at, &prediction, delta, anchors);
            out.attempts += 1;
            let result = correct(b, &next, &start, w);
            if let Ok(candidate) = &result
                && candidate.success
                && candidate.clamped_species.is_empty()
            {
                let point = candidate.state.as_ref().unwrap();
                if swapped(at, point) != straddle {
                    out.reject(to, result)?;
                    out.stop = if straddle {
                        Stop::BranchLost
                    } else {
                        Stop::PhasesCoalesced
                    };
                    out.cause = Some(out.stop);
                    return Ok(());
                }
                if straddle {
                    // The phase labels have switched. Use the tangent in
                    // the new chart for both interpolation and prediction.
                    let direction = tangent(&next, point, &[], &[])?;
                    let other = chart(&next, point, &direction)?;
                    passage_tangent = Some(direction);
                    let value = |i: usize| hermite(from, to, z[i], other[i]);
                    let seed = [value(0), value(1), (value(2) + value(3)) / 2.];
                    out.critical_seeds.push(seed);
                    let critical = critical(b, candidate, seed, w)?;
                    passed = critical.success;
                    out.critical_points.push(critical);
                    if !passed {
                        out.stop = Stop::Stalled;
                        out.accept(to, result.unwrap());
                        return Ok(());
                    }
                }
                let error = densities(point)
                    .iter()
                    .zip(start.anchors)
                    .map(|(rho, a)| (rho / a).ln().abs())
                    .fold(0., f64::max);
                step = o
                    .envelope_max_log_step
                    .min(delta.abs() * 2_f64.min((WINDOW / (2. * error)).sqrt()));
                heading = forward;
                orientation = d;
                let reached = closing;
                closing = passed && (z[1][0] - closure) * (point.pressure.ln() - closure) <= 0.;
                out.accept(to, result.unwrap());
                if reached {
                    out.stop = Stop::ReachedTarget;
                    return Ok(());
                }
                continue 'path;
            }
            let stop = out.reject(to, result)?;
            if straddle
                || closing
                || matches!(
                    stop,
                    Stop::PhaseDisappeared
                        | Stop::Nonfinite
                        | Stop::Infeasible
                        | Stop::BudgetExhausted
                )
            {
                out.stop = stop;
                return Ok(());
            }
            step = delta.abs() / 2.;
            if step < o.minimum_step || retry == o.max_retries_per_step {
                out.stop = if step < o.minimum_step {
                    Stop::StepTooSmall
                } else {
                    Stop::BudgetExhausted
                };
                return Ok(());
            }
            out.retries += 1;
        }
    }
    out.stop = Stop::BudgetExhausted;
    Ok(())
}
