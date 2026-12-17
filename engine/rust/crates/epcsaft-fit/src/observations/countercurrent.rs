//! Two-liquid countercurrent extraction cascade observations and implicit link sensitivities.

use super::*;
use crate::linear::{FullPivotLu, Matrix};
use epcsaft_core::{
    convergence::{Stop, WorkLimit, classify},
    linear_error::{backward_error, compensated_defect},
    numerical_policy as policy,
};
use epcsaft_eq::declared::{
    AmountKind, FeedKind, PhaseKind, SolvedStateActionDirection as Direction,
    SolvedStateObservableKind as Kind,
};

/// Declared two-liquid countercurrent cascade.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Countercurrent {
    pub stages: Vec<DeclaredProblem>,
    pub fixed_feeds: Vec<Vec<f64>>,
    pub aqueous_transfer: Vec<Vec<f64>>,
    pub organic_transfer: Vec<Vec<f64>>,
    pub volume_m3: f64,
    pub link_tolerance: f64,
    pub max_sweeps: usize,
}

pub(super) fn validate(r: &Observation, m: &HelmholtzModel) -> Outcome<()> {
    let c = r.countercurrent.as_ref().ok_or(Status::InadmissibleTrial)?;
    let n = m.parameters().component_count();
    let finite = |x: &Vec<f64>| x.len() == n && x.iter().all(|v| v.is_finite());
    require(
        !c.stages.is_empty()
            && c.fixed_feeds.len() == c.stages.len()
            && c.fixed_feeds.iter().all(finite)
            && positive(c.volume_m3)
            && positive(c.link_tolerance)
            && c.max_sweeps > 0,
    )?;
    for transfer in [&c.aqueous_transfer, &c.organic_transfer] {
        require(transfer.len() == n && transfer.iter().all(finite))?;
        for col in transfer {
            let charge = col
                .iter()
                .zip(&m.parameters().fixed.charge_number)
                .map(|(v, z)| v * f64::from(*z))
                .sum::<f64>();
            let magnitude = col.iter().map(|x| x.abs()).sum::<f64>();
            require(
                magnitude.is_finite()
                    && charge.abs() <= policy::COMPOSITION_SUM_TOLERANCE.value * magnitude,
            )?;
        }
    }
    for p in &c.stages {
        let a = p.inputs();
        let s = &a.specification;
        let phases = p.topology().phases();
        require(
            a.species.len() == n
                && a.feed.kind == FeedKind::Amounts
                && a.loading.is_none()
                && a.solids.is_empty()
                && a.prescribed_liquid_composition.is_none()
                && !s.temperature.is_free()
                && !s.pressure.is_free()
                && s.targets.is_empty()
                && phases.len() == 2
                && phases.iter().all(|v| {
                    v.kind == PhaseKind::Liquid
                        && v.amount == AmountKind::Free
                        && !v.composition_guess.is_empty()
                }),
        )?;
    }
    require(
        r.species.len() == 1
            && c.stages.last().unwrap().topology().phases()[0]
                .support
                .contains(&r.species[0]),
    )
}
impl Countercurrent {
    fn links(&self, i: usize, mut visit: impl FnMut(usize, usize, usize, &[f64])) {
        let mut stream = |from: usize, phase: usize, map: &[Vec<f64>]| {
            for &j in &self.stages[from].topology().phases()[phase].support {
                visit(from, phase, j, &map[j]);
            }
        };
        if i > 0 {
            stream(i - 1, 0, &self.aqueous_transfer)
        }
        if i + 1 < self.stages.len() {
            stream(i + 1, 1, &self.organic_transfer)
        }
    }
    fn feed(&self, i: usize, centers: &[Prediction]) -> Vec<f64> {
        let mut feed = self.fixed_feeds[i].clone();
        self.links(i, |from, phase, j, col| {
            let amount = amount(&centers[from], phase, j);
            for (v, w) in feed.iter_mut().zip(col) {
                *v += w * amount;
            }
        });
        feed
    }
}
fn amount(p: &Prediction, phase: usize, j: usize) -> f64 {
    let v = &p.solved.as_ref().unwrap().state().unwrap().phases[phase];
    v.amount * v.composition[j]
}
pub(super) fn predict(
    m: &HelmholtzModel,
    r: &Observation,
    o: &PredictOptions<'_>,
    work: &mut DriverLimits,
) -> Prediction {
    let c = r.countercurrent.as_ref().unwrap();
    let count = c.stages.len();
    let mut out = Prediction::default();
    let mut systems = vec![];
    if let Some(prior) = o.previous.filter(|p| {
        p.status == Status::Available
            && p.stages.len() == count
            && p.source
                .as_ref()
                .is_some_and(|a| a.countercurrent.as_ref() == Some(c))
    }) {
        out.stages.clone_from(&prior.stages);
    }
    let cold = out.stages.is_empty() && count > 1;
    out.stages.resize_with(count, Prediction::default);
    let mut tol = policy::COUNTERCURRENT_LINK_TOLERANCE;
    tol.value = c.link_tolerance;
    for sweep in usize::from(!cold)..=c.max_sweeps {
        for i in 0..count {
            let p = &c.stages[i];
            let mut inputs = p.inputs().clone();
            if sweep > 0 {
                inputs.feed.values = c.feed(i, &out.stages);
            }
            let mut stage = match DeclaredProblem::new(p.topology().clone(), inputs) {
                Ok(problem) => solved::solve(
                    m,
                    &Observation {
                        kind: PhaseDensity,
                        problem: Some(problem),
                        ..Default::default()
                    },
                    &PredictOptions {
                        previous: out.stages[i].solved.as_ref().map(|_| &out.stages[i]),
                        ..Default::default()
                    },
                    work,
                    &mut systems,
                ),
                Err(e) => {
                    let mut p = refusal(r, Status::InadmissibleTrial);
                    p.message = format!("{e:?}");
                    p
                }
            };
            if stage.status == Status::Available
                && stage
                    .solved
                    .as_ref()
                    .unwrap()
                    .state()
                    .unwrap()
                    .phases
                    .iter()
                    .any(|v| !positive(v.amount))
            {
                stage.fail(Status::TopologyEvent, "nonpositive phase amount")
            }
            if out.first_numerical_failure.is_none() {
                out.first_numerical_failure
                    .clone_from(&stage.first_numerical_failure)
            }
            if stage.status != Status::Available {
                out.fail(
                    stage.status,
                    format!("countercurrent stage {}: {}", i + 1, stage.message),
                );
                out.refused_operation = Some(RefusedOperation::CentralSolve);
                out.refusal_convergence
                    .clone_from(&stage.refusal_convergence);
                out.stages[i] = stage;
                return out;
            }
            out.stages[i] = stage;
        }
        if sweep == 0 {
            continue;
        }
        let (mut worst, mut residual) = (0, 0.);
        for i in 0..count {
            let inlet = &out.stages[i]
                .compiled
                .as_ref()
                .unwrap()
                .problem()
                .inputs()
                .feed
                .values;
            for (x, y) in c.feed(i, &out.stages).iter().zip(inlet) {
                let delta = (x - y).abs();
                if !delta.is_finite() || delta > residual {
                    residual = if delta.is_finite() {
                        delta
                    } else {
                        f64::INFINITY
                    };
                    worst = i;
                }
            }
        }
        let stop = classify(
            residual,
            &tol,
            None,
            None,
            sweep == c.max_sweeps,
            None,
            false,
        );
        let mut closure = Convergence {
            criterion: Some(tol),
            iterations: sweep,
            residual,
            stop,
            ..Default::default()
        };
        if stop == Stop::Converged {
            out.convergence = Some(closure);
            out.requested_tolerance_met = Some(true);
            out.finish(
                r,
                Ok(amount(&out.stages[count - 1], 0, r.species[0]) / c.volume_m3),
            );
            return out;
        }
        if sweep == c.max_sweeps || stop == Stop::Nonfinite {
            closure.cause = format!(
                "countercurrent stage {}: feed link discrepancy {residual} mol exceeds {} mol",
                worst + 1,
                c.link_tolerance
            );
            if stop == Stop::BudgetExhausted {
                closure.limit = WorkLimit::Iterations
            }
            out.fail(Status::CentralSolveUnavailable, closure.cause.clone());
            out.refused_operation = Some(RefusedOperation::CentralSolve);
            out.requested_tolerance_met = Some(false);
            out.convergence = Some(closure.clone());
            out.refusal_convergence = Some(closure.clone());
            out.first_numerical_failure.get_or_insert(closure);
            return out;
        }
    }
    unreachable!()
}
fn responses(
    j: &Matrix,
    rhs: &Matrix,
    index: usize,
    volume: f64,
) -> Result<Vec<f64>, Box<Convergence>> {
    const FORWARD_FACTOR: f64 = 2.;
    let n = j.rows();
    let fail = |stop: Stop, cause: &str| {
        Box::new(Convergence {
            stop,
            cause: cause.into(),
            ..Default::default()
        })
    };
    let singular = || fail(Stop::Singular, "rank-deficient linking Jacobian");
    let lu = FullPivotLu::factor(j, f64::EPSILON * n as f64)
        .map_err(|_| fail(Stop::Nonfinite, "nonfinite linking Jacobian"))?;
    if lu.rank < n {
        return Err(singular());
    }
    let norm = j
        .values()
        .chunks(n)
        .map(|a| a.iter().map(|v| v.abs()).sum::<f64>())
        .fold(0., f64::max);
    let mut inverse = vec![0.; n];
    for i in 0..n {
        let mut e = vec![0.; n];
        e[i] = 1.;
        for (sum, v) in inverse
            .iter_mut()
            .zip(lu.solve(&e).map_err(|_| singular())?)
        {
            *sum += v.abs()
        }
    }
    let condition = norm * inverse.into_iter().fold(0., f64::max);
    let max = |x: &[f64]| x.iter().map(|v| v.abs()).fold(0., f64::max);
    let mut out = vec![];
    for k in 0..rhs.cols() {
        let b: Vec<_> = (0..n).map(|i| rhs[(i, k)]).collect();
        let x = lu.solve(&b).map_err(|_| singular())?;
        let mut defect = vec![0.; n];
        compensated_defect(j.values(), &x, &b, &mut defect)
            .map_err(|_| fail(Stop::Nonfinite, "nonfinite linking defect"))?;
        let error = backward_error(max(&defect), norm, max(&x), max(&b));
        if !(x.iter().all(|v| v.is_finite())
            && error <= policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value
            && FORWARD_FACTOR * condition * error <= policy::EQUILIBRIUM_ACTION_FORWARD_ERROR.value)
        {
            return Err(Box::new(Convergence {
                backward_error: Some(error),
                amplification: Some(condition),
                ..*fail(
                    Stop::Stalled,
                    "linking action exceeds linear solve tolerance",
                )
            }));
        }
        let v = x[index] / volume;
        if !v.is_finite() {
            return Err(fail(
                Stop::Nonfinite,
                "nonfinite terminal concentration action",
            ));
        }
        out.push(v)
    }
    Ok(out)
}
pub(super) fn gradient(
    m: &HelmholtzModel,
    r: &Observation,
    p: &Prediction,
    axes: &actions::Axes<'_>,
) -> PredictionGradient {
    let c = r.countercurrent.as_ref().unwrap();
    let n = m.parameters().component_count();
    let count = c.stages.len();
    let mut g = actions::failed(p, Status::Available);
    if !axes.inputs.is_empty() || p.stages.len() != count {
        return actions::failed(p, Status::ActionUnavailable);
    }
    let width = axes.width();
    if width == 0 {
        return g;
    }
    let at = |i: usize, phase: usize, j: usize| (2 * i + phase) * n + j;
    let size = at(count, 0, 0);
    let mut jac = Matrix::identity(size);
    let mut rhs = Matrix::zeros(size, width);
    for (i, stage) in p.stages.iter().enumerate() {
        let compiled = stage.compiled.as_ref().unwrap();
        let mut dirs = axes.directions(compiled.problem());
        let mut links = vec![];
        c.links(i, |from, phase, j, col| {
            if col.iter().any(|v| *v != 0.) {
                dirs.push(Direction {
                    feed_amounts_mol: col.to_vec(),
                    ..Default::default()
                });
                links.push(at(from, phase, j))
            }
        });
        let mut obs = vec![];
        for (phase, v) in compiled.phases().iter().enumerate() {
            for &j in &v.support {
                obs.push(solved::selector(Kind::PhaseComponentAmount, phase, j))
            }
        }
        let Ok(values) = solved::columns(stage.solved.as_ref().unwrap(), &obs, &dirs) else {
            return actions::failed(p, Status::ActionUnavailable);
        };
        for (k, batch) in values.chunks(obs.len()).enumerate() {
            for v in batch {
                let Ok(d) = solved::action(v) else {
                    g.status = Status::ActionUnavailable;
                    g.message = format!("countercurrent stage {} action: {:?}", i + 1, v.status);
                    return g;
                };
                let row = at(i, v.observable.phase, v.observable.component);
                if k < width {
                    rhs[(row, k)] = d
                } else {
                    jac[(row, links[k - width])] -= d
                }
            }
        }
    }
    // s = S(b + M s, q), so (I - S_f M) ds = S_q dq at the converged links.
    match responses(&jac, &rhs, at(count - 1, 0, r.species[0]), c.volume_m3) {
        Ok(v) => g.value = v,
        Err(e) => {
            g.status = Status::ActionUnavailable;
            g.message = e.cause.clone();
            g.refusal_convergence = Some(*e)
        }
    }
    g
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn singular_feedback_has_no_unique_terminal_action() {
        let jac = Matrix::new(2, 2, vec![1., -1., -1., 1.]).unwrap();
        let e = responses(&jac, &Matrix::identity(2), 1, 1.).unwrap_err();
        assert_eq!(e.stop, Stop::Singular);
    }
}
