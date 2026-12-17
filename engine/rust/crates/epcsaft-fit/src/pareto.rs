//! Normalized objective sweeps. Anchors use the same bounded least-squares
//! solver as ordinary fits. Only sweep points consume the shared NLP iterations.
use crate::{
    bounds::BoxChart,
    linear::Matrix,
    lm::{self, EvaluationError, LeastSquaresProblem, LmControls, Objective, Termination},
    minimax::{
        ConstrainedFit, Controls, Evaluation, Formulation, Model, Rows, SharedModel, Solution,
        evaluate, positive, require,
    },
};
use epcsaft_eq::nlp::{DriverDefect, Status, Stop, Trial, TrialOutcome};
use std::{
    cell::RefCell,
    collections::HashSet,
    rc::Rc,
    time::{Duration, Instant},
};

const ZERO: f64 = 0.0;
const UNIT: f64 = 1.0;
pub type ObjectiveGroups = Vec<Vec<usize>>;

#[derive(Debug, Clone)]
pub enum Method {
    EpsilonConstraint {
        primary: usize,
        levels: Vec<f64>,
    },
    Augmented {
        weights: Vec<Vec<f64>>,
        augmentation: f64,
    },
}

pub struct Request {
    pub controls: Controls,
    pub anchor_controls: LmControls,
    pub groups: ObjectiveGroups,
    /// One weight per residual. Pass unit weights for ordinary least squares.
    pub weights: Vec<f64>,
    pub method: Method,
    pub shared_iterations: i32,
    pub shared_time: Duration,
}

#[derive(Debug, PartialEq, Eq)]
pub enum SweepStop {
    Time,
    Iterations,
    AnchorFailure,
    NoTradeoff,
    Cancelled,
}
#[derive(Debug, Default, PartialEq, Eq)]
pub enum PointStatus {
    #[default]
    NotRun,
    Solved,
    Stopped,
    Unavailable,
}

#[derive(Debug, Default, Clone)]
pub struct Costs {
    pub f: Vec<f64>,
    pub normalized: Vec<f64>,
}

#[derive(Debug, Default)]
pub struct Point {
    pub physical: Vec<f64>,
    pub failures: Vec<crate::api::NativeTrialFailure>,
    pub first_numerical_failure: Option<epcsaft_core::convergence::Convergence>,
    pub status: PointStatus,
    pub start: Vec<f64>,
    pub optimizer: Vec<f64>,
    pub iterations: i32,
    pub solution: Option<Solution<Costs>>,
    pub rejection: Option<String>,
    pub dominated: bool,
    pub duplicate_of: Option<usize>,
    pub ideal_improved: bool,
}
impl Point {
    pub fn message(&self) -> &str {
        self.rejection.as_deref().unwrap_or_else(|| {
            if self.solution.is_some() {
                crate::api::CONSTRAINED_MESSAGE
            } else {
                ""
            }
        })
    }
    pub fn usable(&self) -> bool {
        self.status == PointStatus::Solved
    }
    pub fn nondominated(&self) -> bool {
        self.usable() && !self.dominated
    }
    pub fn costs(&self) -> Option<&Costs> {
        Some(&self.solution.as_ref()?.evaluation.as_ref()?.detail)
    }
}

#[derive(Debug, Default)]
pub struct Frontier {
    pub anchors: Vec<Result<lm::Solution, EvaluationError>>,
    pub payoff: Vec<Option<Vec<f64>>>,
    pub ideal: Vec<f64>,
    pub nadir: Vec<f64>,
    pub scales: Vec<f64>,
    pub no_tradeoff: Vec<usize>,
    pub points: Vec<Point>,
    pub stop: Option<SweepStop>,
}

impl Request {
    fn validate(&self) -> Result<usize, DriverDefect> {
        self.controls.validate()?;
        let count = self.groups.len();
        require(
            count >= 2 && self.shared_iterations > 0 && !self.shared_time.is_zero(),
            "objective count or shared budget",
        )?;
        let mut used = HashSet::new();
        require(
            self.weights.iter().all(|w| w.is_finite() && *w >= ZERO)
                && self.groups.iter().all(|g| {
                    !g.is_empty()
                        && g.iter().all(|&i| {
                            used.insert(i) && self.weights.get(i).is_some_and(|&w| positive(w))
                        })
                }),
            "overlapping, empty or invalid objective groups",
        )?;
        match &self.method {
            Method::EpsilonConstraint { primary, levels } => {
                require(
                    *primary < count
                        && !levels.is_empty()
                        && levels.iter().all(|&e| positive(e) && e < UNIT),
                    "invalid primary or level",
                )?;
                Ok(levels.len())
            }
            Method::Augmented {
                weights,
                augmentation,
            } => {
                require(
                    augmentation.is_finite()
                        && *augmentation >= ZERO
                        && !weights.is_empty()
                        && weights
                            .iter()
                            .all(|v| v.len() == count && v.iter().copied().all(positive)),
                    "invalid augmentation or objective weights",
                )?;
                Ok(weights.len())
            }
        }
    }
    fn costs(&self, data: &Rows) -> Vec<f64> {
        self.groups
            .iter()
            .map(|group| {
                0.5 * group
                    .iter()
                    .map(|&i| {
                        let z = self.weights[i].sqrt() * data.values[i];
                        z * z
                    })
                    .sum::<f64>()
            })
            .collect()
    }
}

struct Anchor<'a> {
    model: &'a SharedModel,
    request: &'a Request,
    group: &'a [usize],
    payoff: Option<Vec<f64>>,
    first: Option<DriverDefect>,
}
impl LeastSquaresProblem for Anchor<'_> {
    fn evaluate(&mut self, x: &[f64]) -> Result<lm::Evaluation, EvaluationError> {
        if self.first.is_some() {
            return Err(EvaluationError::Failure("anchor callback defect".into()));
        }
        self.payoff = None;
        let data = match evaluate(self.model, x, true, self.request.weights.len()) {
            Ok(TrialOutcome::Accept(rows)) => rows,
            Ok(TrialOutcome::RejectBacktrack(s)) => return Err(EvaluationError::Rejected(s)),
            Err(e) => {
                self.first = Some(e);
                return Err(EvaluationError::Failure("anchor callback defect".into()));
            }
        };
        let residuals: Vec<_> = self
            .group
            .iter()
            .map(|&i| self.request.weights[i].sqrt() * data.values[i])
            .collect();
        let jacobian = Matrix::from_fn(self.group.len(), x.len(), |r, c| {
            let i = self.group[r];
            self.request.weights[i].sqrt() * data.actions[i * x.len() + c]
        });
        if !residuals
            .iter()
            .chain(jacobian.values())
            .all(|v| v.is_finite())
        {
            return Err(EvaluationError::Rejected(
                "nonfinite anchor residual or action".into(),
            ));
        }
        // LM restores the final point, including cross-group predictions.
        if self
            .request
            .groups
            .iter()
            .flatten()
            .all(|&i| data.values[i].is_finite())
        {
            self.payoff = Some(self.request.costs(&data));
        }
        Ok(lm::Evaluation {
            residuals,
            jacobian,
        })
    }
}

struct Scalarization {
    request: Rc<Request>,
    ideal: Vec<f64>,
    scales: Vec<f64>,
    index: usize,
}
impl Formulation for Scalarization {
    type Detail = Costs;
    fn assemble(&self, x: &[f64], data: &Rows, columns: bool) -> Evaluation<Costs> {
        let request = &self.request;
        let u = request.controls.start.len();
        let n = x.len();
        let f = request.costs(data);
        let normalized: Vec<_> = f
            .iter()
            .enumerate()
            .map(|(k, v)| (v - self.ideal[k]) / self.scales[k])
            .collect();
        let mut gradient = vec![ZERO; if columns { n } else { 0 }];
        let mut objective = ZERO;
        let mut values = Vec::new();
        let mut jacobian = Vec::new();
        if n > u {
            objective = x[u];
            if columns {
                gradient[u] = UNIT;
            }
        }
        for (k, group) in request.groups.iter().enumerate() {
            let (coefficient, weight, constraint) = match &request.method {
                Method::EpsilonConstraint { primary, .. } if *primary == k => {
                    objective = f[k] / self.scales[k];
                    (UNIT, UNIT, None)
                }
                Method::EpsilonConstraint { levels, .. } => {
                    (ZERO, UNIT, Some(normalized[k] - levels[self.index]))
                }
                Method::Augmented {
                    weights,
                    augmentation,
                } => {
                    let w = weights[self.index][k];
                    objective += augmentation * w * normalized[k];
                    (augmentation * w, w, Some(w * normalized[k] - x[u]))
                }
            };
            if let Some(value) = constraint {
                values.push(value);
            }
            if columns {
                for (c, g) in gradient[..u].iter_mut().enumerate() {
                    let action = group
                        .iter()
                        .map(|&i| {
                            let w = request.weights[i].sqrt();
                            (w * data.values[i]) * (w * data.actions[i * u + c])
                        })
                        .sum::<f64>()
                        / self.scales[k];
                    *g += coefficient * action;
                    if constraint.is_some() {
                        jacobian.push(weight * action);
                    }
                }
                if n > u {
                    jacobian.push(-UNIT);
                }
            }
        }
        Evaluation {
            objective,
            gradient,
            values,
            jacobian,
            detail: Costs { f, normalized },
        }
    }
}

impl Scalarization {
    fn solve(self, model: SharedModel, controls: &Controls) -> Trial<Solution<Costs>> {
        let started = Instant::now();
        let mut start = controls.start.clone();
        let mut bounds = controls.bounds.clone();
        let count = self.request.weights.len();
        let mut m = self.request.groups.len();
        let initial = if matches!(self.request.method, Method::Augmented { .. }) {
            let data = match evaluate(&model, &start, false, count)? {
                TrialOutcome::Accept(data) => data,
                TrialOutcome::RejectBacktrack(reason) => {
                    return Ok(TrialOutcome::RejectBacktrack(reason));
                }
            };
            start.push(ZERO);
            bounds.push((f64::NEG_INFINITY, f64::INFINITY));
            let v = self.assemble(&start, &data, false);
            if !v.values.iter().all(|v| v.is_finite()) {
                return Ok(TrialOutcome::RejectBacktrack(
                    "initial objective unavailable".into(),
                ));
            }
            *start.last_mut().unwrap() = v.values.into_iter().fold(f64::NEG_INFINITY, f64::max);
            Some((data, false))
        } else {
            m -= 1;
            None
        };
        let scales = vec![UNIT; start.len()];
        ConstrainedFit::new(model, self, controls, bounds, m, count)
            .run(controls, started, start, scales, initial)
    }
}

pub fn solve(request: Request, model: impl Model + 'static) -> Result<Frontier, DriverDefect> {
    solve_with_evidence(request, model, |_| {})
}
pub(crate) fn solve_with_evidence(
    request: Request,
    model: impl Model + 'static,
    mut capture: impl FnMut(&mut Point),
) -> Result<Frontier, DriverDefect> {
    let points = request.validate()?;
    let request = Rc::new(request);
    let model: SharedModel = Rc::new(RefCell::new(model));
    let count = request.groups.len();
    let mut front = Frontier {
        payoff: vec![None; count],
        points: (0..points).map(|_| Point::default()).collect(),
        ..Default::default()
    };
    let controls = &request.controls;
    let (lower, upper) = controls.bounds.iter().copied().unzip();
    let bounds = BoxChart::new(lower, upper, controls.activity_distance).expect("validated bounds");
    let objective = Objective {
        bounds: &bounds,
        rows: &[],
        priors: &[],
    };
    let started = Instant::now();
    let remaining = || {
        request
            .shared_time
            .saturating_sub(started.elapsed())
            .min(controls.time_limit)
    };
    for (k, group) in request.groups.iter().enumerate() {
        let time = remaining();
        if time.is_zero() {
            front.stop = Some(SweepStop::Time);
            break;
        }
        let mut anchor = Anchor {
            model: &model,
            request: &request,
            group,
            payoff: None,
            first: None,
        };
        let mut options = request.anchor_controls;
        options.max_iterations = options.max_iterations.min(controls.max_iterations as usize);
        options.time_limit = Some(options.time_limit.unwrap_or(time).min(time));
        let fit = lm::solve(&mut anchor, &controls.start, &objective, options);
        if let Some(err) = anchor.first {
            return Err(err);
        }
        if fit.is_ok() {
            front.payoff[k] = anchor.payoff;
        }
        if !fit.as_ref().is_ok_and(|fit| {
            matches!(
                fit.termination,
                Termination::Settled | Termination::AllPinned
            )
        }) || !front.payoff[k]
            .as_ref()
            .is_some_and(|row| row.iter().all(|v| v.is_finite()))
        {
            front.stop = Some(SweepStop::AnchorFailure);
        }
        front.anchors.push(fit);
    }
    if remaining().is_zero() {
        front.stop = Some(SweepStop::Time);
    }
    if front.stop.is_some() {
        return Ok(front);
    }
    for k in 0..count {
        let ideal = front.payoff[k].as_ref().unwrap()[k];
        let nadir = front
            .payoff
            .iter()
            .flatten()
            .map(|row| row[k])
            .fold(ideal, f64::max);
        front.ideal.push(ideal);
        front.nadir.push(nadir);
        front.scales.push(nadir - ideal);
        if !positive(nadir - ideal) {
            front.no_tradeoff.push(k);
        }
    }
    if !front.no_tradeoff.is_empty() {
        front.stop = Some(SweepStop::NoTradeoff);
        return Ok(front);
    }

    // Discard anchor diagnostics before collecting each scalarization.
    capture(&mut Point::default());
    let mut iterations = request.shared_iterations;
    let mut next = controls.clone();
    for (index, point) in front.points.iter_mut().enumerate() {
        next.time_limit = remaining();
        if iterations <= 0 {
            front.stop = Some(SweepStop::Iterations);
            break;
        }
        if next.time_limit.is_zero() {
            front.stop = Some(SweepStop::Time);
            break;
        }
        next.max_iterations = controls.max_iterations.min(iterations);
        point.start = next.start.clone();
        point.status = PointStatus::Unavailable;
        let scalar = Scalarization {
            request: request.clone(),
            ideal: front.ideal.clone(),
            scales: front.scales.clone(),
            index,
        };
        let solution = match scalar.solve(model.clone(), &next)? {
            TrialOutcome::RejectBacktrack(reason) => {
                point.rejection = Some(reason);
                capture(point);
                continue;
            }
            TrialOutcome::Accept(s) => s,
        };
        let outcome = &solution.outcome;
        point.iterations = outcome.evidence.iterations.last().map_or(0, |it| it.iter);
        iterations -= point.iterations;
        if iterations <= 0 && outcome.status == Status::MaximumIterationsExceeded {
            front.stop = Some(SweepStop::Iterations);
        }
        if let Some(endpoint) = &outcome.evidence.endpoint {
            point.optimizer = endpoint.x[..controls.start.len()].to_vec();
            if let Some(d) = &solution.diagnostics {
                point.status = if d.feasible && d.stationary {
                    PointStatus::Solved
                } else {
                    PointStatus::Stopped
                };
                next.start = point.optimizer.clone();
            }
        }
        let cancelled = outcome.stop == Some(Stop::Cancelled);
        point.solution = Some(solution);
        capture(point);
        if cancelled {
            front.stop = Some(SweepStop::Cancelled);
            break;
        }
    }
    if remaining().is_zero() {
        front.stop = Some(SweepStop::Time);
    }
    classify(&mut front.points, controls.tolerance);
    Ok(front)
}

/// Ties use normalized distances. Dominance uses strict improvement of at
/// least one raw objective with no deterioration of any other.
pub fn classify(points: &mut [Point], tolerance: f64) {
    for i in 0..points.len() {
        let mut duplicate = None;
        let mut dominated = false;
        let Some(cost) = points[i].costs() else {
            continue;
        };
        let improved = cost.normalized.iter().any(|&z| z < -tolerance);
        if points[i].usable() {
            for (j, other) in points.iter().enumerate() {
                if i == j || !other.usable() {
                    continue;
                }
                let Some(other) = other.costs() else { continue };
                if j < i
                    && duplicate.is_none()
                    && other
                        .normalized
                        .iter()
                        .zip(&cost.normalized)
                        .all(|(a, b)| (a - b).abs() <= tolerance)
                {
                    duplicate = Some(j);
                }
                dominated |= other.f.iter().zip(&cost.f).all(|(a, b)| a <= b)
                    && other.f.iter().zip(&cost.f).any(|(a, b)| a < b);
            }
        }
        points[i].duplicate_of = duplicate;
        points[i].dominated = dominated;
        points[i].ideal_improved = improved;
    }
}
