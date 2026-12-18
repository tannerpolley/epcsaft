//! Dense trust-region Levenberg–Marquardt on an active box.
//! Data residuals and Jacobians enter whitened by the measurement model.
use crate::{
    Error, Result,
    bounds::BoxChart,
    finite,
    linear::{Matrix, augmented_qr, check_cutoff, cholesky, norm, triangular_solve},
    loss::Loss,
};
use std::time::{Duration, Instant};

pub struct Evaluation {
    pub residuals: Vec<f64>,
    pub jacobian: Matrix,
}

#[derive(Debug, Clone, PartialEq)]
pub enum EvaluationError {
    /// A trial outside the model domain can be rejected and retried.
    Rejected(String),
    Failure(String),
    Invalid(Error),
}
impl From<Error> for EvaluationError {
    fn from(e: Error) -> Self {
        Self::Invalid(e)
    }
}
pub trait LeastSquaresProblem {
    /// A split evaluator can supply the complete objective (including losses
    /// and priors) before promotion. Joint evaluators return their point once.
    fn trial_cost(&mut self, _x: &[f64]) -> Option<std::result::Result<f64, EvaluationError>> {
        None
    }
    fn evaluate(&mut self, x: &[f64]) -> std::result::Result<Evaluation, EvaluationError>;
}

/// Whitened affine residual L⁻¹(Ax − mean). Rows are never robustified.
#[derive(Debug, Clone)]
pub struct GaussianPrior {
    jacobian: Matrix,
    mean: Vec<f64>,
}
impl GaussianPrior {
    pub fn new(a: &Matrix, mean: &[f64], covariance: &Matrix) -> Result<Self> {
        if a.rows() != mean.len() || covariance.rows() != mean.len() {
            return Err(Error::Shape);
        }
        let l = cholesky(covariance)?;
        let mean = triangular_solve(&l, mean, false)?;
        let mut jacobian = Matrix::zeros(a.rows(), a.cols());
        for j in 0..a.cols() {
            let column: Vec<_> = (0..a.rows()).map(|i| a[(i, j)]).collect();
            for (i, x) in triangular_solve(&l, &column, false)?
                .into_iter()
                .enumerate()
            {
                jacobian[(i, j)] = x
            }
        }
        Ok(Self { jacobian, mean })
    }
    pub fn jacobian(&self) -> &Matrix {
        &self.jacobian
    }
}

#[derive(Debug, Clone, Copy)]
pub struct RowLoss {
    pub loss: Loss,
    pub multiplicity: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct LmControls {
    pub max_iterations: usize,
    pub time_limit: Option<Duration>,
    pub gradient_tolerance: f64,
    pub function_tolerance: f64,
    pub parameter_tolerance: f64,
    pub qr_cutoff: f64,
    pub initial_radius: f64,
    pub min_radius: f64,
    pub max_radius: f64,
    pub min_diagonal: f64,
    pub max_diagonal: f64,
    pub min_gain: f64,
    pub invalid_step_limit: usize,
    pub min_radius_divisor: f64,
    pub shrink_factor: f64,
    pub roundoff_per_row: f64,
}
impl LmControls {
    /// Ceres 2.2 Solver::Options and LM strategy, with Engine FIT_* tolerances.
    pub fn ceres(max_iterations: usize) -> Self {
        Self {
            max_iterations,
            time_limit: None,
            gradient_tolerance: 1e-12,
            function_tolerance: 1e-12,
            parameter_tolerance: 1e-10,
            qr_cutoff: 0.0,
            initial_radius: 1e4,
            min_radius: 1e-32,
            max_radius: 1e16,
            min_diagonal: 1e-6,
            max_diagonal: 1e32,
            min_gain: 1e-3,
            invalid_step_limit: 5,
            min_radius_divisor: 1.0 / 3.0,
            shrink_factor: 2.0,
            roundoff_per_row: 2.0 * f64::EPSILON,
        }
    }
    fn validate(&self) -> Result<()> {
        check_cutoff(self.qr_cutoff)?;
        if [
            self.gradient_tolerance,
            self.function_tolerance,
            self.parameter_tolerance,
            self.min_gain,
            self.roundoff_per_row,
        ]
        .iter()
        .any(|v| !v.is_finite() || *v < 0.0)
            || [
                self.initial_radius,
                self.min_radius,
                self.max_radius,
                self.min_diagonal,
                self.max_diagonal,
                self.min_radius_divisor,
                self.shrink_factor,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.0)
            || self.min_radius > self.initial_radius
            || self.initial_radius > self.max_radius
            || self.min_diagonal > self.max_diagonal
            || self.shrink_factor <= 1.0
            || self.invalid_step_limit == 0
        {
            return Err(Error::InvalidInput);
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Termination {
    Settled,
    AllPinned,
    IterationLimit,
    TimeLimit,
    Failure,
    Stalled,
}

#[derive(Debug)]
pub struct Iteration {
    pub cost: f64,
    pub accepted: bool,
    pub radius: f64,
    pub round: usize,
    pub elapsed: Duration,
}
#[derive(Debug)]
pub struct Solution {
    pub x: Vec<f64>,
    pub cost: f64,
    pub gradient: Vec<f64>,
    pub projected_gradient: f64,
    pub termination: Termination,
    /// Distinguish a trust-region limit from exhausting the outer restart budget.
    pub inner_iteration_limit: bool,
    pub initial_cost: f64,
    pub iterations: Vec<Iteration>,
    pub evaluations: usize,
    pub failures: Vec<EvaluationError>,
}

struct Point {
    x: Vec<f64>,
    cost: f64,
    residuals: Vec<f64>,
    jacobian: Matrix,
    gradient: Vec<f64>,
    raw: Matrix,
    curvature: Vec<f64>,
    data_rows: usize,
}

pub struct Objective<'a> {
    pub bounds: &'a BoxChart,
    /// Empty selects unit multiplicity and quadratic loss on every data row.
    pub rows: &'a [RowLoss],
    pub priors: &'a [GaussianPrior],
}

impl Objective<'_> {
    fn point(&self, x: Vec<f64>, data: Evaluation) -> Result<Point> {
        let m = data.residuals.len();
        let n = x.len();
        if data.jacobian.rows() != m
            || data.jacobian.cols() != n
            || (!self.rows.is_empty() && self.rows.len() != m)
        {
            return Err(Error::Shape);
        }
        finite(data.jacobian.values())?;
        finite(&data.residuals)?;
        let count = m + self.priors.iter().map(|p| p.mean.len()).sum::<usize>();
        let mut raw = Matrix::zeros(count, n);
        let mut residuals = data.residuals;
        let mut cost = 0.0;
        let mut weights = vec![1.0; count];
        let mut curvature = vec![1.0; count];
        for i in 0..m {
            let row = self.rows.get(i).copied().unwrap_or(RowLoss {
                loss: Loss::None,
                multiplicity: 1.0,
            });
            if !row.multiplicity.is_finite() || row.multiplicity < 0.0 {
                return Err(Error::InvalidInput);
            }
            let rho = row.loss.evaluate(residuals[i].powi(2))?;
            cost += 0.5 * row.multiplicity * rho.value;
            weights[i] = (row.multiplicity * rho.first).sqrt();
            curvature[i] = row.multiplicity * rho.curvature;
            residuals[i] *= weights[i];
            for j in 0..n {
                raw[(i, j)] = data.jacobian[(i, j)]
            }
        }
        for prior in self.priors {
            let values = prior.jacobian.apply(&x)?;
            for (i, v) in values.iter().enumerate() {
                let r = v - prior.mean[i];
                cost += 0.5 * r * r;
                for j in 0..n {
                    raw[(residuals.len(), j)] = prior.jacobian[(i, j)]
                }
                residuals.push(r);
            }
        }
        finite(&[cost])?;
        finite(&residuals)?;
        let jacobian = Matrix::from_fn(count, n, |i, j| raw[(i, j)] * weights[i]);
        let gradient = jacobian.transpose().apply(&residuals)?;
        Ok(Point {
            x,
            cost,
            residuals,
            jacobian,
            gradient,
            raw,
            curvature,
            data_rows: m,
        })
    }
}

fn free_columns(pinned: &[bool]) -> Vec<usize> {
    (0..pinned.len()).filter(|&i| !pinned[i]).collect()
}
fn tangent(n: usize, free: &[usize], step: &[f64]) -> Vec<f64> {
    let mut d = vec![0.0; n];
    for (&j, &v) in free.iter().zip(step) {
        d[j] = v
    }
    d
}

impl Point {
    fn lm_step(
        &self,
        free: &[usize],
        scales: &[f64],
        radius: f64,
        c: &LmControls,
    ) -> Result<(Vec<f64>, f64)> {
        let j = Matrix::from_fn(self.residuals.len(), free.len(), |i, k| {
            self.jacobian[(i, free[k])] * scales[k]
        });
        // Ceres clamps squared Jacobi column norms, then takes one
        // square root after dividing by the current trust-region radius.
        let diagonal: Vec<_> = (0..free.len())
            .map(|k| {
                let squared = (0..j.rows()).map(|i| j[(i, k)].powi(2)).sum::<f64>();
                (squared.clamp(c.min_diagonal, c.max_diagonal) / radius).sqrt()
            })
            .collect();
        let solve = augmented_qr(&j, &self.residuals, &diagonal, 1., c.qr_cutoff)?;
        if solve.rank != free.len() {
            return Err(Error::Singular);
        }
        // Model reduction uses the unshortened tangent step, excluding damping.
        let predicted = j
            .apply(&solve.solution)?
            .iter()
            .zip(&self.residuals)
            .map(|(d, e)| -d * (e + 0.5 * d))
            .sum();
        let step: Vec<_> = solve
            .solution
            .iter()
            .zip(scales)
            .map(|(d, s)| d * s)
            .collect();
        Ok((tangent(self.x.len(), free, &step), predicted))
    }

    fn stationarity_step(&self, free: &[usize]) -> Result<Vec<f64>> {
        let n = free.len();
        // The signed normal matrix is only needed after a cost-roundoff stop.
        let info = Matrix::from_fn(n, n, |i, j| {
            (0..self.raw.rows())
                .map(|k| self.raw[(k, free[i])] * self.raw[(k, free[j])] * self.curvature[k])
                .sum()
        });
        let l = cholesky(&info).or_else(|_| {
            let j = Matrix::from_fn(self.residuals.len(), n, |i, k| self.jacobian[(i, free[k])]);
            cholesky(&j.transpose().product(&j)?)
        })?;
        let rhs: Vec<_> = free.iter().map(|&i| -self.gradient[i]).collect();
        let step = triangular_solve(&l, &triangular_solve(&l, &rhs, false)?, true)?;
        Ok(tangent(self.x.len(), free, &step))
    }
}

struct Run<'a, P, F> {
    problem: &'a mut P,
    objective: &'a Objective<'a>,
    controls: LmControls,
    elapsed: F,
    current: Point,
    iterations: Vec<Iteration>,
    evaluations: usize,
    failures: Vec<EvaluationError>,
    round: usize,
    inner_iteration_limit: bool,
}
impl<P: LeastSquaresProblem, F: FnMut() -> Duration> Run<'_, P, F> {
    fn limit(&mut self) -> Option<Termination> {
        if self.iterations.len() >= self.controls.max_iterations {
            Some(Termination::IterationLimit)
        } else if self
            .controls
            .time_limit
            .is_some_and(|t| (self.elapsed)() >= t)
        {
            Some(Termination::TimeLimit)
        } else {
            None
        }
    }
    fn record(&mut self, accepted: bool, radius: f64) {
        self.iterations.push(Iteration {
            cost: self.current.cost,
            accepted,
            radius,
            round: self.round,
            elapsed: (self.elapsed)(),
        });
    }
    fn trial(&mut self, x: Vec<f64>) -> std::result::Result<Option<Point>, Termination> {
        self.evaluations += 1;
        let result = self.problem.evaluate(&x).and_then(|data| {
            if data.residuals.len() != self.current.data_rows {
                return Err(Error::Shape.into());
            }
            Ok(self.objective.point(x, data)?)
        });
        self.outcome(result)
    }
    fn outcome<T>(
        &mut self,
        result: std::result::Result<T, EvaluationError>,
    ) -> std::result::Result<Option<T>, Termination> {
        match result {
            Ok(point) => Ok(Some(point)),
            Err(e) => {
                let recoverable = matches!(e, EvaluationError::Rejected(_));
                self.failures.push(e);
                if recoverable {
                    Ok(None)
                } else {
                    Err(Termination::Failure)
                }
            }
        }
    }
    fn optimize(&mut self) -> Termination {
        let bounds = self.objective.bounds;
        let c = self.controls;
        let mut pinned = vec![false; self.current.x.len()];
        let mut converged = false;
        let mut roundoff_stop = false;
        let mut cost_only = false;
        loop {
            let next = bounds.pinned(&self.current.x, &self.current.gradient);
            if next.iter().all(|&v| v) {
                return Termination::AllPinned;
            }
            if converged && next == pinned {
                if roundoff_stop
                    && (!self.objective.priors.is_empty()
                        || self.objective.rows.iter().any(|r| r.loss != Loss::None))
                {
                    // A cost-only stopping trial can displace the accepted
                    // linearization in the evaluator. Restore it before
                    // taking stationarity steps, as at an active-set restart.
                    if cost_only {
                        self.current = match self.trial(self.current.x.clone()) {
                            Ok(Some(point)) => point,
                            _ => return Termination::Failure,
                        };
                    }
                    return self.refine();
                }
                return Termination::Settled;
            }
            if let Some(stop) = self.limit() {
                return stop;
            }
            // A join keeps old active faces until free gradients settle, unless
            // their union would leave no tangent coordinates.
            let union: Vec<_> = next.iter().zip(&pinned).map(|(&a, &b)| a || b).collect();
            pinned = if converged || union.iter().all(|&v| v) {
                next
            } else {
                union
            };
            self.round += 1;
            converged = false;
            roundoff_stop = false;
            let free = free_columns(&pinned);
            let scales: Vec<_> = free
                .iter()
                .map(|&i| {
                    let j = &self.current.jacobian;
                    let squared = (0..j.rows()).map(|k| j[(k, i)].powi(2)).sum::<f64>();
                    let norm = if squared.is_finite() {
                        squared.sqrt()
                    } else {
                        j.column_norm(i, 0)
                    };
                    1.0 / (1.0 + norm)
                })
                .collect();
            let mut radius = c.initial_radius;
            let mut divisor = c.shrink_factor;
            let mut invalid = 0;
            loop {
                if free
                    .iter()
                    .all(|&i| self.current.gradient[i].abs() <= c.gradient_tolerance)
                {
                    converged = true;
                    break;
                }
                if let Some(stop) = self.limit() {
                    self.inner_iteration_limit = stop == Termination::IterationLimit;
                    return stop;
                }
                if radius <= c.min_radius {
                    return Termination::Stalled;
                }
                let step = self.current.lm_step(&free, &scales, radius, &c);
                let (delta, predicted) = match step {
                    Ok((d, p)) if p.is_finite() && p > 0.0 => (d, p),
                    other => {
                        if let Err(e) = other {
                            self.failures.push(e.into())
                        }
                        invalid += 1;
                        self.record(false, radius);
                        if invalid >= c.invalid_step_limit {
                            return Termination::Failure;
                        }
                        radius /= divisor;
                        divisor *= c.shrink_factor;
                        continue;
                    }
                };
                invalid = 0;
                let x = match bounds.plus(&self.current.x, &delta) {
                    Ok(x) => x,
                    Err(e) => {
                        self.failures.push(e.into());
                        return Termination::Failure;
                    }
                };
                let length = norm(x.iter().zip(&self.current.x).map(|(a, b)| a - b));
                let small_step = length
                    <= c.parameter_tolerance
                        * (norm(self.current.x.iter().copied()) + c.parameter_tolerance);
                // A joint evaluator already has the linearization. For a split
                // evaluator only promote the residual trial after the gain test.
                let mut point = None;
                let trial = if let Some(result) = self.problem.trial_cost(&x) {
                    self.evaluations += 1;
                    self.outcome(result)
                } else {
                    self.trial(x.clone()).map(|p| {
                        point = p;
                        point.as_ref().map(|p| p.cost)
                    })
                };
                let cost = match trial {
                    Ok(cost) => cost,
                    Err(stop) => {
                        self.record(false, radius);
                        return stop;
                    }
                };
                if let Some(cost) = cost {
                    let previous_cost = self.current.cost;
                    let change = previous_cost - cost;
                    let roundoff =
                        c.roundoff_per_row * self.current.residuals.len() as f64 * previous_cost;
                    // A parameter stop at the cost floor keeps the accepted
                    // point. Still commit a resolved decrease near an exact fit.
                    if small_step && (change <= roundoff || predicted <= roundoff) {
                        converged = true;
                        break;
                    }
                    // Ceres tests function tolerance before promoting a cost
                    // trial and returns the last accepted point on convergence.
                    if previous_cost > 0.
                        && change.abs() <= c.function_tolerance * previous_cost
                        && (point.is_none() || predicted <= roundoff)
                    {
                        converged = true;
                        roundoff_stop = change.abs() <= roundoff;
                        cost_only = point.is_none();
                        break;
                    }
                    // Outside the cost floor a quadratic reduction can still
                    // be resolved by differencing the squares before summing.
                    let change = if let Some(point) = &point
                        && change == 0.
                        && predicted > roundoff
                        && self.objective.rows.iter().all(|r| r.loss == Loss::None)
                    {
                        self.current
                            .residuals
                            .iter()
                            .zip(&point.residuals)
                            .map(|(a, b)| 0.5 * (a - b) * (a + b))
                            .sum()
                    } else {
                        change
                    };
                    let ratio = change / predicted;
                    if ratio > c.min_gain && point.is_none() {
                        point = match self.trial(x) {
                            Ok(point) => point,
                            Err(stop) => {
                                self.record(false, radius);
                                return stop;
                            }
                        };
                    }
                    if ratio > c.min_gain
                        && let Some(point) = point
                    {
                        let join = bounds
                            .pinned(&point.x, &point.gradient)
                            .iter()
                            .zip(&pinned)
                            .any(|(&a, &b)| a && !b);
                        let contact = bounds.contact(&self.current.x, &point.x);
                        self.current = point;
                        self.record(true, radius);
                        radius = (radius
                            / c.min_radius_divisor.max(1.0 - (2.0 * ratio - 1.0).powi(3)))
                        .min(c.max_radius);
                        divisor = c.shrink_factor;
                        if contact || join {
                            break;
                        }
                        if small_step || change <= c.function_tolerance * previous_cost {
                            converged = true;
                            roundoff_stop = change <= roundoff;
                            break;
                        }
                        continue;
                    }
                }
                self.record(false, radius);
                radius /= divisor;
                divisor *= c.shrink_factor;
            }
        }
    }

    fn refine(&mut self) -> Termination {
        let bounds = self.objective.bounds;
        let c = self.controls;
        let mut best = self.current.cost;
        let mut refining = false;
        let mut gradient = bounds.projected_norm(&self.current.x, &self.current.gradient);
        while gradient > c.gradient_tolerance {
            if let Some(stop) = self.limit() {
                return stop;
            }
            let free = free_columns(&bounds.pinned(&self.current.x, &self.current.gradient));
            if free.is_empty() {
                break;
            }
            let Ok(mut step) = self.current.stationarity_step(&free) else {
                break;
            };
            let roundoff = c.roundoff_per_row * self.current.residuals.len() as f64 * best;
            if !refining {
                let predicted = 0.5
                    * step
                        .iter()
                        .zip(&self.current.gradient)
                        .map(|(d, g)| d * g)
                        .sum::<f64>()
                        .abs();
                if predicted > roundoff {
                    break;
                }
                refining = true;
            }
            loop {
                if let Some(stop) = self.limit() {
                    return stop;
                }
                let Ok(x) = bounds.plus(&self.current.x, &step) else {
                    return Termination::Failure;
                };
                if x == self.current.x {
                    return Termination::Stalled;
                }
                let trial = match self.trial(x) {
                    Ok(point) => point,
                    Err(stop) => {
                        self.record(false, 0.0);
                        return stop;
                    }
                };
                if let Some(point) = trial {
                    let candidate = bounds.projected_norm(&point.x, &point.gradient);
                    if point.cost - best <= roundoff && candidate < gradient {
                        gradient = candidate;
                        best = best.min(point.cost);
                        self.current = point;
                        self.record(true, 0.0);
                        break;
                    }
                }
                self.record(false, 0.0);
                for d in &mut step {
                    *d *= 0.5
                }
            }
        }
        if refining && gradient > c.gradient_tolerance {
            Termination::Stalled
        } else {
            Termination::Settled
        }
    }
}

pub fn solve(
    problem: &mut impl LeastSquaresProblem,
    start: &[f64],
    objective: &Objective<'_>,
    controls: LmControls,
) -> std::result::Result<Solution, EvaluationError> {
    let started = Instant::now();
    solve_with_clock(problem, start, objective, controls, || started.elapsed())
}

/// Inject cumulative elapsed time for deterministic work-budget testing.
pub fn solve_with_clock(
    problem: &mut impl LeastSquaresProblem,
    start: &[f64],
    objective: &Objective<'_>,
    controls: LmControls,
    elapsed: impl FnMut() -> Duration,
) -> std::result::Result<Solution, EvaluationError> {
    controls.validate()?;
    objective.bounds.validate(start)?;
    let current = objective.point(start.to_vec(), problem.evaluate(start)?)?;
    let initial_cost = current.cost;
    let mut run = Run {
        problem,
        objective,
        controls,
        elapsed,
        current,
        iterations: Vec::new(),
        evaluations: 1,
        failures: Vec::new(),
        round: 0,
        inner_iteration_limit: false,
    };
    let mut termination = run.optimize();
    // Restore the evaluator at exactly the returned optimizer, even after a rejection.
    match run.trial(run.current.x.clone()) {
        Ok(Some(final_point)) => run.current = final_point,
        _ => termination = Termination::Failure,
    }
    Ok(Solution {
        projected_gradient: objective
            .bounds
            .projected_norm(&run.current.x, &run.current.gradient),
        x: run.current.x,
        cost: run.current.cost,
        gradient: run.current.gradient,
        termination,
        inner_iteration_limit: run.inner_iteration_limit,
        initial_cost,
        iterations: run.iterations,
        evaluations: run.evaluations,
        failures: run.failures,
    })
}
