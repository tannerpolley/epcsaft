//! Guarded epigraph fits and the common limited-memory estimation driver.
use epcsaft_eq::nlp::{
    Cause, Curvature, DriverDefect, Dual, IterationObservation, Layout, NlpBackend, NlpProblem,
    Options, PounceBackend, Purpose, SolveOutcome, Start, Status, Stop, Trial, TrialOutcome,
};
use std::{
    cell::RefCell,
    collections::HashSet,
    panic::{AssertUnwindSafe, catch_unwind},
    rc::Rc,
    time::{Duration, Instant},
};

const ZERO: f64 = 0.0;
const LOG_RATIO_NEAR_UNITY: f64 = 0.5;

pub(crate) fn positive(x: f64) -> bool {
    x.is_finite() && x > ZERO
}
pub(crate) fn defect(cause: Cause) -> DriverDefect {
    DriverDefect {
        cause,
        evidence: Box::default(),
    }
}
pub(crate) fn require(valid: bool, message: &str) -> Result<(), DriverDefect> {
    valid
        .then_some(())
        .ok_or_else(|| defect(Cause::InvalidInput(message.into())))
}

/// Raw predictions for minimax, unweighted residuals for a frontier.
/// Actions are row-major with one column per optimizer coordinate.
pub struct Rows {
    pub values: Vec<f64>,
    pub actions: Vec<f64>,
}

pub trait Model {
    fn evaluate(&mut self, x: &[f64], columns: bool) -> Trial<Rows>;
    fn check_work(&mut self) -> Result<Option<Stop>, DriverDefect> {
        Ok(None)
    }
    fn observe(&mut self, _it: IterationObservation<'_>) -> Result<Option<Stop>, DriverDefect> {
        Ok(None)
    }
}
pub(crate) type SharedModel = Rc<RefCell<dyn Model>>;

pub(crate) fn evaluate(model: &SharedModel, x: &[f64], columns: bool, count: usize) -> Trial<Rows> {
    // Initial values, anchor fits and final checks also run outside the NLP adapter.
    let trial = catch_unwind(AssertUnwindSafe(|| model.borrow_mut().evaluate(x, columns)))
        .map_err(|payload| {
            let message = payload
                .downcast_ref::<String>()
                .map(String::as_str)
                .or_else(|| payload.downcast_ref::<&str>().copied())
                .unwrap_or("model panic");
            defect(Cause::Panic(message.into()))
        })??;
    if let TrialOutcome::Accept(rows) = &trial
        && (rows.values.len() != count
            || (columns && count.checked_mul(x.len()) != Some(rows.actions.len())))
    {
        return Err(defect(Cause::Callback(
            "observation or action shape".into(),
        )));
    }
    Ok(trial)
}

#[derive(Debug, Clone)]
pub struct Controls {
    pub start: Vec<f64>,
    pub bounds: Vec<(f64, f64)>,
    pub tolerance: f64,
    pub activity_distance: f64,
    pub max_iterations: i32,
    pub time_limit: Duration,
    pub curvature: Curvature,
}
impl Controls {
    pub(crate) fn validate(&self) -> Result<(), DriverDefect> {
        if self.curvature != Curvature::LimitedMemory {
            return Err(defect(Cause::UnsupportedCurvature));
        }
        require(
            !self.start.is_empty()
                && self.start.len() == self.bounds.len()
                && self
                    .start
                    .iter()
                    .zip(&self.bounds)
                    .all(|(&x, &(l, u))| x.is_finite() && l <= x && x <= u)
                && positive(self.tolerance)
                && positive(self.activity_distance)
                && self.max_iterations > 0
                && !self.time_limit.is_zero(),
            "invalid fit controls, bounds or start",
        )
    }
}

#[derive(Debug, Clone, Copy)]
pub enum Metric {
    Difference,
    Decades,
}
/// For a prediction already in natural logarithms, the reference can be
/// expressed in the same chart or supplied as a positive linear value.
#[derive(Debug, Clone, Copy)]
pub enum Observation {
    Linear(f64),
    LogWithLinearTarget(f64),
    LogWithLogTarget(f64),
}
impl Observation {
    fn reference(self) -> f64 {
        match self {
            Self::Linear(y) | Self::LogWithLinearTarget(y) | Self::LogWithLogTarget(y) => y,
        }
    }
    fn error(self, metric: Metric, y: f64) -> (f64, f64) {
        let target = self.reference();
        if matches!(metric, Metric::Difference) {
            return (y - target, 1.0);
        }
        let (error, slope) = match self {
            Self::Linear(_) => {
                let gap = y - target;
                let e = if gap.abs() < LOG_RATIO_NEAR_UNITY * target {
                    (gap / target).ln_1p()
                } else {
                    y.ln() - target.ln()
                };
                (e, 1.0 / y)
            }
            Self::LogWithLinearTarget(_) => (y - target.ln(), 1.0),
            Self::LogWithLogTarget(_) => (y - target, 1.0),
        };
        (
            error / std::f64::consts::LN_10,
            slope / std::f64::consts::LN_10,
        )
    }
}

#[derive(Debug, Clone)]
pub struct FrozenCheck {
    pub rows: Vec<usize>,
    pub metric: Metric,
    pub maximum: Option<f64>,
    pub mean: Option<f64>,
    pub scale: f64,
    pub report_only: bool,
    pub available: bool,
}
#[derive(Debug, Clone)]
pub struct Request {
    pub controls: Controls,
    pub observations: Vec<Observation>,
    pub targets: Vec<usize>,
    pub checks: Vec<FrozenCheck>,
    pub q: f64,
    pub margin: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Kind {
    Target,
    Maximum(usize),
    Link(usize),
    Mean { group: usize, members: Vec<usize> },
}
#[derive(Debug, Clone)]
pub struct Constraint {
    pub kind: Kind,
    pub row: usize,
    pub metric: Metric,
    pub sign: f64,
    pub threshold: f64,
    pub scale: f64,
    pub auxiliary: Option<usize>,
}

#[derive(Debug)]
pub struct Diagnostics {
    pub primal: f64,
    pub stationarity: f64,
    pub dual_sign: f64,
    pub complementarity: f64,
    pub feasible: bool,
    pub stationary: bool,
    pub lower_distances: Vec<f64>,
    pub upper_distances: Vec<f64>,
    pub active_lower: Vec<usize>,
    pub active_upper: Vec<usize>,
    pub active_rows: Vec<usize>,
}

#[derive(Debug)]
pub struct Evaluation<T> {
    pub objective: f64,
    pub gradient: Vec<f64>,
    pub values: Vec<f64>,
    pub jacobian: Vec<f64>,
    pub detail: T,
}

#[derive(Debug)]
pub struct Solution<T> {
    pub start: Vec<f64>,
    pub bounds: Vec<(f64, f64)>,
    pub variable_scales: Vec<f64>,
    /// Includes the returned point, duals, rejected trials and iteration trace.
    pub outcome: SolveOutcome,
    pub evaluation: Option<Evaluation<T>>,
    pub diagnostics: Option<Diagnostics>,
    pub unavailable: Option<String>,
}

#[derive(Debug)]
pub struct Epigraph {
    pub t: f64,
    pub target_maximum: f64,
    pub gap: f64,
    pub physical_values: Vec<f64>,
}
#[derive(Debug)]
pub struct Fit {
    pub frozen_checks: Vec<FrozenCheck>,
    pub rows: Vec<Constraint>,
    pub solution: Solution<Epigraph>,
    pub physical_dual: Option<Dual>,
}
impl Fit {
    pub fn success(&self) -> bool {
        self.solution.outcome.status == Status::SolveSucceeded
            && self.solution.outcome.stop.is_none()
            && self.solution.diagnostics.is_some()
    }
}

impl Request {
    fn validate(&self) -> Result<(), DriverDefect> {
        self.controls.validate()?;
        let mut used = HashSet::new();
        let valid = |i: usize, metric: Metric| {
            self.observations.get(i).is_some_and(|&o| {
                o.reference().is_finite()
                    && (matches!(metric, Metric::Difference)
                        || matches!(o, Observation::LogWithLogTarget(_))
                        || positive(o.reference()))
            })
        };
        require(
            !self.targets.is_empty()
                && positive(self.q)
                && positive(self.margin)
                && self
                    .targets
                    .iter()
                    .all(|&i| used.insert(i) && valid(i, Metric::Decades)),
            "invalid target, q or margin",
        )?;
        for group in &self.checks {
            require(
                !group.rows.is_empty()
                    && group.rows.iter().all(|&i| valid(i, group.metric))
                    && [group.maximum, group.mean]
                        .into_iter()
                        .flatten()
                        .all(|v| v.is_finite() && v >= ZERO)
                    && (group.report_only
                        || (group.available
                            && positive(group.scale)
                            && (group.mean.is_some() || group.maximum.is_some()))),
                "invalid or unavailable frozen check",
            )?;
        }
        Ok(())
    }
}

fn paired(rows: &mut Vec<Constraint>, row: Constraint) {
    rows.push(row.clone());
    rows.push(Constraint { sign: -1.0, ..row });
}

/// Minimize the maximum absolute decade error under frozen checks.
pub fn solve(request: Request, model: impl Model + 'static) -> Trial<Fit> {
    request.validate()?;
    let started = Instant::now();
    let controls = &request.controls;
    let model: SharedModel = Rc::new(RefCell::new(model));
    let count = request.observations.len();
    let initial = match evaluate(&model, &controls.start, true, count)? {
        TrialOutcome::Accept(rows) => rows,
        TrialOutcome::RejectBacktrack(reason) => return Ok(TrialOutcome::RejectBacktrack(reason)),
    };
    let u = controls.start.len();
    let mut start = controls.start.clone();
    let mut scales = vec![1.0; u];
    let mut rows = Vec::new();
    let mut maximum = ZERO;
    let q = request.q;
    for &i in &request.targets {
        let (e, slope) = request.observations[i].error(Metric::Decades, initial.values[i]);
        if !e.is_finite() || !slope.is_finite() {
            return Ok(TrialOutcome::RejectBacktrack(
                "initial target outside domain".into(),
            ));
        }
        maximum = maximum.max(e.abs());
        paired(
            &mut rows,
            Constraint {
                kind: Kind::Target,
                row: i,
                metric: Metric::Decades,
                sign: 1.0,
                threshold: ZERO,
                scale: q,
                auxiliary: Some(u),
            },
        );
    }
    start.push(maximum + request.margin * q);
    scales.push(q);
    for (g, group) in request
        .checks
        .iter()
        .enumerate()
        .filter(|(_, g)| !g.report_only)
    {
        let mut members = Vec::new();
        let scale = group.scale;
        for &i in &group.rows {
            let row = Constraint {
                kind: Kind::Maximum(g),
                row: i,
                metric: group.metric,
                sign: 1.0,
                threshold: ZERO,
                scale,
                auxiliary: None,
            };
            if let Some(threshold) = group.maximum {
                paired(
                    &mut rows,
                    Constraint {
                        threshold,
                        ..row.clone()
                    },
                );
            }
            if group.mean.is_some() {
                let s = start.len();
                let (error, _) = request.observations[i].error(group.metric, initial.values[i]);
                start.push(error.abs() + request.margin * scale);
                scales.push(scale);
                members.push(s);
                paired(
                    &mut rows,
                    Constraint {
                        kind: Kind::Link(g),
                        auxiliary: Some(s),
                        ..row
                    },
                );
            }
        }
        if let Some(threshold) = group.mean {
            rows.push(Constraint {
                kind: Kind::Mean { group: g, members },
                row: 0,
                metric: group.metric,
                sign: ZERO,
                threshold,
                scale,
                auxiliary: None,
            });
        }
    }
    let mut bounds = controls.bounds.clone();
    bounds.resize(start.len(), (ZERO, f64::INFINITY));
    let form = Envelope {
        observations: request.observations,
        rows: rows.clone(),
        q,
        u,
    };
    let problem = ConstrainedFit::new(model, form, controls, bounds, rows.len(), count);
    let solution = match problem.run(controls, started, start, scales, Some((initial, true)))? {
        TrialOutcome::Accept(s) => s,
        TrialOutcome::RejectBacktrack(reason) => return Ok(TrialOutcome::RejectBacktrack(reason)),
    };
    let physical_dual = solution.outcome.evidence.endpoint.as_ref().map(|p| Dual {
        lambda: p
            .dual
            .lambda
            .iter()
            .zip(&rows)
            .map(|(v, r)| q * v / r.scale)
            .collect(),
        z_l: p.dual.z_l.iter().map(|v| q * v).collect(),
        z_u: p.dual.z_u.iter().map(|v| q * v).collect(),
    });
    Ok(TrialOutcome::Accept(Fit {
        frozen_checks: request.checks,
        rows,
        solution,
        physical_dual,
    }))
}

struct Envelope {
    observations: Vec<Observation>,
    rows: Vec<Constraint>,
    q: f64,
    u: usize,
}

pub(crate) trait Formulation: 'static {
    type Detail;
    fn assemble(&self, x: &[f64], data: &Rows, columns: bool) -> Evaluation<Self::Detail>;
}
impl Formulation for Envelope {
    type Detail = Epigraph;
    fn assemble(&self, x: &[f64], data: &Rows, columns: bool) -> Evaluation<Epigraph> {
        let n = x.len();
        let t = x[self.u];
        let mut gradient = vec![ZERO; if columns { n } else { 0 }];
        if columns {
            gradient[self.u] = 1.0 / self.q;
        }
        let mut jacobian = vec![ZERO; self.rows.len() * gradient.len()];
        let mut values = Vec::with_capacity(self.rows.len());
        let mut physical_values = Vec::with_capacity(self.rows.len());
        let mut target_maximum = ZERO;
        for (r, row) in self.rows.iter().enumerate() {
            let mut value = -row.threshold;
            if let Kind::Mean { members, .. } = &row.kind {
                let m = members.len() as f64;
                for &s in members {
                    value += x[s] / m;
                    if columns {
                        jacobian[r * n + s] = 1.0 / (m * row.scale);
                    }
                }
            } else {
                let i = row.row;
                let (e, slope) = self.observations[i].error(row.metric, data.values[i]);
                value += row.sign * e;
                if row.kind == Kind::Target {
                    target_maximum = target_maximum.max(e.abs());
                }
                if columns {
                    for c in 0..self.u {
                        jacobian[r * n + c] =
                            row.sign * slope * data.actions[i * self.u + c] / row.scale;
                    }
                }
                if let Some(s) = row.auxiliary {
                    value -= x[s];
                    if columns {
                        jacobian[r * n + s] = -1.0 / row.scale;
                    }
                }
            }
            physical_values.push(value);
            values.push(value / row.scale);
        }
        Evaluation {
            objective: t / self.q,
            gradient,
            values,
            jacobian,
            detail: Epigraph {
                t,
                target_maximum,
                gap: t - target_maximum,
                physical_values,
            },
        }
    }
}

pub(crate) struct ConstrainedFit<F: Formulation> {
    model: SharedModel,
    form: F,
    layout: Layout,
    width: usize,
    count: usize,
    cache: Option<(Vec<f64>, Evaluation<F::Detail>)>,
    first: Option<DriverDefect>,
    deadline: Option<Instant>,
}

impl<F: Formulation> ConstrainedFit<F> {
    pub(crate) fn new(
        model: SharedModel,
        form: F,
        controls: &Controls,
        bounds: Vec<(f64, f64)>,
        m: usize,
        count: usize,
    ) -> Self {
        let n = bounds.len();
        let layout = Layout {
            purpose: Purpose::Estimation,
            curvature: Curvature::LimitedMemory,
            x_bounds: bounds,
            g_bounds: vec![(f64::NEG_INFINITY, ZERO); m],
            jac: (0..m).flat_map(|i| (0..n).map(move |j| (i, j))).collect(),
            hess: vec![],
            free_amounts: vec![],
        };
        Self {
            model,
            form,
            layout,
            width: controls.start.len(),
            count,
            cache: None,
            first: None,
            deadline: None,
        }
    }

    fn save(&mut self, x: &[f64], rows: &Rows, columns: bool) -> Trial {
        let v = self.form.assemble(x, rows, columns);
        if !v.objective.is_finite()
            || !v
                .values
                .iter()
                .chain(&v.gradient)
                .chain(&v.jacobian)
                .all(|v| v.is_finite())
        {
            return Ok(TrialOutcome::RejectBacktrack(
                "nonfinite constrained evaluation".into(),
            ));
        }
        self.cache = Some((x.to_vec(), v));
        Ok(TrialOutcome::Accept(()))
    }

    fn at<T>(
        &mut self,
        x: &[f64],
        columns: bool,
        read: impl FnOnce(&Evaluation<F::Detail>) -> T,
    ) -> Trial<T> {
        if let Some(err) = &self.first {
            return Err(err.clone());
        }
        if !self
            .cache
            .as_ref()
            .is_some_and(|(point, v)| point == x && (!columns || !v.gradient.is_empty()))
        {
            if x.len() != self.layout.x_bounds.len() {
                return Err(self
                    .first
                    .insert(defect(Cause::Callback("optimizer shape".into())))
                    .clone());
            }
            if !x.iter().all(|v| v.is_finite()) {
                return Ok(TrialOutcome::RejectBacktrack(
                    "nonfinite trial point".into(),
                ));
            }
            let trial =
                evaluate(&self.model, &x[..self.width], columns, self.count).and_then(|trial| {
                    match trial {
                        TrialOutcome::Accept(rows) => self.save(x, &rows, columns),
                        TrialOutcome::RejectBacktrack(reason) => {
                            Ok(TrialOutcome::RejectBacktrack(reason))
                        }
                    }
                });
            match trial {
                Err(err) => return Err(self.first.insert(err).clone()),
                Ok(TrialOutcome::RejectBacktrack(reason)) => {
                    return Ok(TrialOutcome::RejectBacktrack(reason));
                }
                Ok(TrialOutcome::Accept(())) => {}
            }
        }
        Ok(TrialOutcome::Accept(read(&self.cache.as_ref().unwrap().1)))
    }

    pub(crate) fn run(
        mut self,
        controls: &Controls,
        started: Instant,
        start: Vec<f64>,
        scales: Vec<f64>,
        initial: Option<(Rows, bool)>,
    ) -> Trial<Solution<F::Detail>> {
        if start.iter().any(|v| !v.is_finite()) {
            return Ok(TrialOutcome::RejectBacktrack(
                "nonfinite auxiliary start".into(),
            ));
        }
        if let Some((rows, columns)) = initial
            && let TrialOutcome::RejectBacktrack(reason) = self.save(&start, &rows, columns)?
        {
            return Ok(TrialOutcome::RejectBacktrack(reason));
        }
        self.deadline = started.checked_add(controls.time_limit);
        let options = Options {
            tol: controls.tolerance,
            max_iter: controls.max_iterations,
            seconds: Some(controls.time_limit.as_secs_f64()),
            objective_factor: 1.0,
            feasibility: false,
            free_pressure: false,
            nonreacting_multiphase: false,
            positive_liquid_restart: false,
            start_with_resto: false,
            bound_push: None,
        };
        let problem = Rc::new(RefCell::new(self));
        let result = PounceBackend.solve(
            problem.clone(),
            &Start {
                x: start.clone(),
                warm: None,
            },
            &options,
        );
        let mut problem = problem.borrow_mut();
        if let Some(mut first) = problem.first.take() {
            // Keep a nested driver's own evidence. A local shape defect has only the outer trace.
            if let Err(outer) = result
                && *first.evidence == Default::default()
            {
                first.evidence = outer.evidence;
            }
            return Err(first);
        }
        let outcome = result?;
        let bounds = problem.layout.x_bounds.clone();
        let mut evaluation = None;
        let mut diagnostics = None;
        let mut unavailable = None;
        if let Some(endpoint) = &outcome.evidence.endpoint {
            if outcome.stop.is_some() {
                unavailable = Some("evaluation stopped".into());
            } else {
                match problem.at(&endpoint.x, true, |_| ())? {
                    TrialOutcome::Accept(()) => {
                        let (_, v) = problem.cache.take().unwrap();
                        diagnostics = Some(check(
                            &endpoint.x,
                            &endpoint.dual,
                            &v,
                            &bounds,
                            &scales,
                            controls,
                        )?);
                        evaluation = Some(v);
                    }
                    TrialOutcome::RejectBacktrack(reason) => unavailable = Some(reason),
                }
            }
        } else {
            unavailable = Some("no endpoint".into());
        }
        Ok(TrialOutcome::Accept(Solution {
            start,
            bounds,
            variable_scales: scales,
            outcome,
            evaluation,
            diagnostics,
            unavailable,
        }))
    }
}

impl<F: Formulation> NlpProblem for ConstrainedFit<F> {
    fn layout(&self) -> Layout {
        self.layout.clone()
    }
    fn f(&mut self, x: &[f64]) -> Trial<f64> {
        self.at(x, false, |v| v.objective)
    }
    fn grad_f(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.at(x, true, |v| out.copy_from_slice(&v.gradient))
    }
    fn g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.at(x, false, |v| out.copy_from_slice(&v.values))
    }
    fn jac_g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.at(x, true, |v| out.copy_from_slice(&v.jacobian))
    }
    fn h(&mut self, _: &[f64], _: f64, _: &[f64], _: &mut [f64]) -> Trial {
        Err(self
            .first
            .get_or_insert_with(|| defect(Cause::UnsupportedCurvature))
            .clone())
    }
    fn check_work(&mut self) -> Result<Option<Stop>, DriverDefect> {
        if let Some(err) = &self.first {
            return Err(err.clone());
        }
        if self
            .deadline
            .is_some_and(|deadline| Instant::now() >= deadline)
        {
            return Ok(Some(Stop::WorkLimit));
        }
        self.model
            .borrow_mut()
            .check_work()
            .map_err(|e| self.first.insert(e).clone())
    }
    fn observe(&mut self, it: IterationObservation<'_>) -> Result<Option<Stop>, DriverDefect> {
        if let Some(err) = &self.first {
            return Err(err.clone());
        }
        self.model
            .borrow_mut()
            .observe(it)
            .map_err(|e| self.first.insert(e).clone())
    }
}

/// Recompute residuals in the caller's chart, independent of solver stopping tests.
fn check<T>(
    x: &[f64],
    dual: &Dual,
    v: &Evaluation<T>,
    bounds: &[(f64, f64)],
    scales: &[f64],
    controls: &Controls,
) -> Result<Diagnostics, DriverDefect> {
    let n = x.len();
    if dual.lambda.len() != v.values.len()
        || dual.z_l.len() != n
        || dual.z_u.len() != n
        || !dual
            .lambda
            .iter()
            .chain(&dual.z_l)
            .chain(&dual.z_u)
            .chain(x)
            .all(|v| v.is_finite())
    {
        return Err(defect(Cause::Callback("invalid endpoint or duals".into())));
    }
    let mut gradient = v.gradient.clone();
    let mut primal = ZERO;
    let mut dual_sign = ZERO;
    let mut complementarity = ZERO;
    let mut stationarity = ZERO;
    let mut active_rows = Vec::new();
    for (r, (&value, &lambda)) in v.values.iter().zip(&dual.lambda).enumerate() {
        if -value <= controls.activity_distance {
            active_rows.push(r);
        }
        primal = primal.max(value);
        dual_sign = dual_sign.max(-lambda);
        complementarity = complementarity.max((lambda * value).abs());
        for (c, g) in gradient.iter_mut().enumerate() {
            *g += lambda * v.jacobian[r * n + c];
        }
    }
    let (mut lower_distances, mut upper_distances) = (Vec::new(), Vec::new());
    let (mut active_lower, mut active_upper) = (Vec::new(), Vec::new());
    for c in 0..n {
        let (zl, zu) = (dual.z_l[c], dual.z_u[c]);
        for (distance, z, distances, active) in [
            (
                x[c] - bounds[c].0,
                zl,
                &mut lower_distances,
                &mut active_lower,
            ),
            (
                bounds[c].1 - x[c],
                zu,
                &mut upper_distances,
                &mut active_upper,
            ),
        ] {
            let scaled = distance / scales[c];
            distances.push(scaled);
            if scaled <= controls.activity_distance {
                active.push(c);
            }
            if distance.is_finite() {
                primal = primal.max(-scaled);
                complementarity = complementarity.max((z * distance).abs());
            }
            dual_sign = dual_sign.max(-z);
        }
        let residual = (gradient[c] - zl + zu).abs();
        if !residual.is_finite() {
            return Err(defect(Cause::Callback("nonfinite stationarity".into())));
        }
        stationarity = stationarity.max(residual);
    }
    Ok(Diagnostics {
        primal,
        stationarity,
        dual_sign,
        complementarity,
        feasible: primal <= controls.tolerance,
        stationary: stationarity.max(dual_sign).max(complementarity) <= controls.tolerance,
        lower_distances,
        upper_distances,
        active_lower,
        active_upper,
        active_rows,
    })
}
