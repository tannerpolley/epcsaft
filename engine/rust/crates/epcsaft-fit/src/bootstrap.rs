//! Grouped resampling and summaries that keep undecided draws in the denominator.
use crate::{
    global_search::Mt19937_64,
    lm::{Solution, Termination},
    workers::{Execution, FitBatch, FitError, FitResult, Task, run_fit_candidates},
};
use std::time::Instant;
const ZERO: f64 = 0.0;
const ONE: f64 = 1.0;

pub type Multiplicities = Vec<Vec<usize>>;
pub fn bootstrap_multiplicities(
    groups: usize,
    draws: usize,
    seed: u64,
) -> FitResult<Multiplicities> {
    if groups == 0 || draws == 0 {
        return Err(FitError::Invalid("positive group and draw counts required"));
    }
    let mut rng = Mt19937_64::new(seed);
    let mut table = vec![vec![0; groups]; draws];
    for row in &mut table {
        for _ in 0..groups {
            row[rng.integer(groups)] += 1
        }
    }
    Ok(table)
}

#[derive(Debug, Clone, PartialEq)]
pub enum Resample {
    /// Counts in ascending order of positive-weight group labels.
    Multiplicities(Vec<usize>),
    /// Synthetic observed values, in observation order.
    Observations(Vec<f64>),
}
pub enum Noise<'a> {
    /// Exchangeable, already centered residuals on the observation scale.
    Residual(&'a [f64]),
    /// Independent normal errors with a declared standard deviation per row.
    Gaussian(&'a [f64]),
}
pub fn bootstrap_observations(
    fitted: &[f64],
    noise: Noise<'_>,
    draws: usize,
    seed: u64,
) -> FitResult<Vec<Resample>> {
    let scales = match noise {
        Noise::Residual(x) | Noise::Gaussian(x) => x,
    };
    if fitted.is_empty()
        || draws == 0
        || scales.len() != fitted.len()
        || matches!(noise, Noise::Gaussian(_)) && scales.iter().any(|&s| s < ZERO)
    {
        return Err(FitError::Invalid("invalid bootstrap noise or dimensions"));
    }
    crate::finite(fitted)?;
    crate::finite(scales)?;
    let mut rng = Mt19937_64::new(seed);
    (0..draws)
        .map(|_| {
            let values: Vec<_> = fitted
                .iter()
                .enumerate()
                .map(|(i, &value)| {
                    value
                        + match noise {
                            Noise::Residual(x) => x[rng.integer(x.len())],
                            Noise::Gaussian(s) => {
                                s[i] * (-2.0 * (-rng.uniform()).ln_1p()).sqrt()
                                    * (std::f64::consts::TAU * rng.uniform()).cos()
                            }
                        }
                })
                .collect();
            crate::finite(&values)?;
            Ok(Resample::Observations(values))
        })
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Default)]
pub enum RefitClass {
    #[default]
    NoCandidate,
    RankDeficient,
    Unusable,
    NegativeCurvature,
    Limit,
    Estimate,
}

/// Common diagnostics for local fits. The optimizer includes any input corrections.
#[derive(Debug, Default, Clone, PartialEq)]
pub struct RefitStart {
    pub status: String,
    pub termination: String,
    pub message: String,
    pub usable: bool,
    pub cost: f64,
    pub seconds: f64,
    pub projected_gradient_norm: f64,
    pub rank: usize,
    pub iterations: usize,
    pub residual_evaluations: usize,
    pub jacobian_evaluations: usize,
    pub optimizer: Vec<f64>,
    pub physical: Vec<f64>,
    pub active_lower: Vec<usize>,
    pub active_upper: Vec<usize>,
    pub first_failure: Option<crate::lm::EvaluationError>,
    pub trial_failures: usize,
    pub stability_weighted_residuals: Vec<(usize, f64)>,
    pub stability_cost: f64,
    pub covariance_outcome: String,
    pub information_margin: Option<f64>,
    pub negative_curvature: bool,
}
impl RefitStart {
    /// The model supplies endpoint rank and physical coordinates, including any dependent values.
    pub fn from_solution(s: Solution, rank: usize, physical: Vec<f64>) -> Self {
        let status = match s.termination {
            Termination::Settled | Termination::AllPinned => "converged",
            Termination::IterationLimit | Termination::TimeLimit => "limit_reached",
            Termination::Failure | Termination::Stalled => "failed",
        };
        Self {
            status: status.into(),
            termination: match s.termination {
                Termination::Settled | Termination::AllPinned => "convergence",
                Termination::IterationLimit | Termination::TimeLimit | Termination::Stalled => {
                    "no_convergence"
                }
                Termination::Failure => "failure",
            }
            .into(),
            usable: status != "failed" && s.cost.is_finite(),
            optimizer: s.x,
            physical,
            rank,
            cost: s.cost,
            projected_gradient_norm: s.projected_gradient,
            iterations: s.iterations.len(),
            jacobian_evaluations: s.evaluations,
            trial_failures: s.failures.len(),
            first_failure: s.failures.into_iter().next(),
            ..Self::default()
        }
    }
    pub fn converged(&self) -> bool {
        self.usable && self.status == "converged" && self.cost.is_finite()
    }
}
pub type Prediction = Result<f64, String>;
#[derive(Debug, Default, Clone, PartialEq)]
pub struct BootstrapRecord {
    pub index: usize,
    pub process_id: u32,
    pub outcome: RefitClass,
    pub message: String,
    pub multiplicities: Vec<usize>,
    pub starts: Vec<RefitStart>,
    pub selected_start: Option<usize>,
    pub predictions: Vec<Prediction>,
}
pub fn classify_refit(record: &mut BootstrapRecord, dimension: usize) {
    record.outcome = RefitClass::NoCandidate;
    record.selected_start = None;
    for (j, s) in record.starts.iter().enumerate() {
        let class = if s.status == "limit_reached" {
            RefitClass::Limit
        } else if s.status != "converged" {
            RefitClass::NoCandidate
        } else if !s.usable || !s.cost.is_finite() || s.physical.iter().any(|x| !x.is_finite()) {
            RefitClass::Unusable
        } else if s.negative_curvature {
            RefitClass::NegativeCurvature
        } else if s.rank < dimension {
            RefitClass::RankDeficient
        } else {
            RefitClass::Estimate
        };
        record.outcome = record.outcome.max(class);
        if class == RefitClass::Estimate
            && record
                .selected_start
                .is_none_or(|i| s.cost < record.starts[i].cost)
        {
            record.selected_start = Some(j)
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct RefitRange {
    pub level: f64,
    pub missing_cutoff: f64,
    pub refit: Option<(f64, f64)>,
    pub outer: Option<(f64, f64)>,
}
#[derive(Debug, Default, Clone, PartialEq)]
pub struct RefitStatistics {
    pub missing: usize,
    pub mean: Option<f64>,
    pub standard_deviation: Option<f64>,
    pub bias: Option<f64>,
    pub ranges: Vec<RefitRange>,
}
fn mean(x: &[f64]) -> f64 {
    x.iter().sum::<f64>() / x.len() as f64
}
fn sample_covariance(x: &[f64], y: &[f64], a: f64, b: f64) -> f64 {
    x.iter().zip(y).map(|(u, v)| (u - a) * (v - b)).sum::<f64>() / (x.len() - 1) as f64
}
fn covariance(columns: &[Vec<f64>]) -> Vec<f64> {
    if columns.first().is_none_or(|x| x.len() < 2) {
        return vec![];
    }
    let means: Vec<_> = columns.iter().map(|x| mean(x)).collect();
    let mut matrix = Vec::new();
    for (i, x) in columns.iter().enumerate() {
        for (j, y) in columns.iter().enumerate() {
            matrix.push(sample_covariance(x, y, means[i], means[j]))
        }
    }
    matrix
}
pub fn refit_statistics(
    mut x: Vec<f64>,
    total: usize,
    reference: Option<f64>,
    levels: &[f64],
) -> FitResult<RefitStatistics> {
    if x.len() > total || levels.iter().any(|&v| !(v > ZERO && v < ONE)) {
        return Err(FitError::Invalid("invalid refit count or range level"));
    }
    crate::finite(&x)?;
    let mut out = RefitStatistics {
        missing: total - x.len(),
        ..Default::default()
    };
    if !x.is_empty() {
        let m = mean(&x);
        out.mean = Some(m);
        out.bias = reference.map(|v| m - v);
        if x.len() > 1 {
            out.standard_deviation = Some(sample_covariance(&x, &x, m, m).sqrt())
        }
        x.sort_by(f64::total_cmp);
    }
    let quantiles = |at: f64| {
        let i = at as usize;
        let j = (i + 1).min(x.len() - 1);
        let fraction = at - i as f64;
        let blend = |a, b| (1.0 - fraction) * x[a] + fraction * x[b];
        (blend(i, j), blend(x.len() - 1 - i, x.len() - 1 - j))
    };
    let span = total.saturating_sub(1) as f64;
    let missing = out.missing as f64;
    // Form the boundary once from integer ranks to retain exact equality there.
    let limit = if total > 1 {
        (span - 2.0 * missing) / span
    } else {
        ONE
    };
    for &level in levels {
        let p = (1.0 - level) / 2.0;
        let cutoff = if level == limit { missing } else { span * p };
        out.ranges.push(RefitRange {
            level,
            missing_cutoff: cutoff,
            refit: (!x.is_empty()).then(|| quantiles((x.len() - 1) as f64 * p)),
            outer: (!x.is_empty() && level <= limit)
                .then(|| quantiles((cutoff - missing).max(ZERO))),
        });
    }
    Ok(out)
}

#[derive(Debug, Default)]
pub struct BootstrapResult {
    pub start_rule: String,
    pub missing: usize,
    pub group_labels: Vec<usize>,
    pub records: Vec<BootstrapRecord>,
    pub selected_counts: Vec<usize>,
    pub lower_mass: Vec<f64>,
    pub upper_mass: Vec<f64>,
    pub physical: Vec<RefitStatistics>,
    pub predictions: Vec<RefitStatistics>,
    pub physical_covariance: Vec<f64>,
    pub prediction_covariance: Vec<f64>,
    pub complete_predictions: usize,
    pub base_predictions: Vec<Prediction>,
}
pub fn summarize_bootstrap(
    mut result: BootstrapResult,
    base: &RefitStart,
    levels: &[f64],
) -> FitResult<BootstrapResult> {
    let n = result.records.len();
    let q = result.base_predictions.len();
    let mut physical = vec![vec![]; base.physical.len()];
    let mut predictions = vec![vec![]; q];
    let mut complete = predictions.clone();
    result.missing = 0;
    result.complete_predictions = 0;
    result.selected_counts.fill(0);
    result.lower_mass = vec![0.0; base.optimizer.len()];
    result.upper_mass = result.lower_mass.clone();
    let invalid = FitError::Invalid("inconsistent bootstrap record");
    for draw in &result.records {
        let Some(i) = draw.selected_start else {
            result.missing += 1;
            continue;
        };
        *result
            .selected_counts
            .get_mut(i)
            .ok_or_else(|| invalid.clone())? += 1;
        let s = draw.starts.get(i).ok_or_else(|| invalid.clone())?;
        if s.physical.len() != physical.len() || draw.predictions.len() != q {
            return Err(invalid);
        }
        for (col, &v) in physical.iter_mut().zip(&s.physical) {
            col.push(v)
        }
        for (indices, mass) in [
            (&s.active_lower, &mut result.lower_mass),
            (&s.active_upper, &mut result.upper_mass),
        ] {
            for &index in indices {
                *mass.get_mut(index).ok_or_else(|| invalid.clone())? += 1.0
            }
        }
        let full = q > 0
            && draw
                .predictions
                .iter()
                .all(|v| v.as_ref().is_ok_and(|x| x.is_finite()));
        result.complete_predictions += usize::from(full);
        for (j, row) in draw.predictions.iter().enumerate() {
            if let Ok(v) = row
                && v.is_finite()
            {
                predictions[j].push(*v);
                if full {
                    complete[j].push(*v)
                }
            }
        }
    }
    if n > 0 {
        for mass in result.lower_mass.iter_mut().chain(&mut result.upper_mass) {
            *mass /= n as f64
        }
    }
    result.physical_covariance = covariance(&physical);
    result.prediction_covariance = covariance(&complete);
    result.physical = physical
        .into_iter()
        .zip(&base.physical)
        .map(|(x, &v)| refit_statistics(x, n, Some(v), levels))
        .collect::<FitResult<_>>()?;
    result.predictions = predictions
        .into_iter()
        .zip(&result.base_predictions)
        .map(|(x, v)| refit_statistics(x, n, v.as_ref().ok().copied(), levels))
        .collect::<FitResult<_>>()?;
    Ok(result)
}

pub struct BootstrapRequest<'a> {
    pub base: &'a RefitStart,
    /// None excludes a zero-weight row from group sampling.
    pub groups: &'a [Option<usize>],
    pub draws: &'a [Resample],
    pub levels: &'a [f64],
    pub starts: Option<&'a [Vec<f64>]>,
}
pub trait BootstrapModel {
    /// Multiplicities arrive expanded to the original row order. Apply them outside the loss.
    /// Return failed local fits as records. Reserve errors for interrupts and defects.
    fn refit(&mut self, draw: &Resample, start: &[f64], task: &Task<'_>) -> FitResult<RefitStart>;
    fn predict(&mut self, _optimizer: &[f64]) -> Vec<Prediction> {
        vec![]
    }
}
pub fn bootstrap_fit<M: BootstrapModel>(
    request: &BootstrapRequest<'_>,
    run: Execution<'_>,
    factory: impl Fn(usize) -> M + Sync,
) -> FitResult<BootstrapResult> {
    let base = request.base;
    let default = std::slice::from_ref(&base.optimizer);
    let starts = request.starts.unwrap_or(default);
    if !base.converged()
        || base.optimizer.is_empty()
        || starts.is_empty()
        || request.draws.is_empty()
        || request.levels.is_empty()
        || starts
            .iter()
            .any(|x| x.len() != base.optimizer.len() || crate::finite(x).is_err())
    {
        return Err(FitError::Invalid("invalid bootstrap base, starts or draws"));
    }
    crate::finite(&base.optimizer)?;
    crate::finite(&base.physical)?;
    refit_statistics(vec![], 0, None, request.levels)?;
    let mut labels: Vec<_> = request.groups.iter().flatten().copied().collect();
    labels.sort_unstable();
    labels.dedup();
    let groups: Vec<_> = request
        .groups
        .iter()
        .map(|label| label.map(|v| labels.binary_search(&v).unwrap()))
        .collect();
    let mut records = Vec::new();
    for (index, draw) in request.draws.iter().enumerate() {
        let multiplicities = match draw {
            Resample::Multiplicities(m) if !labels.is_empty() && m.len() == labels.len() => {
                m.clone()
            }
            Resample::Observations(x) if !x.is_empty() && x.len() == groups.len() => {
                crate::finite(x)?;
                vec![]
            }
            _ => return Err(FitError::Invalid("resample width")),
        };
        records.push(BootstrapRecord {
            index,
            multiplicities,
            message: "time limit before refit".into(),
            ..Default::default()
        });
    }
    run.check()?;
    let base_predictions = factory(0).predict(&base.optimizer);
    let rows = run_fit_candidates(
        FitBatch::Bootstrap,
        records.len(),
        run,
        &factory,
        |model, task| {
            let mut row = records[task.index].clone();
            row.process_id = std::process::id();
            row.message.clear();
            let expanded;
            let sample = match &request.draws[task.index] {
                Resample::Multiplicities(m) => {
                    expanded = Resample::Multiplicities(
                        groups.iter().map(|g| g.map_or(1, |i| m[i])).collect(),
                    );
                    &expanded
                }
                draw => draw,
            };
            for start in starts {
                task.run.check()?;
                if task.run.expired() {
                    row.message = "time limit during multi-start".into();
                    break;
                }
                let begin = Instant::now();
                let mut fit = model.refit(sample, start, task)?;
                fit.seconds = begin.elapsed().as_secs_f64();
                row.starts.push(fit);
            }
            classify_refit(&mut row, base.optimizer.len());
            if let Some(i) = row.selected_start {
                row.predictions = model.predict(&row.starts[i].optimizer);
                for value in &mut row.predictions {
                    if value.as_ref().is_ok_and(|v| !v.is_finite()) {
                        *value = Err("nonfinite prediction".into())
                    }
                }
            }
            Ok(row)
        },
    )?;
    for (slot, row) in records.iter_mut().zip(rows.values) {
        *slot = row
    }
    summarize_bootstrap(
        BootstrapResult {
            start_rule: if request.starts.is_some() {
                "declared_starts"
            } else {
                "base_optimum"
            }
            .into(),
            group_labels: labels,
            records,
            selected_counts: vec![0; starts.len()],
            base_predictions,
            ..Default::default()
        },
        base,
        request.levels,
    )
}
