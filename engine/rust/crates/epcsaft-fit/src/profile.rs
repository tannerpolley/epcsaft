//! One fixed base coordinate per refit. Grids and interval limits use base units.
use crate::{
    bootstrap::RefitStart,
    bounds::BoxChart,
    lm::{GaussianPrior, LeastSquaresProblem, LmControls, Objective, RowLoss},
    workers::{Execution, FitBatch, FitError, FitResult, Task, run_fit_candidates},
};

const ZERO: f64 = 0.0;
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ProfileNoiseScale {
    Known,
    Estimated,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ProfileKind {
    Likelihood,
    NonGaussianLikelihood,
    RobustScore,
    Penalized,
    Objective,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ProfileLimitKind {
    Crossed,
    OpenAtBound,
    GridEnd,
    #[default]
    Unavailable,
}

#[derive(Debug, Clone, Copy)]
pub enum Threshold {
    /// A supplied level for twice the cost difference.
    Delta(f64),
    /// A supplied one-degree-of-freedom chi-square or F critical value.
    Critical(f64),
}
impl Threshold {
    fn delta(self, noise: ProfileNoiseScale, variance: Option<f64>) -> FitResult<f64> {
        let v = match (self, noise) {
            (Self::Delta(x), _) | (Self::Critical(x), ProfileNoiseScale::Known) => x,
            (Self::Critical(x), ProfileNoiseScale::Estimated) => {
                x * variance.filter(|s| *s > ZERO).ok_or(FitError::Invalid(
                    "F threshold requires a positive variance factor",
                ))?
            }
        };
        if !v.is_finite() || v <= ZERO {
            return Err(FitError::Invalid(
                "profile thresholds must be finite and positive",
            ));
        }
        Ok(v)
    }
}

pub struct ProfileRequest<'a> {
    pub base: &'a RefitStart,
    pub coordinate: usize,
    pub coordinate_count: usize,
    /// Optimizer bounds include nuisance inputs. q = offset + scale * optimizer[coordinate].
    pub lower: &'a [f64],
    pub upper: &'a [f64],
    pub offset: f64,
    pub scale: f64,
    pub active_distance: f64,
    pub grid: &'a [f64],
    pub thresholds: &'a [Threshold],
    pub noise: ProfileNoiseScale,
    pub variance_factor: Option<f64>,
    pub rows: &'a [RowLoss],
    pub priors: &'a [GaussianPrior],
    pub robust_score: bool,
    pub controls: LmControls,
    pub point_iterations: &'a [usize],
}
#[derive(Debug, Default, PartialEq)]
pub struct ProfilePoint {
    pub q_k: f64,
    pub cost: Option<f64>,
    pub delta: Option<f64>,
    pub delta_scaled: Option<f64>,
    pub fit: RefitStart,
}
#[derive(Debug, Default, PartialEq)]
pub struct ProfileLimit {
    pub kind: ProfileLimitKind,
    pub bracket: Option<[f64; 2]>,
    pub interpolated: Option<f64>,
}
#[derive(Debug, PartialEq)]
pub struct ProfileInterval {
    pub threshold: f64,
    pub lower: ProfileLimit,
    pub upper: ProfileLimit,
}
#[derive(Debug, PartialEq)]
pub struct ProfileResult {
    pub kind: ProfileKind,
    pub noise: ProfileNoiseScale,
    pub chi_square_calibrated: bool,
    pub time_limit_reached: bool,
    pub base_q: f64,
    pub points: Vec<ProfilePoint>,
    pub intervals: Vec<ProfileInterval>,
    pub largest_delta: Option<f64>,
    pub lower_minimum_point: Option<usize>,
}
/// Supply physical coordinates and any stability penalty at the replayed endpoint.
pub trait ProfileModel: LeastSquaresProblem {
    fn endpoint(&self, x: &[f64]) -> (Vec<f64>, f64) {
        (x.to_vec(), ZERO)
    }
}
fn limit(
    points: &[ProfilePoint],
    side: &[usize],
    threshold: f64,
    mut q: f64,
    bound: f64,
) -> ProfileLimit {
    let mut delta = ZERO;
    for &i in side {
        let p = &points[i];
        let Some(next) = p.delta else {
            return ProfileLimit::default();
        };
        if next >= threshold {
            let w = (threshold - delta) / (next - delta);
            return ProfileLimit {
                kind: ProfileLimitKind::Crossed,
                bracket: Some([q, p.q_k]),
                interpolated: Some((1.0 - w) * q + w * p.q_k),
            };
        }
        q = p.q_k;
        delta = next;
    }
    ProfileLimit {
        kind: if q == bound {
            ProfileLimitKind::OpenAtBound
        } else {
            ProfileLimitKind::GridEnd
        },
        ..Default::default()
    }
}
impl ProfileRequest<'_> {
    fn encode(&self, q: f64) -> f64 {
        ((q - self.offset) / self.scale)
            .clamp(self.lower[self.coordinate], self.upper[self.coordinate])
    }
    fn sweep(
        &self,
        model: &mut impl ProfileModel,
        task: &Task<'_>,
        indices: &[usize],
    ) -> FitResult<Vec<(usize, ProfilePoint)>> {
        let mut start = self.base.optimizer.clone();
        let mut points = Vec::new();
        for &i in indices {
            task.run.check()?;
            if task.run.expired() {
                break;
            }
            let q = self.grid[i];
            let k = self.coordinate;
            start[k] = self.encode(q);
            let mut lower = self.lower.to_vec();
            let mut upper = self.upper.to_vec();
            lower[k] = start[k];
            upper[k] = start[k];
            let bounds = BoxChart::new(lower, upper, self.active_distance)?;
            let objective = Objective {
                bounds: &bounds,
                rows: self.rows,
                priors: self.priors,
            };
            let mut controls = self.controls;
            if !self.point_iterations.is_empty() {
                controls.max_iterations = self.point_iterations[i]
            }
            let mut point = ProfilePoint {
                q_k: q,
                ..Default::default()
            };
            match task.solve(model, &start, &objective, controls)? {
                Err(e) => {
                    point.fit = RefitStart {
                        status: "failed".into(),
                        termination: "evaluation_failed".into(),
                        message: format!("{e:?}"),
                        first_failure: Some(e),
                        trial_failures: 1,
                        jacobian_evaluations: 1,
                        ..Default::default()
                    }
                }
                Ok(solution) => {
                    let (physical, penalty) = model.endpoint(&solution.x);
                    point.cost = Some(solution.cost);
                    point.fit = RefitStart::from_solution(solution, 0, physical);
                    point.fit.stability_cost = penalty;
                    if point.fit.converged() {
                        start.clone_from(&point.fit.optimizer);
                        if penalty == ZERO && self.base.stability_cost == ZERO {
                            let delta = 2.0 * (point.fit.cost - self.base.cost);
                            point.delta = Some(delta);
                            point.delta_scaled = self
                                .variance_factor
                                .filter(|v| *v > ZERO)
                                .map(|v| delta / v);
                        }
                    }
                }
            }
            points.push((i, point));
        }
        Ok(points)
    }
}

pub fn profile_likelihood<M: ProfileModel>(
    r: &ProfileRequest<'_>,
    run: Execution<'_>,
    factory: impl Fn(usize) -> M + Sync,
) -> FitResult<ProfileResult> {
    let base = r.base;
    let k = r.coordinate;
    if k >= r.coordinate_count
        || r.coordinate_count > base.optimizer.len()
        || !base.converged()
        || !r.scale.is_finite()
        || r.scale <= ZERO
        || !r.offset.is_finite()
        || r.grid.is_empty()
        || r.thresholds.is_empty()
        || !r.point_iterations.is_empty()
            && (r.point_iterations.len() != r.grid.len() || r.point_iterations.contains(&0))
    {
        return Err(FitError::Invalid(
            "profile requires a usable converged base, valid coordinate, grid and iteration budgets",
        ));
    }
    BoxChart::new(r.lower.to_vec(), r.upper.to_vec(), r.active_distance)?
        .validate(&base.optimizer)?;
    let decode = |x: f64| r.offset + r.scale * x;
    let (lo, hi, q) = (
        decode(r.lower[k]),
        decode(r.upper[k]),
        decode(base.optimizer[k]),
    );
    if !q.is_finite()
        || r.grid.iter().any(|&v| {
            !v.is_finite() || !(lo..=hi).contains(&v) || !((v - r.offset) / r.scale).is_finite()
        })
    {
        return Err(FitError::Invalid(
            "profile grid must be finite and inside coordinate bounds",
        ));
    }
    let thresholds = r
        .thresholds
        .iter()
        .map(|t| t.delta(r.noise, r.variance_factor))
        .collect::<FitResult<Vec<_>>>()?;
    let mut order: Vec<_> = (0..r.grid.len()).collect();
    order.sort_by(|&i, &j| r.grid[i].total_cmp(&r.grid[j]));
    if order.windows(2).any(|w| r.grid[w[0]] == r.grid[w[1]]) {
        return Err(FitError::Invalid("profile grid values must be distinct"));
    }
    let split = order.partition_point(|&i| r.grid[i] < q);
    order[..split].reverse();
    let center = order.get(split).copied().filter(|&i| r.grid[i] == q);
    let sides = [
        &order[..split],
        &order[split + usize::from(center.is_some())..],
    ];
    let mut points: Vec<_> = r
        .grid
        .iter()
        .map(|&q_k| ProfilePoint {
            q_k,
            fit: RefitStart {
                status: "not_run".into(),
                termination: "time_limit".into(),
                message: "profile run time exhausted before the point started".into(),
                ..Default::default()
            },
            ..Default::default()
        })
        .collect();
    let mut store = |rows: Vec<Vec<(usize, ProfilePoint)>>| {
        for (i, p) in rows.into_iter().flatten() {
            points[i] = p
        }
    };
    if let Some(i) = center {
        store(
            run_fit_candidates(FitBatch::Profile, 1, run, &factory, |model, t| {
                r.sweep(model, t, &[i])
            })?
            .values,
        );
    }
    store(
        run_fit_candidates(FitBatch::Profile, 2, run, &factory, |model, t| {
            r.sweep(model, t, sides[t.index])
        })?
        .values,
    );
    let stability =
        base.stability_cost != ZERO || points.iter().any(|p| p.fit.stability_cost != ZERO);
    let kind = if !r.priors.is_empty() {
        ProfileKind::Penalized
    } else if r.rows.iter().any(|v| v.loss != crate::loss::Loss::None) {
        if r.robust_score {
            ProfileKind::RobustScore
        } else {
            ProfileKind::NonGaussianLikelihood
        }
    } else if !stability && r.noise == ProfileNoiseScale::Known {
        ProfileKind::Likelihood
    } else {
        ProfileKind::Objective
    };
    let anchor = base.stability_cost == ZERO && center.is_none_or(|i| points[i].delta.is_some());
    let intervals = thresholds
        .into_iter()
        .map(|threshold| {
            let end = |side, bound| {
                if anchor {
                    limit(&points, side, threshold, q, bound)
                } else {
                    ProfileLimit::default()
                }
            };
            ProfileInterval {
                threshold,
                lower: end(sides[0], lo),
                upper: end(sides[1], hi),
            }
        })
        .collect();
    let largest_delta = points.iter().filter_map(|p| p.delta).reduce(f64::max);
    let lower_minimum_point = center
        .into_iter()
        .chain(sides.into_iter().flatten().copied())
        .filter(|&i| {
            points[i].fit.converged()
                && base.cost - points[i].fit.cost > r.controls.function_tolerance * base.cost.abs()
        })
        .min_by(|&i, &j| points[i].fit.cost.total_cmp(&points[j].fit.cost));
    Ok(ProfileResult {
        kind,
        noise: r.noise,
        chi_square_calibrated: kind == ProfileKind::Likelihood
            && base.active_lower.is_empty()
            && base.active_upper.is_empty()
            && base.rank == base.optimizer.len(),
        time_limit_reached: run.expired(),
        base_q: q,
        points,
        intervals,
        largest_delta,
        lower_minimum_point,
    })
}
