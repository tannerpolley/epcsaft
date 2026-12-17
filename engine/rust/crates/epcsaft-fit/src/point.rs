//! A single joint parameter and reconciled-input point, independent of fitting.
use crate::{
    api::{NativeFitRequest, NativeTrialFailure, ObservationStatus},
    design::{DesignStatus, LogTargetEvaluator, LogTargetResult, Refusal, TargetPoint},
    evaluator::{ObservationEvaluator, invalid},
    fit::{declared_start, target_kind, validate_fit_request},
    linear::Matrix,
    observations::{Observation, ObservationKind, ResidualForm},
    workers::FitResult as Result,
};
use epcsaft_core::Parameters;

#[derive(Clone, Debug, Default)]
pub struct FitPoint {
    pub cost: f64,
    pub data_cost: f64,
    pub prior_cost: f64,
    pub gradient: Vec<f64>,
    pub failure: Option<NativeTrialFailure>,
    pub outside_bounds: bool,
}

#[derive(Clone)]
pub struct FitPointEvaluator {
    pub(crate) evaluator: ObservationEvaluator,
    pub(crate) request: NativeFitRequest,
    pub(crate) seed: Parameters,
    screen: bool,
}
impl FitPointEvaluator {
    pub fn new(seed: &Parameters, r: &NativeFitRequest) -> Result<Self> {
        Self::prepare(seed, r, false, false)
    }
    pub(crate) fn prepare(
        seed: &Parameters,
        r: &NativeFitRequest,
        design: bool,
        screen: bool,
    ) -> Result<Self> {
        if r.minimax.is_some()
            || !design
                && !screen
                && r.observations
                    .iter()
                    .any(|o| o.kind == ObservationKind::Stability)
        {
            return Err(invalid(if r.minimax.is_some() {
                "log target does not support minimax"
            } else {
                "log target does not support stability observations"
            }));
        }
        validate_fit_request(seed, r, screen)?;
        let mut request = r.clone();
        if design {
            if request.weights.is_empty() {
                request.weights = vec![1.; r.observations.len()];
            }
            for (w, row) in request.weights.iter_mut().zip(&r.observations) {
                if row.kind == ObservationKind::Stability {
                    *w = 0.;
                }
            }
        }
        Ok(Self {
            evaluator: ObservationEvaluator::new(seed, &request)?,
            request,
            seed: seed.clone(),
            screen,
        })
    }
    pub fn evaluate(&mut self, x: &[f64], gradient: bool) -> Result<FitPoint> {
        self.evaluate_with(x, gradient, &|| false)
    }
    pub fn evaluate_with(
        &mut self,
        x: &[f64],
        gradient: bool,
        poll: &dyn Fn() -> bool,
    ) -> Result<FitPoint> {
        let (lo, hi) = self.bounds();
        if x.len() != lo.len() || self.screen && gradient {
            return Err(invalid("point width or screen gradient"));
        }
        if x.iter()
            .enumerate()
            .any(|(i, &v)| !v.is_finite() || v < lo[i] || v > hi[i])
        {
            return Ok(FitPoint {
                outside_bounds: true,
                ..Default::default()
            });
        }
        match self.evaluator.evaluate_with(x, !self.screen, poll) {
            Ok(v) => Ok(FitPoint {
                cost: v.cost,
                data_cost: v.cost - v.prior_cost,
                prior_cost: v.prior_cost,
                gradient: if gradient {
                    v.objective_gradient.clone()
                } else {
                    vec![]
                },
                ..Default::default()
            }),
            Err(e @ crate::workers::FitError::Interrupted) => Err(e),
            Err(e) => match self.evaluator.failures.last() {
                Some(f) => Ok(FitPoint {
                    failure: Some(f.clone()),
                    ..Default::default()
                }),
                None => Err(e),
            },
        }
    }
    pub fn declared_start(&self) -> Result<Vec<f64>> {
        declared_start(&self.seed, &self.request, &self.evaluator)
    }
    pub fn bounds(&self) -> &(Vec<f64>, Vec<f64>) {
        &self.evaluator.bounds
    }
    pub fn scales(&self) -> Vec<f64> {
        self.evaluator.scales.clone()
    }
    pub fn target_kind(&self) -> &'static str {
        target_kind(&self.request)
    }
    pub fn information_rows(&self) -> Result<Matrix> {
        let v = self
            .evaluator
            .accepted
            .as_ref()
            .filter(|v| v.columns)
            .ok_or(invalid("missing point actions"))?;
        let ids = (0..v.jacobian.rows())
            .filter(|&i| {
                i >= v.rows.len()
                    || v.rows[i].kind != ObservationKind::Stability
                        && v.statuses[i] == ObservationStatus::Available
            })
            .collect::<Vec<_>>();
        Ok(Matrix::from_fn(ids.len(), v.point.len(), |i, j| {
            v.jacobian[(ids[i], j)]
        }))
    }
    pub fn independent_measurement(&self, row: usize) -> Result<bool> {
        if row >= self.request.observations.len() {
            return Err(invalid("measurement index"));
        }
        let Some(u) = &self.request.uncertainty else {
            return Ok(true);
        };
        if u.groups
            .iter()
            .any(|g| !g.inputs.is_empty() && g.rows.contains(&row))
        {
            return Ok(false);
        }
        if let Some(a) = u.covariance.as_ref().or(u.correlation.as_ref())
            && let Some(chart) = self.evaluator.measurement()?
            && let Some(i) = chart.rows().iter().position(|&j| j == row)
        {
            return Ok((0..a.cols()).all(|j| i == j || a[(i, j)] == 0. && a[(j, i)] == 0.));
        }
        Ok(true)
    }
    pub fn design_row(&self, mut row: Observation, weight: f64, x: &[f64]) -> Result<FitPoint> {
        let base = &self.request;
        let k = base.coordinates.coordinates.len();
        if !weight.is_finite()
            || weight < 0.
            || row.kind == ObservationKind::Stability
            || x.len() < k
        {
            return Err(invalid("design row"));
        }
        row.observed = if row.form == ResidualForm::LogRatio {
            1.
        } else {
            0.
        };
        let mut r = NativeFitRequest {
            parameters: base.parameters.clone(),
            thermochemistry: base.thermochemistry.clone(),
            coordinates: base.coordinates.clone(),
            observations: vec![row],
            holds: base.holds.clone(),
            calibration_laws: base.calibration_laws.clone(),
            ..Default::default()
        };
        r.controls.solver_options = base.controls.solver_options.clone();
        let mut e = ObservationEvaluator::new(&self.seed, &r)?;
        match e.evaluate(&x[..k], true) {
            Ok(v) => Ok(FitPoint {
                gradient: v
                    .jacobian
                    .values()
                    .iter()
                    .map(|z| z * weight.sqrt())
                    .collect(),
                ..Default::default()
            }),
            Err(_) => Ok(FitPoint {
                failure: e.failures.pop(),
                ..Default::default()
            }),
        }
    }
}

pub struct NativeLogTargetEvaluator(pub FitPointEvaluator);
impl NativeLogTargetEvaluator {
    pub fn new(seed: &Parameters, r: &NativeFitRequest) -> Result<Self> {
        Ok(Self(FitPointEvaluator::new(seed, r)?))
    }
    pub fn evaluate(&mut self, x: &[f64]) -> Result<LogTargetResult> {
        self.evaluate_with(x, &|| false)
    }
    pub fn evaluate_with(&mut self, x: &[f64], poll: &dyn Fn() -> bool) -> Result<LogTargetResult> {
        let target_kind = self.0.target_kind().into();
        let scales = self.0.scales();
        let coordinates = self.0.request.coordinates.coordinates.len();
        let evaluate_point = |p: &[f64]| {
            let failed = |cause| Refusal {
                outcome: DesignStatus::EvaluationFailed,
                cause,
            };
            let v = self
                .0
                .evaluate_with(p, true, poll)
                .map_err(|e| failed(format!("{e:?}")))?;
            if v.outside_bounds {
                return Err(Refusal {
                    outcome: DesignStatus::OutsideBounds,
                    cause: "outside optimizer bounds".into(),
                });
            }
            if let Some(f) = v.failure {
                return Err(failed(f.message));
            }
            Ok(TargetPoint {
                data_cost: v.data_cost,
                prior_cost: v.prior_cost,
                cost: v.cost,
                gradient: v.gradient,
            })
        };
        let target = LogTargetEvaluator {
            evaluate_point,
            target_kind,
            coordinates,
            scales,
        }
        .evaluate(x)?;
        if poll() {
            return Err(crate::workers::FitError::Interrupted);
        }
        Ok(target)
    }
}
