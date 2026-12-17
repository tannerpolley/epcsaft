//! Design in the free interest coordinates of a whitened joint Jacobian.
use crate::{
    Error, Result, finite,
    information::{Columns, InformationStatus, ProjectedInformation, project_information},
    linear::Matrix,
    spectral::SpectralControls,
};
const ZERO: f64 = 0.0;
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum DesignStatus {
    #[default]
    Available,
    OutsideBounds,
    EvaluationFailed,
    CandidateNotIndependent,
    SingularBaseInformation,
}
#[derive(Debug, Clone, PartialEq)]
pub struct Refusal {
    pub outcome: DesignStatus,
    pub cause: String,
}

/// Rows of a shared uncertainty declaration, in covariance order.
pub struct Measurements<'a> {
    pub observations: usize,
    pub rows: &'a [usize],
    pub shared_inputs: &'a [usize],
    pub covariance: Option<&'a Matrix>,
}
impl Measurements<'_> {
    fn independent(&self, row: usize) -> Result<bool> {
        if row >= self.observations {
            return Err(Error::InvalidInput);
        }
        if self.shared_inputs.contains(&row) {
            return Ok(false);
        }
        let Some(m) = self.covariance else {
            return Ok(true);
        };
        if m.rows() != self.rows.len() || m.cols() != self.rows.len() {
            return Err(Error::Shape);
        }
        let Some(i) = self.rows.iter().position(|&r| r == row) else {
            return Ok(true);
        };
        Ok((0..m.cols()).all(|j| i == j || m[(i, j)] == ZERO && m[(j, i)] == ZERO))
    }
}
/// An independent observation has no derivatives with respect to the base
/// experiment's latent measurement errors. Supply its row in interest order.
#[derive(Debug, Clone)]
pub struct DesignCandidate {
    pub row: std::result::Result<Vec<f64>, Refusal>,
    pub weight: f64,
    pub measurement_row: Option<usize>,
}
impl DesignCandidate {
    pub fn independent(row: Vec<f64>) -> Self {
        Self {
            row: Ok(row),
            weight: 1.0,
            measurement_row: None,
        }
    }
}
#[derive(Debug, Default, Clone)]
pub struct DesignScore {
    pub outcome: DesignStatus,
    pub failure: Option<String>,
    pub row: Vec<f64>,
    pub delta_d: Option<f64>,
    pub lambda_min: Option<f64>,
    pub trace_inverse: Option<f64>,
    pub g: Option<f64>,
}
#[derive(Debug)]
pub struct DesignStep {
    pub candidate: usize,
    pub log_determinant: f64,
    pub lambda_min: f64,
    pub trace_inverse: f64,
    pub g: Option<f64>,
}
#[derive(Debug, Default)]
pub struct DesignResult {
    pub failure: Option<crate::api::NativeTrialFailure>,
    pub outcome: DesignStatus,
    pub rank: usize,
    pub log_determinant: Option<f64>,
    pub lambda_min: f64,
    pub trace_inverse: Option<f64>,
    pub g: Option<f64>,
    pub candidates: Vec<DesignScore>,
    pub predictions: Vec<DesignScore>,
    pub greedy: Vec<DesignStep>,
}
fn evaluate(
    row: &DesignCandidate,
    columns: &Columns<'_>,
    measurements: Option<&Measurements<'_>>,
) -> Result<DesignScore> {
    if let Some(i) = row.measurement_row
        && !measurements.ok_or(Error::InvalidInput)?.independent(i)?
    {
        return Ok(DesignScore {
            outcome: DesignStatus::CandidateNotIndependent,
            ..Default::default()
        });
    }
    if !row.weight.is_finite() || row.weight < ZERO {
        return Err(Error::InvalidInput);
    }
    let values = match &row.row {
        Ok(v) => v,
        Err(e) => {
            return Ok(DesignScore {
                outcome: e.outcome,
                failure: Some(e.cause.clone()),
                ..Default::default()
            });
        }
    };
    if values.len() != columns.interest.len() {
        return Err(Error::Shape);
    }
    finite(values)?;
    let row = values.iter().map(|v| v * row.weight.sqrt()).collect();
    Ok(DesignScore {
        row,
        ..Default::default()
    })
}
fn append(j: &Matrix, columns: &Columns<'_>, row: &[f64]) -> Matrix {
    let mut extra = vec![0.0; j.cols()];
    for (&i, &v) in columns.interest.iter().zip(row) {
        extra[i] = v
    }
    Matrix::from_fn(j.rows() + 1, j.cols(), |i, k| {
        if i < j.rows() { j[(i, k)] } else { extra[k] }
    })
}
fn eigen_min(info: &ProjectedInformation) -> f64 {
    if info.status == InformationStatus::FullRank {
        info.singular_values[info.rank - 1].powi(2)
    } else {
        ZERO
    }
}
fn log_det(info: &ProjectedInformation) -> f64 {
    2.0 * info.singular_values.iter().map(|v| v.ln()).sum::<f64>()
}
fn trace(info: &ProjectedInformation) -> f64 {
    info.singular_values.iter().map(|v| v.recip().powi(2)).sum()
}
/// Apply the inverse square root in the right singular basis, avoiding a normal-equations inverse.
fn action(info: &ProjectedInformation, columns: &Columns<'_>, row: &[f64]) -> Vec<f64> {
    (0..info.rank)
        .map(|k| {
            let mut component = 0.0;
            let mut free = 0;
            for (j, &i) in columns.interest.iter().enumerate() {
                if columns.active_bounds.contains(&i) {
                    continue;
                }
                component += info.right_vectors[(free, k)]
                    * (row[j] / columns.column_scales[i] * columns.scales[j]);
                free += 1;
            }
            component / info.singular_values[k]
        })
        .collect()
}
fn squared_norm(v: &[f64]) -> f64 {
    v.iter().map(|x| x * x).sum()
}
fn maximum_variance(
    info: &ProjectedInformation,
    columns: &Columns<'_>,
    predictions: &[DesignScore],
) -> Option<f64> {
    predictions
        .iter()
        .filter(|p| p.outcome == DesignStatus::Available)
        .map(|p| squared_norm(&action(info, columns, &p.row)))
        .reduce(f64::max)
}

/// EqID: regression_design_information. Greedy D selection permits replicate experiments.
pub fn score_design(
    j: &Matrix,
    columns: &Columns<'_>,
    controls: SpectralControls,
    measurements: Option<&Measurements<'_>>,
    candidates: &[DesignCandidate],
    prediction_set: Option<&[DesignCandidate]>,
    greedy_count: usize,
) -> Result<DesignResult> {
    Ok(score_with_interrupt(
        j,
        columns,
        controls,
        measurements,
        candidates,
        prediction_set,
        greedy_count,
        &|| false,
    )?
    .expect("uninterrupted design"))
}

// Interrupts can arrive after all observation actions have completed, while
// the information matrices for candidate additions or replicates are built.
#[allow(clippy::too_many_arguments)]
pub(crate) fn score_with_interrupt(
    j: &Matrix,
    columns: &Columns<'_>,
    controls: SpectralControls,
    measurements: Option<&Measurements<'_>>,
    candidates: &[DesignCandidate],
    prediction_set: Option<&[DesignCandidate]>,
    greedy_count: usize,
    poll: &dyn Fn() -> bool,
) -> Result<Option<DesignResult>> {
    let mut base = project_information(j, columns, controls)?;
    let rows = |items: &[DesignCandidate]| {
        items
            .iter()
            .map(|r| evaluate(r, columns, measurements))
            .collect::<Result<Vec<_>>>()
    };
    let mut result = DesignResult {
        rank: base.rank,
        lambda_min: eigen_min(&base),
        candidates: rows(candidates)?,
        predictions: rows(prediction_set.unwrap_or_default())?,
        ..Default::default()
    };
    let predictions = if prediction_set.is_none() {
        result.candidates.clone()
    } else if result
        .predictions
        .iter()
        .all(|p| p.outcome == DesignStatus::Available)
    {
        result.predictions.clone()
    } else {
        vec![]
    };
    if base.status != InformationStatus::FullRank {
        result.outcome = DesignStatus::SingularBaseInformation
    }
    for score in &mut result.candidates {
        if poll() {
            return Ok(None);
        }
        if score.outcome != DesignStatus::Available {
            continue;
        }
        let updated = project_information(&append(j, columns, &score.row), columns, controls)?;
        score.lambda_min = Some(eigen_min(&updated));
        score.outcome = result.outcome;
        if score.outcome == DesignStatus::Available {
            score.delta_d = Some(squared_norm(&action(&base, columns, &score.row)).ln_1p());
            if updated.status == InformationStatus::FullRank {
                score.trace_inverse = Some(trace(&updated));
                score.g = maximum_variance(&updated, columns, &predictions);
            }
        }
    }
    if result.outcome != DesignStatus::Available {
        return Ok(Some(result));
    }
    result.log_determinant = Some(log_det(&base));
    result.trace_inverse = Some(trace(&base));
    result.g = maximum_variance(&base, columns, &predictions);
    let mut joint = j.clone();
    for _ in 0..greedy_count {
        if poll() {
            return Ok(None);
        }
        let mut best = None;
        let mut gain = ZERO;
        for (i, c) in result.candidates.iter().enumerate() {
            if c.outcome != DesignStatus::Available {
                continue;
            }
            let delta = squared_norm(&action(&base, columns, &c.row)).ln_1p();
            if best.is_none() || delta > gain {
                best = Some(i);
                gain = delta
            }
        }
        let Some(candidate) = best else { break };
        joint = append(&joint, columns, &result.candidates[candidate].row);
        base = project_information(&joint, columns, controls)?;
        if base.status != InformationStatus::FullRank {
            return Err(Error::Singular);
        }
        result.greedy.push(DesignStep {
            candidate,
            log_determinant: log_det(&base),
            lambda_min: eigen_min(&base),
            trace_inverse: trace(&base),
            g: maximum_variance(&base, columns, &predictions),
        });
    }
    Ok(Some(result))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TargetColumnRole {
    Coordinate,
    MeasuredInput,
}
pub struct TargetPoint {
    pub data_cost: f64,
    pub prior_cost: f64,
    pub cost: f64,
    pub gradient: Vec<f64>,
}
#[derive(Debug)]
pub struct LogTargetResult {
    pub outcome: DesignStatus,
    pub failure: Option<String>,
    pub target_kind: String,
    pub column_roles: Vec<TargetColumnRole>,
    pub data_term: Option<f64>,
    pub prior_term: Option<f64>,
    pub log_target: Option<f64>,
    pub gradient: Vec<f64>,
    pub base_gradient: Vec<f64>,
}
pub struct LogTargetEvaluator<F> {
    pub evaluate_point: F,
    pub target_kind: String,
    pub coordinates: usize,
    pub scales: Vec<f64>,
}
impl<F: FnMut(&[f64]) -> std::result::Result<TargetPoint, Refusal>> LogTargetEvaluator<F> {
    /// EqID: regression_log_target. Report signed terms in both coordinate charts.
    pub fn evaluate(&mut self, x: &[f64]) -> Result<LogTargetResult> {
        if self.coordinates > x.len()
            || self.scales.len() != x.len()
            || self.scales.iter().any(|&s| !s.is_finite() || s <= ZERO)
        {
            return Err(Error::InvalidInput);
        }
        let mut out = LogTargetResult {
            outcome: DesignStatus::Available,
            failure: None,
            target_kind: self.target_kind.clone(),
            column_roles: (0..x.len())
                .map(|i| {
                    if i < self.coordinates {
                        TargetColumnRole::Coordinate
                    } else {
                        TargetColumnRole::MeasuredInput
                    }
                })
                .collect(),
            data_term: None,
            prior_term: None,
            log_target: None,
            gradient: vec![],
            base_gradient: vec![],
        };
        match (self.evaluate_point)(x) {
            Err(e) => {
                out.outcome = e.outcome;
                out.failure = Some(e.cause)
            }
            Ok(p) => {
                if p.gradient.len() != x.len() {
                    return Err(Error::Shape);
                }
                let base: Vec<_> = p
                    .gradient
                    .iter()
                    .zip(&self.scales)
                    .map(|(g, s)| -g / s)
                    .collect();
                if finite(&base).is_err() || finite(&[p.data_cost, p.prior_cost, p.cost]).is_err() {
                    out.outcome = DesignStatus::EvaluationFailed;
                    out.failure = Some("nonfinite target or base-value gradient".into());
                } else {
                    out.data_term = Some(-p.data_cost);
                    out.prior_term = Some(-p.prior_cost);
                    out.log_target = Some(-p.cost);
                    out.gradient = p.gradient.into_iter().map(|g| -g).collect();
                    out.base_gradient = base;
                }
            }
        }
        Ok(out)
    }
}
