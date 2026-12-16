//! Residual forms, check metrics, and scalar residual evaluation.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ResidualForm {
    #[default]
    Difference,
    LogRatio,
}

use crate::api::{CheckMetric, ObservationStatus};
use epcsaft_core::numerical_policy::LOG_RATIO_NEAR_UNITY;
use std::f64::consts::LN_10;

pub type ResidualError = ObservationStatus;

pub fn validate_residual_declaration(
    form: ResidualForm,
    observed: f64,
    scale: f64,
) -> Result<(), ResidualError> {
    if !observed.is_finite() || (form == ResidualForm::Difference && !scale.is_finite()) {
        return Err(ObservationStatus::Nonfinite);
    }
    match form {
        ResidualForm::Difference if scale <= 0. => Err(ObservationStatus::InadmissibleTrial),
        ResidualForm::LogRatio if observed <= 0. => Err(ObservationStatus::NonpositiveLogArgument),
        _ => Ok(()),
    }
}

fn finite(value: f64) -> Result<f64, ResidualError> {
    value
        .is_finite()
        .then_some(value)
        .ok_or(ObservationStatus::Nonfinite)
}

fn validate_prediction(
    form: ResidualForm,
    already_logged: bool,
    prediction: f64,
) -> Result<(), ResidualError> {
    finite(prediction)?;
    if form == ResidualForm::LogRatio && !already_logged && prediction <= 0. {
        return Err(ObservationStatus::NonpositiveLogArgument);
    }
    Ok(())
}

pub fn residual(
    form: ResidualForm,
    already_logged: bool,
    prediction: f64,
    observed: f64,
    scale: f64,
) -> Result<f64, ResidualError> {
    validate_residual_declaration(form, observed, scale)?;
    validate_prediction(form, already_logged, prediction)?;
    finite(match form {
        ResidualForm::Difference => (prediction - observed) / scale,
        ResidualForm::LogRatio if already_logged => prediction - observed.ln(),
        ResidualForm::LogRatio => {
            let gap = (prediction - observed) / observed;
            if gap.abs() <= LOG_RATIO_NEAR_UNITY.value {
                gap.ln_1p()
            } else {
                prediction.ln() - observed.ln()
            }
        }
    })
}

pub fn residual_slope(
    form: ResidualForm,
    already_logged: bool,
    prediction: f64,
    scale: f64,
) -> Result<f64, ResidualError> {
    validate_prediction(form, already_logged, prediction)?;
    finite(match form {
        ResidualForm::Difference => {
            validate_residual_declaration(form, prediction, scale)?;
            scale.recip()
        }
        ResidualForm::LogRatio if already_logged => 1.,
        ResidualForm::LogRatio => prediction.recip(),
    })
}

/// Signed native or decade error and derivative, before absolute aggregation.
pub fn check_error(
    metric: CheckMetric,
    form: ResidualForm,
    already_logged: bool,
    prediction: f64,
    observed: f64,
) -> Option<(f64, f64)> {
    let (chart, divisor) = match metric {
        CheckMetric::AbsoluteDifference => (ResidualForm::Difference, 1.),
        CheckMetric::AbsoluteLog10Ratio if already_logged => (form, LN_10),
        CheckMetric::AbsoluteLog10Ratio => (ResidualForm::LogRatio, LN_10),
    };
    Some((
        residual(chart, already_logged, prediction, observed, 1.).ok()? / divisor,
        residual_slope(chart, already_logged, prediction, 1.).ok()? / divisor,
    ))
}
