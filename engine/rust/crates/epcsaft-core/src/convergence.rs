use core::fmt;

/// Typed failure returned by native core and EOS operations.
#[derive(Clone, Debug, PartialEq)]
pub enum Failure {
    Declaration(String, Option<Box<Convergence>>),
    Domain(String),
    Convergence(Box<Convergence>),
    Arithmetic(&'static str),
    Shape(&'static str),
    Unavailable { order: usize, cause: String },
}

impl fmt::Display for Failure {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Declaration(msg, _) => write!(f, "declaration error: {msg}"),
            Self::Domain(msg) => write!(f, "domain error: {msg}"),
            Self::Convergence(conv) => write!(f, "convergence failure: {}", describe(conv)),
            Self::Arithmetic(msg) => write!(f, "arithmetic error: {msg}"),
            Self::Shape(msg) => write!(f, "shape error: {msg}"),
            Self::Unavailable { order, cause } => {
                write!(f, "unavailable at order {order}: {cause}")
            }
        }
    }
}

impl std::error::Error for Failure {}
use crate::numerical_policy::{FLOOR_MARGIN, STALL_WINDOW, SolverOption, SolverOptions, Tolerance};
use core::fmt::Write;
use std::{collections::VecDeque, sync::Arc};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
#[repr(u8)]
pub enum Stop {
    Converged,
    ConvergedToFloor,
    #[default]
    Stalled,
    BudgetExhausted,
    LeftDomain,
    Singular,
    Infeasible,
    Nonfinite,
    IllConditioned,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
#[repr(u8)]
pub enum WorkLimit {
    #[default]
    None,
    Deadline,
    Iterations,
    AttemptIterations,
    Evaluations,
    HessianCalls,
    Attempts,
    RecoveryPath,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ConditioningObservation {
    pub operation: String,
    pub basis: String,
    pub norm: String,
    pub method: String,
    pub cause: String,
    pub point_kind: String,
    pub criterion: String,
    pub dimension: usize,
    pub rank: usize,
    pub precision_bits: usize,
    pub iteration: usize,
    pub attempt: Option<usize>,
    pub stage: Option<usize>,
    pub phase: Option<usize>,
    pub component: Option<usize>,
    pub threshold: f64,
    pub condition: f64,
    pub matrix_norm: f64,
    pub error: f64,
    pub criterion_value: f64,
    pub export_displacement: f64,
    pub coordinates: Vec<f64>,
    pub row_scale: Vec<f64>,
    pub column_scale: Vec<f64>,
    pub controls: Vec<f64>,
    pub available: bool,
}
impl Default for ConditioningObservation {
    fn default() -> Self {
        Self {
            operation: String::new(),
            basis: String::new(),
            norm: String::new(),
            method: String::new(),
            cause: "not_evaluated".into(),
            point_kind: "last_linearization".into(),
            criterion: String::new(),
            dimension: 0,
            rank: 0,
            precision_bits: f64::MANTISSA_DIGITS as usize,
            iteration: 0,
            attempt: None,
            stage: None,
            phase: None,
            component: None,
            threshold: 0.0,
            condition: f64::INFINITY,
            matrix_norm: f64::NAN,
            error: f64::NAN,
            criterion_value: f64::NAN,
            export_displacement: f64::NAN,
            coordinates: vec![],
            row_scale: vec![],
            column_scale: vec![],
            controls: vec![],
            available: false,
        }
    }
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct NumericalRank {
    pub basis: String,
    pub dimension: usize,
    pub rank: usize,
    pub threshold: f64,
    pub observation: ConditioningObservation,
    pub first_conditioning_warning: Option<Arc<ConditioningObservation>>,
}
pub fn observe_conditioning(
    record: &mut NumericalRank,
    mut incoming: ConditioningObservation,
    point: &[f64],
) {
    if incoming.error == f64::INFINITY {
        incoming.cause = "nonfinite_projection".into()
    }
    incoming.basis.clone_from(&record.basis);
    incoming.rank = record.rank;
    incoming.dimension = record.dimension;
    incoming.threshold = record.threshold;
    if record.first_conditioning_warning.is_none()
        && (matches!(
            incoming.cause.as_str(),
            "rank_deficient" | "nonfinite_inverse" | "association_pivot_refusal"
        ) || incoming.error == f64::INFINITY
            || incoming.error > incoming.criterion_value)
    {
        let mut warning = incoming.clone();
        warning.coordinates = point.to_vec();
        record.first_conditioning_warning = Some(Arc::new(warning))
    }
    record.observation = incoming;
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Convergence {
    pub residual: f64,
    pub criterion: Option<Tolerance>,
    pub floor: Option<f64>,
    pub amplification: Option<f64>,
    pub contraction: Option<f64>,
    pub iterations: usize,
    pub evaluations: usize,
    pub stop: Stop,
    pub cause: String,
    pub rank: Option<Arc<NumericalRank>>,
    pub backward_error: Option<f64>,
    pub limit: WorkLimit,
}
pub fn refusal(cause: String, limit: WorkLimit) -> Convergence {
    Convergence {
        residual: f64::NAN,
        cause,
        limit,
        ..Default::default()
    }
}
pub fn stopping_criterion(record: &mut Convergence, options: &SolverOptions, i: SolverOption) {
    record.criterion = Some(options.criterion(i))
}
pub fn classify(
    residual: f64,
    criterion: &Tolerance,
    floor: Option<f64>,
    contraction: Option<f64>,
    budget_hit: bool,
    amplification: Option<f64>,
    resolved_bracket: bool,
) -> Stop {
    if !residual.is_finite()
        || [floor, contraction, amplification]
            .into_iter()
            .flatten()
            .any(|v| !v.is_finite())
    {
        Stop::Nonfinite
    } else if resolved_bracket || residual <= criterion.value {
        Stop::Converged
    } else if floor.is_some_and(|v| residual <= FLOOR_MARGIN.value * v) {
        Stop::ConvergedToFloor
    } else if budget_hit && contraction.unwrap_or_default() < 1.0 {
        Stop::BudgetExhausted
    } else {
        Stop::Stalled
    }
}
#[derive(Default, Debug, Clone)]
pub struct ResidualHistory {
    values: VecDeque<f64>,
}
impl ResidualHistory {
    pub fn clear(&mut self) {
        self.values.clear()
    }
    pub fn push(&mut self, residual: f64) -> Result<(), Failure> {
        if !residual.is_finite() {
            return Err(Failure::Arithmetic("nonfinite residual history"));
        }
        self.values.push_back(residual);
        if self.values.len() > STALL_WINDOW.value as usize + 1 {
            self.values.pop_front();
        }
        Ok(())
    }
    pub fn contraction(&self) -> Option<f64> {
        if self.values.len() <= STALL_WINDOW.value as usize || self.values[0] <= 0.0 {
            return None;
        }
        Some((self.values.back()? / self.values[0]).powf(1.0 / STALL_WINDOW.value))
    }
}
pub fn stop_name(stop: Stop) -> &'static str {
    match stop {
        Stop::Converged => "converged",
        Stop::ConvergedToFloor => "converged_to_floor",
        Stop::Stalled => "stalled",
        Stop::BudgetExhausted => "budget_exhausted",
        Stop::LeftDomain => "left_domain",
        Stop::Singular => "singular",
        Stop::Infeasible => "infeasible",
        Stop::Nonfinite => "nonfinite",
        Stop::IllConditioned => "ill_conditioned",
    }
}
// Match the diagnostic %.17g convention, including the exponent cutoffs.
pub fn optional_number(v: Option<f64>) -> String {
    let Some(v) = v else { return "absent".into() };
    if !v.is_finite() {
        return if v.is_nan() {
            if v.is_sign_negative() { "-nan" } else { "nan" }.into()
        } else {
            v.to_string()
        };
    }
    let sci = format!("{v:.16e}");
    let (mantissa, exponent) = sci.split_once('e').unwrap();
    let exp = exponent.parse::<i32>().unwrap();
    let trim = |s: String| {
        if s.contains('.') {
            s.trim_end_matches('0').trim_end_matches('.').to_owned()
        } else {
            s
        }
    };
    if (-4..17).contains(&exp) {
        trim(format!("{v:.*}", (16 - exp) as usize))
    } else {
        format!("{}e{exp:+03}", trim(mantissa.into()))
    }
}
pub fn describe(r: &Convergence) -> String {
    let (name, value) = r.criterion.map_or(("absent", 0.0), |t| (t.name, t.value));
    let mut s = format!(
        "{}: residual {} against {} {} after {} iterations, contraction {}, floor {}, amplification {}",
        stop_name(r.stop),
        optional_number(Some(r.residual)),
        name,
        optional_number(Some(value)),
        r.iterations,
        optional_number(r.contraction),
        optional_number(r.floor),
        optional_number(r.amplification)
    );
    if !r.cause.is_empty() {
        write!(s, "; {}", r.cause).unwrap()
    }
    if let Some(rank) = &r.rank {
        write!(
            s,
            "; {} rank {}/{}; threshold {}",
            rank.basis,
            rank.rank,
            rank.dimension,
            optional_number(Some(rank.threshold))
        )
        .unwrap()
    }
    if r.backward_error.is_some() {
        write!(s, "; backward error {}", optional_number(r.backward_error)).unwrap()
    }
    s
}
#[derive(Debug, Clone, PartialEq)]
pub struct DifferenceCheck {
    pub label: String,
    pub status: String,
    pub cause: String,
    pub exact: f64,
    pub difference: f64,
    pub step: f64,
    pub roundoff: f64,
    pub ratio: f64,
}
impl Default for DifferenceCheck {
    fn default() -> Self {
        Self {
            label: String::new(),
            status: "nonfinite".into(),
            cause: String::new(),
            exact: f64::NAN,
            difference: f64::NAN,
            step: f64::NAN,
            roundoff: f64::NAN,
            ratio: f64::NAN,
        }
    }
}
pub fn admit_difference_parameters(step: f64, tau: f64, kappa: f64) -> Result<(), Failure> {
    if [step, tau, kappa]
        .into_iter()
        .all(|v| v.is_finite() && v > 0.0)
    {
        Ok(())
    } else {
        Err(Failure::Declaration(
            "difference step, tau and kappa must be finite and positive".into(),
            None,
        ))
    }
}
#[allow(clippy::too_many_arguments)]
pub fn difference_check(
    label: String,
    exact: f64,
    plus: f64,
    minus: f64,
    floor_plus: f64,
    floor_minus: f64,
    step: f64,
    tau: f64,
    kappa: f64,
) -> Result<DifferenceCheck, Failure> {
    admit_difference_parameters(step, tau, kappa)?;
    let difference = (plus - minus) / (2.0 * step);
    let roundoff = (floor_plus + floor_minus) / (2.0 * step);
    let mut c = DifferenceCheck {
        label,
        exact,
        difference,
        step,
        roundoff,
        ..Default::default()
    };
    if exact.is_finite() && difference.is_finite() && roundoff.is_finite() {
        let error = (difference - exact).abs();
        let allowance = tau * exact.abs() + kappa * roundoff;
        c.ratio = if allowance > 0.0 {
            error / allowance
        } else if error == 0.0 {
            0.0
        } else {
            f64::INFINITY
        };
        c.status = if c.ratio <= 1.0 { "passed" } else { "failed" }.into()
    }
    Ok(c)
}
