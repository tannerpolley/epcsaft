//! Implicit equilibrium actions, admission, numerical estimates and one-sided limits.
pub mod actions;
pub mod admission;
pub mod caloric;
pub mod limits;
pub mod prepared;
pub mod projection;
pub use crate::problem::{SolvedStateActionStatus, SolvedStateObservableKind};
pub use actions::*;
pub use admission::QualifiedState;
pub use caloric::SolvedStateCaloricCenter;
pub use limits::*;
pub use prepared::PreparedSensitivity;

pub mod estimates;
pub mod factor;
pub mod tangent;

pub use estimates::*;
pub use factor::*;
pub use tangent::*;

use crate::math::{LuControls, MathError};

#[derive(Clone, Copy, Debug)]
pub struct SensitivityPolicy {
    pub lu: LuControls,
    pub action_backward_error: f64,
    /// Optional admission limit on the equilibrated infinity condition.
    pub condition_limit: Option<f64>,
    pub polish_correction_limit: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Classification {
    FullRank,
    RankDeficient,
    IllConditioned,
    BackwardErrorExceeded,
    Overflow,
}

#[derive(Debug, Clone, PartialEq)]
pub enum SensitivityError {
    Dimension,
    InvalidInput,
    Overflow,
    RankDeficient {
        rank: usize,
    },
    IllConditioned {
        condition: f64,
    },
    BackwardErrorExceeded(SolveDiagnostics),
    ClampDependent(ClampProbe),
    ClampedSolventRatio {
        phase: usize,
    },
    HigherOrder {
        completed: Vec<Solve>,
        cause: Box<Self>,
    },
    Math(MathError),
}

impl SensitivityError {
    /// Invalid requests and clamp refusals are separate from factor quality.
    pub fn classification(&self) -> Option<Classification> {
        match self {
            Self::RankDeficient { .. } => Some(Classification::RankDeficient),
            Self::IllConditioned { .. } => Some(Classification::IllConditioned),
            Self::BackwardErrorExceeded(_) => Some(Classification::BackwardErrorExceeded),
            Self::Overflow => Some(Classification::Overflow),
            Self::HigherOrder { cause, .. } => cause.classification(),
            _ => None,
        }
    }
}

impl From<MathError> for SensitivityError {
    fn from(error: MathError) -> Self {
        match error {
            MathError::Dimension => Self::Dimension,
            MathError::InvalidInput => Self::InvalidInput,
            MathError::NonFinite => Self::Overflow,
            other => Self::Math(other),
        }
    }
}

type Result<T> = std::result::Result<T, SensitivityError>;

fn finite(value: f64) -> Result<f64> {
    value
        .is_finite()
        .then_some(value)
        .ok_or(SensitivityError::Overflow)
}

fn norm(x: &[f64]) -> f64 {
    x.iter().map(|v| v.abs()).fold(0.0, f64::max)
}

// Ogita–Rump–Oishi Dot2, as in core/linear_error.hpp. Keep both product
// and addition roundoff until cancellation in the whole row has completed.
#[derive(Default, Clone, Copy)]
struct Sum {
    high: f64,
    low: f64,
}

impl Sum {
    fn add_product(&mut self, a: f64, b: f64) {
        let p = a * b;
        let next = self.high + p;
        let part = next - self.high;
        self.low += (self.high - (next - part)) + (p - part) + a.mul_add(b, -p);
        self.high = next;
    }

    fn value(self) -> Result<f64> {
        finite(self.high + self.low)
    }
}

fn dot(a: &[f64], b: &[f64]) -> Result<f64> {
    if a.len() != b.len() {
        return Err(SensitivityError::Dimension);
    }
    let mut sum = Sum::default();
    for (&a, &b) in a.iter().zip(b) {
        sum.add_product(a, b);
    }
    sum.value()
}

mod difference;
pub use difference::{solved_state_difference, solved_state_observable_id};
