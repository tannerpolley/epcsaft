//! Declared observations, parameter regression and fit diagnostics.

#![forbid(unsafe_code)]

pub mod bounds;
pub mod covariance;
pub mod information;
pub mod linear;
pub mod lm;
pub mod loss;
pub mod minimax;
pub mod pareto;
pub mod spectral;

/// Numerical and declaration failures shared by the dense fit kernels.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    Shape,
    InvalidInput,
    NonFinite,
    NotSymmetric,
    NotPositiveDefinite,
    Singular,
    Indefinite,
    SweepLimit,
}

pub type Result<T> = std::result::Result<T, Error>;

fn finite(values: &[f64]) -> Result<()> {
    if values.iter().all(|x| x.is_finite()) {
        Ok(())
    } else {
        Err(Error::NonFinite)
    }
}
