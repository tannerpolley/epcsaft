//! Declared observations, parameter regression and fit diagnostics.

#![forbid(unsafe_code)]

pub mod api;
pub mod bootstrap;
pub mod bounds;
pub mod coordinates;
pub mod covariance;
pub mod design;
pub mod evaluator;
pub mod fit;
pub mod fit_measurement;
pub mod global_search;
pub mod hydration;
pub mod information;
pub mod linear;
pub mod lm;
pub mod loss;
pub mod minimax;
pub mod observations;
pub mod pareto;
pub mod point;
pub mod profile;
pub mod residual;
pub mod spectral;
pub mod workers;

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
