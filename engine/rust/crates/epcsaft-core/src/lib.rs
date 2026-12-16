//! Scalar types, physical constants, numerical policy, parameters and diagnostics.

#![forbid(unsafe_code)]

pub mod convergence;
pub mod identity;
pub mod numerical_policy;
pub mod parameters;
pub mod physical_constants;
pub mod scalar;
pub mod trace;

pub use convergence::Failure;
pub use parameters::Parameters;
pub use scalar::{Base, Scalar};
