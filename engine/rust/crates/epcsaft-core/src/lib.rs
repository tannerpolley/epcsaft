//! Scalar types, physical constants, numerical policy, parameters and diagnostics.

#![forbid(unsafe_code)]

pub mod convergence;
pub mod scalar;

pub use convergence::Failure;
pub use scalar::{Base, Scalar};
