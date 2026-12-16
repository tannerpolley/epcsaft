//! Scalar types, physical constants, numerical policy, parameters and diagnostics.

#![forbid(unsafe_code)]

pub mod convergence;
pub mod linear_error;
pub mod scalar;
pub mod wider;

pub use convergence::Failure;
pub use scalar::{Base, Scalar};
pub use wider::WiderFloat;
