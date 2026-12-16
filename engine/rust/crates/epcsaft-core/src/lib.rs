//! Scalar types, physical constants, numerical policy, parameters and diagnostics.

#![forbid(unsafe_code)]

pub mod convergence;
pub mod implicit;
pub mod jet;
pub mod scalar;
pub mod taylor;

pub use convergence::Failure;
pub use jet::Jet;
pub use scalar::{Base, Scalar};
pub use taylor::Taylor;
