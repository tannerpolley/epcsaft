//! Scalar types, physical constants, numerical policy, parameters and diagnostics.

#![forbid(unsafe_code)]

pub mod convergence;
pub mod identity;
pub mod implicit;
pub mod interval;
pub mod jet;
pub mod linear_error;
pub mod math;
pub mod numerical_policy;
pub mod parameters;
pub mod physical_constants;
pub mod scalar;
pub mod taylor;
pub mod trace;
pub mod wider;

pub use convergence::Failure;
pub use jet::Jet;
pub use parameters::Parameters;
pub use scalar::{Base, Scalar};
pub use taylor::Taylor;
pub use wider::WiderFloat;
