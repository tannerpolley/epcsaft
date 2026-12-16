//! Admission of explicit input documents for both Engine bindings.

pub mod asl_record;
mod domains;

pub use domains::{
    DomainBound, DomainBounds, DomainLimit, DomainParameters, DomainPoint, DomainQuantity,
    OutsideDomain, admit_domains, outside_domains,
};

// core/numerical_policy.hpp, COMPOSITION_SUM_TOLERANCE.
const COMPOSITION_SUM_TOLERANCE: f64 = 1.0e-12;
