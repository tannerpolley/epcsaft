//! Admission of explicit input documents for both Engine bindings.

pub mod asl_record;
mod document;
mod domains;
pub mod polymer;
mod properties;
pub use crate::parameters::properties::property_coordinates;
pub use document::{
    ParameterDocument, ParameterEntry, build_parameters, fitted_document, prepare_thermochemistry,
};

pub use domains::{
    DomainBound, DomainBounds, DomainLimit, DomainParameters, DomainPoint, DomainQuantity,
    OutsideDomain, admit_domains, outside_domains,
};

// core/numerical_policy.hpp, COMPOSITION_SUM_TOLERANCE.
const COMPOSITION_SUM_TOLERANCE: f64 =
    epcsaft_core::numerical_policy::COMPOSITION_SUM_TOLERANCE.value;
