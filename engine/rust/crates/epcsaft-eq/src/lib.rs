#![forbid(unsafe_code)]

//! Equilibrium problem compilation, solution, stability, continuation and solver adapters.

pub mod activities;
pub mod boundary;
pub mod boundary_event;
pub mod characteristic;
pub mod cloud_shadow;
pub mod compile;
pub mod continuation;
pub mod critical;
pub mod declared;
pub mod driver;
pub mod envelope;
pub mod feed;
pub mod inventory;
pub mod layout;
pub mod loading;
pub mod math;
pub mod nlp;
pub mod nlp_view;
pub mod open;
pub mod problem;
pub mod property_diagram;
pub mod pure_saturation;
pub mod pure_solid_loci;
pub mod rows;
pub mod sensitivity;
pub mod solid_family;
pub mod solid_lcp;
pub mod solids;
pub mod source;
pub mod spinodal;
pub mod stability;
pub mod stoichiometry;
pub mod superancillary;

pub mod asl_record;
pub mod comparison;
pub mod pathology;
pub use asl_record::{AslFeedMap, AslPhase, AslSolid, EquilibriumAslRecord};
pub use comparison::*;
pub use driver::{EquilibriumStart, EquilibriumStartsResult, solve_equilibrium_starts};
pub use pathology::*;
pub use sensitivity::{solved_state_difference, solved_state_observable_id};
pub use stability::{cooling_onset, minimize_stationary_trial};

pub use boundary_event::{
    ContactBracket, EventPolicy, EventSide, EventStatus, Minimum, MonitorEvidence, MonitorOptions,
    PathEvent, SegmentRequest, SegmentResult, Transition, trace_segments, trace_segments_into,
};

pub mod phase_diagram;
pub use phase_diagram::*;
pub mod critical_loci;
pub use critical_loci::*;
