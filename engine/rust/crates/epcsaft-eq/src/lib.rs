#![forbid(unsafe_code)]

//! Equilibrium problem compilation, solution, stability, continuation and solver adapters.

pub mod activities;
pub mod boundary;
pub mod boundary_event;
pub mod characteristic;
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
pub mod problem;
pub mod pure_saturation;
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
