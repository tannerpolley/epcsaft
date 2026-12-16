#![forbid(unsafe_code)]

//! Equilibrium problem compilation, solution, stability, continuation and solver adapters.

pub mod activities;
pub mod boundary_event;
pub mod characteristic;
pub mod compile;
pub mod critical;
pub mod declared;
pub mod driver;
pub mod feed;
pub mod inventory;
pub mod layout;
pub mod math;
pub mod nlp;
pub mod nlp_view;
pub mod problem;
pub mod rows;
pub mod sensitivity;
pub mod solid_family;
pub mod solid_lcp;
pub mod solids;
pub mod spinodal;
pub mod stability;
pub mod stoichiometry;
