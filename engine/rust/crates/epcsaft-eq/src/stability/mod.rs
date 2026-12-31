//! Finite stability searches and neutral tangent-plane minimization.
pub mod grid;
pub mod margin;
pub mod tpd;

pub use grid::{Coverage, Grid, GridError, Node, Schedule, Vertex};
pub use tpd::{TangentPlane, TpdPoint, TpdSearch};

mod addition;
pub(crate) use addition::liquid_packing_bound;
mod discovery;
pub(crate) use discovery::{reservoir_applicable, vanished_phase_stability_from};
mod measure;
mod split;
mod trials;
pub(crate) use trials::{declaration_kind, removed_seed};

pub use crate::problem::{StabilityDescent, StabilityTrial};
pub use discovery::{
    DiscoveryResult, DiscoveryTermination, discover_from, discover_phases, discover_quality,
    discover_with_solid_calorics, recovery_stability, vanished_phase_stability,
};
pub use measure::{prepare_supplied_trials, stability_measure, supplied_trial_measure};
pub use trials::{
    GridOptions, ObservationTrials, PreparedSuppliedTrials, StabilityMeasure, StabilityOptions,
    StabilityReport, StabilitySearchMode, minimize_stationary_trial, same_stability_options,
    stability_test,
};

mod cooling;
pub use cooling::cooling_onset;

mod global;
pub use global::{GlobalStabilityOptions, GlobalStabilityReport, stability_test_global};
mod certified;
pub use certified::{
    CertifiedOptions, CertifiedOutcome, CertifiedParent, CertifiedPhase, Unsupported,
    ideal_distance, stability_test_certified,
};
