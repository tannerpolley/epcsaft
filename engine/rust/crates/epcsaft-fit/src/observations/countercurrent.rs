//! Two-liquid countercurrent extraction cascade observations and implicit link sensitivities.

use epcsaft_eq::declared::DeclaredProblem;

/// Declared two-liquid countercurrent cascade.
#[derive(Clone, Debug, Default)]
pub struct Countercurrent {
    pub stages: Vec<DeclaredProblem>,
    pub fixed_feeds: Vec<Vec<f64>>,
    pub aqueous_transfer: Vec<Vec<f64>>,
    pub organic_transfer: Vec<Vec<f64>>,
    pub volume_m3: f64,
    pub link_tolerance: f64,
    pub max_sweeps: usize,
}
