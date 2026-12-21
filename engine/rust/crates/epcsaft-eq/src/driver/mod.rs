//! One equilibrium driver. Coordinates and persisted duals are always physical.
//! A caller passing a work ledger must reuse it in every nested solve.
mod attempt;
mod endpoint;
mod polish;
mod recovery;

use crate::stability::StabilityReport;
use crate::{
    compile::{CompiledSystem, lu_controls},
    layout::{Coordinate, RowKind},
    math::*,
    nlp::{self, Dual, NlpBackend, PounceBackend, SolveOutcome, Status, Stop},
    nlp_view::EquilibriumNlpView,
    problem::*,
    rows::{self, PhasePoint, PrepareOptions},
    sensitivity::{self, SensitivityPolicy},
    solids,
};
use epcsaft_core::convergence::{ConditioningObservation, NumericalRank, observe_conditioning};
use epcsaft_core::numerical_policy as policy;
use std::sync::Arc;
use std::time::{Duration, Instant};

pub use attempt::{cold_start, newton_eligible};
pub use endpoint::{NullMode, TopologyEvent, admit_null_mode, check_topology};
pub use epcsaft_core::convergence::WorkLimit;
pub use recovery::{SourceRecovery, continue_compiled, solve_compiled_with_recovery, solve_policy};

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct Work {
    pub attempts: usize,
    pub iterations: usize,
    pub evaluations: usize,
    pub hessian_calls: usize,
}
impl Work {
    fn since(self, previous: Self) -> Self {
        Self {
            attempts: self.attempts - previous.attempts,
            iterations: self.iterations - previous.iterations,
            evaluations: self.evaluations - previous.evaluations,
            hessian_calls: self.hessian_calls - previous.hessian_calls,
        }
    }
}
#[derive(Debug)]
pub struct DriverLimits {
    pub remaining: Work,
    pub attempt_iterations: Option<usize>,
    /// Solver work counts each corrector point once.
    pub consumed: Work,
    publication_replays: usize,
    pub deadline: Option<Instant>,
    pub first_defect: Option<nlp::DriverDefect>,
    recovering: bool,
}
impl Default for DriverLimits {
    fn default() -> Self {
        Self::new(&Default::default())
    }
}
impl DriverLimits {
    pub fn new(l: &EquilibriumWorkLimits) -> Self {
        Self {
            attempt_iterations: l.attempt_iterations,
            remaining: Work {
                attempts: l.attempts.unwrap_or(usize::MAX),
                iterations: l.iterations.unwrap_or(usize::MAX),
                evaluations: usize::MAX,
                hessian_calls: usize::MAX,
            },
            deadline: l
                .seconds
                .and_then(|x| Duration::try_from_secs_f64(x).ok())
                .and_then(|d| Instant::now().checked_add(d)),
            consumed: Work::default(),
            publication_replays: 0,
            first_defect: None,
            recovering: false,
        }
    }
    pub fn work_limit(&self) -> WorkLimit {
        if self.expired() {
            WorkLimit::Deadline
        } else if self.remaining.iterations == 0 {
            WorkLimit::Iterations
        } else if self.remaining.evaluations == 0 {
            WorkLimit::Evaluations
        } else if self.remaining.hessian_calls == 0 {
            WorkLimit::HessianCalls
        } else if self.remaining.attempts == 0 {
            WorkLimit::Attempts
        } else {
            WorkLimit::None
        }
    }
    pub fn expired(&self) -> bool {
        self.deadline.is_some_and(|d| Instant::now() >= d)
    }
    pub fn exhausted(&self) -> bool {
        self.work_limit() != WorkLimit::None
    }
    pub fn charge(&mut self, w: Work) {
        for (left, used, count) in [
            (
                &mut self.remaining.attempts,
                &mut self.consumed.attempts,
                w.attempts,
            ),
            (
                &mut self.remaining.iterations,
                &mut self.consumed.iterations,
                w.iterations,
            ),
            (
                &mut self.remaining.evaluations,
                &mut self.consumed.evaluations,
                w.evaluations,
            ),
            (
                &mut self.remaining.hessian_calls,
                &mut self.consumed.hessian_calls,
                w.hessian_calls,
            ),
        ] {
            *left = left.saturating_sub(count);
            *used = used.saturating_add(count);
        }
    }
    /// The shared evaluation cap also pays for rematerializing accepted points.
    pub fn budget_spent(&self) -> Work {
        Work {
            evaluations: self.consumed.evaluations + self.publication_replays,
            ..self.consumed
        }
    }
    fn charge_publications(&mut self, count: usize) {
        self.remaining.evaluations = self.remaining.evaluations.saturating_sub(count);
        self.publication_replays += count;
    }
    fn evaluate(&mut self) -> Result<()> {
        if self.expired() || self.remaining.evaluations == 0 {
            return Err(DeclaredError::Budget(None));
        }
        self.charge(Work {
            evaluations: 1,
            ..Default::default()
        });
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum SolveOrigin {
    #[default]
    Declaration,
    /// A compiled solve through a caller-supplied optimizer.
    Backend,
    OrderedStart,
    Coordinate,
    Nested,
    Recovery,
    Discovery,
    WarmFallback,
}
#[derive(Clone, Debug, Default)]
pub struct StartPoint {
    pub coordinates: Vec<f64>,
    pub warm: Option<Dual>,
    pub origin: SolveOrigin,
    /// Previous densities (mol/m³) when correcting an anchored branch.
    pub anchors: Vec<f64>,
    pub log_packing_lower_bound: Option<(usize, f64)>,
    pub trial: bool,
    /// Restart from a certified finite liquid transfer out of a vapor reservoir.
    pub positive_liquid_restart: bool,
}
impl StartPoint {
    pub fn coordinates(coordinates: Vec<f64>) -> Self {
        Self {
            coordinates,
            origin: SolveOrigin::Coordinate,
            ..Default::default()
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AttemptKind {
    Newton,
    Cold,
    Warm,
    PhysicalAmounts,
    LiquidSplit,
}
#[derive(Clone, Debug)]
pub struct Attempt {
    pub kind: AttemptKind,
    pub origin: SolveOrigin,
    pub work: Work,
    pub limit: WorkLimit,
    pub solver_settings: Option<SolverSettings>,
    pub status: Option<Status>,
    pub topology_event: TopologyEvent,
    pub residual_norm: f64,
    pub failure: Option<DeclaredError>,
}
#[derive(Clone, Debug)]
pub struct SolverSettings {
    pub options: nlp::Options,
    pub bound_push: f64,
    pub warm_mu: Option<f64>,
}
#[derive(Clone, Debug)]
pub struct ClampedSpecies {
    pub phase: usize,
    pub species: usize,
    pub fraction: f64,
    pub affinity: f64,
    pub violation: f64,
}
#[derive(Clone, Default)]
pub struct CriticalSearch {
    pub seeds: Vec<[f64; 2]>,
    pub results: Vec<EquilibriumResult>,
    pub added_work: Vec<(usize, usize, usize)>,
    pub scheduled: usize,
    pub selected: Option<usize>,
    pub budget_exhausted: bool,
}
#[derive(Clone)]
pub struct EquilibriumResult {
    pub compiled: CompiledSystem,
    pub success: bool,
    /// A converged corrector may still fail branch admission on a path.
    pub(crate) branch_refused: bool,
    pub converged: bool,
    pub converged_to_floor: bool,
    pub requested_tolerance_met: bool,
    pub raw_point: Vec<f64>,
    pub state: Option<PhasePoint>,
    pub raw_residuals: Vec<f64>,
    pub numerical_residuals: Vec<f64>,
    pub classified_residuals: Vec<f64>,
    pub residual_norm: f64,
    pub objective: f64,
    pub floor: f64,
    pub correction: Vec<f64>,
    pub correction_floor: Vec<f64>,
    pub estimate_failure: Option<DeclaredError>,
    pub active_solids: Vec<bool>,
    pub solid_candidate: Option<solids::SolidCandidate>,
    pub clamped_species: Vec<ClampedSpecies>,
    pub(crate) trial_bound_species: Vec<usize>,
    pub reduced_hessian_ok: bool,
    pub reduced_hessian_minimum: Option<f64>,
    pub reduced_hessian_equilibrated: Option<f64>,
    pub reduced_hessian_band: Option<f64>,
    pub mechanical_slope_ok: bool,
    pub unstable: bool,
    pub topology_event: TopologyEvent,
    pub vanished_phase: Option<(usize, f64, Vec<f64>)>,
    pub vanished_phase_stability: Option<Arc<StabilityReport>>,
    pub recovery_stability: Option<Arc<StabilityReport>>,
    pub critical_search: Option<CriticalSearch>,
    pub rank_records: Vec<Arc<NumericalRank>>,
    pub linear_solve_diagnostics: Option<LinearSolveDiagnostics>,
    pub message_suffix: String,
    pub generic_rank: Option<usize>,
    pub attempts: Vec<Attempt>,
    pub solver_settings: Option<SolverSettings>,
    pub work_consumed: Work,
    pub optimizer_outcome: Option<SolveOutcome>,
    pub dual: Option<Dual>,
    pub first_numerical_failure: Option<epcsaft_core::convergence::Convergence>,
    pub first_failure: Option<DeclaredError>,
    pub failure: Option<DeclaredError>,
}
impl EquilibriumResult {
    /// Common diagnostic for a rejected declared split in API and ASL results.
    pub fn phase_disappearance_message(&self) -> Option<String> {
        let TopologyEvent::PhaseDisappearance(i) = self.topology_event else {
            return None;
        };
        Some(format!(
            "phase {} vanished: its amount reached at most PHASE_DISAPPEARANCE_AMOUNT of the feed; the declared split was rejected",
            self.compiled.phases()[i].name
        ))
    }

    pub(crate) fn empty(c: &CompiledSystem) -> Self {
        Self {
            compiled: c.clone(),
            success: false,
            branch_refused: false,
            converged: false,
            converged_to_floor: false,
            requested_tolerance_met: false,
            raw_point: vec![],
            state: None,
            raw_residuals: vec![],
            numerical_residuals: vec![],
            classified_residuals: vec![],
            residual_norm: f64::NAN,
            objective: f64::NAN,
            floor: 0.,
            correction: vec![],
            correction_floor: vec![],
            estimate_failure: None,
            active_solids: vec![],
            solid_candidate: None,
            clamped_species: vec![],
            trial_bound_species: vec![],
            reduced_hessian_ok: false,
            reduced_hessian_minimum: None,
            reduced_hessian_equilibrated: None,
            reduced_hessian_band: None,
            mechanical_slope_ok: false,
            unstable: false,
            topology_event: TopologyEvent::None,
            vanished_phase: None,
            vanished_phase_stability: None,
            recovery_stability: None,
            critical_search: None,
            rank_records: vec![],
            linear_solve_diagnostics: None,
            message_suffix: String::new(),
            generic_rank: None,
            attempts: vec![],
            solver_settings: None,
            work_consumed: Work::default(),
            optimizer_outcome: None,
            dual: None,
            first_numerical_failure: None,
            first_failure: None,
            failure: None,
        }
    }
    pub fn tie_groups(&self) -> &[solids::TieGroup] {
        self.solid_candidate
            .as_ref()
            .map_or(&[], |s| s.ties.as_slice())
    }
    pub fn coordinates(&self) -> &[f64] {
        self.state.as_ref().map_or(&self.raw_point, |s| &s.point)
    }
    pub fn warm_start(&self) -> StartPoint {
        StartPoint {
            coordinates: self.coordinates().to_vec(),
            warm: self.dual.clone().filter(|d| {
                self.success
                    && self.requested_tolerance_met
                    && self.clamped_species.is_empty()
                    && d.z_l.iter().chain(&d.z_u).all(|&z| nonnegative(z))
                    && self.optimizer_outcome.as_ref().is_some_and(|o| {
                        o.status == Status::SolveSucceeded
                            && !o
                                .evidence
                                .iterations
                                .iter()
                                .any(|i| i.mode == nlp::Mode::Restoration)
                    })
            }),
            origin: SolveOrigin::Coordinate,
            ..Default::default()
        }
    }
}
fn refusal(e: impl std::fmt::Debug) -> DeclaredError {
    DeclaredError::RefusedOperation {
        operation: RefusedOperation::SolvedStateAction,
        detail: format!("{e:?}"),
    }
}
fn norm(v: &[f64]) -> f64 {
    v.iter()
        .map(|x| {
            if x.is_finite() {
                x.abs()
            } else {
                f64::INFINITY
            }
        })
        .fold(0., f64::max)
}
fn sensitivity_policy(j: &Matrix) -> SensitivityPolicy {
    SensitivityPolicy {
        lu: lu_controls(j),
        action_backward_error: policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value,
        condition_limit: None,
        polish_correction_limit: policy::EQUILIBRIUM_POLISH_CORRECTION.value,
    }
}
pub fn solve_compiled(c: &CompiledSystem) -> Result<EquilibriumResult> {
    solve_policy(
        c,
        &StartPoint::default(),
        &mut PounceBackend,
        &mut DriverLimits::new(&c.inputs().limits),
        None,
        false,
        false,
    )
}
pub fn try_solve_compiled(
    c: &CompiledSystem,
    start: &StartPoint,
    backend: &mut dyn NlpBackend,
    limits: &mut DriverLimits,
) -> Result<EquilibriumResult> {
    solve_compiled_with_recovery(
        c,
        start,
        backend,
        limits,
        Some(&mut crate::source::source_recovery),
    )
}

mod starts;
pub(crate) mod two_density;
pub(crate) use recovery::structural_refusal;
pub use starts::{EquilibriumStart, EquilibriumStartsResult, solve_equilibrium_starts};
pub(crate) use starts::{attempt_limits, check_limits, description};
pub use two_density::LinearSolveDiagnostics;
