//! One equilibrium driver. Coordinates and persisted duals are always physical.
//! A caller passing a work ledger must reuse it in every nested solve.
mod attempt;
mod cage;
pub use cage::{CageOnset, CageSelection, cage_onsets};
mod endpoint;
pub(crate) use endpoint::orient_result;
pub use endpoint::{Redistribution, constraint_weights};
mod polish;
pub(crate) use polish::classify_boundary;
mod recovery;

use crate::declared::{
    CompartmentSpec, DeclaredInputs, DeclaredProblem, DeclaredTopology, PressureOffset,
};
use crate::open::{ConditionState, ConditionValue, MolalReference, OpenCondition, Titrant};
use crate::sensitivity::admission::{ClosedResponse, closed_response};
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

impl DeclaredProblem {
    pub fn with_titrants(
        topology: DeclaredTopology,
        inputs: DeclaredInputs,
        titrants: Vec<Titrant>,
    ) -> Result<Self> {
        Self::new(topology.with_titrants(&inputs, titrants)?, inputs)
    }
    pub fn with_compartments(
        topology: DeclaredTopology,
        inputs: DeclaredInputs,
        compartments: Vec<CompartmentSpec>,
    ) -> Result<Self> {
        Self::new(topology.with_compartments(&inputs, compartments)?, inputs)
    }
}

impl CompiledSystem {
    // A rigid volume pins the split. At fixed pressure offsets a trace
    // carrier can leave the amount exchange mode numerically unresolved.
    pub(crate) fn distinct_compartments(&self, i: usize, j: usize, point: &[f64]) -> bool {
        let pair = [i, j].map(|p| self.topology().compartments().get(p));
        pair.iter()
            .flatten()
            .any(|s| matches!(s.offset, PressureOffset::Free { .. }))
            || (pair
                .iter()
                .flatten()
                .any(|s| !s.confined_carriers.is_empty())
                && endpoint::resolved_curvature(self, point))
    }
    pub(crate) fn phase_seed_pressure(&self, p: usize) -> f64 {
        self.topology()
            .compartments()
            .get(p)
            .map_or(self.seed_pressure(), |s| {
                self.seed_pressure() + s.offset.seed_pa()
            })
    }
}

#[derive(Clone, Copy, Default, Debug, PartialEq, Eq)]
pub struct Work {
    pub attempts: usize,
    pub iterations: usize,
    pub evaluations: usize,
    pub hessian_calls: usize,
}
impl Work {
    pub(crate) fn since(self, previous: Self) -> Self {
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
    pub(crate) fn evaluate(&mut self) -> Result<()> {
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
    /// Lower ln(packing) optimizer bound of each listed phase.
    pub log_packing_lower_bounds: Vec<(usize, f64)>,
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
    pub conditions: Vec<ConditionValue<f64>>,
    pub response: Option<Arc<ClosedResponse>>,
    pub response_failure: Option<SolvedStateActionStatus>,
    pub raw_residuals: Vec<f64>,
    pub numerical_residuals: Vec<f64>,
    pub classified_residuals: Vec<f64>,
    pub residual_norm: f64,
    pub objective: f64,
    pub floor: f64,
    pub correction: Vec<f64>,
    pub correction_floor: Vec<f64>,
    pub estimate_failure: Option<DeclaredError>,
    pub redistribution: Option<Redistribution>,
    pub active_solids: Vec<bool>,
    pub solid_candidate: Option<solids::SolidCandidate>,
    /// Last finite present candidate when the hydrate vanished during classification.
    pub vanished_hydrate: Option<Box<EquilibriumResult>>,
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
    pub null_mode: Option<NullMode>,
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
    pub fn phase_snapshot(&self, phase: usize) -> Result<crate::activities::PhaseSnapshot<'_>> {
        let at = self
            .state
            .as_ref()
            .ok_or_else(|| refusal("missing state"))?;
        let f = at
            .phases
            .get(phase)
            .ok_or_else(|| refusal("unknown phase"))?;
        require(
            !self.compiled.augmented()
                || f.amount
                    > at.feed_total * self.compiled.inputs().policy.phase_disappearance_amount,
            "vanished phase",
        )?;
        Ok(crate::activities::PhaseSnapshot {
            kind: self.compiled.phases()[phase].kind,
            temperature: at.temperature,
            pressure: f.pressure,
            mole_fractions: &f.composition,
            amount_mol: Some(f.amount),
            molar_density: Some(f.composition.iter().sum::<f64>() / f.volume),
            standard_state_id: None,
        })
    }
    /// Evaluate a descriptor on an accepted closed state, without releasing an extent.
    pub fn condition(
        &self,
        phase: usize,
        condition: &OpenCondition,
    ) -> Result<ConditionValue<f64>> {
        let c = &self.compiled;
        let at = self
            .state
            .as_ref()
            .filter(|_| self.success)
            .ok_or_else(|| refusal("condition needs a solved state"))?;
        let f = at
            .phases
            .get(phase)
            .ok_or_else(|| refusal("unknown condition phase"))?;
        require(
            f.amount > at.feed_total * c.inputs().policy.phase_disappearance_amount,
            "vanished condition phase",
        )?;
        let spec = &c.phases()[phase];
        condition.validate(&c.inputs().species, spec, at.temperature, f.pressure)?;
        let n = f.composition.len();
        let log_reference = if let Some(q) = condition.reference_request(n)? {
            let m = c
                .model()
                .helmholtz()
                .ok_or_else(|| refusal("missing solvent model"))?;
            let reference =
                MolalReference::prepare(m, at.temperature, f.pressure, q.solvent, q.source_pa)?;
            Some(
                reference
                    .taylor(m, &q.weights, &Default::default(), 0)?
                    .contraction[0]
                    .ok_or_else(|| refusal("missing reference"))?,
            )
        } else {
            None
        };
        let mut log_x = vec![0.; n];
        let mut activity = vec![0.; n];
        for &i in &spec.support {
            log_x[i] = f.composition[i].ln();
            activity[i] = log_x[i] - f.volume.ln() + f.derivative.gradient[2 + i];
        }
        condition.evaluate(
            &ConditionState {
                temperature: at.temperature,
                pressure: f.pressure,
                x: &f.composition,
                log_x: &log_x,
                density_activity: &activity,
                log_reference,
            },
            condition.target(),
        )
    }

    fn lift_closed(&self, open: &CompiledSystem, extents: &[f64]) -> Result<Vec<f64>> {
        open.layout()
            .columns()
            .iter()
            .map(|&col| match col {
                Coordinate::Titrant(i) => Ok(extents[i]),
                Coordinate::Temperature if open.inputs().cage_onset().is_some() => {
                    Ok(open.seed_temperature())
                }
                Coordinate::Pressure if open.inputs().cage_onset().is_some() => {
                    Ok(open.seed_pressure())
                }
                _ => self
                    .compiled
                    .layout()
                    .column(col)
                    .map(|j| self.coordinates()[j])
                    .ok_or_else(|| refusal("changed closed support")),
            })
            .collect::<Result<Vec<_>>>()
    }

    /// Inspect the local closed response before inversion. The supplied extents
    /// label this inventory in the proposed open declaration. Only F_y is solved.
    pub fn condition_response(
        &self,
        open: &CompiledSystem,
        extents: &[f64],
    ) -> Result<ClosedResponse> {
        let c = &self.compiled;
        let at = self
            .state
            .as_ref()
            .filter(|_| self.success)
            .ok_or_else(|| refusal("missing closed state"))?;
        require(
            !c.augmented()
                && !extents.is_empty()
                && extents.len() == open.topology().titrants.len()
                && c.phases().len() == open.phases().len()
                && c.phases().iter().zip(open.phases()).all(|(l, r)| {
                    l.kind == r.kind
                        && l.name == r.name
                        && l.support == r.support
                        && l.amount == r.amount
                })
                && c.inputs().source_reference == open.inputs().source_reference
                && c.inputs().standard_gibbs_j_per_mol == open.inputs().standard_gibbs_j_per_mol
                && c.inputs().species == open.inputs().species
                && extents
                    .iter()
                    .zip(open.topology().titrants())
                    .all(|(v, t)| (t.lower..=t.upper).contains(v))
                && !at.clamped.iter().any(Option::is_some)
                && c.b() == open.b()
                && c.inputs().reactions == open.inputs().reactions
                && c.inputs().solids == open.inputs().solids
                && at.temperature == open.seed_temperature()
                && at.pressure == open.seed_pressure()
                && c.model()
                    .helmholtz()
                    .zip(open.model().helmholtz())
                    .is_some_and(|(a, b)| a.parameters() == b.parameters()),
            "incompatible closed response declaration",
        )?;
        let y = self.lift_closed(open, extents)?;
        let lifted = rows::prepare_point(
            open,
            &y,
            PrepareOptions {
                solid_present: Some(at.present.clone()),
                ..Default::default()
            },
        )?;
        require(
            lifted.feed.iter().zip(&at.feed).all(|(a, b)| {
                (a - b).abs() <= c.inputs().policy.tolerances.composition_sum * at.feed_total
            }),
            "closed inventory mismatch",
        )?;
        let n = y.len();
        let jac = Matrix::new(n, n, rows::jacobian_at(open, &lifted, false)?).map_err(refusal)?;
        closed_response(open, &lifted, &jac).map_err(refusal)
    }

    pub fn titrant_amounts(&self) -> impl Iterator<Item = (&str, f64)> {
        self.compiled
            .topology()
            .titrants()
            .iter()
            .enumerate()
            .filter_map(|(i, t)| {
                Some((
                    t.name.as_str(),
                    *self
                        .coordinates()
                        .get(self.compiled.layout().column(Coordinate::Titrant(i))?)?,
                ))
            })
    }
    pub fn active_titrant_bounds(&self) -> impl Iterator<Item = (&str, f64)> {
        self.titrant_amounts()
            .zip(self.compiled.topology().titrants())
            .filter_map(|((name, v), t)| (v == t.lower || v == t.upper).then_some((name, v)))
    }
    /// Multiplicative trace and amount factors. Log-charge rows use a
    /// nonlinear transformation retained separately in numerical_residuals.
    pub fn row_scales(&self) -> Result<Vec<f64>> {
        let c = &self.compiled;
        let at = self
            .state
            .as_ref()
            .ok_or_else(|| refusal("missing state"))?;
        let mut scales = rows::classified_residuals(c, at, &vec![1.; c.layout().rows().len()]);
        for &(j, _) in c.log_charge_rows() {
            scales[j] = 1.;
        }
        Ok(scales)
    }
    pub fn pressure_reference(&self) -> Option<usize> {
        self.compiled
            .topology()
            .compartments()
            .iter()
            .position(|s| matches!(s.offset, PressureOffset::Fixed(_)))
    }
    /// Local pressure minus the fixed reference compartment's pressure (Pa).
    pub fn relative_pressure_pa(&self, phase: usize) -> Result<f64> {
        let reference = self
            .pressure_reference()
            .ok_or_else(|| refusal("missing fixed pressure reference"))?;
        let at = self
            .state
            .as_ref()
            .ok_or_else(|| refusal("missing compartment state"))?;
        let offsets = self.compiled.topology().compartments();
        let offset = match offsets
            .get(phase)
            .ok_or_else(|| refusal("unknown compartment"))?
            .offset
        {
            PressureOffset::Fixed(v) => v,
            PressureOffset::Free { .. } => {
                at.point[self
                    .compiled
                    .layout()
                    .column(Coordinate::PressureOffset(phase))
                    .unwrap()]
            }
        };
        Ok(crate::declared::membrane::relative_pressure(
            offsets[reference].offset.seed_pa(),
            offset,
        ))
    }
    pub fn voltage_references(&self) -> &[usize] {
        self.compiled
            .gauges
            .as_ref()
            .map_or(&[], |g| g.gauges.as_slice())
    }
    pub fn confined_charge(&self) -> Result<Vec<f64>> {
        let at = self
            .state
            .as_ref()
            .ok_or_else(|| refusal("missing compartment state"))?;
        self.compiled
            .topology()
            .compartments()
            .iter()
            .map(|s| s.confined_charge(&self.compiled.inputs().species, &at.feed))
            .collect()
    }
    pub fn voltage(&self, a: usize, b: usize) -> Result<Option<f64>> {
        require(
            !self.compiled.topology().compartments.is_empty(),
            "voltage requires a compartment declaration",
        )?;
        let Some(g) = &self.compiled.gauges else {
            return Ok(None);
        };
        let at = self
            .state
            .as_ref()
            .filter(|_| self.success)
            .ok_or_else(|| refusal("missing compartment state"))?;
        let phi = self
            .compiled
            .layout()
            .phases()
            .iter()
            .map(|f| f.charge_dual.map_or(0., |j| at.point[j]))
            .collect::<Vec<_>>();
        let x = at
            .phases
            .iter()
            .map(|f| f.composition.clone())
            .collect::<Vec<_>>();
        g.voltage(at.temperature, &phi, &x, a, b)
    }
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
            conditions: vec![],
            response: None,
            response_failure: None,
            raw_residuals: vec![],
            numerical_residuals: vec![],
            classified_residuals: vec![],
            residual_norm: f64::NAN,
            objective: f64::NAN,
            floor: 0.,
            correction: vec![],
            correction_floor: vec![],
            estimate_failure: None,
            redistribution: None,
            active_solids: vec![],
            solid_candidate: None,
            vanished_hydrate: None,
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
            null_mode: None,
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
