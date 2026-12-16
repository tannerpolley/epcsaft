//! Admission of a classified endpoint without depending on the nonlinear driver.
use super::{ClampedRow, EquilibratedFactor, SensitivityError, SensitivityPolicy, norm};
use crate::{
    compile::CompiledSystem,
    layout::{Condition, Coordinate},
    math::{LuControls, MathError, Matrix},
    problem::{self, ReactionLaw, SolvedStateActionStatus as Status},
    rows::{self, PhasePoint, PrepareOptions},
    solids::{SolidCalorics, TieGroup},
};
use epcsaft_core::{
    identity::exact_zero_dot,
    numerical_policy as policy,
    parameters::{
        PermittivityForm, density_temperature_ion_suppression, solvent_weighted_permittivity,
    },
};
use epcsaft_props::actions::PropertyActionStatus as PropertyStatus;

pub(super) type Admitted<T> = Result<T, Status>;

/// Coordinates include the defining multipliers. The caller can supply the
/// driver's classified norms and face. Admission also replays the actual rows.
#[derive(Clone)]
pub struct QualifiedState<'a> {
    pub system: &'a CompiledSystem,
    pub point: &'a [f64],
    pub classified_residual_norm: f64,
    pub raw_residual_norm: f64,
    pub requested_row: f64,
    pub active_solids: Vec<bool>,
    pub weak_solids: Vec<usize>,
    pub ties: Vec<TieGroup>,
    pub clamped_rows: Vec<usize>,
    /// Solid records at the dissolution reference pressure.
    pub solid_calorics: Vec<Option<SolidCalorics>>,
}
impl<'a> QualifiedState<'a> {
    pub fn new(system: &'a CompiledSystem, point: &'a [f64]) -> Self {
        Self {
            system,
            point,
            classified_residual_norm: 0.,
            raw_residual_norm: 0.,
            requested_row: system.inputs().policy.tolerances.row,
            active_solids: system.solids().iter().map(|s| s.present).collect(),
            weak_solids: vec![],
            ties: vec![],
            clamped_rows: vec![],
            solid_calorics: vec![None; system.solids().len()],
        }
    }
    pub(super) fn validate(&self) -> problem::Result<()> {
        let n = self.system.solids().len();
        problem::require(
            self.point.len() == self.system.layout().unknown_count()
                && self.point.iter().all(|v| v.is_finite())
                && problem::positive(self.requested_row)
                && problem::nonnegative(self.classified_residual_norm)
                && problem::nonnegative(self.raw_residual_norm)
                && self.active_solids.len() == n
                && self.solid_calorics.len() == n
                && self.weak_solids.iter().all(|&i| i < n)
                && self.ties.iter().all(|t| {
                    t.solid < n
                        && !self.active_solids[t.solid]
                        && !t.tied_with.is_empty()
                        && t.tied_with.len() == t.weights.len()
                        && t.tied_with.iter().all(|&i| i < n && self.active_solids[i])
                }),
            "invalid solved-state descriptor",
        )
    }
    pub(super) fn point_data(&self) -> problem::Result<PhasePoint> {
        self.validate()?;
        rows::prepare_point(
            self.system,
            self.point,
            PrepareOptions {
                parameter_actions: self
                    .system
                    .model()
                    .helmholtz()
                    .is_some_and(|m| !m.active_parameters().is_empty()),
                thermal: true,
                clamped_rows: self.clamped_rows.clone(),
                solid_present: Some(self.active_solids.clone()),
                ..Default::default()
            },
        )
    }
    pub(super) fn gate(
        &self,
        at: &PhasePoint,
        residual: &[f64],
        limit_phase: Option<usize>,
        allow_weak: bool,
    ) -> Admitted<()> {
        let c = self.system;
        let central =
            norm(&rows::classified_residuals(c, at, residual)).max(self.classified_residual_norm);
        let tol = self
            .requested_row
            .min(policy::EQUILIBRIUM_ROW_RESIDUAL.value);
        if central > tol || residual.iter().any(|x| !x.is_finite()) {
            return Err(Status::DefiningEquationsNotSatisfied);
        }
        for (p, f) in at.phases.iter().enumerate() {
            if c.layout().phases()[p].amount.is_some()
                && Some(p) != limit_phase
                && f.amount / c.feed_total() <= c.inputs().policy.phase_disappearance_amount
            {
                return Err(Status::PhaseBoundaryNotDifferentiable);
            }
        }
        if !c.inputs().model.is_ideal_solution() {
            for (p, f) in at.phases.iter().enumerate() {
                for g in &at.phases[..p] {
                    let a = f.composition.iter().sum::<f64>();
                    let b = g.composition.iter().sum::<f64>();
                    let dist = f
                        .composition
                        .iter()
                        .zip(&g.composition)
                        .map(|(x, y)| (x / a - y / b).abs())
                        .fold((f.eta.ln() - g.eta.ln()).abs(), f64::max);
                    if dist <= policy::PHASE_COINCIDENCE_DISTANCE.value {
                        return Err(Status::NonuniqueCoalescedPhases);
                    }
                }
            }
        }
        if !allow_weak && !self.weak_solids.is_empty() {
            return Err(Status::PhaseBoundaryNotDifferentiable);
        }
        for (i, s) in c.solids().iter().enumerate() {
            let Some(j) = s.column else { continue };
            let affinity = rows::solid_affinity(c, at, i).map_err(row_status)?;
            if !at.present[i] && affinity > tol {
                return Err(Status::DefiningEquationsNotSatisfied);
            }
            if !allow_weak
                && !self.ties.iter().any(|t| t.solid == i)
                && (if at.present[i] {
                    at.point[j] <= 0.
                } else {
                    affinity.abs() <= self.requested_row
                })
            {
                return Err(Status::PhaseBoundaryNotDifferentiable);
            }
        }
        Ok(())
    }
}
pub(super) fn policy_for(n: usize) -> SensitivityPolicy {
    let error = policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value;
    SensitivityPolicy {
        lu: LuControls {
            pivot_tolerance: n as f64 * f64::EPSILON,
            residual_tolerance: error,
        },
        action_backward_error: error,
        condition_limit: None,
        polish_correction_limit: policy::EQUILIBRIUM_POLISH_CORRECTION.value,
    }
}
pub(super) fn scales(c: &CompiledSystem, at: &PhasePoint) -> Vec<f64> {
    c.layout()
        .columns()
        .iter()
        .map(|x| match x {
            Coordinate::Temperature => at.temperature.max(1.),
            Coordinate::Pressure => at.pressure,
            Coordinate::Amount(_) | Coordinate::SolidAmount(_) => c.feed_total(),
            _ => 1.,
        })
        .collect()
}
pub(super) fn factor(
    c: &CompiledSystem,
    at: &PhasePoint,
    j: &Matrix,
) -> Admitted<EquilibratedFactor> {
    let f = EquilibratedFactor::new(j, policy_for(j.rows())).map_err(solve_status)?;
    if f.diagnostics().rank < j.rows() {
        return Err(Status::RankDeficient);
    }
    let mut clamps = vec![];
    for (r, col) in at.clamped.iter().enumerate() {
        let Some(component) = *col else { continue };
        let row = &c.layout().rows()[r];
        let i = row.index;
        let ratio = c.model().helmholtz().is_some_and(|m| {
            let a = &m.parameters().fixed;
            let form = a.permittivity_form;
            let ionic = c.phases()[row.phase]
                .support
                .iter()
                .any(|&j| a.charge_number[j] != 0);
            ionic
                && if solvent_weighted_permittivity(form) {
                    a.permittivity_solvent_normalized && a.permittivity_solvent[i] != 0
                } else {
                    a.charge_number[i] == 0
                        && (epcsaft_core::parameters::density_temperature_permittivity(form)
                            || a.relative_permittivity.get(i).is_some_and(|v| *v > 0.)
                            || a.permittivity_term_component.contains(&(i as i32)))
                        && (form.is(PermittivityForm::IonSuppression)
                            || form.is(PermittivityForm::ComponentMixing)
                            || form.is(PermittivityForm::DensityTemperature)
                            || density_temperature_ion_suppression(form))
                }
        });
        clamps.push(ClampedRow {
            row: r,
            component,
            solvent_ratio_phase: ratio.then_some(row.phase),
        });
    }
    f.probe_clamps(&clamps, c.layout().primal_size(), &scales(c, at))
        .map_err(solve_status)?;
    Ok(f)
}
pub(super) fn admit(c: &CompiledSystem, directions: &[Vec<f64>]) -> Admitted<()> {
    let z: Vec<_> = c.inputs().species.iter().map(|s| s.charge as f64).collect();
    let mut support = false;
    for d in directions {
        if !exact_zero_dot(&z, &d[2..2 + z.len()]).unwrap_or(false) {
            return Err(Status::IonicInsertion);
        }
        match c.feed_support_status(d).map_err(row_status)? {
            PropertyStatus::Available => (),
            PropertyStatus::IonicInsertion => return Err(Status::IonicInsertion),
            _ => support = true,
        }
    }
    if support {
        return Err(Status::SupportChange);
    }
    let a = c.inputs();
    if !a.standard_gibbs_j_per_mol.is_empty()
        && !a.reactions.is_empty()
        && directions.iter().all(|d| norm(d) > 0.)
        && (a.specification.temperature.is_free() || directions.iter().any(|d| d[0] != 0.))
    {
        let t = c.seed_temperature();
        let targets =
            crate::activities::reaction_standard_series(c.model(), a, t, c.seed_pressure(), 3)
                .map_err(row_status)?
                .targets;
        for (i, g) in targets[0].iter().enumerate() {
            let allowable = f64::EPSILON.sqrt() * g.abs().max(1.);
            if (1..=3).any(|k| targets[k][i].abs() * t.powi(k as i32) > allowable) {
                return Err(Status::MissingThermochemistry);
            }
        }
    }
    let w = rows::control_width(c);
    let parameters = |d: &Vec<f64>| norm(&d[2 + z.len()..w]) > 0.;
    if !c.reference_diagnostics().is_empty()
        && directions.iter().filter(|d| parameters(d)).count() > 2
    {
        return Err(Status::ReferenceUnavailable);
    }
    if directions.len() == 3
        && (matches!(
            c.condition(),
            Some(Condition::Critical { .. } | Condition::Spinodal { .. })
        ) || !c.solids().is_empty()
            && directions
                .iter()
                .any(|d| parameters(d) || norm(&d[..2]) > 0.))
    {
        return Err(Status::EnergyOrderUnavailable);
    }
    for (i, r) in c.inputs().reactions.iter().enumerate() {
        if matches!(r.law, ReactionLaw::SpeciesThermochemistry)
            && directions
                .iter()
                .any(|d| norm(&d[w + 4 * i..w + 4 * i + 4]) > 0.)
        {
            return Err(Status::ReferenceUnavailable);
        }
    }
    Ok(())
}
pub(super) fn row_status(e: problem::DeclaredError) -> Status {
    let msg = format!("{e:?}").to_ascii_lowercase();
    if msg.contains("mode row evaluator required") {
        Status::EnergyOrderUnavailable
    } else if msg.contains("thermal interval boundary") {
        Status::ThermalBoundary
    } else if msg.contains("thermochem") {
        Status::MissingThermochemistry
    } else if msg.contains("energy order") || msg.contains("energyorderunavailable") {
        Status::EnergyOrderUnavailable
    } else if msg.contains("supportchange") {
        Status::SupportChange
    } else if msg.contains("ionicinsertion") {
        Status::IonicInsertion
    } else if msg.contains("nonfinite") {
        Status::NonfiniteJacobian
    } else {
        Status::ReferenceUnavailable
    }
}
pub(super) fn solve_status(e: SensitivityError) -> Status {
    match e {
        SensitivityError::RankDeficient { .. } | SensitivityError::Math(MathError::Singular) => {
            Status::RankDeficient
        }
        SensitivityError::BackwardErrorExceeded(_)
        | SensitivityError::Math(MathError::Residual) => Status::LinearSolveResidual,
        SensitivityError::ClampDependent(_)
        | SensitivityError::ClampedSolventRatio { .. }
        | SensitivityError::IllConditioned { .. } => Status::IllConditioned,
        _ => Status::NonfiniteJacobian,
    }
}
