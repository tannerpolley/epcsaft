//! Admission of a classified endpoint without depending on the nonlinear driver.
use super::{ClampedRow, EquilibratedFactor, SensitivityError, SensitivityPolicy, norm};
use crate::{
    compile::CompiledSystem,
    layout::{Condition, Coordinate},
    math::{LuControls, MathError, Matrix},
    problem::{self, ReactionLaw, SolvedStateActionStatus as Status},
    rows::{self, PhasePoint, PrepareOptions},
    solids::{SolidCalorics, SolidRequest, TieGroup, admit_solids},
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
        let temperature = system
            .layout()
            .column(Coordinate::Temperature)
            .and_then(|j| point.get(j).copied())
            .unwrap_or(system.seed_temperature());
        // Raw coordinate callers have no classified face. Seed a conservative
        // weak list here so the driver's per-solid classification can replace
        // it, including a resolved negative slack below the row tolerance.
        let mut weak_solids = vec![];
        let start = system.layout().primal_size();
        if !system.solids().is_empty()
            && let Some(lambda) = point.get(start..start + system.rank())
            && let Ok(mut solids) = admit_solids(system, SolidRequest::PureEquilibrium)
            && ((!system.inputs().specification.temperature.is_free()
                && !system.inputs().specification.pressure.is_free())
                || rows::prepare_point(system, point, PrepareOptions::default())
                    .and_then(|at| solids.update(&at))
                    .is_ok())
        {
            for (i, solid) in system.solids().iter().enumerate() {
                if solid.column.is_some_and(|j| point[j] == 0.)
                    && solids
                        .solid_affinity(i, lambda)
                        .is_ok_and(|a| a.abs() <= system.inputs().policy.tolerances.row)
                {
                    weak_solids.push(i);
                }
            }
        }
        Self {
            system,
            point,
            classified_residual_norm: 0.,
            raw_residual_norm: 0.,
            requested_row: system.inputs().policy.tolerances.row,
            active_solids: system.solids().iter().map(|s| s.present).collect(),
            weak_solids,
            ties: vec![],
            clamped_rows: vec![],
            solid_calorics: (0..system.solids().len())
                .map(|i| {
                    let t = epcsaft_core::Taylor::<f64, 3>::seed(temperature, 1.);
                    let th = rows::targets::solid_reference(system, i, t).ok()?;
                    Some(SolidCalorics {
                        enthalpy: std::array::from_fn(|k| th.h.derivative(k)),
                        entropy: std::array::from_fn(|k| th.s.derivative(k)),
                    })
                })
                .collect(),
        }
    }
    pub(super) fn has_caloric_reference(&self) -> bool {
        let c = self.system;
        !c.reference_diagnostics().is_empty()
            || c.solid_calorics().iter().any(|v| !v.is_empty())
            || self.solid_calorics.iter().any(Option::is_some)
            || !c.inputs().reactions.is_empty()
                && c.model()
                    .helmholtz()
                    .and_then(|m| m.thermochemistry())
                    .is_some_and(|r| {
                        c.phases()
                            .iter()
                            .flat_map(|p| &p.support)
                            .any(|&i| r.component_intervals[i].is_empty())
                    })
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
        if c.free_cage_declaration.is_some() {
            return Err(Status::FreeCageHydrate);
        }
        let central =
            norm(&rows::classified_residuals(c, at, residual)).max(self.classified_residual_norm);
        let tol = self
            .requested_row
            .min(policy::EQUILIBRIUM_ROW_RESIDUAL.value);
        if central > tol || residual.iter().any(|x| !x.is_finite()) {
            return Err(Status::DefiningEquationsNotSatisfied);
        }
        if c.augmented() || (c.path.is_some() && c.inputs().prescribed_liquid_composition.is_none())
        {
            if rows::inventory_audit(c, at) > tol {
                return Err(Status::DefiningEquationsNotSatisfied);
            }
            for (i, t) in c.topology().titrants.iter().enumerate() {
                let xi = at.point[c.layout().column(Coordinate::Titrant(i)).unwrap()];
                if xi <= t.lower || xi >= t.upper {
                    return Err(Status::PhaseBoundaryNotDifferentiable);
                }
            }
        }
        for (p, f) in at.phases.iter().enumerate() {
            if c.layout().phases()[p].amount.is_some()
                && Some(p) != limit_phase
                && f.amount
                    / if c.augmented() || c.path.is_some() {
                        at.feed_total
                    } else {
                        c.feed_total()
                    }
                    <= c.inputs().policy.phase_disappearance_amount
            {
                return Err(Status::PhaseBoundaryNotDifferentiable);
            }
        }
        if !c.inputs().model.is_ideal_solution() {
            for (p, f) in at.phases.iter().enumerate() {
                for (q, g) in at.phases[..p].iter().enumerate() {
                    let a = f.composition.iter().sum::<f64>();
                    let b = g.composition.iter().sum::<f64>();
                    let dist = f
                        .composition
                        .iter()
                        .zip(&g.composition)
                        .map(|(x, y)| (x / a - y / b).abs())
                        .fold((f.eta.ln() - g.eta.ln()).abs(), f64::max);
                    if dist <= policy::PHASE_COINCIDENCE_DISTANCE.value
                        && !c.distinct_compartments(p, q, &at.point)
                    {
                        return Err(Status::NonuniqueCoalescedPhases);
                    }
                }
            }
        }
        if !allow_weak
            && self
                .weak_solids
                .iter()
                .any(|&i| !self.ties.iter().any(|t| t.solid == i))
        {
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
                && at.present[i]
                && at.point[j] <= 0.
            {
                return Err(Status::PhaseBoundaryNotDifferentiable);
            }
        }
        Ok(())
    }
}
pub(crate) fn policy_for(n: usize) -> SensitivityPolicy {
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
            _ => c.chart_scale(*x),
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
pub(super) fn admit(c: &CompiledSystem, at: &PhasePoint, directions: &[Vec<f64>]) -> Admitted<()> {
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
        let t = at.temperature;
        let targets = crate::activities::reaction_standard_series(c.model(), a, t, at.pressure, 3)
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
    if directions.len() > 1 && a.saturated() {
        return Err(Status::EnergyOrderUnavailable);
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
    } else if msg.contains("missing thermal interval") {
        Status::OutsideInterval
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

/// Linear response of the *actual* observables in declaration units
/// when freezing the dose and solving the remaining closed equations.
pub struct ClosedResponse {
    pub matrix: Matrix,
    pub rank: usize,
    pub condition: Option<f64>,
    pub closed_condition: Option<f64>,
}

pub fn closed_response(
    c: &CompiledSystem,
    at: &PhasePoint,
    jac: &Matrix,
) -> Result<ClosedResponse, Status> {
    let k = c.topology().titrants.len();
    let n = at.point.len();
    if k == 0 || n != c.layout().unknown_count() || jac.rows() != n || jac.cols() != n {
        return Err(Status::RankDeficient);
    }
    // The declaration rows are last, but dose columns precede the duals.
    let cols = c.layout().columns();
    let y: Vec<_> = (0..n)
        .filter(|&j| !matches!(cols[j], Coordinate::Titrant(_)))
        .collect();
    let fy = Matrix::from_fn(n - k, n - k, |i, j| {
        jac[(i, y[j])] * c.chart_scale(cols[y[j]])
    });
    let factor = EquilibratedFactor::new(&fy, policy_for(n - k)).map_err(solve_status)?;
    if factor.diagnostics().rank != n - k {
        return Err(Status::RankDeficient);
    }
    // At a root each condition residual differs from its actual observable
    // locally by a nonzero row multiplier. Test resolution in residual units.
    let gradients = (n - k..n)
        .map(|i| {
            let g = y
                .iter()
                .map(|&j| jac[(i, j)] * c.chart_scale(cols[j]))
                .collect::<Vec<_>>();
            factor.adjoint(&g).map(|a| a.value).map_err(solve_status)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut response = Matrix::from_fn(k, k, |_, _| 0.);
    for l in 0..k {
        let col = c.layout().column(Coordinate::Titrant(l)).unwrap();
        let rhs = (0..n - k).map(|i| -jac[(i, col)]).collect::<Vec<_>>();
        let solved = factor.solve(&rhs).map_err(solve_status)?;
        // Project componentwise rounding in F_y dy = rhs and the measured
        // solve defect through F_y^-T c_y before any response equilibration.
        let eps = n as f64 * f64::EPSILON;
        let errors = (0..n - k)
            .map(|i| {
                let products = fy
                    .row(i)
                    .iter()
                    .zip(&solved.value)
                    .map(|(a, b)| (a * b).abs())
                    .sum::<f64>();
                eps * (rhs[i].abs() + products)
                    + solved.diagnostics.residual[i].abs() / factor.diagnostics().row[i]
            })
            .collect::<Vec<_>>();
        let dy = solved.value;
        let mut tangent = vec![0.; n];
        tangent[col] = 1.;
        for (&j, v) in y.iter().zip(dy) {
            tangent[j] = v * c.chart_scale(cols[j]);
        }
        let values = rows::evaluate_row_series(
            c,
            at,
            &[at.point.clone(), tangent.clone()],
            &vec![0.; rows::extended_control_width(c)],
        )
        .map_err(row_status)?;
        if let Some((_, e)) = values.unavailable {
            return Err(row_status(e));
        }
        for i in 0..k {
            let terms = jac.row(n - k + i).iter().zip(&tangent).map(|(a, b)| a * b);
            let rounding = eps * terms.clone().map(f64::abs).sum::<f64>();
            let projected = gradients[i]
                .iter()
                .zip(&errors)
                .map(|(a, e)| a.abs() * e)
                .sum::<f64>();
            if terms.sum::<f64>().abs() > rounding + projected {
                response[(i, l)] = values.condition_values[1][i];
            }
        }
    }
    let scaled = Matrix::from_fn(k, k, |i, j| {
        response[(i, j)] * c.chart_scale(Coordinate::Titrant(j))
    });
    let f = EquilibratedFactor::new(&scaled, policy_for(k)).map_err(solve_status)?;
    Ok(ClosedResponse {
        matrix: response,
        rank: f.diagnostics().rank,
        condition: f.diagnostics().condition,
        closed_condition: factor.diagnostics().condition,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::activities::EOS_STANDARD_STATE_ID;
    use crate::compile::{CompiledModel, compile_declared};
    use crate::declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology};
    use crate::problem::{
        AmountKind, EquilibriumPolicy, Feed, FeedKind, Intensive, ModelKind, PhaseKind, PhaseSpec,
        ReactionLaw, ReactionLogPolynomial, ReactionSpec, Species, Specification, Tolerances,
    };
    use epcsaft_props::{
        HelmholtzModel,
        surface::{ParameterDocument, ParameterEntry, build_parameters},
    };

    #[test]
    fn admit_evaluates_reactive_standard_gibbs_at_solved_temperature() {
        // Choose ln K(T) = s * (T/T0 - 1)^4 / (T/T0)^2 with T0 = 150 K (matching seed_temperature).
        // Then G_r(T) = -R T ln K(T) = -R s (T - T0)^4 / (T0^2 T) has value and first three
        // T derivatives identically zero at seed T0 = 150 K, while its T derivatives are
        // strongly nonzero at solved T = 165 K.
        let t0 = 150.0;
        let s = 1e-8;
        let coeffs = [
            6.0 * s,
            -4.0 * t0 * s,
            0.0,
            -4.0 * s / t0,
            t0 * t0 * s,
            s / (t0 * t0),
        ];
        let mut doc = ParameterDocument {
            component_ids: vec!["s0".into(), "s1".into()],
            base_choice: "pc-saft".into(),
            association_choice: "none".into(),
            polar_choice: "none".into(),
            electrolyte_choice: "none".into(),
            permittivity_choice: "none".into(),
            ..Default::default()
        };
        for (i, (m, sig, eps)) in [(1.0, 3.7039, 150.03), (1.6069, 3.5206, 191.42)]
            .into_iter()
            .enumerate()
        {
            for (field, magnitude, unit) in [
                ("charge_number", 0.0, "elementary-charge"),
                ("segment_count", m, "dimensionless"),
                ("sigma_constant", sig, "angstrom"),
                ("dispersion_energy_over_k", eps, "kelvin"),
                ("molar_mass", 16.0 + 14.0 * i as f64, "gram / mole"),
            ] {
                doc.entries.push(ParameterEntry {
                    field: field.into(),
                    identity: format!("{field}/{i}"),
                    index: vec![i],
                    magnitude,
                    unit: unit.into(),
                });
            }
        }
        doc.entries.push(ParameterEntry {
            field: "k_ij".into(),
            identity: "k_ij/0,1".into(),
            index: vec![0, 1],
            magnitude: 0.0,
            unit: "dimensionless".into(),
        });
        let model = HelmholtzModel::new(build_parameters(&doc).unwrap(), vec![]).unwrap();
        let inputs = DeclaredInputs {
            model: ModelKind::Helmholtz,
            species: vec![
                Species {
                    id: "s0".into(),
                    charge: 0,
                    molar_mass_kg_per_mol: Some(0.016),
                },
                Species {
                    id: "s1".into(),
                    charge: 0,
                    molar_mass_kg_per_mol: Some(0.030),
                },
            ],
            specification: Specification {
                temperature: Intensive::Fixed(t0),
                pressure: Intensive::Fixed(1e6),
                targets: vec![],
            },
            feed: Feed {
                kind: FeedKind::Amounts,
                values: vec![0.5, 0.5],
                solvent: vec![],
                solvent_mass_kg: 1.0,
            },
            prescribed_liquid_composition: None,
            reactions: vec![ReactionSpec {
                name: "isomer".into(),
                stoichiometry: vec![-1.0, 1.0],
                law: ReactionLaw::Correlation(ReactionLogPolynomial {
                    coefficients: coeffs,
                    reference_temperature: t0,
                    temperature_min: 130.0,
                    temperature_max: 220.0,
                    standard_state_id: EOS_STANDARD_STATE_ID.into(),
                }),
                reference: None,
            }],
            standard_gibbs_j_per_mol: vec![0.0, 0.0],
            source_reference: None,
            solids: vec![],
            loading: None,
            policy: EquilibriumPolicy {
                tolerances: Tolerances {
                    composition_sum: 1e-12,
                    reaction_charge: f64::EPSILON.sqrt(),
                    row: 1e-10,
                },
                packing_floor: f64::MIN_POSITIVE,
                packing_ceiling: 0.74,
                phase_disappearance_amount: 1e-8,
            },
            limits: Default::default(),
        };
        let topology = DeclaredTopology::new(
            PhaseSpec {
                name: "Liquid".into(),
                kind: PhaseKind::Liquid,
                support: vec![0, 1],
                amount: AmountKind::Free,
                composition_guess: vec![],
                packing_guess: None,
            },
            vec![],
        )
        .unwrap();
        let problem = DeclaredProblem::new(topology, inputs).unwrap();
        let compiled = compile_declared(&CompiledModel::Helmholtz(model), &problem).unwrap();
        let point = compiled.generic_point().unwrap();
        let mut at = rows::prepare_point(&compiled, &point, Default::default()).unwrap();
        let mut dir = vec![0.0; rows::extended_control_width(&compiled)];
        dir[0] = 1.0; // temperature direction triggers the standard_gibbs gate
        // At seed temperature T0 = 150 K, G_r^(1..=3) == 0 -> admitted.
        assert_eq!(admit(&compiled, &at, std::slice::from_ref(&dir)), Ok(()));
        // When solved at.temperature differs (165 K), G_r^(1..=3) != 0 -> must refuse
        // with MissingThermochemistry (would erroneously return Ok(()) if seed_temperature() were used).
        at.temperature = 165.0;
        assert_eq!(
            admit(&compiled, &at, std::slice::from_ref(&dir)),
            Err(Status::MissingThermochemistry)
        );
        // When solved at.temperature lies outside [130, 220] K -> must refuse with ReferenceUnavailable.
        at.temperature = 250.0;
        assert_eq!(
            admit(&compiled, &at, std::slice::from_ref(&dir)),
            Err(Status::ReferenceUnavailable)
        );
    }
}
