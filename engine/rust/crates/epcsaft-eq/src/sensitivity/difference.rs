//! Central differences verify exact actions. A changed phase branch has no comparison.
use super::{SolvedStateActionDirection, SolvedStateObservable, solved_state_actions};
use crate::{
    boundary,
    compile::CompiledSystem,
    continuation::{declared, rebuild},
    driver::*,
    layout::RowKind,
    nlp::PounceBackend,
    problem::*,
    rows,
};
use epcsaft_core::{
    convergence::{DifferenceCheck, admit_difference_parameters, difference_check},
    numerical_policy::DENSITY_ANCHOR_LOG_WINDOW,
};
fn invalid(e: epcsaft_core::Failure) -> DeclaredError {
    match e {
        epcsaft_core::Failure::Declaration(s, _) => DeclaredError::InvalidInput(s),
        _ => DeclaredError::InvalidInput(format!("{e:?}")),
    }
}
impl RowKind {
    pub fn name(self) -> &'static str {
        use RowKind::*;
        match self {
            Fugacity => "fugacity",
            PartialPressure => "partial_pressure",
            WaterActivity => "water_activity",
            PH => "pH",
            Redox => "redox",
            LoadingRatio => "loading_ratio",
            PhaseVolume => "phase_volume",
            SaturationPressure => "saturation_pressure",
            ReactionMassAction => "ideal_mole_fraction_reaction",
            ReactionMolarity => "ideal_molarity_reaction",
            Chemical => "chemical_potential_stationarity",
            InternalEnergy => "extensive_internal_energy_specification",
            Volume => "extensive_volume_specification",
            Pressure => "pressure_equality",
            Moiety => "material_balance",
            Electro => "phase_electroneutrality",
            Normalization => "phase_normalization",
            PrescribedComposition => "prescribed_liquid_composition",
            Enthalpy => "extensive_enthalpy_specification",
            Entropy => "extensive_entropy_specification",
            CriticalMode | CriticalNormalization | CriticalCubic => "critical_equations",
            SpinodalMode | SpinodalNormalization => "diffusive_spinodal",
            EnvelopeCondition => "envelope_local_condition",
            AzeotropeCondition => "azeotrope_condition",
            CageNormalization | CageOccupancy => "cage_hydrate_gibbs",
            SolidAffinity => "solid_saturation_index",
        }
    }
}
impl CompiledSystem {
    pub fn jacobian_difference(
        &self,
        point: &[f64],
        relative_step: f64,
        tau: f64,
        kappa: f64,
    ) -> Result<Vec<DifferenceCheck>> {
        admit_difference_parameters(relative_step, tau, kappa).map_err(invalid)?;
        let n = point.len();
        require(
            n == self.layout().unknown_count(),
            "jacobian difference needs every solved-chart coordinate",
        )?;
        let at = rows::prepare_point(self, point, Default::default())?;
        let exact = rows::jacobian_at(self, &at, false)?;
        let mut checks = Vec::new();
        for (j, label) in self.coordinate_labels().iter().enumerate() {
            let (mut plus, mut minus) = (point.to_vec(), point.to_vec());
            let h = relative_step
                * if self.augmented() {
                    self.chart_scale(self.layout().columns()[j])
                } else {
                    point[j].abs().max(1.)
                };
            plus[j] += h;
            minus[j] -= h;
            let up = rows::evaluate(self, &plus)?;
            let down = rows::evaluate(self, &minus)?;
            for (i, row) in self.layout().rows().iter().enumerate() {
                checks.push(
                    difference_check(
                        format!(
                            "{}[{},{}] / {}",
                            row.kind.name(),
                            row.phase,
                            row.index,
                            label
                        ),
                        exact[i * n + j],
                        up.values[i],
                        down.values[i],
                        up.floor,
                        down.floor,
                        0.5 * (plus[j] - minus[j]),
                        tau,
                        kappa,
                    )
                    .map_err(invalid)?,
                )
            }
        }
        Ok(checks)
    }
}
pub fn solved_state_observable_id(o: &SolvedStateObservable) -> String {
    use SolvedStateObservableKind::*;
    let i = o.component;
    let name = match o.kind {
        TitrantAmount => return format!("titrant[{}].amount", o.phase),
        ConditionValue => return format!("titrant[{}].condition", o.phase),
        PressureOffset => "pressure_offset".into(),
        ConfinedCharge => "confined_charge".into(),
        PotentialDifference => format!("potential_difference_from[{i}]"),
        Temperature => return "temperature".into(),
        Pressure => return "pressure".into(),
        SpeciesStandardMinusPlane => return format!("standard_minus_plane[{i}]"),
        PhaseAmount => "amount".into(),
        PhaseComponentAmount => format!("amount[{i}]"),
        PhaseMoleFraction => format!("mole_fraction[{i}]"),
        PhaseVolume => "volume".into(),
        PhaseMolarDensity => "molar_density".into(),
        PhasePackingFraction => "packing_fraction".into(),
        PhasePressure => "pressure".into(),
        PhaseResidualChemicalPotentialOverRt => format!("residual_chemical_potential_over_rt[{i}]"),
        PhaseProperty => format!(
            "property/{}",
            o.property
                .filter(|v| (*v as usize)
                    <= epcsaft_props::actions::PropertyObservable::TotalIsochoricHeatCapacity
                        as usize)
                .map_or_else(|| "unknown".into(), |v| format!("{v:?}"))
        ),
        PhaseLogActivity => format!("log_activity[{i}]"),
        PhaseGibbsMolarVolume => "gibbs_molar_volume".into(),
        SystemEnthalpy => return "system.enthalpy".into(),
        EquilibriumIsobaricHeatCapacity => return "system.isobaric_heat_capacity".into(),
        SolidAmount => "amount".into(),
        SolidSaturationIndex => "saturation_index".into(),
        Loading => return "loading".into(),
        PhaseBulkRelativePermittivity => "bulk_relative_permittivity".into(),
        AssociationSiteFraction => format!(
            "site_fraction[{}]",
            o.site.map_or_else(|| "unset".into(), |i| i.to_string())
        ),
        SystemEntropy => return "system.entropy".into(),
        SystemInternalEnergy => return "system.internal_energy".into(),
        SystemVolume => return "system.volume".into(),
        PhaseCompressibilityFactor => "compressibility_factor".into(),
        PhaseIsothermalCompressibility => "isothermal_compressibility".into(),
        PhaseIsobaricExpansivity => "isobaric_expansivity".into(),
        PhaseSpeedOfSound => "speed_of_sound".into(),
        PhaseJouleThomsonCoefficient => "joule_thomson_coefficient".into(),
        PhaseLogFugacityCoefficient => format!("log_fugacity_coefficient[{i}]"),
        PhaseFraction => "phase_fraction".into(),
        PhaseEnthalpy | SolidEnthalpy => "enthalpy".into(),
    };
    let domain = if matches!(o.kind, SolidAmount | SolidSaturationIndex | SolidEnthalpy) {
        "solid"
    } else {
        "phase"
    };
    format!("{domain}[{}].{name}", o.phase)
}
fn same_branch(a: &EquilibriumResult, b: &EquilibriumResult) -> bool {
    let (Some(x), Some(y)) = (&a.state, &b.state) else {
        return false;
    };
    let present = |r: &EquilibriumResult| {
        r.compiled
            .solids()
            .iter()
            .map(|s| s.column.is_some_and(|j| r.coordinates()[j] > 0.))
            .collect::<Vec<_>>()
    };
    x.phases.len() == y.phases.len()
        && boundary::densities(x)
            .iter()
            .zip(boundary::densities(y))
            .all(|(a, b)| (b / a).ln().abs() <= DENSITY_ANCHOR_LOG_WINDOW.value)
        && present(a) == present(b)
}
pub fn solved_state_difference(
    central: &EquilibriumResult,
    observables: &[SolvedStateObservable],
    d: &SolvedStateActionDirection,
    step: f64,
    tau: f64,
    kappa: f64,
) -> Result<Vec<DifferenceCheck>> {
    admit_difference_parameters(step, tau, kappa).map_err(invalid)?;
    let c = &central.compiled;
    let mut out = observables
        .iter()
        .map(|o| DifferenceCheck {
            label: solved_state_observable_id(o),
            status: "unsupported_direction".into(),
            ..Default::default()
        })
        .collect::<Vec<_>>();
    let zero = |v: &[f64]| v.iter().all(|&x| x == 0.);
    let mut d = d.clone();
    if c.model().helmholtz().is_none()
        || !zero(d.reaction_coefficients.as_flattened())
        || !zero(&d.solid_log_k)
    {
        return Ok(out);
    }
    if zero(&d.active_parameters) {
        d.active_parameters.clear();
    }
    d.reaction_coefficients.clear();
    d.solid_log_k.clear();
    if zero(&d.feed_amounts_mol) {
        d.feed_amounts_mol.clear()
    }
    d.targets
        .retain(|(_, v)| !matches!(v, TargetValue::Molar(0.) | TargetValue::Extensive(0.)));
    if d.control(c).is_err() {
        return Ok(out);
    }
    let directions = std::slice::from_ref(&d);
    let exact = solved_state_actions(&central.action_state(), observables, directions)?;
    let mut values = [vec![], vec![]];
    for (side, h) in values.iter_mut().zip([step, -step]) {
        let mut a = declared(c).clone();
        let spec = &mut a.specification;
        if let Intensive::Fixed(t) = &mut spec.temperature {
            *t += h * d.temperature_k
        }
        if let Intensive::Fixed(p) = &mut spec.pressure {
            *p += h * d.pressure_pa
        }
        for (k, v) in &mut spec.targets {
            if let Some((_, delta)) = d.targets.iter().find(|(kind, _)| kind == k) {
                match (v, delta) {
                    (TargetValue::Extensive(x), TargetValue::Extensive(dx))
                    | (TargetValue::Molar(x), TargetValue::Molar(dx)) => *x += h * dx,
                    _ => return Ok(out),
                }
            }
        }
        if !d.feed_amounts_mol.is_empty() {
            a.feed = Feed {
                kind: FeedKind::Amounts,
                values: (if c.base_feed.is_empty() {
                    c.n_feed()
                } else {
                    &c.base_feed
                })
                .iter()
                .zip(&d.feed_amounts_mol)
                .map(|(x, v)| x + h * v)
                .collect(),
                solvent: vec![],
                solvent_mass_kg: 1.,
            }
        }
        let varied;
        let model = if d.active_parameters.is_empty() {
            c.model()
        } else {
            let m = c.model().helmholtz().unwrap();
            let values = m
                .active_parameter_values()
                .into_iter()
                .zip(&d.active_parameters)
                .map(|(v, s)| v + h * s)
                .collect::<Vec<_>>();
            varied = crate::compile::CompiledModel::Helmholtz(
                m.with_active_values(&values).map_err(invalid)?,
            );
            &varied
        };
        let next = if c.augmented() {
            use crate::open::{OpenCondition::*, RedoxTarget::*};
            let mut top = c.problem().unwrap().topology().clone();
            for (k, &delta) in top.titrants.iter_mut().zip(&d.condition_targets) {
                let v = match &mut k.condition {
                    Fugacity { target_pa, .. } | PartialPressure { target_pa, .. } => target_pa,
                    WaterActivity { target, .. }
                    | PH { target, .. }
                    | LoadingRatio { target, .. }
                    | Redox {
                        target: Pe(target) | EhV(target),
                        ..
                    } => target,
                };
                *v += h * delta;
            }
            let mut offsets = d.pressure_offsets_pa.iter();
            let mut volumes = d.phase_volumes_m3.iter();
            for s in &mut top.compartments {
                match &mut s.offset {
                    crate::declared::PressureOffset::Fixed(v) => {
                        *v += h * offsets.next().copied().unwrap_or(0.)
                    }
                    crate::declared::PressureOffset::Free { volume_m3, .. } => {
                        *volume_m3 += h * volumes.next().copied().unwrap_or(0.)
                    }
                }
            }
            crate::compile::compile_declared(
                model,
                &crate::declared::DeclaredProblem::new(top, a)?,
            )?
        } else {
            rebuild(c, model, a)?
        }
        .with_solid_calorics(c.solid_calorics().to_vec())?;
        if next.layout().columns() != c.layout().columns()
            || next.layout().rows() != c.layout().rows()
        {
            for check in &mut out {
                check.status = "branch_changed".into();
            }
            return Ok(out);
        }
        // Pure coexistence eliminates pressure in the two-density Newton
        // chart. A coordinate restart would instead invoke the NLP with
        // an independent pressure, even far below one pascal.
        let start = if two_density::eligible(&next) {
            StartPoint {
                coordinates: central.coordinates().to_vec(),
                ..Default::default()
            }
        } else {
            central.warm_start()
        };
        let neighbor = boundary::correct(
            &mut PounceBackend,
            &next,
            &start,
            &mut DriverLimits::new(&next.inputs().limits),
        )?;
        let cause = if !neighbor.success {
            Some(
                neighbor
                    .failure
                    .as_ref()
                    .map(description)
                    .unwrap_or_else(|| "stalled".into()),
            )
        } else if neighbor.topology_event != TopologyEvent::None {
            Some("topology_event".into())
        } else {
            None
        };
        if cause.is_some() || !same_branch(central, &neighbor) {
            for check in &mut out {
                check.status = if cause.is_some() {
                    "neighbor_unavailable"
                } else {
                    "branch_changed"
                }
                .into();
                check.cause = cause.clone().unwrap_or_default()
            }
            return Ok(out);
        }
        *side = solved_state_actions(&neighbor.action_state(), observables, directions)?
            .results
            .iter()
            .map(|r| r.value.unwrap_or(f64::NAN))
            .collect();
    }
    for (i, check) in out.iter_mut().enumerate() {
        let (p, m) = (values[0][i], values[1][i]);
        *check = difference_check(
            std::mem::take(&mut check.label),
            exact.results[i].action.unwrap_or(f64::NAN),
            p,
            m,
            f64::EPSILON * p.abs(),
            f64::EPSILON * m.abs(),
            step,
            tau,
            kappa,
        )
        .map_err(invalid)?;
    }
    Ok(out)
}
