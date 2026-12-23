//! Immutable admitted models. Rebinding creates an independent identity and caches.
use crate::{
    ActiveParameter, ParameterFamily as F, SweepCounters,
    parameters::{
        Layout, admit_structure, lift, positive, require, validate_bimsa, validate_mixing,
    },
    workspace::{ReactionReferences, References},
};
use epcsaft_core::{
    Failure, Parameters,
    numerical_policy::{CLOSE_PACKING_FRACTION, COMPOSITION_SUM_TOLERANCE, SolverOptions},
    parameters::*,
    physical_constants::*,
};
use epcsaft_eos::{
    association_plan::{self, Plan},
    geometry::{self, Geometry},
    ideal,
};
use std::{
    any::Any,
    collections::BTreeSet,
    sync::{Arc, Mutex, Weak},
};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CaloricBasis {
    #[default]
    Declared,
    Formation,
    NonFormation,
}
#[derive(Clone, Debug, Default)]
pub struct FormationReference {
    pub enthalpy_basis: CaloricBasis,
    pub entropy_basis: CaloricBasis,
    pub reference_state: String,
    pub reference_temperature: f64,
    pub enthalpy_offset: Option<f64>,
    pub entropy_offset: Option<f64>,
}
#[derive(Clone, Debug, Default)]
pub struct ThermochemistryRecord {
    pub standard_pressure: f64,
    pub component_intervals: Vec<Vec<ideal::Interval>>,
    pub formation_references: Vec<Option<FormationReference>>,
}
impl ThermochemistryRecord {
    fn validate(&self, n: usize) -> Result<(), Failure> {
        require(
            positive(self.standard_pressure) && self.component_intervals.len() == n,
            "thermochemistry standard pressure or component order",
        )?;
        for list in &self.component_intervals {
            if !list.is_empty() {
                ideal::validate_intervals(list)?
            }
        }
        require(
            self.formation_references.is_empty() || self.formation_references.len() == n,
            "formation reference component order",
        )?;
        for a in self.formation_references.iter().flatten() {
            require(
                !a.reference_state.is_empty() && positive(a.reference_temperature),
                "formation reference state or temperature",
            )?;
            for (offset, basis) in [
                (a.enthalpy_offset, a.enthalpy_basis),
                (a.entropy_offset, a.entropy_basis),
            ] {
                require(
                    offset.is_none_or(|v| v.is_finite() && basis != CaloricBasis::Declared),
                    "invalid formation offset",
                )?;
            }
        }
        Ok(())
    }
}
type DomainRecord = dyn Any + Send + Sync;
#[derive(Clone)]
pub struct HelmholtzModel(pub(crate) Arc<ModelInner>);
pub(crate) struct ModelInner {
    parameters: Parameters,
    active: Vec<ActiveParameter>,
    options: SolverOptions,
    plan: Plan,
    thermal: Option<ThermochemistryRecord>,
    domains: Option<Arc<DomainRecord>>,
    token: Arc<()>,
    pub(crate) counters: Mutex<SweepCounters>,
    pub(crate) references: References,
    pub(crate) reaction_references: ReactionReferences,
}
impl std::fmt::Debug for HelmholtzModel {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("HelmholtzModel")
            .field("components", &self.parameters().component_count())
            .finish_non_exhaustive()
    }
}
impl HelmholtzModel {
    pub fn new(parameters: Parameters, active: Vec<ActiveParameter>) -> Result<Self, Failure> {
        Self::with_options(parameters, active, None, SolverOptions::default())
    }
    pub fn with_options(
        parameters: Parameters,
        active: Vec<ActiveParameter>,
        thermal: Option<ThermochemistryRecord>,
        options: SolverOptions,
    ) -> Result<Self, Failure> {
        Self::with_records(parameters, active, thermal, options, None)
    }
    pub(crate) fn with_records(
        mut parameters: Parameters,
        active: Vec<ActiveParameter>,
        thermal: Option<ThermochemistryRecord>,
        options: SolverOptions,
        domains: Option<Arc<DomainRecord>>,
    ) -> Result<Self, Failure> {
        let options = options.resolved(&SolverOptions::default())?;
        admit_structure(&mut parameters)?;
        validate(&parameters)?;
        crate::parameters::properties::validate(&parameters)?;
        if let Some(record) = &thermal {
            record.validate(parameters.component_count())?
        }
        let mut used = BTreeSet::new();
        let mut edges = vec![false; parameters.fixed.association_active.len()];
        for a in &active {
            require(!parameters.fixed.ideal_gas, "ideal-gas active parameters")?;
            a.validate(&parameters)?;
            for &i in &a.indices {
                require(used.insert((a.family, i)), "active_parameter duplicate")?;
                if a.family.layout() == Layout::SitePair {
                    edges[i] = true;
                }
            }
        }
        let plan = association_plan::classify(&parameters.fixed, &edges).checked(&parameters);
        Ok(Self(Arc::new(ModelInner {
            parameters,
            active,
            options,
            thermal,
            domains,
            plan,
            token: Arc::new(()),
            counters: Mutex::default(),
            references: References::default(),
            reaction_references: ReactionReferences::default(),
        })))
    }
    pub fn parameters(&self) -> &Parameters {
        &self.0.parameters
    }
    pub fn active_parameters(&self) -> &[ActiveParameter] {
        &self.0.active
    }
    pub fn solver_options(&self) -> &SolverOptions {
        &self.0.options
    }
    pub fn association_plan(&self) -> Plan {
        self.0.plan
    }
    pub fn thermochemistry(&self) -> Option<&ThermochemistryRecord> {
        self.0.thermal.as_ref()
    }
    pub(crate) fn domain_record(&self) -> Option<&DomainRecord> {
        self.0.domains.as_deref()
    }
    pub(crate) fn identity(&self) -> Weak<()> {
        Arc::downgrade(&self.0.token)
    }
    pub fn counters(&self) -> SweepCounters {
        *self.0.counters.lock().unwrap()
    }
    pub fn active_parameter_values(&self) -> Vec<f64> {
        self.active_parameters()
            .iter()
            .map(|a| a.family.values(self.parameters())[a.indices[0]])
            .collect()
    }
    pub fn with_active_values(&self, values: &[f64]) -> Result<Self, Failure> {
        require(
            values.len() == self.0.active.len() && values.iter().all(|v| v.is_finite()),
            "active parameter values",
        )?;
        let mut p = lift(self.parameters(), self.active_parameters(), values);
        crate::parameters::properties::rebind(&mut p);
        Self::with_records(
            p,
            self.0.active.clone(),
            self.0.thermal.clone(),
            self.0.options.clone(),
            self.0.domains.clone(),
        )
    }
    pub fn validate_composition(&self, x: &[f64]) -> Result<(), Failure> {
        require(
            x.len() == self.parameters().component_count(),
            "invalid composition size",
        )?;
        require(
            x.iter().all(|v| v.is_finite() && *v >= 0.),
            "invalid mole fraction",
        )?;
        require(
            (x.iter().sum::<f64>() - 1.).abs() <= COMPOSITION_SUM_TOLERANCE.value,
            "invalid composition sum",
        )
    }
    pub fn validate_electroneutrality(&self, x: &[f64]) -> Result<(), Failure> {
        self.validate_composition(x)?;
        let charge = x
            .iter()
            .zip(&self.parameters().fixed.charge_number)
            .map(|(v, &z)| v * f64::from(z))
            .sum::<f64>();
        if charge.abs() > COMPOSITION_SUM_TOLERANCE.value {
            return Err(Failure::Declaration(
                format!(
                    "non-electroneutral composition: charge sum {charge}, expected 0 within {}",
                    COMPOSITION_SUM_TOLERANCE.value
                ),
                None,
            ));
        }
        Ok(())
    }
    pub fn validate_point(&self, t: f64, v: f64, amounts: &[f64]) -> Result<(), Failure> {
        if !positive(t) || !positive(v) {
            return Err(Failure::Domain("invalid temperature or volume".into()));
        }
        let f = &self.parameters().fixed;
        require(
            amounts.len() == f.charge_number.len()
                && amounts.iter().all(|&a| a >= 0.)
                && positive(amounts.iter().sum()),
            "invalid amounts",
        )?;
        if solvent_weighted_permittivity(f.permittivity_form)
            && f.permittivity_solvent_normalized
            && amounts
                .iter()
                .zip(&f.charge_number)
                .any(|(&a, &z)| a > 0. && z != 0)
            && !amounts
                .iter()
                .zip(&f.permittivity_solvent)
                .any(|(&a, &s)| s != 0 && a > 0.)
        {
            return Err(Failure::Domain(
                "invalid permittivity has no solvent denominator".into(),
            ));
        }
        if !f.temperature_law_reference_k.is_empty() {
            let p = self.parameters();
            let laws = geometry::law_values(t, p)?;
            for row in &f.cation_mixing {
                if row.slope_law >= 0 && !positive(laws[row.slope_law as usize]) {
                    return Err(Failure::Domain("invalid evaluated ion_mixing A_phi".into()));
                }
            }
            for &[target, slot, _] in &f.temperature_law_slot {
                let law = match target {
                    0 => TemperatureLaw::KijComplement,
                    1 => TemperatureLaw::Kij,
                    2 => TemperatureLaw::Lij,
                    3 => TemperatureLaw::AssociationEnergyOverK,
                    4 => TemperatureLaw::AssociationVolume,
                    _ => return Err(Failure::Shape("temperature law target")),
                };
                let width = if target <= TemperatureLaw::Lij as i32 {
                    p.component_count()
                } else {
                    p.site_count()
                };
                geometry::law_value(law, slot as usize, width, &laws, p, t)?;
            }
        }
        if !f.sigma_term_component.is_empty() {
            let total = amounts.iter().sum::<f64>();
            let x = amounts.iter().map(|a| a / total).collect::<Vec<_>>();
            self.geometry(t, &x)?;
        }
        Ok(())
    }
    fn geometry(&self, t: f64, x: &[f64]) -> Result<Geometry<f64>, Failure> {
        self.validate_composition(x)?;
        require(positive(t), "temperature")?;
        let mut g = Geometry::default();
        if !self.parameters().fixed.ideal_gas {
            geometry::prepare(t, 0., x, self.parameters(), geometry::Mode::Vacuum, &mut g)?;
        }
        Ok(g)
    }
    pub fn packing_fraction_coefficient(&self, t: f64, x: &[f64]) -> Result<f64, Failure> {
        Ok(PI / 6. * NUMBER_DENSITY_PER_ANGSTROM3 * self.geometry(t, x)?.m_moments[3])
    }
    pub fn molar_density_upper_bound(&self, t: f64, x: &[f64]) -> Result<f64, Failure> {
        self.validate_composition(x)?;
        let p = self.parameters();
        let f = &p.fixed;
        let local = local_field_permittivity(f.permittivity_form);
        let mut normalized = x.to_vec();
        if local {
            let total = f.local_field_order.iter().rev().map(|&i| x[i]).sum::<f64>();
            for a in &mut normalized {
                *a /= total
            }
        }
        let x = &normalized;
        let g = self.geometry(t, x)?;
        let coefficient = PI / 6. * NUMBER_DENSITY_PER_ANGSTROM3 * g.m_moments[3];
        if !positive(coefficient) {
            return Err(Failure::Domain("invalid packing coefficient".into()));
        }
        let mut cap = CLOSE_PACKING_FRACTION.value / coefficient;
        if msa_screening(f.electrolyte_form) {
            let d = if p.msa_diameter_angstrom.is_empty() {
                &g.sigma
            } else {
                &p.msa_diameter_angstrom
            };
            let volume = x
                .iter()
                .enumerate()
                .filter(|(i, _)| f.charge_number[*i] != 0)
                .map(|(i, &a)| a * d[i] * d[i] * d[i])
                .sum::<f64>();
            if volume > 0. {
                cap = cap.min((6. / PI) / (volume * NUMBER_DENSITY_PER_ANGSTROM3))
            }
        }
        if local {
            let optical = f
                .local_field_order
                .iter()
                .map(|&i| {
                    x[i] * (PARTICLES_PER_MOL * f.local_field_polarizability[i]
                        / (3. * VACUUM_PERMITTIVITY_F_PER_M))
                })
                .sum::<f64>();
            if optical > 0. {
                cap = cap.min(1. / optical)
            }
            if f.local_field_orientation_law
                .contains(&OrientationLaw::WaterReference)
            {
                let mut ws = crate::density::DensityWorkspace::default();
                let domain = crate::density::density_bounds(p, t, 1.0, x, &mut ws)?;
                cap = cap.min(domain.offered.upper);
            }
        }
        Ok(cap)
    }
    pub fn density_bounds(
        &self,
        t: f64,
        target_pressure: f64,
        x: &[f64],
    ) -> Result<crate::density::DensityDomain, Failure> {
        crate::workspace::with_workspace(self, |ws| {
            crate::density::density_bounds(
                self.parameters(),
                t,
                target_pressure,
                x,
                &mut ws.density,
            )
        })
    }
    pub fn density_diagnostics(
        &self,
        t: f64,
        target_pressure: f64,
        x: &[f64],
        request: &crate::density::DensityDiagnosticRequest,
    ) -> Result<crate::density::DensityDiagnostics, Failure> {
        crate::workspace::with_workspace(self, |ws| {
            crate::density::density_diagnostics(
                self.parameters(),
                self.solver_options(),
                t,
                target_pressure,
                x,
                request,
                &mut ws.density,
            )
        })
    }
    pub fn density_root(
        &self,
        t: f64,
        target_pressure: f64,
        x: &[f64],
        request: crate::density::DensityRequest,
    ) -> Result<crate::density::DensityRoot, crate::density::DensityError> {
        crate::workspace::with_workspace_result(self, |ws| {
            self.density_root_with_workspace(t, target_pressure, x, request, ws)
        })
    }
    pub fn density_root_with_workspace(
        &self,
        t: f64,
        target_pressure: f64,
        x: &[f64],
        request: crate::density::DensityRequest,
        ws: &mut crate::workspace::Workspace,
    ) -> Result<crate::density::DensityRoot, crate::density::DensityError> {
        ws.density.model_root(self, t, target_pressure, x, request)
    }
}
fn symmetric<T: PartialEq>(a: &[T], n: usize) -> bool {
    a.len() == n * n
        && a.iter()
            .enumerate()
            .all(|(k, v)| *v == a[k % n * n + k / n])
}
fn check(size: usize, fields: &[&[f64]]) -> Result<(), Failure> {
    require(
        fields
            .iter()
            .all(|v| v.len() == size && v.iter().all(|x| x.is_finite())),
        "invalid parameter array size or nonfinite value",
    )
}
fn validate(p: &Parameters) -> Result<(), Failure> {
    let f = &p.fixed;
    let (n, s) = (p.component_count(), p.site_count());
    require(
        n > 0 && f.charge_number.len() == n,
        "invalid component or charge count",
    )?;
    let ions = f.charge_number.iter().any(|&z| z != 0);
    if f.ideal_gas {
        return require(
            !ions
                && f.molar_mass_kg_per_mol.iter().copied().all(positive)
                && s == 0
                && !f.electrolyte_form.declared()
                && !f.permittivity_form.declared()
                && (!f.polar_family.declared() || f.polar_family.is(PolarFamily::None))
                && f.dipole_count.is_empty()
                && f.quadrupole_count.is_empty()
                && f.dipole_chain_policy == DipoleChainPolicy::CapMixedAtTwo
                && f.k_ij_qq_declared.is_empty()
                && f.k_ij_mu_q_declared.is_empty()
                && F::ALL
                    .into_iter()
                    .all(|a| a.values(p) == a.values(&Parameters::default())),
            "invalid ideal-gas declaration",
        );
    }
    check(
        n,
        &[
            &p.sigma_constant,
            &p.dispersion_energy_over_k,
            &f.molar_mass_kg_per_mol,
            &f.relative_permittivity,
            &p.packing_diameter_angstrom,
            &p.screening_diameter_angstrom,
            &p.charging_diameter_angstrom,
            &f.solvation_factor,
            &f.permittivity_reference_temperature_k,
            &p.ion_suppression_coefficient,
            &p.dielectric_volume_m3_per_mol,
            &p.dielectric_temperature_k,
            &f.dipole_scaling_dipole_unit2,
            &f.polarizability_scaling_angstrom3,
            &f.correlation_integral_parameter,
        ],
    )?;
    check(
        n * n,
        &[
            &p.k_ij,
            &p.l_ij,
            &p.k_ij_reciprocal_temperature_slope,
            &f.k_ij_reference_temperature_k,
        ],
    )?;
    check(
        s * s,
        &[&p.association_energy_over_k, &p.association_volume],
    )?;
    check(
        f.sigma_term_component.len(),
        &[&p.sigma_term_amplitude, &f.sigma_term_exponent],
    )?;
    check(
        f.permittivity_term_component.len(),
        &[&p.permittivity_term_coefficient],
    )?;
    check(
        f.temperature_law_term_law.len(),
        &[&p.temperature_law_coefficient],
    )?;
    require(
        f.permittivity_term_power.len() == p.permittivity_term_coefficient.len()
            && f.temperature_law_term_power.len() == p.temperature_law_coefficient.len(),
        "invalid term powers",
    )?;
    require(
        f.site_component
            .iter()
            .chain(&f.sigma_term_component)
            .chain(&f.permittivity_term_component)
            .all(|&i| (i as usize) < n),
        "invalid component index",
    )?;
    require(
        f.temperature_law_term_law
            .iter()
            .all(|&i| (i as usize) < f.temperature_law_reference_k.len()),
        "temperature law index",
    )?;
    require(
        f.molecular_ion.is_empty() || f.molecular_ion.len() == n,
        "molecular ion size",
    )?;
    require(
        p.segment_count.iter().copied().all(positive),
        "segment_count",
    )?;
    require(
        p.sigma_constant.iter().copied().all(positive),
        "sigma_constant",
    )?;
    require(
        p.dispersion_energy_over_k
            .iter()
            .all(|&v| v.is_finite() && v >= 0.),
        "dispersion_energy_over_k",
    )?;
    require(
        symmetric(&p.k_ij, n) && symmetric(&p.l_ij, n),
        "component pair symmetry",
    )?;
    require(
        f.site_multiplicity.len() == s
            && f.site_multiplicity.iter().all(|&m| m > 0)
            && symmetric(&f.association_active, s)
            && symmetric(&p.association_energy_over_k, s)
            && symmetric(&p.association_volume, s),
        "invalid site declaration",
    )?;
    require(
        [&f.site_pathway, &f.site_correction]
            .into_iter()
            .all(|a| a.is_empty() || a.len() == s),
        "invalid site metadata",
    )?;
    if !p.pathway_weight.is_empty() {
        check(3, &[&p.pathway_weight])?;
        require(
            f.pathway_loading.iter().all(|&i| (i as usize) < n),
            "pathway loading",
        )?
    }
    let mut law_lij = BTreeSet::new();
    for &[target, slot, law] in &f.temperature_law_slot {
        let slot = slot as usize;
        require(
            (0..=4).contains(&target) && (law as usize) < f.temperature_law_reference_k.len(),
            "invalid temperature law",
        )?;
        if target <= TemperatureLaw::Lij as i32 {
            require(slot < n * n, "component pair law index")?;
            if target == TemperatureLaw::Lij as i32 {
                law_lij.extend([slot, slot % n * n + slot / n]);
            }
        } else {
            require(
                slot < s * s && f.association_active[slot] != ASSOCIATION_ION_PAIR_EDGE,
                "invalid site law index",
            )?
        }
    }
    require(
        p.l_ij
            .iter()
            .enumerate()
            .all(|(i, &l)| l < 1. || law_lij.contains(&i)),
        "invalid l_ij",
    )?;
    for rule in &f.association_thermal_rule {
        require(
            [
                rule.edge,
                rule.mirror,
                rule.first_self,
                if rule.kind == AssociationRuleKind::Induced {
                    rule.volume_source
                } else {
                    rule.second_self
                },
            ]
            .iter()
            .all(|&i| {
                (i as usize) < s * s
                    && f.association_active[i as usize] != ASSOCIATION_ION_PAIR_EDGE
            }) && [rule.volume_correction, rule.energy_correction]
                .iter()
                .all(|&i| i == -1 || (i as usize) < f.temperature_law_reference_k.len()),
            "invalid combining rule",
        )?;
    }
    let contact = &p.contact_distance_angstrom;
    require(
        contact.is_empty() || symmetric(contact, s) && contact.iter().all(|v| v.is_finite()),
        "invalid contact distance",
    )?;
    for (k, &edge) in f.association_active.iter().enumerate() {
        let a = k / s;
        let b = k % s;
        let i = f.site_component[a] as usize;
        let j = f.site_component[b] as usize;
        let distance = contact.get(k).copied().unwrap_or(0.);
        let e = p.association_energy_over_k[k];
        let volume = p.association_volume[k];
        if edge == ASSOCIATION_ION_PAIR_EDGE {
            require(
                i64::from(f.charge_number[i]) * i64::from(f.charge_number[j]) < 0
                    && distance > 0.
                    && e == 0.
                    && volume == 0.
                    && (f.site_pathway.is_empty() || f.site_pathway[a] == f.site_pathway[b]),
                "invalid ion-pair edge",
            )?;
        } else {
            require(
                (0..ASSOCIATION_ION_PAIR_EDGE).contains(&edge)
                    && distance == 0.
                    && (edge == 0 || e >= 0. && volume >= 0.),
                "invalid ordinary association edge",
            )?;
        }
        if association_uses_size_mixing(edge)
            && f.association_volume_scale == AssociationVolumeScale::DiameterCubed
        {
            let slot = i.min(j) * n + i.max(j);
            require(
                p.l_ij[slot] == 0.
                    && f.temperature_law_slot.iter().all(|&[t, k, l]| {
                        t != TemperatureLaw::Lij as i32
                            || k as usize != slot
                            || f.temperature_law_term_law
                                .iter()
                                .zip(&p.temperature_law_coefficient)
                                .all(|(&law, &v)| law != l || v == 0.)
                    }),
                "diameter-cubed requires zero l_ij",
            )?;
        }
    }
    validate_polar(p, ions)?;
    validate_mixing(p)?;
    validate_bimsa(p)?;
    validate_ions(p, ions)
}

// Gross and Vrabec (2006), p. 1196. Physical chain-length cap.
const DIPOLE_CHAIN_CAP: f64 = 2.;
fn validate_polar(p: &Parameters, ions: bool) -> Result<(), Failure> {
    let f = &p.fixed;
    let n = p.component_count();
    let d = &p.dipole_moment_dipole_unit;
    let q = &p.quadrupole_moment_dipole_unit_angstrom;
    let expected = match (d.is_empty(), q.is_empty()) {
        (true, true) => PolarFamily::None,
        (false, true) => PolarFamily::DipoleDipole,
        (true, false) => PolarFamily::QuadrupoleQuadrupole,
        (false, false) => PolarFamily::DipoleQuadrupole,
    };
    require(
        if expected == PolarFamily::DipoleQuadrupole {
            !ions && f.polar_family.is(expected)
        } else {
            !f.polar_family.declared() || f.polar_family.is(expected)
        },
        "polar family and moments disagree",
    )?;
    for (moment, count) in [(d, &f.dipole_count), (q, &f.quadrupole_count)] {
        if !moment.is_empty() || !count.is_empty() {
            check(n, &[moment, count])?;
            require(
                moment.iter().chain(count).all(|&v| v >= 0.),
                "negative moment or count",
            )?
        }
    }
    let dipole = |i: usize| !d.is_empty() && d[i] > 0. && f.dipole_count[i] > 0.;
    let quad = |i: usize| !q.is_empty() && q[i] > 0. && f.quadrupole_count[i] > 0.;
    if f.dipole_chain_policy == DipoleChainPolicy::RequireAtMostTwo {
        require(
            !d.is_empty() && (0..n).all(|i| !dipole(i) || p.segment_count[i] <= DIPOLE_CHAIN_CAP),
            "dipole requires segment count at most two",
        )?
    }
    for (values, mask, cross) in [
        (&p.k_ij_qq, &f.k_ij_qq_declared, false),
        (&p.k_ij_mu_q, &f.k_ij_mu_q_declared, true),
    ] {
        if values.is_empty() && mask.is_empty() {
            continue;
        }
        check(n * n, &[values])?;
        require(
            symmetric(values, n) && symmetric(mask, n),
            "polar pair symmetry",
        )?;
        for (k, &flag) in mask.iter().enumerate() {
            let (i, j) = (k / n, k % n);
            require(
                if flag == 0 {
                    values[k] == 0.
                } else {
                    flag == 1
                        && i != j
                        && if cross {
                            dipole(i) && quad(j) || dipole(j) && quad(i)
                        } else {
                            quad(i) && quad(j)
                        }
                },
                "undeclared or invalid polar pair",
            )?;
        }
    }
    Ok(())
}

fn validate_ions(p: &Parameters, ions: bool) -> Result<(), Failure> {
    let f = &p.fixed;
    let n = p.component_count();
    let form = f.permittivity_form;
    let local = local_field_permittivity(form);
    let msa = msa_screening(f.electrolyte_form);
    let charging = has_charging(f.electrolyte_form);
    require(
        ions == f.ionic_dispersion.declared()
            && ions == f.electrolyte_form.declared()
            && (ions || local) == form.declared(),
        "inconsistent electrolyte or permittivity declarations",
    )?;
    require(
        !form.declared() || ion_only_permittivity(form) || f.charge_number.contains(&0),
        "dielectric solvent",
    )?;
    require(
        (f.charging_work_form != ChargingWorkForm::Legacy) == (local && charging),
        "charging work form",
    )?;
    require(
        p.ionic_region_relative_permittivity.is_finite()
            && (!charging || local || p.ionic_region_relative_permittivity > 0.)
            && f.charging_c_shell.is_finite()
            && p.charging_c_dielectric.is_finite(),
        "invalid charging parameters",
    )?;
    require(
        f.charging_solvation_membership.is_empty() || f.charging_solvation_membership.len() == n,
        "solvation membership",
    )?;
    let diam = &p.msa_diameter_angstrom;
    if !diam.is_empty() {
        require(msa && ions, "unconsumed msa_diameter")?;
        check(n, &[diam])?
    }
    let weighted = volume_weighted_permittivity(form);
    let solvents = &f.permittivity_solvent;
    if solvent_weighted_permittivity(form) {
        require(
            solvents.len() == n && solvents.contains(&1),
            "permittivity solvent set",
        )?;
        if weighted {
            check(n, &[&f.solvent_molar_volume_m3_per_mol])?;
            require(f.permittivity_solvent_normalized, "solvent normalization")?
        }
    }
    for (i, &z) in f.charge_number.iter().enumerate() {
        let mass = f.molar_mass_kg_per_mol[i];
        require(mass >= 0. && (z != 0 || mass > 0.), "molar mass")?;
        if !diam.is_empty() {
            require(
                if z != 0 { diam[i] > 0. } else { diam[i] == 0. },
                "msa_diameter",
            )?
        }
        if z != 0 {
            require(
                (geometry::molecular_ion(p, i) || p.packing_diameter_angstrom[i] > 0.)
                    && (msa || p.screening_diameter_angstrom[i] > 0.)
                    && (!charging || p.charging_diameter_angstrom[i] > 0.),
                "missing positive ion diameter",
            )?;
        }
        if solvent_weighted_permittivity(form) {
            let member = solvents[i];
            require(
                member == 0
                    || member == 1
                        && z == 0
                        && (f.relative_permittivity[i] > 0.
                            || f.permittivity_term_component.contains(&(i as i32))),
                "invalid permittivity solvent",
            )?;
            if weighted {
                let v = f.solvent_molar_volume_m3_per_mol[i];
                require(if member == 1 { v > 0. } else { v == 0. }, "solvent volume")?
            }
        }
    }
    let suppression = &f.ion_solvent_suppression_coefficient;
    if form.is(PermittivityForm::SolventVolumeWeightingIonSuppression) {
        check(n * n, &[suppression])?;
        require(
            symmetric(suppression, n)
                && suppression.iter().enumerate().all(|(k, &v)| {
                    v == 0.
                        || f.charge_number[k / n] != 0 && solvents[k % n] != 0
                        || f.charge_number[k % n] != 0 && solvents[k / n] != 0
                }),
            "invalid ion-solvent suppression",
        )?;
    } else {
        require(suppression.is_empty(), "unconsumed ion-solvent suppression")?
    }
    if local {
        validate_local(p)?
    }
    Ok(())
}

fn validate_local(p: &Parameters) -> Result<(), Failure> {
    let f = &p.fixed;
    let n = p.component_count();
    require(
        f.local_field_orientation_law.len() == n
            && f.local_field_order.len() == n
            && f.local_field_order
                .iter()
                .copied()
                .collect::<BTreeSet<_>>()
                .into_iter()
                .eq(0..n),
        "local field order",
    )?;
    check(
        n,
        &[
            &f.local_field_dipole,
            &f.local_field_polarizability,
            &f.local_field_reducing_volume,
            &f.local_field_b,
            &f.local_field_d,
            &f.local_field_e,
            &f.local_field_reference_temperature,
        ],
    )?;
    check(
        n * n,
        &[
            &f.local_field_cross_even,
            &f.local_field_cross_odd,
            &f.local_field_suppression_volume,
            &f.charging_shell_loading_volume,
            &f.charging_shell_thickness,
        ],
    )?;
    let shell = f.charging_work_form == ChargingWorkForm::C1Shell;
    let common = f.local_field_reduction == LocalFieldReduction::CommonReducedDensity;
    require(
        if shell {
            (0.0..=1.).contains(&f.charging_shell_dielectric_fraction)
        } else {
            f.charging_shell_dielectric_fraction == 0.
        },
        "shell dielectric fraction",
    )?;
    require(
        f.permittivity_term_component.is_empty()
            && f.permittivity_solvent.is_empty()
            && f.charging_c_shell == 0.
            && p.charging_c_dielectric == 0.
            && p.ionic_region_relative_permittivity == 0.
            && f.charging_solvation_membership.is_empty(),
        "unconsumed local field declarations",
    )?;
    require(
        [
            &f.local_field_cross_even,
            &f.local_field_suppression_volume,
            &f.charging_shell_loading_volume,
            &f.charging_shell_thickness,
        ]
        .into_iter()
        .all(|v| symmetric(v, n)),
        "local field pair symmetry",
    )?;
    for (i, &z) in f.charge_number.iter().enumerate() {
        let law = f.local_field_orientation_law[i];
        let generic = law == OrientationLaw::LogReducedDensity;
        require(
            f.local_field_polarizability[i] >= 0.
                && f.solvation_factor[i] == 0.
                && f.relative_permittivity[i] == 0.
                && p.ion_suppression_coefficient[i] == 0.
                && p.dielectric_volume_m3_per_mol[i] == 0.
                && p.dielectric_temperature_k[i] == 0.,
            "unconsumed local field inputs",
        )?;
        require(
            if law == OrientationLaw::None {
                f.local_field_dipole[i] == 0.
            } else {
                z == 0 && f.local_field_dipole[i] > 0.
            },
            "orientation dipole",
        )?;
        require(
            if generic || z == 0 && common {
                f.local_field_reducing_volume[i] > 0.
            } else {
                f.local_field_reducing_volume[i] == 0.
            },
            "local field reducing volume",
        )?;
        require(
            if generic {
                f.local_field_reference_temperature[i] > 0.
            } else {
                f.local_field_reference_temperature[i] == 0.
                    && f.local_field_b[i] == 0.
                    && f.local_field_d[i] == 0.
                    && f.local_field_e[i] == 0.
            },
            "orientation reference temperature",
        )?;
        for (j, &other) in f.charge_number.iter().enumerate() {
            let k = i * n + j;
            let salt = (z == 0) != (other == 0);
            let (loading, thickness, suppression) = (
                f.charging_shell_loading_volume[k],
                f.charging_shell_thickness[k],
                f.local_field_suppression_volume[k],
            );
            require(
                loading >= 0.
                    && thickness >= 0.
                    && suppression >= 0.
                    && (shell && salt || loading == 0. && thickness == 0.)
                    && (salt
                        && local_field_ion_suppression(f.permittivity_form)
                        && f.local_field_orientation_law[if z == 0 { i } else { j }]
                            != OrientationLaw::None
                        || suppression == 0.),
                "invalid local field shell or suppression",
            )?;
            require(
                (common && z == 0 && other == 0 && i != j
                    || f.local_field_cross_even[k] == 0. && f.local_field_cross_odd[k] == 0.)
                    && f.local_field_cross_odd[k] == -f.local_field_cross_odd[j * n + i],
                "local field cross terms",
            )?;
        }
    }
    Ok(())
}
