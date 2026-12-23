use crate::{Failure, Scalar};
use std::{collections::BTreeMap, sync::Arc};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Declared<T>(Option<T>);
impl<T> Default for Declared<T> {
    fn default() -> Self {
        Self(None)
    }
}
impl<T> From<T> for Declared<T> {
    fn from(v: T) -> Self {
        Self(Some(v))
    }
}
impl<T> Declared<T> {
    pub fn declared(&self) -> bool {
        self.0.is_some()
    }
    pub fn is(&self, v: T) -> bool
    where
        T: PartialEq,
    {
        self.0.as_ref() == Some(&v)
    }
    pub fn require(&self, name: &str) -> Result<&T, Failure> {
        self.0
            .as_ref()
            .ok_or_else(|| Failure::Declaration(format!("missing declaration: {name}"), None))
    }
}
pub const ASSOCIATION_GEOMETRIC_MEAN_EDGE: i32 = 3;
pub const ASSOCIATION_ION_PAIR_EDGE: i32 = 4;
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum PermittivityForm {
    #[default]
    SolventMoleWeighting = 5,
    IonSuppression = 1,
    ComponentMixing = 2,
    DensityTemperature = 3,
    DipolarPerturbation = 4,
    DensityTemperatureIonSuppression = 6,
    DensityTemperatureSusceptibilitySuppression = 7,
    SolventVolumeWeighting,
    DensityTemperatureArithmetic,
    FullSpeciesMoleWeighting,
    SolventVolumeWeightingIonSuppression,
    LocalFieldDensity,
    LocalFieldDensityIonSuppression,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum LocalFieldReduction {
    #[default]
    PartialDensity,
    CommonReducedDensity,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum OrientationLaw {
    #[default]
    None,
    WaterReference,
    LogReducedDensity,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum ChargingWorkForm {
    #[default]
    Legacy,
    DirectGasSafe,
    C1Shell,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum ElectrolyteForm {
    #[default]
    Screening = 1,
    ScreeningCharging = 2,
    Msa,
    MsaCharging,
    SymmetricBiMsa,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum IonicDispersion {
    #[default]
    AllIonPairs = 1,
    ExcludeSameSign = 2,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum PolarFamily {
    #[default]
    None,
    DipoleDipole,
    QuadrupoleQuadrupole,
    DipoleQuadrupole,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum DipoleChainPolicy {
    #[default]
    CapMixedAtTwo,
    RequireAtMostTwo,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum AssociationVolumeScale {
    #[default]
    SigmaCubed,
    DiameterCubed,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum AssociationRuleKind {
    #[default]
    ArithmeticGeometric,
    SizeCorrected,
    GeometricMeanStrength,
    Induced,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum TemperatureLaw {
    #[default]
    KijComplement = 0,
    Kij = 1,
    Lij = 2,
    AssociationEnergyOverK = 3,
    AssociationVolume = 4,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum ElectrostaticMixing {
    #[default]
    LegacyCations,
    None,
    Unsymmetrical,
    Local,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum IonMixingKernel {
    #[default]
    Legacy,
    L,
    X,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum IonMixingContact {
    #[default]
    Unity,
    Additive,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
#[repr(i32)]
pub enum ChargeEnergy {
    #[default]
    FormFactorOnly,
    ChargedHardChain,
}
pub fn local_field_ion_suppression(form: Declared<PermittivityForm>) -> bool {
    form.is(PermittivityForm::LocalFieldDensityIonSuppression)
}
pub fn local_field_permittivity(form: Declared<PermittivityForm>) -> bool {
    form.is(PermittivityForm::LocalFieldDensity) || local_field_ion_suppression(form)
}
pub fn volume_weighted_permittivity(form: Declared<PermittivityForm>) -> bool {
    form.is(PermittivityForm::SolventVolumeWeighting)
        || form.is(PermittivityForm::SolventVolumeWeightingIonSuppression)
}
pub fn solvent_weighted_permittivity(form: Declared<PermittivityForm>) -> bool {
    form.is(PermittivityForm::SolventMoleWeighting) || volume_weighted_permittivity(form)
}
pub fn ion_only_permittivity(form: Declared<PermittivityForm>) -> bool {
    form.is(PermittivityForm::ComponentMixing)
        || form.is(PermittivityForm::FullSpeciesMoleWeighting)
}
pub fn density_temperature_ion_suppression(form: Declared<PermittivityForm>) -> bool {
    form.is(PermittivityForm::DensityTemperatureIonSuppression)
        || form.is(PermittivityForm::DensityTemperatureSusceptibilitySuppression)
}
pub fn density_temperature_permittivity(form: Declared<PermittivityForm>) -> bool {
    form.is(PermittivityForm::DensityTemperature)
        || form.is(PermittivityForm::DensityTemperatureArithmetic)
        || density_temperature_ion_suppression(form)
}
pub fn condensed_only_permittivity(form: Declared<PermittivityForm>) -> bool {
    (form.is(PermittivityForm::DensityTemperatureIonSuppression)
        || !density_temperature_permittivity(form))
        && !form.is(PermittivityForm::DipolarPerturbation)
        && !local_field_permittivity(form)
}
pub fn msa_screening(form: Declared<ElectrolyteForm>) -> bool {
    form.is(ElectrolyteForm::Msa)
        || form.is(ElectrolyteForm::MsaCharging)
        || form.is(ElectrolyteForm::SymmetricBiMsa)
}
pub fn has_charging(form: Declared<ElectrolyteForm>) -> bool {
    form.is(ElectrolyteForm::ScreeningCharging) || form.is(ElectrolyteForm::MsaCharging)
}
pub fn association_uses_size_mixing(edge: i32) -> bool {
    edge == 1 || edge == 2
}
#[derive(Debug, Clone, PartialEq, Default, Copy)]
pub struct AssociationThermalRule {
    pub kind: AssociationRuleKind,
    pub edge: i32,
    pub mirror: i32,
    pub first_self: i32,
    pub second_self: i32,
    pub volume_correction: i32,
    pub energy_correction: i32,
    pub volume_source: i32,
}
#[derive(Debug, Clone, PartialEq)]
pub struct IonMixing {
    /// First solvent, unordered like-sign ions, then counter-ion.
    pub participants: [i32; 4],
    pub additional_solvents: Vec<i32>,
    pub form: ElectrostaticMixing,
    pub reference_solvent: i32,
    pub slope_law: i32,
    pub kernel: IonMixingKernel,
    pub contact: IonMixingContact,
    pub reference_density_kg_per_m3: f64,
    pub reference_packing_fraction: f64,
    pub counter_ions: Vec<i32>,
}
impl Default for IonMixing {
    fn default() -> Self {
        Self {
            participants: Default::default(),
            additional_solvents: Default::default(),
            form: Default::default(),
            reference_solvent: -1,
            slope_law: -1,
            kernel: Default::default(),
            contact: Default::default(),
            reference_density_kg_per_m3: Default::default(),
            reference_packing_fraction: Default::default(),
            counter_ions: Default::default(),
        }
    }
}
#[derive(Debug, Clone, PartialEq, Copy)]
pub struct SegmentRow {
    pub component: usize,
    /// Includes the occurrence count.
    pub m: f64,
    pub sigma: f64,
    pub epsilon: f64,
    pub dipole: f64,
    pub occurrences: usize,
}
impl Default for SegmentRow {
    fn default() -> Self {
        Self {
            component: Default::default(),
            m: Default::default(),
            sigma: Default::default(),
            epsilon: Default::default(),
            dipole: Default::default(),
            occurrences: 1,
        }
    }
}
#[derive(Debug, Clone, PartialEq, Default, Copy)]
pub struct SegmentBond {
    pub first: usize,
    pub second: usize,
    pub count: f64,
}
#[derive(Debug, Clone, PartialEq, Default, Copy)]
pub struct SegmentPair {
    pub k: f64,
    pub l: f64,
}
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ChargeCenter {
    pub row: usize,
    pub numerator: f64,
    pub gaussian_width: Option<f64>,
}
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ChargeLink {
    pub length: f64,
    pub charged_bond: Option<SegmentBond>,
}
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ChargeChain {
    pub component: usize,
    pub denominator: f64,
    pub centers: Vec<ChargeCenter>,
    pub links: Vec<ChargeLink>,
}
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SegmentGroups {
    pub rows: Vec<SegmentRow>,
    pub bonds: Vec<SegmentBond>,
    pub pairs: BTreeMap<(usize, usize), SegmentPair>,
    pub phi: Vec<f64>,
    pub site_rows: Vec<usize>,
}
#[derive(Debug, Clone, PartialEq, Default)]
pub struct ChargeGraph {
    pub energy: ChargeEnergy,
    pub chains: Vec<ChargeChain>,
}
/// Each row owns a contiguous run of independent slots in its family.
/// A two-component tracer is directed. Reciprocal pairs are sorted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PropertyForm {
    MolecularCubic,
    SegmentCubic,
    InternalSwitch,
    SelfCubic,
    SelfFiveTerm,
    BinaryPure,
    BinaryTracer,
    BinaryPair,
    Geometric,
    ExplicitPairs,
    InfluencePair,
}
#[derive(Debug, Clone, PartialEq)]
pub struct PropertyRow {
    pub form: PropertyForm,
    pub components: Vec<usize>,
    pub offset: usize,
    pub source: String,
    pub locator: String,
    pub domain: String,
    pub eos_basis: String,
    pub fingerprint: String,
    pub origin_eos_fingerprint: String,
    /// Temperature and pressure minima and maxima in SI.
    pub bounds: [Option<f64>; 4],
    pub mixture_rule: String,
}
#[derive(Debug, Clone, PartialEq, Default)]
pub struct PropertyRecords {
    /// Local guard for native reconstruction from mutated parameter arrays.
    /// The portable document fingerprint is carried separately on each row.
    pub native_binding: u64,
    pub component_ids: Vec<String>,
    pub rows: Vec<PropertyRow>,
}
#[derive(Debug, Clone, PartialEq)]
pub struct FixedParameters {
    pub properties: PropertyRecords,
    pub charge_graph: Option<Arc<ChargeGraph>>,
    pub groups: Option<Arc<SegmentGroups>>,
    pub ideal_gas: bool,
    pub sigma_term_component: Vec<i32>,
    pub sigma_term_amplitude_identity: Vec<String>,
    pub sigma_term_exponent: Vec<f64>,
    pub molar_mass_kg_per_mol: Vec<f64>,
    pub k_ij_reference_temperature_k: Vec<f64>,
    pub site_ids: Vec<String>,
    /// Site declaration order. Site-pair arrays use row-major slots.
    pub site_component: Vec<i32>,
    pub site_multiplicity: Vec<i32>,
    pub association_active: Vec<i32>,
    pub site_pathway: Vec<i32>,
    pub site_correction: Vec<i32>,
    /// Component indices of the loading ratio, or -1 when absent.
    pub pathway_loading: [i32; 2],
    pub temperature_law_reference_k: Vec<f64>,
    pub temperature_law_term_law: Vec<i32>,
    /// Polynomial power, or -1 for the reciprocal-temperature term.
    pub temperature_law_term_power: Vec<i32>,
    pub temperature_law_coefficient_identity: Vec<String>,
    /// Target, row-major slot (smaller index first), and law index.
    pub temperature_law_slot: Vec<[i32; 3]>,
    pub association_thermal_rule: Vec<AssociationThermalRule>,
    pub charge_number: Vec<i32>,
    pub molecular_ion: Vec<i32>,
    pub solvation_factor: Vec<f64>,
    /// Ions and declared solvents. Empty includes all components.
    pub charging_solvation_membership: Vec<i32>,
    pub cation_mixing: Vec<IonMixing>,
    pub charging_c_shell: f64,
    pub electrolyte_form: Declared<ElectrolyteForm>,
    pub ionic_dispersion: Declared<IonicDispersion>,
    pub charging_work_form: ChargingWorkForm,
    pub charging_shell_dielectric_fraction: f64,
    /// Loading volumes in m³/mol. Shell thicknesses are dimensionless.
    pub charging_shell_loading_volume: Vec<f64>,
    pub charging_shell_thickness: Vec<f64>,
    pub local_field_reduction: LocalFieldReduction,
    pub local_field_orientation_law: Vec<OrientationLaw>,
    /// Stable component ID order. Local field data use SI units.
    pub local_field_order: Vec<usize>,
    pub local_field_dipole: Vec<f64>,
    pub local_field_polarizability: Vec<f64>,
    pub local_field_reducing_volume: Vec<f64>,
    pub local_field_b: Vec<f64>,
    pub local_field_d: Vec<f64>,
    pub local_field_e: Vec<f64>,
    pub local_field_reference_temperature: Vec<f64>,
    pub local_field_cross_even: Vec<f64>,
    pub local_field_cross_odd: Vec<f64>,
    pub local_field_suppression_volume: Vec<f64>,
    pub permittivity_form: Declared<PermittivityForm>,
    pub permittivity_solvent: Vec<i32>,
    pub permittivity_solvent_normalized: bool,
    pub solvent_molar_volume_m3_per_mol: Vec<f64>,
    pub ion_solvent_suppression_coefficient: Vec<f64>,
    pub relative_permittivity: Vec<f64>,
    pub permittivity_term_component: Vec<i32>,
    pub permittivity_term_coefficient_identity: Vec<String>,
    pub permittivity_term_power: Vec<i32>,
    pub permittivity_reference_temperature_k: Vec<f64>,
    pub dipole_scaling_dipole_unit2: Vec<f64>,
    pub polarizability_scaling_angstrom3: Vec<f64>,
    pub correlation_integral_parameter: Vec<f64>,
    pub polar_family: Declared<PolarFamily>,
    pub dipole_chain_policy: DipoleChainPolicy,
    /// Reciprocal component-pair masks distinguish undeclared and explicit zero.
    pub k_ij_qq_declared: Vec<i32>,
    pub k_ij_mu_q_declared: Vec<i32>,
    pub dipole_count: Vec<f64>,
    pub quadrupole_count: Vec<f64>,
    pub association_volume_scale: AssociationVolumeScale,
}
impl Default for FixedParameters {
    fn default() -> Self {
        Self {
            properties: Default::default(),
            charge_graph: Default::default(),
            groups: Default::default(),
            ideal_gas: Default::default(),
            sigma_term_component: Default::default(),
            sigma_term_amplitude_identity: Default::default(),
            sigma_term_exponent: Default::default(),
            molar_mass_kg_per_mol: Default::default(),
            k_ij_reference_temperature_k: Default::default(),
            site_ids: Default::default(),
            site_component: Default::default(),
            site_multiplicity: Default::default(),
            association_active: Default::default(),
            site_pathway: Default::default(),
            site_correction: Default::default(),
            pathway_loading: [-1, -1],
            temperature_law_reference_k: Default::default(),
            temperature_law_term_law: Default::default(),
            temperature_law_term_power: Default::default(),
            temperature_law_coefficient_identity: Default::default(),
            temperature_law_slot: Default::default(),
            association_thermal_rule: Default::default(),
            charge_number: Default::default(),
            molecular_ion: Default::default(),
            solvation_factor: Default::default(),
            charging_solvation_membership: Default::default(),
            cation_mixing: Default::default(),
            charging_c_shell: Default::default(),
            electrolyte_form: Default::default(),
            ionic_dispersion: Default::default(),
            charging_work_form: Default::default(),
            charging_shell_dielectric_fraction: Default::default(),
            charging_shell_loading_volume: Default::default(),
            charging_shell_thickness: Default::default(),
            local_field_reduction: Default::default(),
            local_field_orientation_law: Default::default(),
            local_field_order: Default::default(),
            local_field_dipole: Default::default(),
            local_field_polarizability: Default::default(),
            local_field_reducing_volume: Default::default(),
            local_field_b: Default::default(),
            local_field_d: Default::default(),
            local_field_e: Default::default(),
            local_field_reference_temperature: Default::default(),
            local_field_cross_even: Default::default(),
            local_field_cross_odd: Default::default(),
            local_field_suppression_volume: Default::default(),
            permittivity_form: Default::default(),
            permittivity_solvent: Default::default(),
            permittivity_solvent_normalized: Default::default(),
            solvent_molar_volume_m3_per_mol: Default::default(),
            ion_solvent_suppression_coefficient: Default::default(),
            relative_permittivity: Default::default(),
            permittivity_term_component: Default::default(),
            permittivity_term_coefficient_identity: Default::default(),
            permittivity_term_power: Default::default(),
            permittivity_reference_temperature_k: Default::default(),
            dipole_scaling_dipole_unit2: Default::default(),
            polarizability_scaling_angstrom3: Default::default(),
            correlation_integral_parameter: Default::default(),
            polar_family: Default::default(),
            dipole_chain_policy: Default::default(),
            k_ij_qq_declared: Default::default(),
            k_ij_mu_q_declared: Default::default(),
            dipole_count: Default::default(),
            quadrupole_count: Default::default(),
            association_volume_scale: Default::default(),
        }
    }
}
#[derive(Debug, Clone, PartialEq)]
pub struct Parameters<S = f64> {
    pub viscosity: Vec<S>,
    pub thermal_conductivity: Vec<S>,
    pub self_diffusion: Vec<S>,
    pub binary_diffusion: Vec<S>,
    pub binary_correction: Vec<S>,
    pub influence: Vec<S>,
    pub influence_correction: Vec<S>,
    pub fixed: Arc<FixedParameters>,
    pub ionic_region_relative_permittivity: S,
    pub charging_c_dielectric: S,
    pub packing_diameter_angstrom: Vec<S>,
    pub screening_diameter_angstrom: Vec<S>,
    pub msa_diameter_angstrom: Vec<S>,
    pub charging_diameter_angstrom: Vec<S>,
    pub ion_suppression_coefficient: Vec<S>,
    pub segment_count: Vec<S>,
    pub sigma_constant: Vec<S>,
    pub sigma_term_amplitude: Vec<S>,
    pub permittivity_term_coefficient: Vec<S>,
    pub dipole_moment_dipole_unit: Vec<S>,
    pub quadrupole_moment_dipole_unit_angstrom: Vec<S>,
    pub dispersion_energy_over_k: Vec<S>,
    pub k_ij: Vec<S>,
    pub k_ij_qq: Vec<S>,
    pub k_ij_mu_q: Vec<S>,
    pub k_ij_reciprocal_temperature_slope: Vec<S>,
    pub l_ij: Vec<S>,
    pub association_energy_over_k: Vec<S>,
    pub association_volume: Vec<S>,
    /// Site-pair slots, empty without ion pairs.
    pub contact_distance_angstrom: Vec<S>,
    pub dielectric_volume_m3_per_mol: Vec<S>,
    pub dielectric_temperature_k: Vec<S>,
    pub temperature_law_coefficient: Vec<S>,
    pub cation_pair_mixing: Vec<S>,
    pub cation_triple_mixing: Vec<S>,
    /// Constant, loading and temperature coefficients, empty unless declared.
    pub pathway_weight: Vec<S>,
}
impl<S: Scalar> Default for Parameters<S> {
    fn default() -> Self {
        Self {
            viscosity: Vec::new(),
            thermal_conductivity: Vec::new(),
            self_diffusion: Vec::new(),
            binary_diffusion: Vec::new(),
            binary_correction: Vec::new(),
            influence: Vec::new(),
            influence_correction: Vec::new(),
            fixed: Default::default(),
            ionic_region_relative_permittivity: S::ZERO,
            charging_c_dielectric: S::ZERO,
            packing_diameter_angstrom: Default::default(),
            screening_diameter_angstrom: Default::default(),
            msa_diameter_angstrom: Default::default(),
            charging_diameter_angstrom: Default::default(),
            ion_suppression_coefficient: Default::default(),
            segment_count: Default::default(),
            sigma_constant: Default::default(),
            sigma_term_amplitude: Default::default(),
            permittivity_term_coefficient: Default::default(),
            dipole_moment_dipole_unit: Default::default(),
            quadrupole_moment_dipole_unit_angstrom: Default::default(),
            dispersion_energy_over_k: Default::default(),
            k_ij: Default::default(),
            k_ij_qq: Default::default(),
            k_ij_mu_q: Default::default(),
            k_ij_reciprocal_temperature_slope: Default::default(),
            l_ij: Default::default(),
            association_energy_over_k: Default::default(),
            association_volume: Default::default(),
            contact_distance_angstrom: Default::default(),
            dielectric_volume_m3_per_mol: Default::default(),
            dielectric_temperature_k: Default::default(),
            temperature_law_coefficient: Default::default(),
            cation_pair_mixing: Default::default(),
            cation_triple_mixing: Default::default(),
            pathway_weight: Default::default(),
        }
    }
}
// Component indices are validated at model admission.
fn index(i: i32) -> usize {
    usize::try_from(i).expect("admitted component index")
}
fn word(n: usize) -> i32 {
    i32::try_from(n).expect("admitted identity index")
}
impl IonMixing {
    pub fn new(s: i32, i: i32, j: i32, k: i32) -> Self {
        Self {
            participants: [s, i, j, k],
            ..Self::default()
        }
    }
    pub fn triple_count(&self) -> usize {
        if self.kernel == IonMixingKernel::Legacy {
            1
        } else {
            self.counter_ions.len()
        }
    }
    pub fn unsymmetrical(&self, charge: &[i32]) -> bool {
        matches!(
            self.form,
            ElectrostaticMixing::Unsymmetrical | ElectrostaticMixing::Local
        ) && charge[index(self.participants[1])] != charge[index(self.participants[2])]
    }
    pub fn dry<S: Scalar>(&self, x: &[S]) -> bool {
        std::iter::once(&self.participants[0])
            .chain(&self.additional_solvents)
            .all(|&s| x[index(s)].center() == S::ZERO.center())
    }
}
impl SegmentGroups {
    pub fn pair(&self, a: usize, b: usize) -> SegmentPair {
        if self.rows[a].component == self.rows[b].component {
            return SegmentPair::default();
        }
        self.pairs
            .get(&(a.min(b), a.max(b)))
            .copied()
            .unwrap_or_default()
    }
}
impl<S> Parameters<S> {
    pub fn component_count(&self) -> usize {
        if self.fixed.ideal_gas {
            self.fixed.molar_mass_kg_per_mol.len()
        } else {
            self.segment_count.len()
        }
    }
    pub fn site_count(&self) -> usize {
        self.fixed.site_component.len()
    }
}
fn append(out: &mut Vec<i32>, value: f64) {
    for bytes in value.to_ne_bytes().as_chunks::<4>().0 {
        out.push(i32::from_ne_bytes(*bytes))
    }
}
impl FixedParameters {
    pub fn charged_chain(&self) -> bool {
        self.charge_graph
            .as_ref()
            .is_some_and(|g| g.energy == ChargeEnergy::ChargedHardChain)
    }
    pub fn local_mixing(&self) -> bool {
        self.cation_mixing
            .iter()
            .any(|r| r.form == ElectrostaticMixing::Local)
    }
    pub fn form_identity(&self) -> Vec<i32> {
        let mut out = vec![
            self.ideal_gas.into(),
            self.electrolyte_form.0.map_or(0, |v| v as i32),
            self.ionic_dispersion.0.map_or(0, |v| v as i32),
            self.permittivity_form.0.map_or(0, |v| v as i32),
        ];
        for r in &self.cation_mixing {
            out.extend(r.participants);
            if r.kernel != IonMixingKernel::Legacy {
                out.extend([
                    -9,
                    r.kernel as i32,
                    r.contact as i32,
                    word(r.counter_ions.len()),
                ]);
                out.extend(&r.counter_ions);
                for scale in [r.reference_density_kg_per_m3, r.reference_packing_fraction] {
                    for shift in (0..64).step_by(16) {
                        out.push(((scale.to_bits() >> shift) & 0xffff) as i32)
                    }
                }
            }
            if r.form != ElectrostaticMixing::LegacyCations {
                out.extend([
                    -3,
                    r.form as i32,
                    r.reference_solvent,
                    r.slope_law,
                    word(r.additional_solvents.len()),
                ]);
                out.extend(&r.additional_solvents);
            }
        }
        if local_field_permittivity(self.permittivity_form) {
            out.extend([
                -8,
                self.local_field_reduction as i32,
                self.charging_work_form as i32,
            ]);
            out.extend(
                self.local_field_orientation_law
                    .iter()
                    .map(|&law| law as i32),
            );
        }
        if solvent_weighted_permittivity(self.permittivity_form) {
            out.push(self.permittivity_solvent_normalized.into());
            out.extend(&self.permittivity_solvent);
        }
        if !self.charging_solvation_membership.is_empty() {
            out.push(-1);
            out.extend(&self.charging_solvation_membership)
        }
        if let Some(g) = &self.charge_graph {
            out.extend([-11, g.energy as i32, word(g.chains.len())]);
            for c in &g.chains {
                out.extend([word(c.component), word(c.centers.len())]);
                append(&mut out, c.denominator);
                for center in &c.centers {
                    out.push(word(center.row));
                    append(&mut out, center.numerator);
                    append(&mut out, center.gaussian_width.unwrap_or_default())
                }
                for link in &c.links {
                    append(&mut out, link.length);
                    append(&mut out, link.charged_bond.map_or(0.0, |b| b.count))
                }
            }
        }
        if let Some(g) = &self.groups {
            out.extend([-10, word(g.rows.len()), word(g.bonds.len())]);
            out.extend(g.rows.iter().map(|r| word(r.component)));
            for b in &g.bonds {
                out.extend([word(b.first), word(b.second)])
            }
            out.extend(g.site_rows.iter().copied().map(word));
        }
        if self.association_volume_scale == AssociationVolumeScale::DiameterCubed {
            out.push(-2)
        }
        if self.polar_family.is(PolarFamily::DipoleQuadrupole) {
            out.push(-4)
        }
        if self.dipole_chain_policy == DipoleChainPolicy::RequireAtMostTwo {
            out.push(-5)
        }
        if !self.k_ij_qq_declared.is_empty() || !self.k_ij_mu_q_declared.is_empty() {
            out.push(-6);
            out.extend(&self.k_ij_qq_declared);
            out.push(-7);
            out.extend(&self.k_ij_mu_q_declared)
        }
        if !self.properties.rows.is_empty() {
            out.push(-10);
            for id in &self.properties.component_ids {
                out.push(word(id.len()));
                out.extend(id.bytes().map(i32::from));
            }
            for row in &self.properties.rows {
                out.extend([-11, row.form as i32, word(row.offset)]);
                out.extend(row.components.iter().copied().map(word));
                out.push(-12);
                for s in [
                    &row.source,
                    &row.locator,
                    &row.domain,
                    &row.eos_basis,
                    &row.fingerprint,
                    &row.mixture_rule,
                ] {
                    out.push(word(s.len()));
                    out.extend(s.bytes().map(i32::from));
                }
            }
        }
        out
    }
}
