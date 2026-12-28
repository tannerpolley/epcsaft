//! Model-independent equilibrium declarations. All indices are zero based.
//! Amounts are mol, temperature K, pressure Pa, and molar masses kg/mol.
use crate::nlp::{DriverDefect, SolveOutcome};
use std::collections::BTreeMap;

#[derive(Clone, Debug, PartialEq)]
pub enum DeclaredError {
    RefusedOperation {
        operation: RefusedOperation,
        detail: String,
    },
    InvalidInput(String),
    NumericalStop(Box<SolveOutcome>),
    Budget(Option<Box<SolveOutcome>>),
    DriverDefect(DriverDefect),
}

pub(crate) type Result<T> = std::result::Result<T, DeclaredError>;

pub(crate) fn require(ok: bool, why: &str) -> Result<()> {
    if ok {
        Ok(())
    } else {
        Err(DeclaredError::InvalidInput(why.into()))
    }
}

pub(crate) fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.0
}
pub(crate) fn nonnegative(x: f64) -> bool {
    x.is_finite() && x >= 0.0
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModelKind {
    Helmholtz,
    IdealGas,
    IdealMoleFraction,
    IdealMolarity,
}

impl ModelKind {
    pub fn is_ideal_solution(self) -> bool {
        matches!(self, Self::IdealMoleFraction | Self::IdealMolarity)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Species {
    pub id: String,
    pub charge: i32,
    pub molar_mass_kg_per_mol: Option<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PhaseKind {
    Liquid,
    Vapor,
}

/// A pin is a fraction of total feed moles, including zero for an incipient phase.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AmountKind {
    /// Zero solid amount with equality of the fluid and solid potentials.
    Saturated,
    Free,
    Pinned(f64),
}

#[derive(Clone, Debug, PartialEq)]
pub struct PhaseSpec {
    pub name: String,
    pub kind: PhaseKind,
    pub support: Vec<usize>,
    pub amount: AmountKind,
    pub composition_guess: Vec<f64>,
    pub packing_guess: Option<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FeedKind {
    MoleFractions,
    Amounts,
    MassFractions,
    Molalities,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Feed {
    pub kind: FeedKind,
    /// For molalities, solvent entries are relative mol amounts and solutes are mol/kg.
    pub values: Vec<f64>,
    pub solvent: Vec<usize>,
    pub solvent_mass_kg: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Intensive {
    Fixed(f64),
    Free(Option<f64>),
}

impl Intensive {
    pub fn is_free(self) -> bool {
        matches!(self, Self::Free(_))
    }
    pub fn seed(self) -> Option<f64> {
        match self {
            Self::Fixed(x) => Some(x),
            Self::Free(x) => x,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum TargetKind {
    Volume,
    Enthalpy,
    Entropy,
    InternalEnergy,
}

/// Extensive values are m³, J or J/K. Molar values are per mole of feed.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TargetValue {
    Extensive(f64),
    Molar(f64),
}

impl TargetValue {
    pub fn extensive(self, total_mol: f64) -> Result<f64> {
        require(positive(total_mol), "invalid feed total")?;
        let v = match self {
            Self::Extensive(x) => x,
            Self::Molar(x) => x * total_mol,
        };
        require(v.is_finite(), "nonfinite extensive target")?;
        Ok(v)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Specification {
    pub temperature: Intensive,
    pub pressure: Intensive,
    pub targets: Vec<(TargetKind, TargetValue)>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FlashPair {
    Tp,
    Ph,
    Ps,
    Tv,
    Uv,
    Px,
    Tx,
    Pv,
    Pu,
    Th,
    Ts,
    Tu,
    Hs,
}
impl FlashPair {
    pub fn isochoric(self) -> bool {
        matches!(self, Self::Tv | Self::Uv)
    }
    pub fn local(self) -> bool {
        matches!(
            self,
            Self::Pv | Self::Pu | Self::Th | Self::Ts | Self::Tu | Self::Hs
        )
    }
}
impl Specification {
    /// Independent closed-system coordinates. Empty targets with a free
    /// intensive require a separate pin (or a special condition).
    pub fn pair(&self) -> Option<FlashPair> {
        use FlashPair::*;
        use TargetKind::*;
        Some(
            match (
                self.temperature.is_free(),
                self.pressure.is_free(),
                self.targets.as_slice(),
            ) {
                (false, false, []) => Tp,
                (true, false, []) => Px,
                (false, true, []) => Tx,
                (true, false, [(Enthalpy, _)]) => Ph,
                (true, false, [(Entropy, _)]) => Ps,
                (false, true, [(Volume, _)]) => Tv,
                (
                    true,
                    true,
                    [(Volume, _), (InternalEnergy, _)] | [(InternalEnergy, _), (Volume, _)],
                ) => Uv,
                (true, false, [(Volume, _)]) => Pv,
                (true, false, [(InternalEnergy, _)]) => Pu,
                (false, true, [(Enthalpy, _)]) => Th,
                (false, true, [(Entropy, _)]) => Ts,
                (false, true, [(InternalEnergy, _)]) => Tu,
                (true, true, [(Enthalpy, _), (Entropy, _)] | [(Entropy, _), (Enthalpy, _)]) => Hs,
                _ => return None,
            },
        )
    }
    pub fn flash_pair(&self) -> bool {
        self.pair().is_some_and(FlashPair::local)
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct AffineLoading {
    pub initial: Vec<f64>,
    pub direction: Vec<f64>,
    pub lower: f64,
    pub upper: f64,
    pub seed: f64,
    pub pressure_pa: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SpeciesReference {
    InfiniteDilution,
    PureLiquid,
    PureGas,
}

#[derive(Clone, Debug, PartialEq)]
pub struct NeutralReference {
    pub solvent_index: Option<usize>,
    pub solute_molality_ratios: Vec<f64>,
    pub standard_molality_mol_per_kg: f64,
    pub species_reference: Vec<SpeciesReference>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ReferenceSourceBasis {
    CommonMolalityInfiniteDilution,
    RawMoleFractionInfiniteDilution,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ReactionReference {
    pub reference_pressure_pa: Option<f64>,
    pub source_basis: ReferenceSourceBasis,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ReactionLogPolynomial {
    /// a,b,c,d,e,f in a+b/T+c ln(T/Tref)+d T+e/T²+f T².
    pub coefficients: [f64; 6],
    pub reference_temperature: f64,
    pub temperature_min: f64,
    pub temperature_max: f64,
    pub standard_state_id: String,
}

#[derive(Clone, Debug, PartialEq)]
pub enum ReactionLaw {
    EquilibriumConstant(f64),
    AffinityJPerMol(f64),
    Correlation(ReactionLogPolynomial),
    SpeciesThermochemistry,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ReactionSpec {
    pub name: String,
    pub stoichiometry: Vec<f64>,
    pub law: ReactionLaw,
    pub reference: Option<ReactionReference>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SolidSpec {
    pub cage: Option<epcsaft_props::CageHydrateSpec>,
    pub dissolution: ReactionSpec,
    pub molar_volume_m3_per_mol: f64,
    pub amount: AmountKind,
    pub pressure_min_pa: Option<f64>,
    pub pressure_max_pa: Option<f64>,
}

pub fn solid_law(solid: &SolidSpec) -> &ReactionSpec {
    &solid.dissolution
}

pub fn same_reaction(
    a: &ReactionSpec,
    b: &ReactionSpec,
    compare_temperature_bounds: bool,
    structural: bool,
) -> bool {
    if a.name != b.name || a.stoichiometry != b.stoichiometry || a.reference != b.reference {
        return false;
    }
    match (&a.law, &b.law) {
        (ReactionLaw::Correlation(x), ReactionLaw::Correlation(y)) => {
            x.standard_state_id == y.standard_state_id
                && (structural
                    || (x.coefficients == y.coefficients
                        && x.reference_temperature == y.reference_temperature
                        && (!compare_temperature_bounds
                            || (x.temperature_min == y.temperature_min
                                && x.temperature_max == y.temperature_max))))
        }
        (x, y) => x == y || (structural && std::mem::discriminant(x) == std::mem::discriminant(y)),
    }
}

pub fn same_problem_state(
    a: &crate::declared::DeclaredProblem,
    b: &crate::declared::DeclaredProblem,
) -> bool {
    a == b
}

#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct EquilibriumWorkLimits {
    pub attempts: Option<usize>,
    pub iterations: Option<usize>,
    pub attempt_iterations: Option<usize>,
    pub seconds: Option<f64>,
    pub attempt_seconds: Option<f64>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Tolerances {
    pub composition_sum: f64,
    pub reaction_charge: f64,
    pub row: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EquilibriumPolicy {
    pub tolerances: Tolerances,
    pub packing_floor: f64,
    pub packing_ceiling: f64,
    pub phase_disappearance_amount: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StabilityDescent {
    ResolvedDescent,
    NoWitness,
    Undecided,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TrialDisposition {
    Distinct,
    ReturnedToParent,
}

#[derive(Clone, Debug, PartialEq)]
pub struct StabilityPhaseComparison {
    pub phase: usize,
    pub added_species: Vec<usize>,
    pub missing_species: Vec<usize>,
    pub composition_max_distance: f64,
    pub volume_log_distance: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct StabilityTrial {
    pub disposition: TrialDisposition,
    pub phase: PhaseSpec,
    pub seed: String,
    pub evidence: String,
    pub message: String,
    pub optimizer: Option<SolveOutcome>,
    pub raw_coordinates: Vec<f64>,
    pub raw_residuals: Vec<f64>,
    pub composition: Vec<f64>,
    pub split_coordinates: Vec<f64>,
    pub reduced_split_coordinates: Vec<f64>,
    pub basis: Vec<Vec<f64>>,
    pub row_transformation: Vec<Vec<f64>>,
    pub quantities: BTreeMap<String, f64>,
    pub split_checks: Vec<BTreeMap<String, f64>>,
    pub present_phase_comparisons: Vec<StabilityPhaseComparison>,
    pub diagnostic_cause: String,
    pub donor: Option<usize>,
    pub resolved_descent: bool,
    pub pivot_only: bool,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RefusedOperation {
    Declaration,
    CentralSolve,
    ExcessHydratePhase,
    HydrateClassification,
    SourceRecovery,
    LoadingSearch,
    SearchNodeSolve,
    SearchNodeAction,
    SearchNodeEstimate,
    SearchCandidateSolve,
    SearchCandidateEstimate,
    SearchCandidateAdmission,
    SearchRootSelection,
    SolvedStateAction,
    Thermochemistry,
    DensityClosure,
    ObservationForm,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolvedStateObservableKind {
    Temperature,
    Pressure,
    SpeciesStandardMinusPlane,
    PhaseAmount,
    PhaseComponentAmount,
    PhaseMoleFraction,
    PhaseVolume,
    PhaseMolarDensity,
    PhasePackingFraction,
    PhasePressure,
    PhaseResidualChemicalPotentialOverRt,
    PhaseProperty,

    PhaseLogActivity,
    PhaseGibbsMolarVolume,
    SystemEnthalpy,
    EquilibriumIsobaricHeatCapacity,
    SolidAmount,
    SolidSaturationIndex,
    Loading,
    PhaseBulkRelativePermittivity,
    AssociationSiteFraction,
    SystemEntropy,
    SystemInternalEnergy,
    SystemVolume,
    PhaseCompressibilityFactor,
    PhaseIsothermalCompressibility,
    PhaseIsobaricExpansivity,
    PhaseSpeedOfSound,
    PhaseJouleThomsonCoefficient,
    PhaseLogFugacityCoefficient,
    PhaseFraction,
    PhaseEnthalpy,
    SolidEnthalpy,
    TitrantAmount,
    ConditionValue,
    PressureOffset,
    ConfinedCharge,
    PotentialDifference,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SolvedStateActionStatus {
    Available,
    CentralSolveUnavailable,
    FreeCageHydrate,
    DefiningEquationsNotSatisfied,
    PhaseBoundaryNotDifferentiable,
    NonuniqueCoalescedPhases,
    RankDeficient,
    NonfiniteJacobian,
    LinearSolveResidual,
    SupportChange,
    IonicInsertion,
    EnergyOrderUnavailable,
    DensityUnavailable,
    PressureSingular,
    AssociationSingular,
    AssociationIllConditioned,
    AssociationResidual,
    MissingThermochemistry,
    ReferenceUnavailable,
    OutsideInterval,
    ThermalBoundary,
    CentralPropertyUnavailable,
    Nonfinite,
    IllConditioned,
}
pub fn solved_state_status_name(status: SolvedStateActionStatus) -> &'static str {
    match status {
        SolvedStateActionStatus::FreeCageHydrate => "free_cage_hydrate",
        SolvedStateActionStatus::Available => "available",
        SolvedStateActionStatus::CentralSolveUnavailable => "central_solve_unavailable",
        SolvedStateActionStatus::DefiningEquationsNotSatisfied => {
            "defining_equations_not_satisfied"
        }
        SolvedStateActionStatus::PhaseBoundaryNotDifferentiable => {
            "phase_boundary_not_differentiable"
        }
        SolvedStateActionStatus::NonuniqueCoalescedPhases => "nonunique_coalesced_phases",
        SolvedStateActionStatus::RankDeficient => "rank_deficient",
        SolvedStateActionStatus::NonfiniteJacobian => "nonfinite_jacobian",
        SolvedStateActionStatus::LinearSolveResidual => "linear_solve_residual",
        SolvedStateActionStatus::SupportChange => "support_change",
        SolvedStateActionStatus::IonicInsertion => "ionic_insertion",
        SolvedStateActionStatus::EnergyOrderUnavailable => "energy_order_unavailable",
        SolvedStateActionStatus::DensityUnavailable => "density_unavailable",
        SolvedStateActionStatus::PressureSingular => "pressure_singular",
        SolvedStateActionStatus::AssociationSingular => "association_singular",
        SolvedStateActionStatus::AssociationIllConditioned => "association_ill_conditioned",
        SolvedStateActionStatus::AssociationResidual => "association_residual",
        SolvedStateActionStatus::MissingThermochemistry => "missing_thermochemistry",
        SolvedStateActionStatus::ReferenceUnavailable => "reference_unavailable",
        SolvedStateActionStatus::OutsideInterval => "outside_interval",
        SolvedStateActionStatus::ThermalBoundary => "thermal_boundary",
        SolvedStateActionStatus::CentralPropertyUnavailable => "central_property_unavailable",
        SolvedStateActionStatus::Nonfinite => "nonfinite",
        SolvedStateActionStatus::IllConditioned => "ill_conditioned",
    }
}
