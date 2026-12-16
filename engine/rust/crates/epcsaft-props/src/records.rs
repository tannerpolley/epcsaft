//! Solver-independent declarations and public property discriminants.
use crate::thermochemistry::ReactionLogPolynomial;
use epcsaft_eos::ideal::Interval;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum AmountKind {
    #[default]
    Free,
    Pinned,
}
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AmountSpec {
    pub kind: AmountKind,
    pub fraction: f64,
}
impl AmountSpec {
    pub fn free() -> Self {
        Self::default()
    }
    pub fn pinned(fraction: f64) -> Self {
        Self {
            kind: AmountKind::Pinned,
            fraction,
        }
    }
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SpeciesReference {
    InfiniteDilution,
    PureLiquid,
    PureGas,
}
#[derive(Clone, Debug, Default, PartialEq)]
pub struct NeutralReferenceDeclaration {
    pub solvent_index: Option<usize>,
    pub solute_molality_ratios: Vec<f64>,
    pub standard_molality_mol_per_kg: f64,
    pub species_reference: Vec<SpeciesReference>,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ReferenceSourceBasis {
    CommonMolalityInfiniteDilution,
    RawMoleFractionInfiniteDilution,
}
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ReactionReference {
    pub source_basis: ReferenceSourceBasis,
    pub reference_pressure_pa: Option<f64>,
}
#[derive(Clone, Debug, Default)]
pub struct SolidSpec {
    pub name: String,
    pub stoichiometry: Vec<f64>,
    pub equilibrium_constant: Option<f64>,
    pub correlation: Option<ReactionLogPolynomial>,
    pub reference: Option<ReactionReference>,
    pub molar_volume_m3_per_mol: f64,
    pub amount: AmountSpec,
    pub calorics: Vec<Interval>,
    pub pressure_min_pa: Option<f64>,
    pub pressure_max_pa: Option<f64>,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum StateStatus {
    Available,
    ParameterError,
    DeclarationError,
    ConvergenceError,
    DensityStructureError,
    EosError,
    DomainError,
    PressurePrecisionLimited,
}
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum PartialHeatCapacities {
    #[default]
    Omit,
    Include,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum NeutralProperty {
    ResidualHelmholtz,
    Pressure,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum VirialParameterStatus {
    Available,
    DipolarChainCap,
    UnlikeEnergyRoot,
    UndefinedLoading,
    Nonfinite,
}
pub type VirialAvailability = VirialParameterStatus;
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ThermochemistryStatus {
    #[default]
    MissingRecord,
    Available,
    OutsideInterval,
    Nonfinite,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum CaloricQuantity {
    Enthalpy,
    Entropy,
    Gibbs,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PropertyObservable {
    IdealEnthalpy,
    IdealInternalEnergy,
    IdealEntropy,
    IdealIsobaricHeatCapacity,
    IdealIsochoricHeatCapacity,
    ResidualEnthalpy,
    ResidualInternalEnergy,
    ResidualEntropy,
    ResidualIsobaricHeatCapacity,
    ResidualIsochoricHeatCapacity,
    TotalEnthalpy,
    TotalInternalEnergy,
    TotalEntropy,
    TotalIsobaricHeatCapacity,
    TotalIsochoricHeatCapacity,
    MolarVolumeTemperatureDerivative,
    MolarVolumePressureDerivative,
    LogFugacityCoefficient,
    Pressure,
    CompressibilityFactor,
    IsothermalCompressibility,
    IsobaricExpansivity,
    SpeedOfSound,
    JouleThomsonCoefficient,
    TotalGibbs,
}
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum PropertyActionStatus {
    Available,
    MissingThermochemistry,
    OutsideInterval,
    ThermalBoundary,
    SupportChange,
    IonicInsertion,
    AssociationSingular,
    AssociationIllConditioned,
    AssociationResidual,
    DensityUnavailable,
    PressureSingular,
    CentralPropertyUnavailable,
    Nonfinite,
    MissingMolarMass,
    EnergyOrderUnavailable,
    UnlikeEnergyRoot,
}
