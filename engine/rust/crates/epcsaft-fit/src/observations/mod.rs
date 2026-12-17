//! Declared measurements and their physical projections.
mod actions;
mod addition;
pub mod countercurrent;
pub mod direct;
mod solved;
mod stability;

#[cfg_attr(not(test), expect(dead_code))]
pub mod reference;
use crate::coordinates::{CalibrationLaws, CoordinateSet, ReactionCoordinate};
use crate::residual::{residual, validate_residual_declaration};
pub use crate::{
    api::{CheckMetric, ObservationStatus},
    residual::ResidualForm,
};
use ObservationKind::*;
use ObservationStatus as Status;
pub use countercurrent::Countercurrent;
use epcsaft_core::convergence::Convergence;
use epcsaft_eq::declared::{
    DeclaredProblem, DeclaredResult, DeclaredSystem, DriverLimits, LoadingReport,
    ObservationTrials, PreparedSuppliedTrials, ReactionSpec, RefusedOperation, StabilityMeasure,
    StabilityReport, same_problem_state,
};
use epcsaft_props::{
    HelmholtzModel,
    actions::{PropertyObservable, ResidualEnergyAction},
    density::DensityBranch,
};
pub use reference::ReferenceCache;
use std::{fmt, sync::Arc, time::Instant};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ObservationKind {
    MeanIonicActivityCoefficient,
    OsmoticCoefficient,
    MixtureOsmoticCoefficient,
    SolvationGibbsEnergy,
    TransferGibbsEnergy,
    BulkRelativePermittivity,
    #[default]
    Density,
    IsobaricHeatCapacity,
    EquilibriumIsobaricHeatCapacity,
    PhaseDensity,
    EquilibriumPressure,
    EquilibriumTemperature,
    PhaseMoleFraction,
    PhaseFraction,
    PartialPressure,
    PhaseAmountRatio,
    PhaseSolventActivity,
    LogEquilibriumConstant,
    AdditionEnthalpy,
    SaturationCappedAdditionEnthalpy,
    SystemEnthalpy,
    FeedEnthalpy,
    Stability,
    PhaseBulkRelativePermittivity,
    AssociationSiteFraction,
    PhaseSoluteActivity,
    PhaseConcentration,
    LogLinear,
    CountercurrentConcentration,
    IsochoricHeatCapacity,
    EnthalpyOfVaporization,
    SolidAmount,
    SolidSaturationIndex,
    CellPotential,
    SecondVirial,
    ThirdVirial,
    SpeedOfSound,
    IsothermalCompressibility,
    ThermalExpansivity,
    JouleThomson,
    ExcessEnthalpy,
    ExcessVolume,
    InfiniteDilutionActivityCoefficient,
    HenryConstant,
}
impl ObservationKind {
    pub const ALL: [Self; 44] = [
        MeanIonicActivityCoefficient,
        OsmoticCoefficient,
        MixtureOsmoticCoefficient,
        SolvationGibbsEnergy,
        TransferGibbsEnergy,
        BulkRelativePermittivity,
        Density,
        IsobaricHeatCapacity,
        EquilibriumIsobaricHeatCapacity,
        PhaseDensity,
        EquilibriumPressure,
        EquilibriumTemperature,
        PhaseMoleFraction,
        PhaseFraction,
        PartialPressure,
        PhaseAmountRatio,
        PhaseSolventActivity,
        LogEquilibriumConstant,
        AdditionEnthalpy,
        SaturationCappedAdditionEnthalpy,
        SystemEnthalpy,
        FeedEnthalpy,
        Stability,
        PhaseBulkRelativePermittivity,
        AssociationSiteFraction,
        PhaseSoluteActivity,
        PhaseConcentration,
        LogLinear,
        CountercurrentConcentration,
        IsochoricHeatCapacity,
        EnthalpyOfVaporization,
        SolidAmount,
        SolidSaturationIndex,
        CellPotential,
        SecondVirial,
        ThirdVirial,
        SpeedOfSound,
        IsothermalCompressibility,
        ThermalExpansivity,
        JouleThomson,
        ExcessEnthalpy,
        ExcessVolume,
        InfiniteDilutionActivityCoefficient,
        HenryConstant,
    ];
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ObservationOwner {
    Direct,
    Solved,
    Addition,
    Stability,
    Countercurrent,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Projection {
    Primitive,
    Sum,
    PressureTimesSum,
    DensityTimesSum,
    Ratio,
    Fraction,
    Density,
    Activity,
    LogLinear,
    Vaporization,
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Family {
    Excess,
    Insertion,
    Virial,
    Electrolyte,
    Pressure,
    Response,
    Equilibrium,
    Law,
    Addition,
    Trial,
    Countercurrent,
}
#[derive(Clone, Copy, Debug)]
pub struct ObservationSpec {
    family: Family,
    pub owner: ObservationOwner,
    pub unit: &'static str,
    pub projection: Projection,
    pub response: Option<PropertyObservable>,
    pub observable: Option<epcsaft_eq::declared::SolvedStateObservableKind>,
    pub requires_species: bool,
    pub can_have_solids: bool,
    pub pressure_closed: bool,
    pub electrolyte: bool,
    pub direct: bool,
    pub insertion: bool,
    pub caloric: bool,
    pub mixing: bool,
    pub virial: bool,
    pub reference: bool,
    pub mass_basis_allowed: bool,
    pub requires_thermochemistry: bool,
    pub batchable: bool,
}
pub fn spec(kind: ObservationKind) -> ObservationSpec {
    use Family::*;
    use Projection::{
        Activity, DensityTimesSum, Fraction, PressureTimesSum, Primitive, Ratio, Sum, Vaporization,
    };
    use PropertyObservable as Property;
    use epcsaft_eq::declared::SolvedStateObservableKind as Solved;
    // Family, SI unit, projection, direct response, solved operand, species selector, solids.
    #[rustfmt::skip]
    let (family, unit, projection, response, observable, requires_species, can_have_solids) = match kind {
        MeanIonicActivityCoefficient      => (Electrolyte, "1", Primitive, None, None, false, false),
        OsmoticCoefficient                => (Electrolyte, "1", Primitive, None, None, false, false),
        MixtureOsmoticCoefficient         => (Electrolyte, "1", Primitive, None, None, false, false),
        SolvationGibbsEnergy              => (Electrolyte, "J/mol", Primitive, None, None, false, false),
        TransferGibbsEnergy               => (Electrolyte, "J/mol", Primitive, None, None, false, false),
        BulkRelativePermittivity          => (Electrolyte, "1", Primitive, None, None, false, false),
        Density                           => (Pressure, "mol/m^3", Primitive, None, None, false, false),
        IsobaricHeatCapacity              => (Pressure, "J/(mol K)", Primitive, Some(Property::TotalIsobaricHeatCapacity), None, false, false),
        EquilibriumIsobaricHeatCapacity   => (Equilibrium, "J/(mol-feed K)", Primitive, None, Some(Solved::EquilibriumIsobaricHeatCapacity), false, false),
        PhaseDensity                      => (Equilibrium, "mol/m^3", Projection::Density, None, Some(Solved::PhaseMolarDensity), false, true),
        EquilibriumPressure               => (Equilibrium, "Pa", Primitive, None, Some(Solved::Pressure), false, false),
        EquilibriumTemperature            => (Equilibrium, "K", Primitive, None, Some(Solved::Temperature), false, false),
        PhaseMoleFraction                 => (Equilibrium, "1", Sum, None, Some(Solved::PhaseMoleFraction), true, true),
        PhaseFraction                     => (Equilibrium, "1", Fraction, None, Some(Solved::PhaseAmount), false, false),
        PartialPressure                   => (Equilibrium, "Pa", PressureTimesSum, None, Some(Solved::PhaseMoleFraction), true, true),
        PhaseAmountRatio                  => (Equilibrium, "1", Ratio, None, Some(Solved::PhaseComponentAmount), true, true),
        PhaseSolventActivity              => (Equilibrium, "1", Activity, None, Some(Solved::PhaseLogActivity), true, false),
        LogEquilibriumConstant            => (Law, "1", Primitive, None, None, false, false),
        AdditionEnthalpy                  => (Addition, "J/mol", Primitive, None, None, false, false),
        SaturationCappedAdditionEnthalpy  => (Addition, "J/mol", Primitive, None, None, false, false),
        SystemEnthalpy                    => (Equilibrium, "J/mol", Primitive, None, Some(Solved::SystemEnthalpy), false, false),
        FeedEnthalpy                      => (Pressure, "J/mol", Primitive, Some(Property::TotalEnthalpy), None, false, false),
        Stability                         => (Trial, "1", Primitive, None, None, false, false),
        PhaseBulkRelativePermittivity     => (Equilibrium, "1", Primitive, None, Some(Solved::PhaseBulkRelativePermittivity), false, false),
        AssociationSiteFraction           => (Equilibrium, "1", Primitive, None, Some(Solved::AssociationSiteFraction), false, false),
        PhaseSoluteActivity               => (Equilibrium, "1", Activity, None, Some(Solved::PhaseLogActivity), true, false),
        PhaseConcentration                => (Equilibrium, "mol/m^3", DensityTimesSum, None, Some(Solved::PhaseMoleFraction), true, false),
        LogLinear                         => (Equilibrium, "1", Projection::LogLinear, None, Some(Solved::Temperature), false, true),
        CountercurrentConcentration       => (Countercurrent, "mol/m^3", Primitive, None, None, false, false),
        IsochoricHeatCapacity             => (Pressure, "J/(mol K)", Primitive, Some(Property::TotalIsochoricHeatCapacity), None, false, false),
        EnthalpyOfVaporization            => (Equilibrium, "J/mol", Vaporization, None, Some(Solved::PhaseProperty), false, false),
        SolidAmount                       => (Equilibrium, "mol", Primitive, None, Some(Solved::SolidAmount), false, true),
        SolidSaturationIndex              => (Equilibrium, "decades", Primitive, None, Some(Solved::SolidSaturationIndex), false, true),
        CellPotential                     => (Equilibrium, "V", Projection::LogLinear, None, Some(Solved::Temperature), false, false),
        SecondVirial                      => (Virial, "m^3/mol", Primitive, None, None, false, false),
        ThirdVirial                       => (Virial, "m^6/mol^2", Primitive, None, None, false, false),
        SpeedOfSound                      => (Response, "m/s", Primitive, Some(Property::SpeedOfSound), None, false, false),
        IsothermalCompressibility         => (Response, "1/Pa", Primitive, Some(Property::IsothermalCompressibility), None, false, false),
        ThermalExpansivity                => (Response, "1/K", Primitive, Some(Property::IsobaricExpansivity), None, false, false),
        JouleThomson                      => (Response, "K/Pa", Primitive, Some(Property::JouleThomsonCoefficient), None, false, false),
        ExcessEnthalpy                    => (Excess, "J/mol", Primitive, None, None, false, false),
        ExcessVolume                      => (Excess, "m^3/mol", Primitive, None, None, false, false),
        InfiniteDilutionActivityCoefficient => (Insertion, "1", Primitive, None, None, false, false),
        HenryConstant                     => (Insertion, "Pa", Primitive, None, None, false, false),
    };
    use ObservationOwner as Owner;
    let owner = match family {
        Equilibrium => Owner::Solved,
        Addition => Owner::Addition,
        Trial => Owner::Stability,
        Countercurrent => Owner::Countercurrent,
        _ => Owner::Direct,
    };
    let heat = matches!(kind, IsobaricHeatCapacity | IsochoricHeatCapacity);
    let caloric = heat
        || matches!(
            kind,
            FeedEnthalpy | EquilibriumIsobaricHeatCapacity | SystemEnthalpy
        );
    ObservationSpec {
        family,
        owner,
        unit,
        projection,
        response,
        observable,
        requires_species,
        can_have_solids,
        pressure_closed: matches!(family, Pressure | Response),
        electrolyte: family == Electrolyte,
        direct: owner == Owner::Direct && family != Law,
        insertion: family == Insertion,
        caloric,
        mixing: family == Excess,
        virial: family == Virial,
        reference: matches!(family, Excess | Insertion),
        mass_basis_allowed: matches!(kind, Density | PhaseDensity),
        requires_thermochemistry: caloric
            || matches!(kind, SpeedOfSound | JouleThomson | LogEquilibriumConstant),
        batchable: matches!(
            family,
            Excess | Insertion | Response | Equilibrium | Electrolyte | Virial
        ),
    }
}
pub fn is_addition(k: ObservationKind) -> bool {
    spec(k).owner == ObservationOwner::Addition
}
pub fn is_pressure_closed(k: ObservationKind) -> bool {
    spec(k).pressure_closed
}
pub fn is_electrolyte(k: ObservationKind) -> bool {
    spec(k).electrolyte
}
pub fn is_direct(k: ObservationKind) -> bool {
    spec(k).direct
}
pub fn is_insertion(k: ObservationKind) -> bool {
    spec(k).insertion
}
pub fn is_batchable(k: ObservationKind) -> bool {
    spec(k).batchable
}
#[derive(Clone, Debug)]
pub struct Observation {
    pub kind: ObservationKind,
    pub temperature: f64,
    pub pressure: f64,
    pub composition: Vec<f64>,
    pub ion_indices: [usize; 2],
    pub stoichiometry: [i32; 2],
    pub molality: f64,
    pub analytical_solute_molality: f64,
    pub finite_solute_molalities: Option<Vec<f64>>,
    pub reference_composition: Vec<f64>,
    pub branch: DensityBranch,
    pub problem: Option<DeclaredProblem>,
    pub final_problem: Option<DeclaredProblem>,
    pub feed_amount: f64,
    pub basis_amount: f64,
    pub loading_cap: f64,
    pub loading_bounds: [f64; 2],
    pub loading_grid: Vec<f64>,
    pub reaction: String,
    /// Source laws for standalone ln K measurements without an equilibrium request.
    pub reactions: Vec<ReactionSpec>,
    pub phase: usize,
    pub species: Vec<usize>,
    pub denominator_phase: usize,
    pub denominator_species: Vec<usize>,
    pub mass_basis: bool,
    pub observed: f64,
    pub form: ResidualForm,
    pub scale: f64,
    pub pressure_reference: Option<DeclaredProblem>,
    pub pressure_ratio: f64,
    pub site: Option<usize>,
    pub solvent: Option<usize>,
    pub negative_log10: bool,
    pub log_terms: Vec<(f64, Observation)>,
    pub pure_branches: Vec<DensityBranch>,
    pub electron_count: f64,
    pub stability_options: ObservationTrials,
    pub countercurrent: Option<Countercurrent>,
}
impl Default for Observation {
    fn default() -> Self {
        Self {
            kind: Density,
            temperature: 0.,
            pressure: 0.,
            composition: vec![],
            ion_indices: [0; 2],
            stoichiometry: [0; 2],
            molality: 0.,
            analytical_solute_molality: 0.,
            finite_solute_molalities: None,
            reference_composition: vec![],
            branch: DensityBranch::Unspecified,
            problem: None,
            final_problem: None,
            feed_amount: 0.,
            basis_amount: 0.,
            loading_cap: 0.,
            loading_bounds: [0.; 2],
            loading_grid: vec![],
            reaction: String::new(),
            reactions: vec![],
            phase: 0,
            species: vec![],
            denominator_phase: 0,
            denominator_species: vec![],
            mass_basis: false,
            observed: 0.,
            form: ResidualForm::Difference,
            scale: 1.,
            pressure_reference: None,
            pressure_ratio: 1.,
            site: None,
            solvent: None,
            negative_log10: false,
            log_terms: vec![],
            pure_branches: vec![],
            electron_count: 0.,
            stability_options: ObservationTrials::default(),
            countercurrent: None,
        }
    }
}
#[derive(Clone, Debug, Default)]
pub struct ObservationInputDirection {
    pub temperature: f64,
    pub pressure: f64,
    pub composition: Vec<f64>,
    /// Direct rows use a normalized feed tangent, in component order.
    pub feed: Vec<f64>,
    pub molality: f64,
    pub analytical_solute_molality: f64,
    /// An extra physical reaction column, after active model parameters.
    pub reaction: Option<ReactionCoordinate>,
}
#[derive(Clone)]
pub struct Prediction {
    pub(crate) model: Option<HelmholtzModel>,
    source: Option<Arc<Observation>>,
    pub stages: Vec<Prediction>,
    /// Projected solid affinities by declaration index, when requested.
    pub solid_affinity_decades: Vec<Option<f64>>,
    pub mixing: Option<Arc<epcsaft_props::reference::MixingProperties>>,
    pub insertion: Option<Arc<epcsaft_props::reference::HenryConstant>>,
    loading_column: Option<usize>,
    // Retain the original handles independently of the public result fields.
    endpoint: Option<(Arc<DeclaredSystem>, Arc<DeclaredResult>)>,
    pub value: Option<f64>,
    pub residual: Option<f64>,
    pub status: Status,
    pub message: String,
    pub unit: &'static str,
    pub analytical_osmotic_coefficient: Option<f64>,
    pub analytical_osmotic_cause: String,
    pub component_ids: Vec<String>,
    pub refused_operation: Option<RefusedOperation>,
    pub convergence: Option<Convergence>,
    pub refusal_convergence: Option<Convergence>,
    pub first_numerical_failure: Option<Convergence>,
    pub branch: Option<DensityBranch>,
    pub stable_root_count: Option<usize>,
    anchor_density: Option<f64>,
    pub requested_tolerance_met: Option<bool>,
    pub solved: Option<Arc<DeclaredResult>>,
    pub compiled: Option<Arc<DeclaredSystem>>,
    pub final_solved: Option<Arc<DeclaredResult>>,
    pub final_compiled: Option<Arc<DeclaredSystem>>,
    pub saturation: Option<Arc<LoadingReport>>,
    pub saturation_loading: Option<f64>,
    pub endpoint_loading: Option<f64>,
    pub added_amount: Option<f64>,
    pub enthalpy_difference: Option<f64>,
    pub cap_branch: String,
    pub stability: Option<Arc<StabilityMeasure>>,
    pub supplied_stability: Option<Arc<StabilityReport>>,
    pub supplied_available: bool,
    pub pressure_reference: Option<Arc<Prediction>>,
    pub reference_pressure_ratio: f64,
    pub stability_raw_gradient: Vec<f64>,
}
impl Default for Prediction {
    fn default() -> Self {
        Self {
            model: None,
            source: None,
            stages: vec![],
            solid_affinity_decades: vec![],
            mixing: None,
            insertion: None,
            loading_column: None,
            endpoint: None,
            value: None,
            residual: None,
            status: Status::default(),
            message: String::new(),
            unit: "",
            analytical_osmotic_coefficient: None,
            analytical_osmotic_cause: String::new(),
            component_ids: Vec::new(),
            refused_operation: None,
            convergence: None,
            refusal_convergence: None,
            first_numerical_failure: None,
            branch: None,
            stable_root_count: None,
            anchor_density: None,
            requested_tolerance_met: None,
            solved: None,
            compiled: None,
            final_solved: None,
            final_compiled: None,
            saturation: None,
            saturation_loading: None,
            endpoint_loading: None,
            added_amount: None,
            enthalpy_difference: None,
            cap_branch: String::new(),
            stability: None,
            supplied_stability: None,
            supplied_available: false,
            pressure_reference: None,
            reference_pressure_ratio: 1.,
            stability_raw_gradient: Vec::new(),
        }
    }
}
impl fmt::Debug for Prediction {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Prediction")
            .field("value", &self.value)
            .field("residual", &self.residual)
            .field("status", &self.status)
            .field("message", &self.message)
            .field("unit", &self.unit)
            .field("cap_branch", &self.cap_branch)
            .field("supplied_available", &self.supplied_available)
            .finish_non_exhaustive()
    }
}
#[derive(Clone, Debug, Default)]
pub struct PredictionGradient {
    /// Active model columns followed by the requested directions in order.
    pub value: Vec<f64>,
    pub central_value: Option<f64>,
    pub status: Status,
    pub message: String,
    pub parameter_actions: Vec<ResidualEnergyAction>,
    pub first_numerical_failure: Option<Convergence>,
    pub refusal_convergence: Option<Convergence>,
    pub raw_minimum: Vec<f64>,
    pub virial_columns: Vec<epcsaft_props::VirialParameterColumn>,
}
#[derive(Default)]
pub struct PredictOptions<'a> {
    pub start: Option<&'a DeclaredResult>,
    pub prepared: Option<Arc<DeclaredSystem>>,
    pub previous: Option<&'a Prediction>,
    pub previous_model: Option<&'a HelmholtzModel>,
    pub same_parameters: bool,
    pub deadline: Option<Instant>,
    pub admission: &'a [&'a Observation],
    pub recover_bubble: bool,
    pub earlier: Option<&'a Prediction>,
    pub calibration_laws: Option<&'a CalibrationLaws>,
    pub supplied: Option<Arc<PreparedSuppliedTrials>>,
    pub component_ids: Vec<String>,
}
type Outcome<T> = Result<T, Status>;
fn positive(v: f64) -> bool {
    v.is_finite() && v > 0.
}
fn same(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}
fn activity(k: ObservationKind) -> bool {
    matches!(k, MeanIonicActivityCoefficient | OsmoticCoefficient)
}
pub fn same_state(a: &Observation, b: &Observation) -> bool {
    let s = spec(a.kind);
    if !s.batchable || s.family != spec(b.kind).family {
        return false;
    }
    if s.owner == ObservationOwner::Solved {
        if (a.kind == PhaseSolventActivity || b.kind == PhaseSolventActivity)
            && (a.kind != b.kind || a.phase != b.phase || a.species != b.species)
        {
            return false;
        }
        return a
            .problem
            .as_ref()
            .zip(b.problem.as_ref())
            .is_some_and(|(x, y)| same_problem_state(x, y));
    }
    if a.temperature.to_bits() != b.temperature.to_bits() || !same(&a.composition, &b.composition) {
        return false;
    }
    if s.virial {
        return true;
    }
    if a.pressure.to_bits() != b.pressure.to_bits() || a.branch != b.branch {
        return false;
    }
    if s.mixing {
        return a.pure_branches == b.pure_branches;
    }
    !s.electrolyte
        || ((a.kind == b.kind || activity(a.kind) && activity(b.kind) && positive(a.molality))
            && a.molality.to_bits() == b.molality.to_bits()
            && a.ion_indices == b.ion_indices
            && a.stoichiometry == b.stoichiometry
            && same(&a.reference_composition, &b.reference_composition)
            && match (&a.finite_solute_molalities, &b.finite_solute_molalities) {
                (None, None) => true,
                (Some(x), Some(y)) => same(x, y),
                _ => false,
            })
}
fn require(ok: bool) -> Outcome<()> {
    ok.then_some(()).ok_or(Status::InadmissibleTrial)
}
fn problem(r: &Observation) -> Outcome<&DeclaredProblem> {
    r.problem.as_ref().ok_or(Status::InadmissibleTrial)
}
fn same_model(a: &HelmholtzModel, b: &HelmholtzModel) -> bool {
    std::ptr::eq(a.parameters(), b.parameters())
}
pub fn validate_declaration(r: &Observation, m: &HelmholtzModel) -> Outcome<()> {
    validate_declaration_with(r, m, &CalibrationLaws::new())
}
pub fn validate(r: &Observation, m: &HelmholtzModel) -> Outcome<()> {
    validate_with(r, m, None, &CalibrationLaws::new())
}
pub fn project_prediction(r: &Observation, v: f64) -> Prediction {
    let mut p = Prediction {
        unit: unit(r),
        ..Default::default()
    };
    p.value = v.is_finite().then_some(v);
    match residual(r.form, r.kind == LogLinear, v, r.observed, r.scale) {
        Ok(value) => {
            p.residual = Some(value);
            p.status = Status::Available;
        }
        Err(status) => p.status = status,
    }
    p
}
fn unit(r: &Observation) -> &'static str {
    match (r.mass_basis, r.kind) {
        (true, Density | PhaseDensity) => "kg/m^3",
        _ => spec(r.kind).unit,
    }
}
fn refusal(r: &Observation, status: Status) -> Prediction {
    Prediction {
        unit: unit(r),
        status,
        message: if status == Status::NotEvaluated {
            format!(
                "{:?} requires a Stage 3 declared equilibrium problem",
                r.kind
            )
        } else {
            format!("{:?}: {}", r.kind, status.as_str())
        },
        ..Default::default()
    }
}
/// Compatibility label for the actual retained equilibrium attempt.
pub fn solver_status(state: &DeclaredResult) -> &'static str {
    state.solver_status()
}
impl Prediction {
    fn fail(&mut self, status: Status, message: impl Into<String>) {
        self.status = status;
        self.message = message.into();
        self.value = None;
        self.residual = None;
    }
    fn finish(&mut self, r: &Observation, v: Outcome<f64>) {
        self.unit = unit(r);
        match v {
            Ok(v) => {
                let result = project_prediction(r, v);
                self.value = result.value;
                self.residual = result.residual;
                self.status = result.status;
                self.message.clear();
                if self.status == Status::Available
                    && let (Some(state), Some(record)) = (&self.solved, &self.convergence)
                    && state.success()
                {
                    self.message = format!(
                        "{}: {}",
                        solver_status(state),
                        epcsaft_core::convergence::describe(record)
                    );
                }
                if self.status != Status::Available {
                    self.message = match (self.status, self.value) {
                        (Status::Nonfinite, Some(_)) => "the residual is not finite",
                        (Status::Nonfinite, None) => "the predicted value is not finite",
                        _ => self.status.as_str(),
                    }
                    .into();
                }
            }
            Err(e) => self.fail(e, e.as_str()),
        }
    }
    fn intact(&self) -> bool {
        match (&self.endpoint, &self.compiled, &self.solved) {
            (Some((c, s)), Some(a), Some(b)) => Arc::ptr_eq(c, a) && Arc::ptr_eq(s, b),
            (None, _, None) => true,
            _ => false,
        }
    }
    fn matches(&self, m: &HelmholtzModel, r: &Observation) -> bool {
        self.intact()
            && self.model.as_ref().is_some_and(|a| same_model(a, m))
            && (spec(r.kind).owner != ObservationOwner::Solved || self.compiled.is_some())
            && self.source.as_ref().is_some_and(|a| {
                same_state(a, r)
                    || match spec(r.kind).owner {
                        ObservationOwner::Addition => addition::matches(a, r),
                        ObservationOwner::Stability => {
                            a.kind == Stability
                                && a.problem == r.problem
                                && a.pressure_reference == r.pressure_reference
                                && a.pressure_ratio == r.pressure_ratio
                                && a.stability_options == r.stability_options
                        }
                        ObservationOwner::Countercurrent => {
                            a.countercurrent == r.countercurrent && a.species == r.species
                        }
                        ObservationOwner::Direct => {
                            !is_batchable(a.kind)
                                && a.kind == r.kind
                                && a.problem == r.problem
                                && a.reactions == r.reactions
                                && a.reaction == r.reaction
                                && a.temperature.to_bits() == r.temperature.to_bits()
                                && a.pressure.to_bits() == r.pressure.to_bits()
                                && a.branch == r.branch
                                && same(&a.composition, &r.composition)
                        }
                        // A stability pressure ratio changes the solved experiment.
                        // Ordinary solved rows already match the immutable source
                        // above, independently of their continuation guesses.
                        ObservationOwner::Solved => {
                            a.kind == Stability
                                && self
                                    .compiled
                                    .as_ref()
                                    .is_some_and(|c| Some(c.problem()) == r.problem.as_ref())
                        }
                    }
            })
    }
}
pub fn predict(m: &HelmholtzModel, r: &Observation) -> Prediction {
    predict_validated(m, r)
}
pub fn predict_validated(m: &HelmholtzModel, r: &Observation) -> Prediction {
    predict_with(
        m,
        r,
        PredictOptions {
            recover_bubble: true,
            ..Default::default()
        },
        None,
        None,
    )
}
pub fn differentiate(
    m: &HelmholtzModel,
    r: &Observation,
    inputs: &[ObservationInputDirection],
) -> PredictionGradient {
    differentiate_group_with(
        m,
        &[r],
        &predict(m, r),
        None,
        inputs,
        None,
        None,
        &CalibrationLaws::new(),
    )
    .remove(0)
}
pub fn differentiate_group(
    m: &HelmholtzModel,
    rows: &[Observation],
    inputs: &[ObservationInputDirection],
) -> Vec<PredictionGradient> {
    let mut out = vec![PredictionGradient::default(); rows.len()];
    let mut done = vec![false; rows.len()];
    let mut cache = ReferenceCache::new(m);
    for (i, r) in rows.iter().enumerate() {
        if done[i] {
            continue;
        }
        let group: Vec<_> = (i..rows.len())
            .filter(|&j| !done[j] && (i == j || same_state(r, &rows[j])))
            .collect();
        let p = predict_with(m, r, Default::default(), Some(&mut cache), None);
        // A declaration refusal belongs to that row, even when the state is shared.
        if p.source.is_none() {
            out[i] = actions::failed(&p, p.status);
            done[i] = true;
            continue;
        }
        let items: Vec<_> = group.iter().map(|&j| &rows[j]).collect();
        for (j, g) in group.into_iter().zip(differentiate_group_with(
            m,
            &items,
            &p,
            None,
            inputs,
            None,
            Some(&mut cache),
            &CalibrationLaws::new(),
        )) {
            done[j] = true;
            out[j] = g;
        }
    }
    out
}
pub fn validate_declaration_with(
    r: &Observation,
    m: &HelmholtzModel,
    laws: &CalibrationLaws,
) -> Outcome<()> {
    let s = spec(r.kind);
    validate_residual_declaration(r.form, r.observed, r.scale)?;
    require(
        (!r.mass_basis || s.mass_basis_allowed)
            && r.site.is_some() == (r.kind == AssociationSiteFraction)
            && r.solvent.is_some() == (r.kind == PhaseSoluteActivity)
            && (!r.negative_log10 || r.solvent.is_some())
            && (r.finite_solute_molalities.is_none() || r.kind == MeanIonicActivityCoefficient)
            && r.log_terms.is_empty() != (s.projection == Projection::LogLinear)
            && r.countercurrent.is_some() == (r.kind == CountercurrentConcentration)
            && (s.can_have_solids
                || r.problem
                    .as_ref()
                    .is_none_or(|p| p.inputs().solids.is_empty()))
            && r.final_problem
                .as_ref()
                .is_none_or(|p| p.inputs().solids.is_empty()),
    )?;
    match s.owner {
        ObservationOwner::Direct => direct::validate(r, m),
        ObservationOwner::Solved => solved::validate(r, m, laws),
        ObservationOwner::Addition => addition::validate(r, m),
        ObservationOwner::Countercurrent => countercurrent::validate(r, m),
        ObservationOwner::Stability => stability::validate(r, m, laws),
    }
}
pub fn validate_with(
    r: &Observation,
    m: &HelmholtzModel,
    prepared: Option<&DeclaredSystem>,
    laws: &CalibrationLaws,
) -> Outcome<()> {
    validate_declaration_with(r, m, laws)?;
    if matches!(
        spec(r.kind).owner,
        ObservationOwner::Direct | ObservationOwner::Countercurrent
    ) {
        return Ok(());
    }
    let p = problem(r)?;
    if let Some(c) = prepared {
        require(c.problem() == p)?;
    } else {
        solved::compile(m, p)?;
    }
    if is_addition(r.kind) {
        solved::compile(m, r.final_problem.as_ref().unwrap())?;
    }
    if r.kind == Stability && r.pressure_reference.is_some() {
        let mut reference = pressure_reference_row(r);
        reference.phase = r.phase;
        validate_with(&reference, m, None, laws)?;
    }
    Ok(())
}
pub fn project_prediction_with(
    m: &HelmholtzModel,
    r: &Observation,
    p: &mut Prediction,
    laws: &CalibrationLaws,
) {
    if !p.matches(m, r) {
        p.stability = None;
        p.fail(
            Status::CentralSolveUnavailable,
            "prediction model or declaration mismatch",
        );
        return;
    }
    if let Err(e) = validate_declaration_with(r, m, laws) {
        p.fail(e, e.as_str());
        return;
    }
    if p.status == Status::TopologyEvent
        || p.status == Status::CentralSolveUnavailable && p.solved.is_none()
    {
        return;
    }
    let mut cache = ReferenceCache::new(m);
    match spec(r.kind).owner {
        ObservationOwner::Solved => solved::project(m, r, p, laws, &mut cache),
        ObservationOwner::Direct => p.finish(r, direct::evaluate(m, r, None, &mut cache)),
        _ => {
            if let Some(v) = p.value {
                p.finish(r, Ok(v))
            }
        }
    }
}
pub fn pressure_reference_row(r: &Observation) -> Observation {
    Observation {
        kind: EquilibriumPressure,
        problem: r.pressure_reference.clone(),
        observed: 1.,
        form: ResidualForm::Difference,
        scale: 1.,
        ..Default::default()
    }
}

pub fn predict_with(
    m: &HelmholtzModel,
    r: &Observation,
    options: PredictOptions<'_>,
    references: Option<&mut ReferenceCache<'_>>,
    limits: Option<&mut DriverLimits>,
) -> Prediction {
    if references
        .as_ref()
        .is_some_and(|cache| !same_model(cache.model, m))
    {
        return refusal(r, Status::InadmissibleTrial);
    }
    let owner = spec(r.kind).owner;
    if owner != ObservationOwner::Direct && r.problem.is_none() && r.countercurrent.is_none() {
        return refusal(r, Status::NotEvaluated);
    }
    if options.supplied.is_some() && r.kind != Stability {
        return refusal(r, Status::InadmissibleTrial);
    }
    let empty = CalibrationLaws::new();
    let laws = options.calibration_laws.unwrap_or(&empty);
    if let Err(e) = validate_declaration_with(r, m, laws) {
        return refusal(r, e);
    }
    for item in options.admission {
        if let Err(e) = validate_declaration_with(item, m, laws) {
            return refusal(item, e);
        }
    }
    let mut own = r
        .problem
        .as_ref()
        .map(|p| DriverLimits::new(&p.inputs().limits))
        .unwrap_or_default();
    let work = limits.unwrap_or(&mut own);
    let deadline = work.deadline;
    work.deadline = deadline.into_iter().chain(options.deadline).min();
    let mut p = with_cache(m, references, |cache| match owner {
        ObservationOwner::Direct => {
            let anchor = options
                .previous
                .filter(|p| {
                    options.same_parameters && p.status == Status::Available && p.matches(m, r)
                })
                .and_then(|p| p.anchor_density);
            direct::predict(m, r, cache, anchor)
        }
        ObservationOwner::Solved => {
            let mut p = solved::solve(m, r, &options, work, &mut cache.systems);
            if p.status == Status::Available {
                solved::project(m, r, &mut p, laws, cache);
            }
            p
        }
        ObservationOwner::Addition => addition::predict(m, r, &options, cache, work),
        ObservationOwner::Countercurrent => countercurrent::predict(m, r, &options, work),
        ObservationOwner::Stability => stability::predict(m, r, &options, cache, work),
    });
    work.deadline = deadline;
    p.endpoint = p.compiled.clone().zip(p.solved.clone());
    p.source = Some(Arc::new(r.clone()));
    p.model = Some(m.clone());
    p.component_ids = options.component_ids;
    p.unit = unit(r);
    p
}
pub fn differentiate_with(
    m: &HelmholtzModel,
    r: &Observation,
    prediction: &Prediction,
    laws: &CalibrationLaws,
) -> PredictionGradient {
    differentiate_group_with(m, &[r], prediction, None, &[], None, None, laws).remove(0)
}
pub type OptimizerAction<'a> = &'a dyn Fn(&[f64], &mut [f64]);
#[allow(clippy::too_many_arguments)]
pub fn differentiate_group_with(
    m: &HelmholtzModel,
    rows: &[&Observation],
    prediction: &Prediction,
    coordinates: Option<&CoordinateSet>,
    inputs: &[ObservationInputDirection],
    optimizer_action: Option<OptimizerAction<'_>>,
    references: Option<&mut ReferenceCache<'_>>,
    calibration_laws: &CalibrationLaws,
) -> Vec<PredictionGradient> {
    if references
        .as_ref()
        .is_some_and(|cache| !same_model(cache.model, m))
    {
        return vec![actions::failed(prediction, Status::InadmissibleTrial); rows.len()];
    }
    with_cache(m, references, |cache| {
        actions::group(
            m,
            rows,
            prediction,
            coordinates,
            inputs,
            optimizer_action,
            cache,
            calibration_laws,
        )
    })
}
fn with_cache<T>(
    m: &HelmholtzModel,
    references: Option<&mut ReferenceCache<'_>>,
    f: impl FnOnce(&mut ReferenceCache<'_>) -> T,
) -> T {
    if let Some(c) = references {
        f(c)
    } else {
        f(&mut ReferenceCache::new(m))
    }
}
