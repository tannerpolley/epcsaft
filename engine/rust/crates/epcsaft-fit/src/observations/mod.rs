//! Declared measurements and their physical projections.
pub mod countercurrent;
pub mod direct;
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
        EquilibriumIsobaricHeatCapacity   => (Equilibrium, "J/(mol K)", Primitive, None, Some(Solved::EquilibriumIsobaricHeatCapacity), false, false),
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
pub fn validate_declaration(r: &Observation, m: &HelmholtzModel) -> Outcome<()> {
    let s = spec(r.kind);
    validate_residual_declaration(r.form, r.observed, r.scale)?;
    if r.mass_basis && !s.mass_basis_allowed
        || r.site.is_some() != (r.kind == AssociationSiteFraction)
        || r.solvent.is_some() != (r.kind == PhaseSoluteActivity)
        || r.negative_log10 && r.solvent.is_none()
        || r.finite_solute_molalities.is_some() && r.kind != MeanIonicActivityCoefficient
        || r.log_terms.is_empty() == (s.projection == Projection::LogLinear)
    {
        return Err(Status::InadmissibleTrial);
    }
    if s.owner == ObservationOwner::Direct {
        direct::validate(r, m)
    } else {
        Err(Status::NotEvaluated)
    }
}
pub fn validate(r: &Observation, m: &HelmholtzModel) -> Outcome<()> {
    validate_declaration(r, m)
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
                "{:?} observation dispatch pending Stage 3 integration",
                spec(r.kind).owner
            )
        } else {
            format!("{:?}: {}", r.kind, status.as_str())
        },
        ..Default::default()
    }
}
pub fn predict(m: &HelmholtzModel, r: &Observation) -> Prediction {
    predict_validated(m, r)
}
pub fn predict_validated(m: &HelmholtzModel, r: &Observation) -> Prediction {
    if spec(r.kind).owner != ObservationOwner::Direct {
        return refusal(r, Status::NotEvaluated);
    }
    match validate(r, m).and_then(|()| direct::evaluate(m, r, None)) {
        Ok(v) => project_prediction(r, v),
        Err(e) => refusal(r, e),
    }
}
pub fn differentiate(
    m: &HelmholtzModel,
    r: &Observation,
    inputs: &[ObservationInputDirection],
) -> PredictionGradient {
    let p = predict(m, r);
    let mut g = PredictionGradient {
        central_value: p.value,
        status: p.status,
        message: p.message,
        ..Default::default()
    };
    if g.status != Status::Available {
        return g;
    }
    if spec(r.kind).virial
        && let Ok(v) = m.virial_coefficients(r.temperature, &r.composition, false, true)
    {
        g.virial_columns = v.parameter_columns
    }
    let axes = (0..m.active_parameters().len())
        .map(direct::Axis::Parameter)
        .chain(inputs.iter().map(direct::Axis::Input));
    for axis in axes {
        let result = match axis {
            direct::Axis::Parameter(j) if spec(r.kind).virial => g
                .virial_columns
                .get(j)
                .and_then(|c| {
                    if r.kind == SecondVirial {
                        c.second
                    } else {
                        c.third
                    }
                })
                .ok_or(Status::ActionUnavailable),
            _ => direct::evaluate(m, r, Some(axis)),
        };
        match result {
            Ok(v) if v.is_finite() => g.value.push(v),
            result => {
                g.status = result.err().unwrap_or(Status::Nonfinite);
                g.message = format!(
                    "{:?} column {}: {}",
                    r.kind,
                    g.value.len(),
                    g.status.as_str()
                );
                break;
            }
        }
    }
    g
}
pub fn differentiate_group(
    m: &HelmholtzModel,
    rows: &[Observation],
    inputs: &[ObservationInputDirection],
) -> Vec<PredictionGradient> {
    rows.iter().map(|r| differentiate(m, r, inputs)).collect()
}

pub fn validate_declaration_with(
    r: &Observation,
    m: &HelmholtzModel,
    _calibration_laws: &CalibrationLaws,
) -> Outcome<()> {
    validate_declaration(r, m)
}

pub fn validate_with(
    r: &Observation,
    m: &HelmholtzModel,
    _prepared: Option<&DeclaredSystem>,
    calibration_laws: &CalibrationLaws,
) -> Outcome<()> {
    validate_declaration_with(r, m, calibration_laws)
}

pub fn project_prediction_with(
    _m: &HelmholtzModel,
    r: &Observation,
    prediction: &mut Prediction,
    _calibration_laws: &CalibrationLaws,
) {
    if let Some(v) = prediction.value {
        let projected = project_prediction(r, v);
        prediction.unit = projected.unit;
        prediction.value = projected.value;
        prediction.residual = projected.residual;
        prediction.status = projected.status;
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
    _options: PredictOptions<'_>,
    _references: Option<&mut ReferenceCache<'_>>,
    _limits: Option<&mut DriverLimits>,
) -> Prediction {
    predict(m, r)
}

pub fn differentiate_with(
    m: &HelmholtzModel,
    r: &Observation,
    _prediction: &Prediction,
    _calibration_laws: &CalibrationLaws,
) -> PredictionGradient {
    differentiate(m, r, &[])
}

pub type OptimizerAction<'a> = &'a dyn Fn(&[f64], &mut [f64]);

#[allow(clippy::too_many_arguments)]
pub fn differentiate_group_with(
    m: &HelmholtzModel,
    rows: &[&Observation],
    _prediction: &Prediction,
    _coordinates: Option<&CoordinateSet>,
    inputs: &[ObservationInputDirection],
    _optimizer_action: Option<OptimizerAction<'_>>,
    _references: Option<&mut ReferenceCache<'_>>,
    _calibration_laws: &CalibrationLaws,
) -> Vec<PredictionGradient> {
    rows.iter().map(|r| differentiate(m, r, inputs)).collect()
}
