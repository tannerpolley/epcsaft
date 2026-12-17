use super::*;
named!(
    obs::ObservationKind,
    "ObservationKind",
    MeanIonicActivityCoefficient,
    OsmoticCoefficient,
    MixtureOsmoticCoefficient,
    SolvationGibbsEnergy,
    TransferGibbsEnergy,
    BulkRelativePermittivity,
    IsobaricHeatCapacity,
    EquilibriumIsobaricHeatCapacity,
    LogEquilibriumConstant,
    Density,
    PhaseDensity,
    EquilibriumPressure,
    EquilibriumTemperature,
    PhaseMoleFraction,
    PhaseFraction,
    PartialPressure,
    PhaseAmountRatio,
    PhaseSolventActivity,
    AdditionEnthalpy,
    SaturationCappedAdditionEnthalpy,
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
    HenryConstant
);
named!(obs::ResidualForm, "ResidualForm", Difference, LogRatio);
named!(
    c::ReactionCoefficient,
    "ReactionCoefficient",
    A,
    B,
    C,
    D,
    EnthalpyShift,
    LogShift
);
named!(
    meas::MeasuredInputKind,
    "MeasuredInputKind",
    Temperature,
    Pressure,
    MoleFraction,
    Molality
);
named!(
    api::CheckMetric,
    "CheckMetric",
    AbsoluteDifference,
    AbsoluteLog10Ratio
);
named!(
    profile::ProfileNoiseScale,
    "ProfileNoiseScale",
    Known,
    Estimated
);
named!(
    global::GlobalSampler,
    "GlobalSampler",
    Sobol,
    LatinHypercube
);
named!(
    design::DesignStatus,
    "DesignStatus",
    Available,
    OutsideBounds,
    EvaluationFailed,
    CandidateNotIndependent,
    SingularBaseInformation
);
named!(
    design::TargetColumnRole,
    "TargetColumnRole",
    Coordinate,
    MeasuredInput
);
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    // The two internal enthalpy operands occupy ordinal slots but aren't
    // declarations on the Python surface.
    let py = m.py();
    let members = PyDict::new(py);
    for kind in obs::ObservationKind::ALL {
        if !matches!(
            kind,
            obs::ObservationKind::SystemEnthalpy | obs::ObservationKind::FeedEnthalpy
        ) {
            members.set_item(format!("{kind:?}"), kind as usize)?;
        }
    }
    let cls = py
        .import("enum")?
        .getattr("Enum")?
        .call1(("ObservationKind", members))?;
    cls.setattr("__module__", "epcsaft._core")?;
    m.add("ObservationKind", cls)?;
    enumeration(m, "ResidualForm", "Difference LogRatio")?;
    enumeration(
        m,
        "ObservationStatus",
        "NotEvaluated Available ReferenceUnavailable DensityUnavailable CentralSolveUnavailable TopologyEvent MissingMolarMass ThermochemistryUnavailable NonpositiveLogArgument ActionUnavailable Nonfinite InadmissibleTrial HeldSpecies",
    )?;
    enumeration(m, "CheckMetric", "AbsoluteDifference AbsoluteLog10Ratio")?;
    enumeration(m, "ReactionCoefficient", "A B C D EnthalpyShift LogShift")?;
    enumeration(
        m,
        "MeasuredInputKind",
        "Temperature Pressure MoleFraction Molality",
    )?;
    enumeration(m, "GlobalSampler", "Sobol LatinHypercube")?;
    enumeration(m, "ProfileNoiseScale", "Known Estimated")?;
    enumeration(
        m,
        "DesignStatus",
        "Available OutsideBounds EvaluationFailed CandidateNotIndependent SingularBaseInformation",
    )?;
    enumeration(m, "TargetColumnRole", "Coordinate MeasuredInput")?;
    enumeration(
        m,
        "RefusedOperation",
        "declaration central_solve source_recovery loading_search search_node_solve search_node_action search_node_estimate search_candidate_solve search_candidate_estimate search_candidate_admission search_root_selection solved_state_action thermochemistry density_closure observation_form",
    )?;
    enumeration(m, "LossKind", "None_ Huber SoftLOne Cauchy Arctan")?;
    Ok(())
}
named!(
    c::ParameterFamily,
    "ParameterFamily",
    SegmentCount,
    SigmaConstant,
    DispersionEnergyOverK,
    Kij,
    Lij,
    AssociationEnergyOverK,
    AssociationVolume,
    BornDiameter,
    DebyeHuckelDiameter,
    PackingDiameter,
    IonSuppressionCoefficient,
    BornCDielectric,
    IonicRegionRelativePermittivity,
    KijReciprocalTemperatureSlope,
    DielectricVolume,
    DielectricTemperature,
    CationPairMixing,
    CationTripleMixing,
    TemperatureLawCoefficient,
    PathwayWeight,
    MsaDiameter,
    DipoleMoment,
    QuadrupoleMoment,
    SigmaTermAmplitude,
    PermittivityTermCoefficient,
    ContactDistance,
    KijQQ,
    KijMuQ
);
impl View for api::ObservationStatus {
    fn view(&self, py: Python<'_>) -> Output {
        if *self == Self::PinnedSpecies {
            member(py, "ObservationStatus", "HeldSpecies")
        } else {
            member(py, "ObservationStatus", &format!("{self:?}"))
        }
    }
}
impl View for eq::RefusedOperation {
    fn view(&self, py: Python<'_>) -> Output {
        member(py, "RefusedOperation", &label(self))
    }
}
