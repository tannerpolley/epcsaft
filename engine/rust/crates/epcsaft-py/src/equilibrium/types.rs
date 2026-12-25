use super::*;
use crate::records::{
    AmountSpec, NeutralReferenceDeclaration, ReactionLogPolynomial, ReactionReference, SolidSpec,
};
named!(q::PhaseKind, "PhaseKind", Liquid, Vapor);
named!(
    q::FeedKind,
    "FeedKind",
    MoleFractions,
    Amounts,
    MassFractions,
    Molalities
);
named!(eq::Quantity, "Quantity", Linear, Positive, LogPositive);
named!(eq::ComparisonMode, "ComparisonMode", Strict, EstimatedError);
named!(
    layout::RowKind,
    "RowKind",
    ReactionMolarity,
    ReactionMassAction,
    Chemical,
    Pressure,
    SaturationPressure,
    Moiety,
    Electro,
    Normalization,
    PrescribedComposition,
    Enthalpy,
    InternalEnergy,
    Entropy,
    Volume,
    CriticalMode,
    CriticalNormalization,
    SpinodalMode,
    SpinodalNormalization,
    CriticalCubic,
    EnvelopeCondition,
    AzeotropeCondition,
    SolidAffinity,
    CageNormalization,
    CageOccupancy,
    Fugacity,
    PartialPressure,
    WaterActivity,
    PH,
    Redox,
    LoadingRatio,
    PhaseVolume
);
named!(
    ch::CharacteristicCause,
    "CharacteristicCause",
    Bound,
    MechanicalLimit,
    Unstable,
    Singular,
    NonIsolated,
    NoBracket,
    Transversality,
    Domain,
    Evaluation,
    Resolution,
    StepBudget
);
named!(
    q::SolvedStateObservableKind,
    "SolvedStateObservableKind",
    Temperature,
    Pressure,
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
    SystemEntropy,
    SystemInternalEnergy,
    SystemVolume,
    EquilibriumIsobaricHeatCapacity,
    SolidAmount,
    SolidSaturationIndex,
    PhaseCompressibilityFactor,
    PhaseIsothermalCompressibility,
    PhaseIsobaricExpansivity,
    PhaseSpeedOfSound,
    PhaseJouleThomsonCoefficient,
    PhaseLogFugacityCoefficient,
    PhaseFraction,
    PhaseEnthalpy,
    SolidEnthalpy,
    Loading,
    TitrantAmount,
    ConditionValue,
    PressureOffset,
    ConfinedCharge,
    PotentialDifference
);
named!(
    q::SolvedStateActionStatus,
    "SolvedStateActionStatus",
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
    IllConditioned
);
named!(
    act::DrivingForceStatus,
    "DrivingForceStatus",
    Available,
    GaugeDependent,
    SpeciesUnavailable,
    StandardUnavailable,
    PhaseUnavailable,
    Nonfinite
);
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    enumeration(m, "PhaseKind", "Liquid Vapor")?;
    enumeration(
        m,
        "FeedKind",
        "MoleFractions Amounts MassFractions Molalities",
    )?;
    enumeration(m, "DiscoveryMode", "Full Fast FastTested")?;
    enumeration(m, "EnvelopeCoordinate", "LogTemperature LogPressure LogK")?;
    enumeration(m, "Quantity", "Linear Positive LogPositive")?;
    enumeration(m, "ComparisonMode", "Strict EstimatedError")?;
    enumeration(
        m,
        "RowKind",
        "ReactionMolarity ReactionMassAction Chemical Pressure SaturationPressure Moiety Electro Normalization PrescribedComposition Enthalpy InternalEnergy Entropy Volume CriticalMode CriticalNormalization SpinodalMode SpinodalNormalization CriticalCubic EnvelopeCondition AzeotropeCondition SolidAffinity CageNormalization CageOccupancy Fugacity PartialPressure WaterActivity PH Redox LoadingRatio PhaseVolume",
    )?;
    enumeration(
        m,
        "SuperancillaryStop",
        "RequestedLimit CriticalLimit DriverRefusal UnresolvedReference UnresolvedInterval",
    )?;
    enumeration(
        m,
        "SuperancillaryQueryCause",
        "Available OutsideCertifiedDomain",
    )?;
    enumeration(
        m,
        "BranchEndCondition",
        "LoadingFold VaporMechanicalLimit VaporKindRefused",
    )?;
    enumeration(m, "Attempt", "Cold Warm Newton PhysicalAmounts")?;
    enumeration(
        m,
        "TopologyEvent",
        "None_ PhaseDisappeared PhasesCoalesced BranchEnd",
    )?;
    enumeration(
        m,
        "ContinuationStop",
        "reached_target initial_failure invalid_path singular_jacobian branch_lost phase_disappeared phases_coalesced left_domain infeasible nonfinite stalled step_too_small budget_exhausted critical_endpoint held_species turning_point",
    )?;
    enumeration(m, "CharacteristicCurve", "Zeno Boyle Amagat Charles")?;
    enumeration(
        m,
        "CharacteristicCause",
        "Bound MechanicalLimit Unstable Singular NonIsolated NoBracket Transversality Domain Evaluation Resolution StepBudget",
    )?;
    enumeration(
        m,
        "SolvedStateObservableKind",
        "Temperature Pressure PhaseAmount PhaseComponentAmount PhaseMoleFraction PhaseVolume PhaseMolarDensity PhasePackingFraction PhasePressure PhaseResidualChemicalPotentialOverRt PhaseProperty PhaseLogActivity PhaseGibbsMolarVolume SystemEnthalpy SystemEntropy SystemInternalEnergy SystemVolume EquilibriumIsobaricHeatCapacity SolidAmount SolidSaturationIndex PhaseCompressibilityFactor PhaseIsothermalCompressibility PhaseIsobaricExpansivity PhaseSpeedOfSound PhaseJouleThomsonCoefficient PhaseLogFugacityCoefficient PhaseFraction PhaseEnthalpy SolidEnthalpy Loading TitrantAmount ConditionValue PressureOffset ConfinedCharge PotentialDifference",
    )?;
    enumeration(
        m,
        "SolvedStateActionStatus",
        "Available CentralSolveUnavailable FreeCageHydrate DefiningEquationsNotSatisfied PhaseBoundaryNotDifferentiable NonuniqueCoalescedPhases RankDeficient NonfiniteJacobian LinearSolveResidual SupportChange IonicInsertion EnergyOrderUnavailable DensityUnavailable PressureSingular AssociationSingular AssociationIllConditioned AssociationResidual MissingThermochemistry ReferenceUnavailable OutsideInterval ThermalBoundary CentralPropertyUnavailable Nonfinite IllConditioned",
    )?;
    enumeration(
        m,
        "BoundaryKind",
        "PhaseAppears PhaseDisappears SolidOnset SolidExhausted",
    )?;
    enumeration(m, "BoundarySide", "Before After Both")?;
    enumeration(
        m,
        "BoundaryQuantity",
        "FluidAmountFraction SolidAmountFraction StationaryTPD NegativeSaturationIndex",
    )?;
    enumeration(
        m,
        "BoundaryStatus",
        "Supplied Located Unlocated Transverse GrazingEvent InconsistentEventSide SimultaneousEvents CoalescedPhases SingularJacobian Unavailable",
    )?;
    enumeration(
        m,
        "DrivingForceStatus",
        "Available GaugeDependent SpeciesUnavailable StandardUnavailable PhaseUnavailable Nonfinite",
    )?;
    classes!(m, IdealMoleFraction);
    functions!(
        m,
        _row_override,
        _row_options,
        feed_inventory,
        feed_composition,
        salt_solute_molalities
    );
    Ok(())
}

#[pyfunction]
fn _row_override(mapping: Option<&Any<'_>>) -> PyResult<Option<f64>> {
    let Some(m) = mapping else { return Ok(None) };
    if m.len()? == 0 {
        return Ok(None);
    }
    if m.len()? != 1 || !m.contains("EQUILIBRIUM_ROW_RESIDUAL")? {
        return Err(ParameterError::new_err("expected EQUILIBRIUM_ROW_RESIDUAL"));
    }
    Ok(Some(
        diagnostics::options(Some(m))?.value(policy::SolverOption::Row),
    ))
}
#[pyfunction]
pub fn _row_options(py: Python<'_>, row: Option<f64>) -> Output {
    let mut options = policy::SolverOptions::default();
    if let Some(x) = row {
        options
            .set_named("EQUILIBRIUM_ROW_RESIDUAL", x, 0b100)
            .map_err(errors::native)?;
    }
    let list = options.view(py)?;
    list.bind(py)
        .get_item(2)?
        .into_py_any(py)
        .and_then(|v| vec![v].into_py_any(py))
}

#[pyclass(module = "epcsaft._core")]
pub struct IdealMoleFraction {
    #[pyo3(get)]
    component_ids: Vec<String>,
    #[pyo3(get)]
    charge_number: Vec<i32>,
    #[pyo3(get)]
    activity_basis: String,
    #[pyo3(get)]
    solution_volume_m3: Option<f64>,
    #[pyo3(get)]
    unit_activity_solvent: Option<String>,
    row: Option<f64>,
    kind: CompiledModel,
}
#[pymethods]
impl IdealMoleFraction {
    #[new]
    #[pyo3(signature=(component_ids,charge_number,solver_options=None,activity_basis=None,solution_volume_m3=None,unit_activity_solvent=None))]
    fn new(
        component_ids: Vec<String>,
        charge_number: Vec<i32>,
        solver_options: Option<&Any<'_>>,
        activity_basis: Option<String>,
        solution_volume_m3: Option<f64>,
        unit_activity_solvent: Option<String>,
    ) -> PyResult<Self> {
        let row = _row_override(solver_options)?;
        if component_ids.len() != charge_number.len() || component_ids.is_empty() {
            return Err(ParameterError::new_err(
                "component_ids and charge_number must have equal nonzero length",
            ));
        }
        let activity_basis = activity_basis.unwrap_or_else(|| "mole_fraction".into());
        let kind = match activity_basis.as_str() {
            "mole_fraction" if solution_volume_m3.is_none() && unit_activity_solvent.is_none() => {
                CompiledModel::IdealMoleFraction
            }
            "molarity" => CompiledModel::IdealMolarity {
                solution_volume_m3: solution_volume_m3.ok_or_else(|| {
                    ParameterError::new_err("molarity requires solution_volume_m3")
                })?,
                solvent_index: unit_activity_solvent
                    .as_ref()
                    .map(|s| {
                        component_ids
                            .iter()
                            .position(|i| i == s)
                            .ok_or_else(|| ParameterError::new_err("unknown unit_activity_solvent"))
                    })
                    .transpose()?,
            },
            _ => {
                return Err(ParameterError::new_err(
                    "invalid ideal activity_basis or volume declaration",
                ));
            }
        };
        Ok(Self {
            component_ids,
            charge_number,
            activity_basis,
            solution_volume_m3,
            unit_activity_solvent,
            row,
            kind,
        })
    }
    #[getter]
    fn solver_options(&self, py: Python<'_>) -> Output {
        _row_options(py, self.row)
    }
}
pub struct Model {
    pub kind: CompiledModel,
    pub species: Vec<q::Species>,
    pub policy: q::EquilibriumPolicy,
}
fn policy(row: f64) -> q::EquilibriumPolicy {
    q::EquilibriumPolicy {
        tolerances: q::Tolerances {
            composition_sum: policy::COMPOSITION_SUM_TOLERANCE.value,
            reaction_charge: f64::EPSILON.sqrt(),
            row,
        },
        packing_floor: policy::PACKING_FRACTION_FLOOR.value,
        packing_ceiling: policy::PACKING_FRACTION_CEILING.value,
        phase_disappearance_amount: policy::PHASE_DISAPPEARANCE_AMOUNT.value,
    }
}
impl Model {
    pub fn eos(m: &HelmholtzModel, ids: Vec<String>) -> PyResult<Self> {
        Self::native(&m.inner, ids)
    }
    pub fn native(m: &props::HelmholtzModel, ids: Vec<String>) -> PyResult<Self> {
        let p = m.parameters();
        let n = p.component_count();
        if !ids.is_empty() && ids.len() != n {
            return Err(ParameterError::new_err(
                "component_ids length does not match model",
            ));
        }
        let species = (0..n)
            .map(|i| q::Species {
                id: ids.get(i).cloned().unwrap_or_else(|| i.to_string()),
                charge: p.fixed.charge_number.get(i).copied().unwrap_or_default(),
                molar_mass_kg_per_mol: p
                    .fixed
                    .molar_mass_kg_per_mol
                    .get(i)
                    .copied()
                    .filter(|v| v.is_sign_positive() && v.is_normal()),
            })
            .collect();
        Ok(Self {
            kind: CompiledModel::Helmholtz(m.clone()),
            species,
            policy: policy(m.solver_options().value(policy::SolverOption::Row)),
        })
    }
    pub fn read(m: &Any<'_>, ids: Vec<String>) -> PyResult<Self> {
        if let Ok(h) = m.extract::<PyRef<HelmholtzModel>>() {
            return Self::eos(&h, ids);
        }
        let i = m.extract::<PyRef<IdealMoleFraction>>()?;
        if !ids.is_empty() {
            return Err(PyTypeError::new_err(
                "unexpected component_ids for IdealMoleFraction",
            ));
        }
        Ok(Self {
            kind: i.kind.clone(),
            species: i
                .component_ids
                .iter()
                .zip(&i.charge_number)
                .map(|(id, &charge)| q::Species {
                    id: id.clone(),
                    charge,
                    molar_mass_kg_per_mol: None,
                })
                .collect(),
            policy: policy(i.row.unwrap_or(policy::EQUILIBRIUM_ROW_RESIDUAL.value)),
        })
    }
}
fn amount(a: AmountSpec) -> q::AmountKind {
    match a.0.kind {
        props::AmountKind::Free => q::AmountKind::Free,
        props::AmountKind::Saturated => q::AmountKind::Saturated,
        props::AmountKind::Pinned => q::AmountKind::Pinned(a.0.fraction),
    }
}
pub fn phase(p: &Any<'_>, n: usize) -> PyResult<q::PhaseSpec> {
    let mut support = get!(p, support, Vec<usize>);
    let kind = get!(p, kind, Arg<q::PhaseKind>).0;
    let name = get!(p, name, String);
    if support.is_empty() {
        if get!(p, support_declared, bool) {
            return Err(errors::DeclarationError::new_err(format!(
                "empty support in phase {name}"
            )));
        }
        // The native compiler and stability search resolve omitted vapors
        // against their respective eligible zero-charge species.
        if kind == q::PhaseKind::Liquid {
            support.extend(0..n)
        }
    }
    Ok(q::PhaseSpec {
        name,
        kind,
        support,
        amount: amount(get!(p, amount)),
        composition_guess: get!(p, composition_guess),
        packing_guess: get!(p, packing_guess),
    })
}
pub fn feed(f: &Any<'_>) -> PyResult<q::Feed> {
    Ok(q::Feed {
        kind: get!(f, kind, Arg<q::FeedKind>).0,
        values: get!(f, values),
        solvent: get!(f, solvent),
        solvent_mass_kg: get!(f, solvent_mass_kg),
    })
}
fn intensive(v: &Any<'_>) -> PyResult<q::Intensive> {
    let x = get!(v, value, Option<f64>);
    Ok(if get!(v, free, bool) {
        q::Intensive::Free(x)
    } else {
        q::Intensive::Fixed(x.ok_or_else(|| ParameterError::new_err("missing fixed intensive"))?)
    })
}
pub fn reference(v: Option<NeutralReferenceDeclaration>) -> Option<q::NeutralReference> {
    v.map(|v| q::NeutralReference {
        solvent_index: v.solvent_index,
        solute_molality_ratios: v.solute_molality_ratios,
        standard_molality_mol_per_kg: v.standard_molality_mol_per_kg,
        species_reference: v
            .species
            .into_iter()
            .map(|x| match x {
                props::reference::SpeciesReference::InfiniteDilution => {
                    q::SpeciesReference::InfiniteDilution
                }
                props::reference::SpeciesReference::PureLiquid => q::SpeciesReference::PureLiquid,
                props::reference::SpeciesReference::PureGas => q::SpeciesReference::PureGas,
            })
            .collect(),
    })
}
fn law(
    name: String,
    stoichiometry: Vec<f64>,
    k: Option<f64>,
    g: Option<f64>,
    corr: Option<ReactionLogPolynomial>,
    r: Option<ReactionReference>,
) -> PyResult<q::ReactionSpec> {
    use q::ReactionLaw::*;
    let law = match (k, g, corr) {
        (Some(v), None, None) => EquilibriumConstant(v),
        (None, Some(v), None) => AffinityJPerMol(v),
        (None, None, Some(c)) => Correlation(q::ReactionLogPolynomial {
            coefficients: [c.a, c.b, c.c, c.d, c.e, c.f],
            reference_temperature: c.reference_temperature,
            temperature_min: c.temperature_min,
            temperature_max: c.temperature_max,
            standard_state_id: c.standard_state_id,
        }),
        (None, None, None) if r.is_none() => SpeciesThermochemistry,
        _ => {
            return Err(ParameterError::new_err(format!(
                "inconsistent standard state: reaction {name} needs at most one target; a source reference requires a target"
            )));
        }
    };
    Ok(q::ReactionSpec {
        name,
        stoichiometry,
        law,
        reference: r.map(|v| q::ReactionReference {
            reference_pressure_pa: v.reference_pressure_pa,
            source_basis: match v.basis {
                props::reference::ReferenceSourceBasis::CommonMolalityInfiniteDilution => {
                    q::ReferenceSourceBasis::CommonMolalityInfiniteDilution
                }
                props::reference::ReferenceSourceBasis::RawMoleFractionInfiniteDilution => {
                    q::ReferenceSourceBasis::RawMoleFractionInfiniteDilution
                }
            },
        }),
    })
}
pub fn reaction(p: &Any<'_>) -> PyResult<q::ReactionSpec> {
    law(
        get!(p, name),
        get!(p, stoichiometry),
        get!(p, equilibrium_constant),
        get!(p, affinity_j_per_mol),
        get!(p, correlation),
        get!(p, reference),
    )
}
pub fn solid(v: SolidSpec) -> PyResult<q::SolidSpec> {
    if v.equilibrium_constant.is_some() == v.correlation.is_some() {
        return Err(ParameterError::new_err(format!(
            "solid {}: needs exactly one of a positive equilibrium constant or a correlation",
            v.name
        )));
    }
    Ok(q::SolidSpec {
        cage: v.cage.map(|sites| props::CageHydrateSpec {
            cages: sites
                .into_iter()
                .map(|(multiplicity_per_water, guests)| props::CageSpec {
                    multiplicity_per_water,
                    guests: guests
                        .into_iter()
                        .map(|(species_index, law)| props::CageGuestOccupancy {
                            species_index,
                            occupancy: match law {
                                None => props::GuestOccupancy::Excluded,
                                Some([a_k_per_pa, b_k, temperature_min_k, temperature_max_k]) => {
                                    props::GuestOccupancy::TwoParameter {
                                        a_k_per_pa,
                                        b_k,
                                        temperature_min_k,
                                        temperature_max_k,
                                    }
                                }
                            },
                        })
                        .collect(),
                })
                .collect(),
        }),
        dissolution: law(
            v.name,
            v.stoichiometry,
            v.equilibrium_constant,
            None,
            v.correlation,
            v.reference,
        )?,
        molar_volume_m3_per_mol: v.molar_volume_m3_per_mol,
        amount: amount(v.amount),
        pressure_min_pa: v.pressure_min_pa,
        pressure_max_pa: v.pressure_max_pa,
    })
}
pub fn target_fields() -> [(q::TargetKind, &'static str, &'static str); 4] {
    use q::TargetKind::*;
    [
        (Enthalpy, "enthalpy_j", "enthalpy_j_per_mol"),
        (Entropy, "entropy_j_per_k", "entropy_j_per_mol_k"),
        (
            InternalEnergy,
            "internal_energy_j",
            "internal_energy_j_per_mol",
        ),
        (Volume, "volume_m3", "volume_m3_per_mol"),
    ]
}
pub fn targets(p: &Any<'_>, direction: bool) -> PyResult<Vec<(q::TargetKind, q::TargetValue)>> {
    use q::TargetValue::*;
    let mut targets = vec![];
    for (kind, ext, mol) in target_fields() {
        for (key, molar) in [(ext, false), (mol, true)] {
            if let Some(v) = p.getattr(key)?.extract::<Option<f64>>()?
                && (!direction || v != f64::default())
            {
                targets.push((kind, if molar { Molar(v) } else { Extensive(v) }))
            }
        }
    }
    Ok(targets)
}
pub fn inputs(model: &Model, p: &Any<'_>) -> PyResult<DeclaredInputs> {
    let mut policy = model.policy;
    if let Some(row) = get!(p, _row, Option<f64>) {
        policy.tolerances.row = row
    }
    Ok(DeclaredInputs {
        model: model.kind.kind(),
        species: model.species.clone(),
        specification: q::Specification {
            temperature: intensive(&p.getattr("temperature")?)?,
            pressure: intensive(&p.getattr("pressure")?)?,
            targets: targets(p, false)?,
        },
        feed: feed(&p.getattr("feed")?)?,
        prescribed_liquid_composition: get!(p, prescribed_liquid_composition),
        reactions: get!(p, reactions, Vec<Any>)
            .iter()
            .map(reaction)
            .collect::<PyResult<_>>()?,
        standard_gibbs_j_per_mol: get!(p, standard_gibbs_j_per_mol),
        source_reference: reference(get!(p, neutral_reference)),
        solids: get!(p, solids, Vec<SolidSpec>)
            .into_iter()
            .map(solid)
            .collect::<PyResult<_>>()?,
        loading: None,
        policy,
        limits: Default::default(),
    })
}
use eq::{
    declared::{CompartmentSpec, PressureOffset},
    open::{HalfReaction, OpenCondition, RedoxStandard, RedoxTarget, Titrant},
};

pub fn open_condition(c: &Any<'_>) -> PyResult<OpenCondition> {
    let is = |name| c.is_instance(&class(c.py(), name)?);
    Ok(if is("FugacitySpec")? {
        OpenCondition::Fugacity {
            species: get!(c, species),
            target_pa: get!(c, pa),
        }
    } else if is("PartialPressureSpec")? {
        OpenCondition::PartialPressure {
            species: get!(c, species),
            target_pa: get!(c, pa),
        }
    } else if is("WaterActivitySpec")? {
        OpenCondition::WaterActivity {
            solvent: get!(c, solvent),
            target: get!(c, value),
        }
    } else if is("PHSpec")? {
        OpenCondition::PH {
            solvent: get!(c, solvent),
            hydrogen: get!(c, hydrogen),
            target: get!(c, value),
        }
    } else if is("LoadingRatioSpec")? {
        OpenCondition::LoadingRatio {
            numerator: get!(c, numerator),
            denominator: get!(c, denominator),
            target: get!(c, value),
        }
    } else if is("RedoxSpec")? {
        let r = reaction(&c.getattr("reaction")?)?;
        let standard = RedoxStandard {
            solvent: get!(c, solvent),
            standard_state_id: get!(c, standard_state_id),
            electrode_reference: get!(c, electrode_reference),
            reference: r
                .reference
                .ok_or_else(|| ParameterError::new_err("missing half-reaction reference"))?,
        };
        OpenCondition::Redox {
            reaction: Box::new(HalfReaction {
                stoichiometry: r.stoichiometry,
                nu_e: get!(c, nu_e),
                law: r.law,
                standard: standard.clone(),
            }),
            standard,
            target: RedoxTarget::new(get!(c, pe), get!(c, eh_v)).map_err(error)?,
        }
    } else {
        return Err(ParameterError::new_err("unknown open condition"));
    })
}

pub fn compartment(p: &Any<'_>) -> PyResult<CompartmentSpec> {
    let confined_carriers = get!(p, confined_carriers, Vec<usize>);
    if !confined_carriers.is_empty() && !get!(p, support_declared, bool) {
        return Err(ParameterError::new_err(
            "confined carriers require explicit support",
        ));
    }
    let offset = match (
        intensive(&p.getattr("pressure_offset_pa")?)?,
        get!(p, volume_m3, Option<f64>),
    ) {
        (q::Intensive::Fixed(v), None) => PressureOffset::Fixed(v),
        (q::Intensive::Free(Some(guess_pa)), Some(volume_m3)) => PressureOffset::Free {
            guess_pa,
            volume_m3,
        },
        _ => {
            return Err(ParameterError::new_err(
                "pair a free pressure offset guess with volume_m3 or use a fixed offset alone",
            ));
        }
    };
    Ok(CompartmentSpec {
        offset,
        confined_carriers,
    })
}

pub fn extensions(p: &Any<'_>) -> PyResult<(Vec<Titrant>, Vec<CompartmentSpec>)> {
    let titrants = get!(p, titrants, Vec<Any>)
        .iter()
        .map(|t| {
            let c = t.getattr("condition")?;
            Ok(Titrant {
                name: get!(t, name),
                direction: get!(t, direction),
                lower: get!(t, lower_mol),
                upper: get!(t, upper_mol),
                seed: get!(t, seed_mol),
                phase: get!(c, phase),
                condition: open_condition(&c)?,
            })
        })
        .collect::<PyResult<Vec<_>>>()?;
    let mut compartments = get!(p, phases, Vec<Any>)
        .iter()
        .map(compartment)
        .collect::<PyResult<Vec<_>>>()?;
    if compartments
        .iter()
        .all(|c| c == &CompartmentSpec::default())
    {
        compartments.clear();
    }
    if !titrants.is_empty() && !compartments.is_empty() {
        return Err(ParameterError::new_err(
            "mixed open and membrane declarations",
        ));
    }
    if (!titrants.is_empty() || !compartments.is_empty())
        && (condition(p)?.is_some() || !p.getattr("discovery")?.is_none())
    {
        return Err(ParameterError::new_err(
            "open and membrane declarations require explicit phases without path conditions",
        ));
    }
    Ok((titrants, compartments))
}

pub(super) fn condition(p: &Any<'_>) -> PyResult<Option<layout::Condition>> {
    use layout::{Condition::*, EnvelopeCoordinate::*};
    let mut conditions = vec![];
    if let Some(v) = get!(p, critical, Option<Any>) {
        conditions.push(Critical {
            density_guess: get!(v, density_guess_mol_per_m3),
            mode_guess: get!(v, mode_guess),
        })
    }
    if let Some(v) = get!(p, spinodal, Option<Any>) {
        conditions.push(Spinodal {
            density_guess: get!(v, density_guess_mol_per_m3),
            mode_guess: get!(v, mode_guess),
            density_nodes: get!(v, density_nodes),
        })
    }
    if let Some(v) = get!(p, envelope, Option<Any>) {
        conditions.push(Envelope {
            coordinate: match v
                .getattr("kind")?
                .getattr("name")?
                .extract::<String>()?
                .as_str()
            {
                "LogTemperature" => LogTemperature,
                "LogPressure" => LogPressure,
                "LogK" => LogK(get!(v, component)),
                _ => return Err(ParameterError::new_err("invalid envelope coordinate")),
            },
            target: get!(v, target),
        })
    }
    if get!(p, azeotrope, bool) {
        conditions.push(Azeotrope)
    }
    if conditions.len() > 1 {
        return Err(ParameterError::new_err(
            "conflicting equilibrium conditions",
        ));
    }
    Ok(conditions.pop())
}
pub fn solid_calorics(p: &Any<'_>) -> PyResult<Vec<Vec<props::ideal::Interval>>> {
    Ok(get!(p, solids, Vec<SolidSpec>)
        .iter()
        .map(|s| {
            s.calorics
                .iter()
                .map(props::ideal::Interval::from)
                .collect()
        })
        .collect())
}
pub fn compiled(m: &Model, p: &Any<'_>) -> PyResult<compile::CompiledSystem> {
    let top = topology(m, p)?;
    let inputs = inputs(m, p)?;
    let solid_calorics = solid_calorics(p)?;
    let special = condition(p)?;
    let (titrants, compartments) = extensions(p)?;
    run(p.py(), "compile_problem", || match special {
        Some(s) => compile::compile_special(&m.kind, &top, &inputs, &s)?
            .with_solid_calorics(solid_calorics),
        None => {
            let problem = if !titrants.is_empty() {
                DeclaredProblem::with_titrants(top, inputs, titrants)?
            } else if !compartments.is_empty() {
                DeclaredProblem::with_compartments(top, inputs, compartments)?
            } else {
                DeclaredProblem::new(top, inputs)?
            };
            compile::compile_declared(&m.kind, &problem.with_solid_calorics(solid_calorics)?)
        }
    })
}
pub fn options(o: &Any<'_>) -> PyResult<ch::ContinuationOptions> {
    Ok(ch::ContinuationOptions {
        initial_step: get!(o, initial_step),
        minimum_step: get!(o, minimum_step),
        max_steps: get!(o, max_steps),
        max_retries_per_step: get!(o, max_retries_per_step),
        envelope_max_log_step: get!(o, envelope_max_log_step),
        envelope_straddle: get!(o, envelope_straddle),
    })
}
pub fn limits(o: &Any<'_>) -> PyResult<q::EquilibriumWorkLimits> {
    Ok(q::EquilibriumWorkLimits {
        attempts: get!(o, attempts),
        iterations: get!(o, iterations),
        attempt_iterations: get!(o, attempt_iterations),
        seconds: get!(o, seconds),
        attempt_seconds: get!(o, attempt_seconds),
    })
}
#[pyfunction]
fn feed_inventory(model: &Any<'_>, feed: &Any<'_>) -> PyResult<(Vec<f64>, f64)> {
    let m = Model::read(model, vec![])?;
    eq::feed::feed_inventory(&m.species, &self::feed(feed)?, &m.policy.tolerances).map_err(error)
}
#[pyfunction]
fn feed_composition(model: &Any<'_>, feed: &Any<'_>) -> PyResult<Vec<f64>> {
    Ok(feed_inventory(model, feed)?.0)
}
type Salts = BTreeMap<String, (BTreeMap<usize, u32>, f64)>;
#[pyfunction]
fn salt_solute_molalities(
    model: &HelmholtzModel,
    solvent: usize,
    salts: Salts,
) -> PyResult<Vec<f64>> {
    let salts = salts
        .into_iter()
        .map(|(name, (formula, molality_mol_per_kg))| act::SaltMolality {
            name,
            formula: formula.into_iter().collect(),
            molality_mol_per_kg,
        })
        .collect::<Vec<_>>();
    act::salt_solute_molalities(&model.inner, solvent, &salts).map_err(error)
}

pub fn topology(m: &Model, p: &Any<'_>) -> PyResult<DeclaredTopology> {
    if !get!(p, topology_declared, bool) {
        return Err(ParameterError::new_err(
            "phase count unknown; declare phases",
        ));
    }
    let prescribed = get!(p, prescribed_liquid_composition, Option<Vec<f64>>);
    let phases = get!(p, phases, Vec<Any>)
        .iter()
        .map(|v| {
            let mut spec = phase(v, m.species.len())?;
            if let Some(x) = &prescribed
                && !get!(v, support_declared, bool)
                && get!(v, support, Vec<usize>).is_empty()
            {
                spec.support = (0..x.len()).filter(|&i| x[i] > 0.).collect();
            }
            Ok(spec)
        })
        .collect::<PyResult<Vec<_>>>()?;
    DeclaredTopology::resolve_phases(&m.kind, &m.species, phases).map_err(|e| match e {
        q::DeclaredError::InvalidInput(detail) => errors::DeclarationError::new_err(detail),
        other => error(other),
    })
}

named!(eq::EventPolicy, "EventPolicy", Stop, Cross);
pub(super) fn work_limits(o: Option<&Any<'_>>) -> PyResult<q::EquilibriumWorkLimits> {
    let l = o.map(limits).transpose()?.unwrap_or_default();
    if l.attempt_seconds.is_some() || l.seconds.is_some_and(|v| !v.is_finite() || v < 0.) {
        return Err(ParameterError::new_err(
            "paths require a finite nonnegative total seconds limit, without attempt_seconds",
        ));
    }
    Ok(l)
}
pub(super) fn monitor(o: &Any<'_>, n: usize) -> PyResult<Option<eq::MonitorOptions>> {
    get!(o, monitor, Option<Any>)
        .map(|v| {
            Ok(eq::MonitorOptions {
                cadence: get!(v, cadence),
                searches: get!(v, searches),
                trials: get!(v, trials),
                phases: get!(v, phases, Option<Vec<Any>>)
                    .map(|ps| ps.iter().map(|p| phase(p, n)).collect::<PyResult<_>>())
                    .transpose()?,
            })
        })
        .transpose()
}
pub(super) fn axis(s: &str) -> PyResult<layout::Coordinate> {
    use layout::Coordinate::*;
    match s {
        "temperature" => Ok(Temperature),
        "pressure" => Ok(Pressure),
        _ => s
            .strip_prefix("lever:")
            .and_then(|i| i.parse().ok())
            .map(Lever)
            .ok_or_else(|| {
                ParameterError::new_err("expected temperature, pressure or lever:<index>")
            }),
    }
}
pub(super) fn arc_options(
    o: &Any<'_>,
    default_axis: layout::Coordinate,
) -> PyResult<eq::continuation::ArclengthRequest> {
    let options = options(o)?;
    Ok(eq::continuation::ArclengthRequest {
        maximum_step: get!(o, maximum_step, Option<f64>).unwrap_or(options.initial_step),
        resolution: get!(o, resolution, Option<f64>).unwrap_or(options.minimum_step),
        max_refinements: get!(o, max_refinements),
        initial_axis: get!(o, initial_axis, Option<String>)
            .as_deref()
            .map(axis)
            .transpose()?
            .unwrap_or(default_axis),
        sign: get!(o, sign),
        temperature: get!(o, temperature_bounds, Option<[f64; 2]>).unwrap_or([80., 800.]),
        pressure: get!(o, pressure_bounds, Option<[f64; 2]>).unwrap_or([1e3, 1e8]),
        straddle: get!(o, straddle),
        target: None,
        options,
    })
}

pub(super) fn polynomial(law: &q::ReactionLogPolynomial) -> ReactionLogPolynomial {
    let [a, b, c, d, e, f] = law.coefficients;
    ReactionLogPolynomial {
        a,
        b,
        c,
        d,
        e,
        f,
        reference_temperature: law.reference_temperature,
        temperature_min: law.temperature_min,
        temperature_max: law.temperature_max,
        standard_state_id: law.standard_state_id.clone(),
    }
}

fn law_view(v: &Any<'_>, r: &q::ReactionSpec) -> PyResult<()> {
    use q::ReactionLaw::*;
    v.setattr("name", &r.name)?;
    v.setattr("stoichiometry", &r.stoichiometry)?;
    match &r.law {
        EquilibriumConstant(k) => v.setattr("equilibrium_constant", *k)?,
        AffinityJPerMol(g) => v.setattr("affinity_j_per_mol", *g)?,
        Correlation(law) => {
            v.setattr("correlation", polynomial(law))?;
        }
        SpeciesThermochemistry => {}
    }
    if let Some(reference) = r.reference {
        use props::reference::ReferenceSourceBasis as Basis;
        v.setattr(
            "reference",
            ReactionReference {
                reference_pressure_pa: reference.reference_pressure_pa,
                basis: match reference.source_basis {
                    q::ReferenceSourceBasis::CommonMolalityInfiniteDilution => {
                        Basis::CommonMolalityInfiniteDilution
                    }
                    q::ReferenceSourceBasis::RawMoleFractionInfiniteDilution => {
                        Basis::RawMoleFractionInfiniteDilution
                    }
                },
            },
        )?;
    }
    Ok(())
}
pub(super) fn envelope(
    py: Python<'_>,
    coordinate: layout::EnvelopeCoordinate,
    target: f64,
) -> Output {
    use layout::EnvelopeCoordinate::*;
    let (kind, component) = match coordinate {
        LogTemperature => ("LogTemperature", 0),
        LogPressure => ("LogPressure", 0),
        LogK(i) => ("LogK", i),
    };
    let v = class(py, "EnvelopeCondition")?.call0()?;
    v.setattr("kind", member(py, "EnvelopeCoordinate", kind)?)?;
    v.setattr("component", component)?;
    v.setattr("target", target)?;
    Ok(v.unbind())
}

pub(super) fn path_cell(c: &compile::CompiledSystem) -> bool {
    let spec = &c
        .problem()
        .map_or(c.inputs(), DeclaredProblem::inputs)
        .specification;
    c.layout().section_row().is_some()
        || c.layout().columns().iter().any(|x| match x {
            layout::Coordinate::Lever(_) => true,
            layout::Coordinate::Temperature => !spec.temperature.is_free(),
            layout::Coordinate::Pressure => !spec.pressure.is_free(),
            _ => false,
        })
}

/// Reconstruct the physical declaration, including topology changes. An affine
/// path stores its feed and intensive coordinates on the point. Its target
/// increments are private to the path compiler, so retain their endpoint basis.
pub(super) fn declaration(
    py: Python<'_>,
    c: &compile::CompiledSystem,
    at: Option<&rows::PhasePoint>,
    end: Option<&DeclaredInputs>,
) -> Output {
    let d = class(py, "EquilibriumProblem")?.call0()?;
    let a = c.inputs();
    let original = c.problem().map_or(a, DeclaredProblem::inputs);
    let spec = &original.specification;
    let live = at.filter(|_| path_cell(c));
    // A released feed coordinate can close a phase pin on a locus. At fixed
    // feed restore that degree of freedom with a live intensive instead.
    let pins = c
        .phases()
        .iter()
        .filter(|p| p.amount != q::AmountKind::Free)
        .count();
    let required = pins
        + match c.condition() {
            Some(layout::Condition::Critical { .. }) => 2,
            Some(layout::Condition::Spinodal { .. } | layout::Condition::Envelope { .. }) => 1,
            _ => 0,
        };
    let mut free_t = spec.temperature.is_free();
    let mut free_p = spec.pressure.is_free();
    if live.is_some() && matches!(c.condition(), Some(layout::Condition::Azeotrope)) && free_p {
        free_t = false;
    } else if live.is_some() && required > usize::from(free_t) + usize::from(free_p) {
        free_t |= free_p
            || required == 2
            || c.layout().column(layout::Coordinate::Temperature).is_some()
                && c.layout().column(layout::Coordinate::Pressure).is_none();
        free_p |= !free_t || required == 2;
    }
    let lever = live.and_then(|p| {
        c.layout()
            .column(layout::Coordinate::Lever(0))
            .map(|j| p.point[j])
    });
    for (key, free, value) in [
        (
            "temperature",
            free_t,
            live.map(|p| p.temperature).or(spec.temperature.seed()),
        ),
        (
            "pressure",
            free_p,
            live.map(|p| p.pressure).or(spec.pressure.seed()),
        ),
    ] {
        let x = d.getattr(key)?;
        x.setattr("free", free)?;
        x.setattr("value", value)?;
    }
    let f = d.getattr("feed")?;
    if let Some(p) = live {
        f.setattr("kind", q::FeedKind::Amounts.view(py)?)?;
        f.setattr("values", &p.feed)?;
    } else {
        f.setattr("kind", original.feed.kind.view(py)?)?;
        f.setattr("values", &original.feed.values)?;
        f.setattr("solvent", &original.feed.solvent)?;
        f.setattr("solvent_mass_kg", original.feed.solvent_mass_kg)?;
    }
    d.setattr("row_tolerance", a.policy.tolerances.row)?;
    d.setattr("phases", c.phases().view(py)?)?;
    d.setattr("standard_gibbs_j_per_mol", &a.standard_gibbs_j_per_mol)?;
    let mut prescribed = a.prescribed_liquid_composition.clone();
    if let (Some(q), Some(x), Some(y)) = (
        lever,
        &mut prescribed,
        end.and_then(|e| e.prescribed_liquid_composition.as_ref()),
    ) {
        for (x, y) in x.iter_mut().zip(y) {
            *x += q * (y - *x);
        }
    }
    d.setattr("prescribed_liquid_composition", prescribed)?;
    for (kind, ext, molar) in target_fields() {
        if let Some((_, value)) = spec.targets.iter().find(|(k, _)| *k == kind) {
            use q::TargetValue::*;
            let (key, mut x) = match *value {
                Molar(v) => (molar, v),
                Extensive(v) => (ext, v),
            };
            if let (Some(q), Some((_, Molar(y) | Extensive(y)))) = (
                lever,
                end.and_then(|e| e.specification.targets.iter().find(|(k, _)| *k == kind)),
            ) {
                x += q * (y - x);
            }
            d.setattr(key, x)?;
        }
    }
    if let Some(r) = &a.source_reference {
        use props::reference::SpeciesReference as Ref;
        d.setattr(
            "neutral_reference",
            NeutralReferenceDeclaration {
                solvent_index: r.solvent_index,
                solute_molality_ratios: r.solute_molality_ratios.clone(),
                standard_molality_mol_per_kg: r.standard_molality_mol_per_kg,
                species: r
                    .species_reference
                    .iter()
                    .map(|s| match s {
                        q::SpeciesReference::InfiniteDilution => Ref::InfiniteDilution,
                        q::SpeciesReference::PureLiquid => Ref::PureLiquid,
                        q::SpeciesReference::PureGas => Ref::PureGas,
                    })
                    .collect(),
            },
        )?;
    }
    let reactions = PyList::empty(py);
    for r in &a.reactions {
        let v = class(py, "ReactionSpec")?.call0()?;
        law_view(&v, r)?;
        reactions.append(v)?;
    }
    d.setattr("reactions", reactions)?;
    let solids = PyList::empty(py);
    for (i, s) in a.solids.iter().enumerate() {
        let v = class(py, "SolidSpec")?.call0()?;
        law_view(&v, &s.dissolution)?;
        if let Some(spec) = &s.cage {
            let sites: crate::records::CageInput = spec
                .cages
                .iter()
                .map(|site| {
                    let guests = site
                        .guests
                        .iter()
                        .map(|guest| {
                            (
                                guest.species_index,
                                match guest.occupancy {
                                    props::GuestOccupancy::Excluded => None,
                                    props::GuestOccupancy::TwoParameter {
                                        a_k_per_pa,
                                        b_k,
                                        temperature_min_k,
                                        temperature_max_k,
                                    } => Some([
                                        a_k_per_pa,
                                        b_k,
                                        temperature_min_k,
                                        temperature_max_k,
                                    ]),
                                },
                            )
                        })
                        .collect();
                    (site.multiplicity_per_water, guests)
                })
                .collect();
            v.setattr("cage", sites)?;
        }
        v.setattr("molar_volume_m3_per_mol", s.molar_volume_m3_per_mol)?;
        v.setattr("pressure_min_pa", s.pressure_min_pa)?;
        v.setattr("pressure_max_pa", s.pressure_max_pa)?;
        let present = at
            .and_then(|p| p.present.get(i))
            .copied()
            .unwrap_or(c.solids()[i].present);
        v.setattr(
            "amount",
            AmountSpec(match s.amount {
                q::AmountKind::Pinned(x) => props::AmountSpec::pinned(x),
                q::AmountKind::Saturated if s.cage.is_some() => props::AmountSpec::saturated(),
                q::AmountKind::Saturated => {
                    return Err(ParameterError::new_err(
                        "saturated solid boundary enforces chemical-potential equality at zero amount and cannot be represented as a pinned-zero declaration",
                    ));
                }
                q::AmountKind::Free if !present => props::AmountSpec::pinned(0.),
                q::AmountKind::Free => props::AmountSpec::free(),
            }),
        )?;
        if let Some(intervals) = c.solid_calorics().get(i) {
            v.setattr(
                "calorics",
                intervals
                    .iter()
                    .map(parameters::IdealInterval::from)
                    .collect::<Vec<_>>(),
            )?;
        }
        solids.append(v)?;
    }
    d.setattr("solids", solids)?;
    use layout::Condition::*;
    match c.condition() {
        Some(Envelope { coordinate, target }) => {
            d.setattr("envelope", envelope(py, *coordinate, *target)?)?
        }
        Some(Azeotrope) => d.setattr("azeotrope", true)?,
        Some(
            condition @ (Critical {
                density_guess,
                mode_guess,
            }
            | Spinodal {
                density_guess,
                mode_guess,
                ..
            }),
        ) => {
            let (key, name) = if matches!(condition, Critical { .. }) {
                ("critical", "CriticalDeclaration")
            } else {
                ("spinodal", "SpinodalDeclaration")
            };
            let v = class(py, name)?.call0()?;
            v.setattr("density_guess_mol_per_m3", *density_guess)?;
            v.setattr("mode_guess", mode_guess)?;
            if let Spinodal { density_nodes, .. } = condition {
                v.setattr("density_nodes", density_nodes)?;
            }
            d.setattr(key, v)?;
        }
        None => {}
    }
    Ok(d.unbind())
}
pub(super) fn wrap_state(
    py: Python<'_>,
    r: &driver::EquilibriumResult,
    end: Option<&DeclaredInputs>,
) -> Output {
    if r.compiled
        .inputs()
        .solids
        .iter()
        .any(|s| s.amount == q::AmountKind::Saturated && s.cage.is_none())
    {
        return solve::wrap(py, r.clone(), None);
    }
    solve::wrap(
        py,
        r.clone(),
        Some(declaration(py, &r.compiled, r.state.as_ref(), end)?),
    )
}

/// Aggregate advisories once, preserving the phase index and mapping each
/// pure result back to its parent component in binary order.
pub(super) struct Domains<'a> {
    pub model: &'a HelmholtzModel,
    pub rows: Vec<props::surface::OutsideDomain>,
    row: usize,
}
impl<'a> Domains<'a> {
    pub fn new(model: &'a HelmholtzModel) -> Self {
        Self {
            model,
            rows: vec![],
            row: 0,
        }
    }
    pub fn state(&mut self, r: &driver::EquilibriumResult, pure: Option<usize>) -> PyResult<()> {
        if self.model.bounds.is_some()
            && let Some(at) = &r.state
        {
            self.point(at, pure)?;
        }
        Ok(())
    }
    pub fn point(&mut self, at: &rows::PhasePoint, pure: Option<usize>) -> PyResult<()> {
        let mut x = vec![];
        for f in &at.phases {
            if let Some(i) = pure {
                x.extend([f64::from(i == 0), f64::from(i == 1)]);
            } else {
                x.extend_from_slice(&f.composition);
            }
        }
        self.phases(&x, at.temperature, at.phases.iter().map(|f| f.pressure))
    }
    pub fn phases(
        &mut self,
        x: &[f64],
        temperature: f64,
        pressures: impl Iterator<Item = f64>,
    ) -> PyResult<()> {
        for (i, pressure) in pressures.enumerate() {
            solve::phase_domains(
                self.model,
                &mut self.rows,
                self.row,
                i,
                x,
                temperature,
                pressure,
            )?;
        }
        self.row += 1;
        Ok(())
    }
    pub fn skip(&mut self) {
        self.row += 1;
    }
    pub fn mark(&self) -> (usize, usize) {
        (self.rows.len(), self.row)
    }
    pub fn since(&self, py: Python<'_>, (from, offset): (usize, usize)) -> Output {
        if self.rows.len() == from {
            Ok(py.None())
        } else if offset == 0 {
            self.rows[from..].view(py)
        } else {
            let mut local = self.rows[from..].to_vec();
            for violation in &mut local {
                violation.row -= offset;
            }
            local.view(py)
        }
    }
    pub fn finish(self, py: Python<'_>, value: Object) -> Output {
        solve::warn_domains(py, &self.rows)?;
        Ok(value)
    }
}

#[cfg(test)]
mod tests {
    use super::{AmountSpec, ParameterError, Python, declaration, driver, props, wrap_state};
    use AmountKind::{Free, Pinned, Saturated};
    use PhaseKind::{Liquid, Vapor};
    use epcsaft_eq::{
        compile::*,
        declared::*,
        solids::{FusionData, fusion_log_k_law},
    };
    use epcsaft_props::HelmholtzModel;
    use pyo3::prelude::*;

    #[allow(dead_code)]
    mod gibbs {
        include!("../../../epcsaft-eq/tests/common/gibbs.rs");
    }

    #[test]
    fn saturated_solid_cannot_replay_as_pinned_zero() {
        let m = gibbs::model(&[0]);
        let mut a = gibbs::inputs(&m, vec![1.]);
        a.source_reference = Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![SpeciesReference::PureLiquid],
        });
        let fusion = FusionData {
            t_m: 150.,
            p_m: 5e6,
            delta_h_m: 1000.,
            delta_cp: 0.,
            molar_volume: 1e-5,
            temperature_range: [120., 180.],
        };
        a.specification.temperature = Intensive::Fixed(fusion.t_m);
        a.solids.push(SolidSpec {
            cage: None,
            dissolution: ReactionSpec {
                name: "solid".into(),
                stoichiometry: vec![1.],
                law: ReactionLaw::Correlation(fusion_log_k_law(&fusion).unwrap()),
                reference: Some(ReactionReference {
                    reference_pressure_pa: Some(fusion.p_m),
                    source_basis: ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
                }),
            },
            amount: Pinned(0.),
            molar_volume_m3_per_mol: fusion.molar_volume,
            pressure_min_pa: None,
            pressure_max_pa: None,
        });
        let pinned = gibbs::compile(&m, gibbs::one(1), a.clone());
        a.specification.temperature = Intensive::Free(Some(fusion.t_m));
        a.solids[0].amount = Saturated;
        let saturated = gibbs::compile(&m, gibbs::one(1), a);
        let result = driver::solve_compiled(&saturated).unwrap();
        crate::equilibrium::binding_test(c"AmountSpec.pinned(0.).kind");
        Python::attach(|py| -> PyResult<()> {
            let err = declaration(py, &saturated, None, None).unwrap_err();
            assert!(err.is_instance_of::<ParameterError>(py));
            assert!(err.to_string().contains("chemical-potential equality"));
            assert!(
                wrap_state(py, &result, None)?
                    .bind(py)
                    .getattr("declaration")?
                    .is_none()
            );
            let d = declaration(py, &pinned, None, None)?;
            let amount = d
                .bind(py)
                .getattr("solids")?
                .get_item(0)?
                .getattr("amount")?
                .extract::<AmountSpec>()?;
            assert_eq!(amount.0, props::AmountSpec::pinned(0.));
            Ok(())
        })
        .unwrap();
    }
}
