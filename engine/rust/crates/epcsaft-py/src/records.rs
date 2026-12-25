//! Solver-independent ASL snapshots. The shared codec owns wire order and validation.
use super::*;
use epcsaft_eq::{problem::PhaseKind, stability::margin::PhaseMargin};
use errors::ParameterError;
use model::HelmholtzModel;
use parameters::{IdealInterval, ParameterDocument};
use props::{
    reference as r,
    surface::{self, asl_record as asl},
};

named!(props::AmountKind, "AmountKind", Free, Pinned, Saturated);
named!(
    r::SpeciesReference,
    "SpeciesReference",
    InfiniteDilution,
    PureLiquid,
    PureGas
);
named!(
    r::ReferenceSourceBasis,
    "ReferenceSourceBasis",
    CommonMolalityInfiniteDilution,
    RawMoleFractionInfiniteDilution
);

#[pyclass(module = "epcsaft._core", from_py_object)]
#[derive(Clone, Default)]
pub struct AmountSpec(pub props::AmountSpec);
#[pymethods]
impl AmountSpec {
    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.clone()
    }
    #[new]
    fn new() -> Self {
        Self::default()
    }
    #[staticmethod]
    fn free() -> Self {
        Self(props::AmountSpec::free())
    }
    #[staticmethod]
    fn saturated() -> Self {
        Self(props::AmountSpec::saturated())
    }
    #[staticmethod]
    fn pinned(value: f64) -> Self {
        Self(props::AmountSpec::pinned(value))
    }
    #[getter]
    fn fraction(&self) -> f64 {
        self.0.fraction
    }
    #[setter]
    fn set_fraction(&mut self, v: f64) {
        self.0.fraction = v;
    }
    #[getter]
    fn kind(&self, py: Python<'_>) -> Output {
        self.0.kind.view(py)
    }
    #[setter]
    fn set_kind(&mut self, v: Arg<props::AmountKind>) {
        self.0.kind = v.0;
    }
}
#[pyclass(module = "epcsaft._core", from_py_object)]
#[derive(Default, Clone)]
pub struct NeutralReferenceDeclaration {
    #[pyo3(get, set)]
    pub solvent_index: Option<usize>,
    #[pyo3(get, set)]
    pub solute_molality_ratios: Vec<f64>,
    #[pyo3(get, set)]
    pub standard_molality_mol_per_kg: f64,
    pub species: Vec<r::SpeciesReference>,
}
#[pymethods]
impl NeutralReferenceDeclaration {
    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.clone()
    }
    #[new]
    fn new() -> Self {
        Self::default()
    }
    #[getter]
    fn species_reference(&self, py: Python<'_>) -> Output {
        self.species.view(py)
    }
    #[setter]
    fn set_species_reference(&mut self, v: Vec<Arg<r::SpeciesReference>>) {
        self.species = values(v);
    }
}
impl NeutralReferenceDeclaration {
    pub fn native(&self) -> PyResult<r::NeutralReferenceDeclaration> {
        Ok(r::NeutralReferenceDeclaration {
            solvent_index: self
                .solvent_index
                .ok_or_else(|| ParameterError::new_err("solvent index required"))?,
            solute_molality_ratios: self.solute_molality_ratios.clone(),
            standard_molality_mol_per_kg: self.standard_molality_mol_per_kg,
            species_reference: self.species.clone(),
        })
    }
    fn snapshot(&self) -> asl::NeutralReference {
        asl::NeutralReference {
            solvent_index: self.solvent_index,
            solute_molality_ratios: self.solute_molality_ratios.clone(),
            standard_molality_mol_per_kg: self.standard_molality_mol_per_kg,
            species_reference: self.species.iter().map(|s| *s as usize).collect(),
        }
    }
}
#[pyclass(module = "epcsaft._core", from_py_object, subclass)]
#[derive(Clone)]
pub struct ReactionReference {
    pub basis: r::ReferenceSourceBasis,
    #[pyo3(get, set)]
    pub reference_pressure_pa: Option<f64>,
}
#[pymethods]
impl ReactionReference {
    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.clone()
    }
    #[new]
    #[pyo3(signature=(source_basis,reference_pressure_pa=None))]
    fn new(source_basis: Arg<r::ReferenceSourceBasis>, reference_pressure_pa: Option<f64>) -> Self {
        Self {
            basis: source_basis.0,
            reference_pressure_pa,
        }
    }
    #[getter]
    fn source_basis(&self, py: Python<'_>) -> Output {
        self.basis.view(py)
    }
    #[setter]
    fn set_source_basis(&mut self, v: Arg<r::ReferenceSourceBasis>) {
        self.basis = v.0;
    }
}
#[pyclass(module = "epcsaft._core", get_all, set_all, from_py_object, subclass)]
#[derive(Clone)]
pub struct ReactionLogPolynomial {
    pub a: f64,
    pub b: f64,
    pub c: f64,
    pub d: f64,
    pub reference_temperature: f64,
    pub temperature_min: f64,
    pub temperature_max: f64,
    pub standard_state_id: String,
    pub e: f64,
    pub f: f64,
}
#[pymethods]
impl ReactionLogPolynomial {
    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.clone()
    }
    #[new]
    #[pyo3(signature=(a,b,c,d,reference_temperature,temperature_min,temperature_max,standard_state_id,e=0.,f=0.))]
    fn new(
        a: f64,
        b: f64,
        c: f64,
        d: f64,
        reference_temperature: f64,
        temperature_min: f64,
        temperature_max: f64,
        standard_state_id: String,
        e: f64,
        f: f64,
    ) -> Self {
        Self {
            a,
            b,
            c,
            d,
            reference_temperature,
            temperature_min,
            temperature_max,
            standard_state_id,
            e,
            f,
        }
    }
}
pub type CageInput = Vec<(f64, Vec<(usize, Option<[f64; 4]>)>)>;

#[pyclass(module = "epcsaft._core", get_all, frozen)]
pub struct CageOccupancy {
    pub theta: Vec<Vec<f64>>,
    pub empty_fraction: Vec<f64>,
    pub trapped_guest_moles_per_water: Vec<f64>,
    pub hydration_number: Option<f64>,
    pub saturation_term: f64,
}

#[pyclass(module = "epcsaft._core", get_all, set_all, from_py_object)]
#[derive(Default, Clone)]
pub struct SolidSpec {
    pub cage: Option<CageInput>,
    pub name: String,
    pub stoichiometry: Vec<f64>,
    pub equilibrium_constant: Option<f64>,
    pub correlation: Option<ReactionLogPolynomial>,
    pub reference: Option<ReactionReference>,
    pub molar_volume_m3_per_mol: f64,
    pub amount: AmountSpec,
    pub calorics: Vec<IdealInterval>,
    pub pressure_min_pa: Option<f64>,
    pub pressure_max_pa: Option<f64>,
}
#[pymethods]
impl SolidSpec {
    fn __deepcopy__(&self, _memo: &Bound<'_, PyAny>) -> Self {
        self.clone()
    }
    #[new]
    fn new() -> Self {
        Self::default()
    }
}
impl SolidSpec {
    fn snapshot(&self) -> PyResult<asl::SolidRow> {
        if self.cage.is_some() {
            return Err(ParameterError::new_err(
                "ASL solid rows exclude cage hydrates",
            ));
        }
        let q = self
            .correlation
            .as_ref()
            .ok_or_else(|| ParameterError::new_err("ASL solid rows require a ln K(T) law"))?;
        Ok(asl::SolidRow {
            name: self.name.clone(),
            stoichiometry: self.stoichiometry.clone(),
            coefficients: [q.a, q.b, q.c, q.d, q.e, q.f],
            reference_temperature: q.reference_temperature,
            temperature_min: q.temperature_min,
            temperature_max: q.temperature_max,
            standard_state_id: q.standard_state_id.clone(),
            reference: self.reference.as_ref().map(|v| asl::ReactionReference {
                reference_pressure_pa: v.reference_pressure_pa,
                source_basis: usize::from(
                    v.basis == r::ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
                ),
            }),
            pressure_min_pa: self.pressure_min_pa,
            pressure_max_pa: self.pressure_max_pa,
            molar_volume_m3_per_mol: self.molar_volume_m3_per_mol,
        })
    }
}
fn indices(items: Vec<i32>) -> PyResult<Vec<usize>> {
    items
        .into_iter()
        .map(|i| {
            usize::try_from(i)
                .map_err(|_| ParameterError::new_err("negative site index or multiplicity"))
        })
        .collect()
}
pub fn interval(i: &props::ideal::Interval) -> asl::IdealInterval {
    use props::ideal::Form::*;
    let anchors = |a: &props::ideal::Anchor| vec![a.t, a.h, a.s];
    let (form, coefficients, anchors) = match &i.correlation.form {
        Polynomial(c, a) => ("polynomial", c.clone(), anchors(a)),
        ScaledTemperatureEight(c, h) => ("shomate", c.to_vec(), vec![*h]),
        DimensionlessSeven(c) => ("nasa7", c.to_vec(), vec![]),
        DimensionlessNine(c) => ("nasa9", c.to_vec(), vec![]),
        HyperbolicFive(c, a) => ("dippr107", c.to_vec(), anchors(a)),
        OscillatorSum(c, a) => ("planck-einstein", c.clone(), anchors(a)),
        ScaledPolynomial(c, a) => ("wilhoit-rmg", c.to_vec(), anchors(a)),
    };
    asl::IdealInterval {
        lower: i.lower,
        upper: i.upper,
        lower_inclusive: i.lower_inclusive,
        upper_inclusive: i.upper_inclusive,
        source_pressure: i.correlation.source_pressure,
        form: form.into(),
        coefficients,
        anchors,
    }
}
pub fn snapshot(document: ParameterDocument, m: &HelmholtzModel) -> PyResult<asl::ModelRecord> {
    let d: surface::ParameterDocument = document.into();
    let document = asl::AslDocument {
        component_ids: d.component_ids,
        site_component: indices(d.site_component)?,
        site_multiplicity: indices(d.site_multiplicity)?,
        base_choice: d.base_choice,
        association_choice: d.association_choice,
        electrolyte_choice: d.electrolyte_choice,
        ionic_dispersion_choice: d.ionic_dispersion_choice,
        permittivity_choice: d.permittivity_choice,
        polar_choice: d.polar_choice,
        dipole_chain_policy: d.dipole_chain_policy,
        association_volume_scale: d.association_volume_scale,
        entries: d
            .entries
            .into_iter()
            .map(|e| asl::AslEntry {
                identity: e.identity,
                field: e.field,
                index: e.index,
                magnitude: e.magnitude,
                unit: e.unit,
            })
            .collect(),
    };
    let calorics = m.inner.thermochemistry().map(|v| asl::Thermochemistry {
        standard_pressure: v.standard_pressure,
        component_intervals: v
            .component_intervals
            .iter()
            .map(|v| v.iter().map(interval).collect())
            .collect(),
        formation_references: v
            .formation_references
            .iter()
            .map(|f| {
                f.as_ref().map(|f| asl::FormationReference {
                    enthalpy_basis: f.enthalpy_basis as usize,
                    entropy_basis: f.entropy_basis as usize,
                    reference_state: f.reference_state.clone(),
                    reference_temperature: f.reference_temperature,
                    enthalpy_offset: f.enthalpy_offset,
                    entropy_offset: f.entropy_offset,
                })
            })
            .collect(),
    });
    Ok(asl::ModelRecord {
        document,
        solver_options: diagnostics::OPTIONS.map(|o| m.inner.solver_options().value(o)),
        active_parameters: m
            .inner
            .active_parameters()
            .iter()
            .map(|a| asl::ActiveParameter {
                family: a.family as usize,
                indices: a.indices.clone(),
            })
            .collect(),
        calorics,
    })
}

#[pyfunction]
fn caloric_asl_rows(py: Python<'_>) -> Output {
    Ok(
        PyDict::from_sequence(&asl::caloric_asl_rows().into_bound_py_any(py)?)?
            .into_any()
            .unbind(),
    )
}
#[pyfunction]
fn property_asl_rows(py: Python<'_>, model: &HelmholtzModel, solid_count: usize) -> Output {
    let rows = asl::property_asl_rows(model.inner.parameters().component_count(), solid_count);
    let result = PyDict::from_sequence(&rows.into_bound_py_any(py)?)?;
    for (i, key) in asl::transport_rows(&model.inner)
        .into_iter()
        .map(|(key, _)| key)
        .chain(["bulk_relative_permittivity".to_owned()])
        .enumerate()
    {
        result.set_item(key, rows[11].1 + 1 + i)?;
    }
    Ok(result.into_any().unbind())
}
#[pyfunction(signature=(document,model,require_phase_identity,solids,neutral_reference,solvent=None))]
fn property_asl_record(
    document: ParameterDocument,
    model: &HelmholtzModel,
    require_phase_identity: bool,
    solids: Vec<PyRef<'_, SolidSpec>>,
    neutral_reference: Option<&NeutralReferenceDeclaration>,
    solvent: Option<String>,
) -> PyResult<String> {
    let record = asl::PropertyAslRecord {
        model: snapshot(document, model)?,
        transport_rows: asl::transport_rows(&model.inner)
            .into_iter()
            .map(|(name, _)| name)
            .collect(),
        require_phase_identity,
        solvent,
        neutral_reference: neutral_reference.map(|v| v.snapshot()),
        solids: solids
            .iter()
            .map(|s| s.snapshot())
            .collect::<PyResult<_>>()?,
    };
    asl::property_asl_record(record, &model.inner.parameters().fixed.charge_number)
        .map_err(ParameterError::new_err)
}
#[pyfunction]
fn phase_margin_asl_record(
    document: ParameterDocument,
    model: &HelmholtzModel,
    parent: Arg<PhaseKind>,
    trial: Arg<PhaseKind>,
    support: Vec<usize>,
    composition: Vec<f64>,
) -> PyResult<String> {
    PhaseMargin::trial_seed(&model.inner, &support, &composition)
        .map_err(|e| ParameterError::new_err(e.message(0)))?;
    asl::PhaseMarginAslRecord {
        model: snapshot(document, model)?,
        parent: usize::from(parent.0 == PhaseKind::Vapor),
        trial: usize::from(trial.0 == PhaseKind::Vapor),
        support,
        composition,
    }
    .encode()
    .map_err(ParameterError::new_err)
}
#[pyfunction]
fn ionic_reference_asl_record(
    document: ParameterDocument,
    model: &HelmholtzModel,
    solvent_fractions: Vec<f64>,
    ions: [usize; 2],
    stoichiometry: [usize; 2],
) -> PyResult<String> {
    let f = &model.inner.parameters().fixed;
    let record = asl::IonicReferenceAslRecord {
        model: snapshot(document, model)?,
        solvent_fractions,
        ions,
        stoichiometry,
    };
    asl::ionic_reference_asl_record(record, &f.charge_number, &f.molar_mass_kg_per_mol)
        .map_err(|e| errors::native(epcsaft_core::Failure::Declaration(e.into(), None)))
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    enumeration(m, "SpeciesReference", "InfiniteDilution PureLiquid PureGas")?;
    enumeration(
        m,
        "ReferenceSourceBasis",
        "CommonMolalityInfiniteDilution RawMoleFractionInfiniteDilution",
    )?;
    enumeration(m, "AmountKind", "Free Pinned Saturated")?;
    classes!(
        m,
        AmountSpec,
        NeutralReferenceDeclaration,
        ReactionReference,
        ReactionLogPolynomial,
        CageOccupancy,
        SolidSpec
    );
    functions!(
        m,
        caloric_asl_rows,
        property_asl_rows,
        property_asl_record,
        phase_margin_asl_record,
        ionic_reference_asl_record
    );
    Ok(())
}
