//! Ordered source records are copied on assignment and admission.
use super::*;
use errors::ParameterError;
use props::ParameterFamily as Family;
use props::surface as s;

#[pyclass(module = "epcsaft._core", get_all, set_all, from_py_object)]
#[derive(Clone, Default)]
struct ParameterEntry {
    identity: String,
    field: String,
    index: Vec<usize>,
    magnitude: f64,
    unit: String,
}
#[pymethods]
impl ParameterEntry {
    #[new]
    fn new() -> Self {
        Self::default()
    }
}

#[pyclass(module = "epcsaft._core", get_all, set_all, from_py_object)]
#[derive(Clone, Default)]
pub struct ParameterDocument {
    component_ids: Vec<String>,
    site_ids: Vec<String>,
    site_component: Vec<i32>,
    site_multiplicity: Vec<i32>,
    base_choice: String,
    association_choice: String,
    electrolyte_choice: String,
    ionic_dispersion_choice: String,
    permittivity_choice: String,
    polar_choice: String,
    association_volume_scale: Option<String>,
    dipole_chain_policy: Option<String>,
    entries: Vec<ParameterEntry>,
}
#[pymethods]
impl ParameterDocument {
    #[new]
    #[pyo3(signature=(source=None))]
    fn new(source: Option<Self>) -> Self {
        source.unwrap_or_default()
    }
}
macro_rules! convert {
    ($a:ident,$b:ident,[$($field:ident),*],[$($list:ident),*])=>{
        impl From<$a> for s::$b{
            fn from(v:$a)->Self {Self{$($field:v.$field,)*$($list:v.$list.into_iter().map(Into::into).collect(),)*}}
        }
        impl From<s::$b> for $a{
            fn from(v:s::$b)->Self {Self{$($field:v.$field,)*$($list:v.$list.into_iter().map(Into::into).collect(),)*}}
        }
    }
}
convert!(
    ParameterEntry,
    ParameterEntry,
    [identity, field, index, magnitude, unit],
    []
);
convert!(
    ParameterDocument,
    ParameterDocument,
    [
        component_ids,
        site_ids,
        site_component,
        site_multiplicity,
        base_choice,
        association_choice,
        electrolyte_choice,
        ionic_dispersion_choice,
        permittivity_choice,
        polar_choice,
        association_volume_scale,
        dipole_chain_policy
    ],
    [entries]
);

#[pyclass(module = "epcsaft._core")]
pub struct Parameters(pub epcsaft_core::Parameters);
#[pymethods]
impl Parameters {
    #[getter]
    fn component_count(&self) -> usize {
        self.0.component_count()
    }
    #[getter]
    fn site_count(&self) -> usize {
        self.0.site_count()
    }
    #[getter]
    fn ideal_gas(&self) -> bool {
        self.0.fixed.ideal_gas
    }
    #[getter]
    fn molar_masses(&self) -> Vec<f64> {
        self.0.fixed.molar_mass_kg_per_mol.clone()
    }
    #[getter]
    fn charge_number(&self) -> Vec<i32> {
        self.0.fixed.charge_number.clone()
    }
    #[getter]
    fn sigma_term_amplitude_identities(&self) -> Vec<String> {
        self.0.fixed.sigma_term_amplitude_identity.clone()
    }
    #[getter]
    fn permittivity_term_coefficient_identities(&self) -> Vec<String> {
        self.0.fixed.permittivity_term_coefficient_identity.clone()
    }
    #[getter]
    fn temperature_law_coefficient_identities(&self) -> Vec<String> {
        self.0.fixed.temperature_law_coefficient_identity.clone()
    }
}
#[pyfunction]
fn build_parameters(document: ParameterDocument) -> PyResult<Parameters> {
    let source = document.into();
    diagnostics::scope("build_parameters", || {
        s::build_parameters(&source).map_err(|mut err| {
            // Add the offending source field to generic native index and
            // magnitude errors without changing the native admission decision.
            if let epcsaft_core::Failure::Declaration(message, None) = &mut err {
                let entries = &source.entries;
                if message == "invalid parameter magnitude"
                    && let Some(v) = entries.iter().find(|v| !v.magnitude.is_finite())
                {
                    message.push_str(&format!(" for {}", v.field));
                } else if message == "invalid parameter index"
                    && entries.iter().any(|v| {
                        v.field == "temperature_law_coefficient"
                            && v.index
                                .last()
                                .is_some_and(|&power| i32::try_from(power).is_err())
                    })
                {
                    *message = "invalid temperature law term: power outside integer range".into();
                }
            }
            err
        })
    })
    .map(Parameters)
}
#[pyfunction]
fn fitted_document(start: ParameterDocument, fitted: &Parameters) -> PyResult<ParameterDocument> {
    s::fitted_document(&start.into(), &fitted.0)
        .map(Into::into)
        .map_err(errors::native)
}

impl NativeEnum for Family {
    const CLASS: &'static str = "ParameterFamily";
    fn parse(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|v| format!("{v:?}") == name)
    }
}
impl View for Family {
    fn view(&self, py: Python<'_>) -> Output {
        member(py, "ParameterFamily", &format!("{self:?}"))
    }
}
#[pyclass(module = "epcsaft._core", from_py_object)]
#[derive(Clone)]
pub struct ActiveParameter(pub props::ActiveParameter);
#[pymethods]
impl ActiveParameter {
    #[new]
    fn new(family: Arg<Family>, indices: Vec<usize>) -> Self {
        Self(props::ActiveParameter {
            family: family.0,
            indices,
        })
    }
    #[getter]
    fn family(&self, py: Python<'_>) -> Output {
        self.0.family.view(py)
    }
    #[setter]
    fn set_family(&mut self, value: Arg<Family>) {
        self.0.family = value.0;
    }
    #[getter]
    fn indices(&self) -> Vec<usize> {
        self.0.indices.clone()
    }
    #[setter]
    fn set_indices(&mut self, value: Vec<usize>) {
        self.0.indices = value;
    }
}

named!(
    props::CaloricBasis,
    "CaloricBasis",
    Declared,
    Formation,
    NonFormation
);
named!(
    props::CaloricQuantity,
    "CaloricQuantity",
    Enthalpy,
    Entropy,
    Gibbs
);
macro_rules! thermal_form{
    ($name:ident,$coeff:ty,$($key:ident),*)=>{
        #[pyclass(module="epcsaft._core",get_all,set_all,from_py_object)]
        #[derive(Clone)]
        struct $name {coefficients:$coeff,$($key:f64),*}
        #[pymethods]
        impl $name{#[new]fn new(coefficients:$coeff,$($key:f64),*)->Self{ Self{coefficients,$($key),*} }}
    }
}
thermal_form!(
    IdealPolynomial,
    Vec<f64>,
    reference_temperature,
    reference_enthalpy,
    reference_entropy
);
thermal_form!(IdealShomate, [f64; 8], formation_enthalpy);
thermal_form!(IdealNASA7, [f64; 7],);
thermal_form!(IdealNASA9, [f64; 9],);
thermal_form!(
    IdealDIPPR107,
    [f64; 5],
    reference_temperature,
    reference_enthalpy,
    reference_entropy
);
thermal_form!(
    IdealOscillatorSum,
    Vec<f64>,
    reference_temperature,
    reference_enthalpy,
    reference_entropy
);
thermal_form!(
    IdealScaledPolynomial,
    [f64; 7],
    reference_temperature,
    reference_enthalpy,
    reference_entropy
);

use props::ideal::{self, Anchor, Correlation, Form, Interval};

fn native_form(value: &Bound<'_, PyAny>) -> PyResult<Form> {
    macro_rules! anchored {
        ($class:ty,$variant:ident) => {
            if let Ok(v) = value.extract::<$class>() {
                return Ok(Form::$variant(
                    v.coefficients,
                    Anchor {
                        t: v.reference_temperature,
                        h: v.reference_enthalpy,
                        s: v.reference_entropy,
                    },
                ));
            }
        };
    }
    anchored!(IdealPolynomial, Polynomial);
    anchored!(IdealDIPPR107, HyperbolicFive);
    anchored!(IdealOscillatorSum, OscillatorSum);
    anchored!(IdealScaledPolynomial, ScaledPolynomial);
    if let Ok(v) = value.extract::<IdealShomate>() {
        return Ok(Form::ScaledTemperatureEight(
            v.coefficients,
            v.formation_enthalpy,
        ));
    }
    if let Ok(v) = value.extract::<IdealNASA7>() {
        return Ok(Form::DimensionlessSeven(v.coefficients));
    }
    if let Ok(v) = value.extract::<IdealNASA9>() {
        return Ok(Form::DimensionlessNine(v.coefficients));
    }
    Err(pyo3::exceptions::PyTypeError::new_err(
        "expected an ideal correlation form",
    ))
}
impl View for Form {
    fn view(&self, py: Python<'_>) -> Output {
        match self {
            Form::Polynomial(a, r) => {
                IdealPolynomial::new(a.clone(), r.t, r.h, r.s).into_py_any(py)
            }
            Form::ScaledTemperatureEight(a, h) => IdealShomate::new(*a, *h).into_py_any(py),
            Form::DimensionlessSeven(a) => IdealNASA7::new(*a).into_py_any(py),
            Form::DimensionlessNine(a) => IdealNASA9::new(*a).into_py_any(py),
            Form::HyperbolicFive(a, r) => IdealDIPPR107::new(*a, r.t, r.h, r.s).into_py_any(py),
            Form::OscillatorSum(a, r) => {
                IdealOscillatorSum::new(a.clone(), r.t, r.h, r.s).into_py_any(py)
            }
            Form::ScaledPolynomial(a, r) => {
                IdealScaledPolynomial::new(*a, r.t, r.h, r.s).into_py_any(py)
            }
        }
    }
}
#[pyclass(module = "epcsaft._core", from_py_object)]
#[derive(Clone)]
struct IdealCorrelation(Correlation);
#[pymethods]
impl IdealCorrelation {
    #[new]
    fn new(form: &Bound<'_, PyAny>, source_pressure: f64) -> PyResult<Self> {
        Ok(Self(Correlation {
            form: native_form(form)?,
            source_pressure,
        }))
    }
    #[getter]
    fn form(&self, py: Python<'_>) -> Output {
        self.0.form.view(py)
    }
    #[setter]
    fn set_form(&mut self, value: &Bound<'_, PyAny>) -> PyResult<()> {
        self.0.form = native_form(value)?;
        Ok(())
    }
    #[getter]
    fn source_pressure(&self) -> f64 {
        self.0.source_pressure
    }
    #[setter]
    fn set_source_pressure(&mut self, v: f64) {
        self.0.source_pressure = v;
    }
}
#[pyclass(module = "epcsaft._core", get_all, set_all, from_py_object)]
#[derive(Clone)]
pub struct IdealInterval {
    lower: f64,
    upper: f64,
    lower_inclusive: bool,
    upper_inclusive: bool,
    correlation: IdealCorrelation,
}
#[pymethods]
impl IdealInterval {
    #[new]
    fn new(
        lower: f64,
        upper: f64,
        lower_inclusive: bool,
        upper_inclusive: bool,
        correlation: IdealCorrelation,
    ) -> Self {
        Self {
            lower,
            upper,
            lower_inclusive,
            upper_inclusive,
            correlation,
        }
    }
}
impl From<&IdealInterval> for Interval {
    fn from(i: &IdealInterval) -> Self {
        Self {
            lower: i.lower,
            upper: i.upper,
            lower_inclusive: i.lower_inclusive,
            upper_inclusive: i.upper_inclusive,
            correlation: i.correlation.0.clone(),
        }
    }
}
impl From<&Interval> for IdealInterval {
    fn from(i: &Interval) -> Self {
        Self::new(
            i.lower,
            i.upper,
            i.lower_inclusive,
            i.upper_inclusive,
            IdealCorrelation(i.correlation.clone()),
        )
    }
}
#[pyclass(module = "epcsaft._core", from_py_object)]
#[derive(Clone)]
struct FormationReference(props::FormationReference);
#[pymethods]
impl FormationReference {
    #[new]
    #[pyo3(signature=(enthalpy_basis,entropy_basis,reference_state,reference_temperature,enthalpy_offset=None,entropy_offset=None))]
    fn new(
        enthalpy_basis: Arg<props::CaloricBasis>,
        entropy_basis: Arg<props::CaloricBasis>,
        reference_state: String,
        reference_temperature: f64,
        enthalpy_offset: Option<f64>,
        entropy_offset: Option<f64>,
    ) -> Self {
        Self(props::FormationReference {
            enthalpy_basis: enthalpy_basis.0,
            entropy_basis: entropy_basis.0,
            reference_state,
            reference_temperature,
            enthalpy_offset,
            entropy_offset,
        })
    }
    #[getter]
    fn enthalpy_basis(&self, py: Python<'_>) -> Output {
        self.0.enthalpy_basis.view(py)
    }
    #[getter]
    fn entropy_basis(&self, py: Python<'_>) -> Output {
        self.0.entropy_basis.view(py)
    }
    #[getter]
    fn reference_state(&self) -> &str {
        &self.0.reference_state
    }
    #[getter]
    fn reference_temperature(&self) -> f64 {
        self.0.reference_temperature
    }
    #[getter]
    fn enthalpy_offset(&self) -> Option<f64> {
        self.0.enthalpy_offset
    }
    #[getter]
    fn entropy_offset(&self) -> Option<f64> {
        self.0.entropy_offset
    }
}
#[pyclass(module = "epcsaft._core", get_all, set_all)]
pub struct ThermochemistryRecord {
    standard_pressure: f64,
    component_intervals: Vec<Vec<IdealInterval>>,
    formation_references: Vec<Option<FormationReference>>,
}
#[pymethods]
impl ThermochemistryRecord {
    #[new]
    #[pyo3(signature=(standard_pressure,component_intervals,formation_references=Vec::new()))]
    fn new(
        standard_pressure: f64,
        component_intervals: Vec<Vec<IdealInterval>>,
        formation_references: Vec<Option<FormationReference>>,
    ) -> Self {
        Self {
            standard_pressure,
            component_intervals,
            formation_references,
        }
    }
}
impl ThermochemistryRecord {
    pub fn from_native(v: &props::ThermochemistryRecord) -> Self {
        Self {
            standard_pressure: v.standard_pressure,
            component_intervals: v
                .component_intervals
                .iter()
                .map(|list| list.iter().map(Into::into).collect())
                .collect(),
            formation_references: v
                .formation_references
                .iter()
                .map(|f| f.clone().map(FormationReference))
                .collect(),
        }
    }
    pub fn native(&self) -> props::ThermochemistryRecord {
        props::ThermochemistryRecord {
            standard_pressure: self.standard_pressure,
            component_intervals: self
                .component_intervals
                .iter()
                .map(|list| list.iter().map(Into::into).collect())
                .collect(),
            formation_references: self
                .formation_references
                .iter()
                .map(|f| f.as_ref().map(|v| v.0.clone()))
                .collect(),
        }
    }
}
#[pyfunction]
fn validate_thermochemistry(
    record: &ThermochemistryRecord,
    component_count: usize,
) -> PyResult<()> {
    let r = record.native();
    if !r.standard_pressure.is_finite()
        || r.standard_pressure <= 0.
        || r.component_intervals.len() != component_count
        || (!r.formation_references.is_empty() && r.formation_references.len() != component_count)
    {
        return Err(ParameterError::new_err(
            "thermochemistry standard pressure or component order",
        ));
    }
    for f in r.formation_references.iter().flatten() {
        if f.reference_state.is_empty()
            || !f.reference_temperature.is_finite()
            || f.reference_temperature <= 0.
        {
            return Err(ParameterError::new_err(
                "formation reference state or temperature",
            ));
        }
        for (v, b) in [
            (f.enthalpy_offset, f.enthalpy_basis),
            (f.entropy_offset, f.entropy_basis),
        ] {
            if v.is_some_and(|a| !a.is_finite() || b == props::CaloricBasis::Declared) {
                return Err(ParameterError::new_err("invalid formation offset"));
            }
        }
    }
    diagnostics::scope("validate_thermochemistry", || {
        for list in &r.component_intervals {
            if !list.is_empty() {
                ideal::validate_intervals(list)?;
            }
        }
        Ok(())
    })
}
#[pyfunction]
fn prepare_thermochemistry(
    record: &ThermochemistryRecord,
    source_gas_constant: f64,
) -> PyResult<ThermochemistryRecord> {
    let v =
        s::prepare_thermochemistry(record.native(), source_gas_constant).map_err(errors::native)?;
    Ok(ThermochemistryRecord::from_native(&v))
}
#[pyfunction]
fn reaction_thermochemistry_density(
    py: Python<'_>,
    record: &ThermochemistryRecord,
    stoichiometry: Vec<f64>,
    temperature: f64,
) -> Output {
    props::reaction_thermochemistry_density(&record.native(), &stoichiometry, temperature)
        .map_err(errors::native)?
        .view(py)
}
record!(
    ReactionThermochemistry,
    props::ReactionThermochemistry,
    [
        gibbs,
        enthalpy,
        heat_capacity,
        pressure_gibbs,
        ln_k_pressure,
        ln_k_density,
        k_pressure,
        k_density,
        gibbs_derivatives,
        status,
        cause
    ]
);
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add(
        "GAS_CONSTANT_J_PER_MOL_K",
        epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K,
    )?;
    enumeration(
        m,
        "ParameterFamily",
        &Family::ALL.map(|v| format!("{v:?}")).join(" "),
    )?;
    enumeration(m, "DipoleChainPolicy", "CapMixedAtTwo RequireAtMostTwo")?;
    enumeration(
        m,
        "PolarFamily",
        "None_ DipoleDipole QuadrupoleQuadrupole DipoleQuadrupole",
    )?;
    enumeration(m, "CaloricBasis", "Declared Formation NonFormation")?;
    enumeration(m, "CaloricQuantity", "Enthalpy Entropy Gibbs")?;
    classes!(
        m,
        ParameterEntry,
        ParameterDocument,
        Parameters,
        ActiveParameter,
        IdealPolynomial,
        IdealShomate,
        IdealNASA7,
        IdealNASA9,
        IdealDIPPR107,
        IdealOscillatorSum,
        IdealScaledPolynomial,
        IdealCorrelation,
        IdealInterval,
        FormationReference,
        ThermochemistryRecord,
        ReactionThermochemistry
    );
    functions!(
        m,
        build_parameters,
        fitted_document,
        validate_thermochemistry,
        prepare_thermochemistry,
        reaction_thermochemistry_density
    );
    Ok(())
}
