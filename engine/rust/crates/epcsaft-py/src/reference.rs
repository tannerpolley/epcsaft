//! Reference states retain their native owner identity across calls.
use super::*;
use actions::PressureActionDirection;
use errors::{ParameterError, native};
use model::HelmholtzModel as Model;
use props::actions::PropertyActionStatus as Status;
use props::{density::DensityBranch as Branch, reference as r};
use r::Formula;

fn availability(value: Option<f64>) -> Status {
    match value {
        Some(v) if v.is_finite() => Status::Available,
        Some(_) => Status::Nonfinite,
        None => Status::CentralPropertyUnavailable,
    }
}

fn osmotic_value(py: Python<'_>, value: Option<f64>) -> Output {
    match value {
        Some(v) => v.view(py),
        None => epcsaft_core::convergence::Stop::ConvergedToFloor.view(py),
    }
}

use records::{NeutralReferenceDeclaration, ReactionReference};

named!(
    r::MixingStatus,
    "MixingStatus",
    Available,
    Absent,
    MissingBranch,
    ChargedSpecies,
    BranchUnavailable,
    DensityUnavailable,
    PropertyUnavailable,
    UnstableReference
);
named!(
    r::SechenovStatus,
    "SechenovStatus",
    Available,
    Unresolved,
    Nonfinite,
    EndpointUnavailable
);
named!(
    r::OsmoticPressureStatus,
    "OsmoticPressureStatus",
    Available,
    ConstantVolumeOnly,
    PressureLimit,
    NoCrossing,
    Unresolved
);
record!(ReferenceState,r::ReferenceState,[temperature,pressure,composition,root,residual_enthalpy]
    #[getter]fn molar_density(&self)->f64{self.0.density()}
    #[getter]fn log_fugacity_coefficient(&self)->Vec<Option<f64>>{self.0.log_phi.clone()}
    #[getter]fn density_pressure_closure(&self,py:Python<'_>)->Output{self.0.root.pressure_closure.view(py)}
    #[getter]fn density_convergence(&self,py:Python<'_>)->Output{self.0.root.convergence.view(py)}
);
record!(
    MixingReference,
    r::MixingReference,
    [requested, status, cause, state, sibling, log_phi_gap]
);
#[pyclass(module = "epcsaft._core", get_all)]
struct MixingValue {
    quantity: Object,
    status: Object,
    value: Option<f64>,
}
#[pyclass(module = "epcsaft._core", dict, get_all)]
struct MixingProperties {
    mixture: Object,
    pure: Object,
    results: Object,
}
#[pymethods]
impl MixingProperties {
    #[getter]
    fn domain_violations(slf: &Bound<'_, Self>) -> Output {
        domains::violations(slf.as_any())
    }
}
#[pyfunction]
fn pure_reference(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    component_index: usize,
    branch: Arg<Branch>,
) -> Output {
    model
        .inner
        .pure_reference(temperature, pressure, component_index, branch.0)
        .map_err(native)?
        .view(py)
}
#[pyfunction]
fn mixing_properties(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    composition: Vec<f64>,
    branch: Arg<Branch>,
    pure_branches: Vec<Arg<Branch>>,
    quantities: Vec<Object>,
) -> Output {
    let v = model
        .inner
        .mixing_properties(
            temperature,
            pressure,
            &composition,
            branch.0,
            &values(pure_branches),
        )
        .map_err(native)?;
    model.point(
        py,
        mixing_view(py, &v, quantities)?,
        &composition,
        temperature,
        Some(pressure),
    )
}
pub(crate) fn mixing_view(
    py: Python<'_>,
    v: &r::MixingProperties,
    quantities: Vec<Object>,
) -> Output {
    let mut rows = vec![];
    for quantity in quantities {
        if !quantity
            .bind(py)
            .is_instance(&py.import("epcsaft._core")?.getattr("MixingQuantity")?)?
        {
            return Err(ParameterError::new_err("expected MixingQuantity"));
        }
        let value = match quantity
            .getattr(py, "name")?
            .extract::<String>(py)?
            .as_str()
        {
            "ExcessGibbs" => v.excess_gibbs,
            "ExcessEntropy" => v.excess_entropy,
            "ExcessEnthalpy" => v.excess_enthalpy,
            "ExcessVolume" => v.excess_volume,
            "ExcessIsobaricHeatCapacity" => v.excess_isobaric_heat_capacity,
            "MixingGibbs" => v.mixing_gibbs,
            "MixingEntropy" => v.mixing_entropy,
            "MixingEnthalpy" => v.mixing_enthalpy,
            "MixingVolume" => v.mixing_volume,
            _ => return Err(ParameterError::new_err("unknown mixing quantity")),
        };
        let status = if value.is_some() {
            r::MixingStatus::Available
        } else if v.mixture.status != r::MixingStatus::Available {
            v.mixture.status
        } else {
            r::MixingStatus::PropertyUnavailable
        };
        rows.push(MixingValue {
            quantity,
            status: status.view(py)?,
            value,
        });
    }
    let result = MixingProperties {
        mixture: v.mixture.view(py)?,
        pure: v.pure.view(py)?,
        results: rows.into_py_any(py)?,
    };
    result.into_py_any(py)
}
record!(
    ReferenceDerivative,
    r::ReferenceDerivative,
    [temperature_order, pressure_order, parameters, value, status]
);
record!(
    ReactionDiagnostic,
    r::ReactionDiagnostic,
    [reference_pressure_pa, derivatives, species, log_scale]
);
record!(
    ReferenceTaylor,
    r::ReferenceTaylor,
    [volume, contraction, status]
);
#[pyclass(module = "epcsaft._core", get_all)]
pub struct SpeciesActivities {
    pub standard_molality_mol_per_kg: f64,
    pub solvent_index: usize,
    pub log_activities: Vec<Option<f64>>,
    pub activities: Vec<Option<f64>>,
    pub causes: Vec<&'static str>,
}
#[pyfunction]
fn reaction_references(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    declaration: &NeutralReferenceDeclaration,
    rows: Vec<(Vec<f64>, ReactionReference)>,
    order: usize,
) -> Output {
    let rows: Vec<_> = rows
        .into_iter()
        .map(|(stoichiometry, v)| r::ReactionReference {
            stoichiometry,
            reference_pressure_pa: v.reference_pressure_pa,
            source_basis: v.basis,
        })
        .collect();
    model
        .inner
        .reaction_references(temperature, pressure, &declaration.native()?, &rows, order)
        .map_err(native)?
        .view(py)
}
#[pyfunction]
fn reference_taylor(
    py: Python<'_>,
    model: &Model,
    state: &ReferenceState,
    weights: Vec<f64>,
    direction: PressureActionDirection,
    order: usize,
) -> Output {
    model
        .inner
        .reference_taylor(&state.0, &weights, &direction.0, order)
        .map_err(native)?
        .view(py)
}
#[pyfunction]
fn species_activities(
    py: Python<'_>,
    model: &Model,
    state: &ReferenceState,
    references: Vec<Option<f64>>,
    declaration: &NeutralReferenceDeclaration,
    basis: Arg<r::ReferenceSourceBasis>,
) -> Output {
    let declaration = declaration.native()?;
    let result = model
        .inner
        .species_activities(&state.0, &references, &declaration, basis.0)
        .map_err(native)?;
    let causes = references
        .iter()
        .enumerate()
        .map(|(i, reference)| {
            if reference.is_none() {
                "species reference unavailable"
            } else if result.log_activities[i].is_none() {
                "nonfinite log activity"
            } else if result.activities[i].is_none() {
                "activity exponentiation overflow or underflow"
            } else {
                ""
            }
        })
        .collect();
    SpeciesActivities {
        standard_molality_mol_per_kg: declaration.standard_molality_mol_per_kg,
        solvent_index: declaration.solvent_index,
        log_activities: result.log_activities,
        activities: result.activities,
        causes,
    }
    .into_py_any(py)
}

#[derive(Clone)]
struct WithReference<T> {
    result: T,
    options: epcsaft_core::numerical_policy::SolverOptions,
    solvent_fractions: Vec<f64>,
}
impl<T> std::ops::Deref for WithReference<T> {
    type Target = T;
    fn deref(&self) -> &T {
        &self.result
    }
}
impl<T> WithReference<T> {
    fn new(model: &Model, result: T, solvent: &[f64]) -> Self {
        Self {
            result,
            options: model.inner.solver_options().clone(),
            solvent_fractions: solvent.to_vec(),
        }
    }
}
domain_record!(InfiniteDilutionReference,WithReference<r::InfiniteDilutionReference>,[solvent_state]
    #[getter]fn parameter_derivative(&self,py:Python<'_>)->Output{
        let column=|action|props::actions::ResidualEnergyAction{action,status:availability(action)};
        self.0.parameter_derivative.iter().map(|[a,b]|(column(*a),column(*b))).collect::<Vec<_>>().view(py)
    }
    #[getter]fn diagnostics(&self)->Vec<actions::PropertyActionDiagnostics>{
        vec![actions::PropertyActionDiagnostics(Some(self.0.solvent_state.root.clone()))]
    }
    #[getter]fn solver_options(&self,py:Python<'_>)->Output{self.0.options.view(py)}
    // The native limit is analytic. It has no finite terminal molality or sequence error.
    #[getter]fn molality(&self)->f64{0.}
    #[getter]fn convergence_error(&self)->Option<f64>{None}
    #[getter]fn pure_solvent_state(&self,py:Python<'_>)->Output{
        if self.pure_solvent_log_fugacity().is_some(){self.0.solvent_state.view(py)}else{Ok(py.None())}
    }
    #[getter]fn solvent_status(&self,py:Python<'_>)->Output{props::PropertyActionStatus::Available.view(py)}
    #[getter]fn solvent_cause(&self)->&'static str{""}
    #[getter]fn log_fugacity(&self)->Option<(f64,f64)>{self.0.log_fugacity.map(Into::into)}
    #[getter]fn pure_solvent_log_fugacity(&self)->Option<f64>{
        let s=&self.0.solvent_state;
        s.composition.iter().position(|&x|x==1.).and_then(|i|s.log_phi[i])
    }
    #[getter]fn solvent_convergence(&self,py:Python<'_>)->Output{self.0.solvent_state.root.convergence.view(py)}
);
// Retain the inputs for native state and pure-reference projections requested lazily.
#[derive(Clone)]
struct AtPressure<T> {
    model: Arc<props::HelmholtzModel>,
    temperature: f64,
    pressure: f64,
    composition: Arc<[f64]>,
    value: T,
}
impl<T> std::ops::Deref for AtPressure<T> {
    type Target = T;
    fn deref(&self) -> &T {
        &self.value
    }
}
domain_record!(SolventActivity,AtPressure<r::SolventActivity>,[solvent_activity,solvent_activity_parameter_derivative,osmotic_parameter_derivative]
    #[getter]fn status(&self,py:Python<'_>)->Output{availability(Some(self.0.solvent_activity)).view(py)}
    #[getter]fn cause(&self)->String{cause(availability(Some(self.0.solvent_activity)))}
    #[getter]fn osmotic_coefficient(&self,py:Python<'_>)->Output{osmotic_value(py,self.0.osmotic_coefficient)}
    #[getter]fn mole_fraction_osmotic_coefficient(&self,py:Python<'_>)->Output{osmotic_value(py,self.0.mole_fraction_osmotic_coefficient)}
    #[getter]fn osmotic_cause(&self)->&'static str{
        if self.0.osmotic_coefficient.is_some(){""}
        else if self.0.composition.iter().filter(|&&v|v>0.).count()==1{"OsmoticUndefinedPureSolvent"}
        else{"OsmoticMolalityFloor"}
    }
    #[getter]fn parameter_status(&self,py:Python<'_>)->Output{
        self.0.solvent_activity_parameter_derivative.iter().copied().map(availability).collect::<Vec<_>>().view(py)
    }
    #[getter]fn parameter_cause(&self)->Vec<String>{
        self.0.solvent_activity_parameter_derivative.iter().map(|&v|cause(availability(v))).collect()
    }
    #[getter]fn state(&self,py:Python<'_>)->Output{
        let q=&self.0;
        q.model.state_at_pressure(q.temperature,q.pressure,&q.composition,Branch::Liquid,None,false,false,props::PartialHeatCapacities::Omit)
            .map_err(errors::density)?.view(py)
    }
);
domain_record!(ElectrolyteActivity,WithReference<r::ElectrolyteActivity>,[mean_ionic_mole_fraction_scale,mean_ionic_log_molality_scale,mean_ionic_molality_scale,mean_ionic_molarity_scale,ionic_strength_mol_per_kg,ionic_strength_mol_per_m3,solute_molalities,solute_molarities]
    #[getter]fn mean_ionic_parameter_derivative(&self,py:Python<'_>)->Output{
        self.0.mean_ionic_parameter_derivative.iter().map(|&action|
            props::actions::ResidualEnergyAction{action,status:availability(action)}
        ).collect::<Vec<_>>().view(py)
    }
    #[getter]fn solver_options(&self,py:Python<'_>)->Output{self.0.options.view(py)}
    #[getter]fn reference_solvent_fractions(&self)->Vec<f64>{self.0.solvent_fractions.clone()}
    #[getter]fn single_ion(&self)->(f64,f64){self.0.single_ion.into()}
    #[getter]fn osmotic_coefficient(&self,py:Python<'_>)->Output{
        self.0.solvent.as_ref().map_or_else(||Ok(py.None()),|v|osmotic_value(py,v.osmotic_coefficient))
    }
    fn __repr__(slf:&Bound<'_,Self>)->PyResult<String>{describe(slf.as_any(),"ElectrolyteActivity",&["mean_ionic_molality_scale","osmotic_coefficient","single_ion"])}
);
record!(
    ElectrolyteInputAction,
    r::ElectrolyteInputAction,
    [mean_ionic, osmotic, reference_column]
);
record!(
    HenryParameterColumn,
    r::HenryParameter,
    [log_henry, henry_constant_px, log_gamma_infinity]
    #[getter]fn insertion_status(&self,py:Python<'_>)->Output{availability(self.0.log_henry).view(py)}
    #[getter]fn pure_status(&self,py:Python<'_>)->Output{availability(self.0.log_gamma_infinity).view(py)}
);
fn neutral_status(py: Python<'_>, status: Status) -> Output {
    let name = match status {
        Status::Available => "Available",
        Status::IonicInsertion => "NonNeutralDeclaration",
        Status::DensityUnavailable => "DensityUnavailable",
        Status::Nonfinite => "Nonfinite",
        _ => return Err(errors::EosError::new_err("unmapped native Henry status")),
    };
    member(py, "NeutralReferenceStatus", name)
}
domain_record!(HenryConstant,AtPressure<r::HenryConstant>,[component_index,raw_log_reference,henry_constant_px,log_gamma_infinity,gamma_infinity,parameter_columns]
    #[getter]fn status(&self,py:Python<'_>)->Output{neutral_status(py,self.0.status)}
    #[getter]fn message(&self)->String{cause(self.0.status)}
    #[getter]fn pure_liquid(&self,py:Python<'_>)->Output{
        let q=&self.0;
        q.model.pure_reference(q.temperature,q.pressure,q.component_index,Branch::Liquid).map_err(native)?.view(py)
    }
);
#[pyclass(module = "epcsaft._core")]
struct SechenovEndpoint {
    #[pyo3(get)]
    molality: f64,
    #[pyo3(get)]
    log_henry_pm: Option<f64>,
    outcome: Status,
}
#[pymethods]
impl SechenovEndpoint {
    #[getter]
    fn status(&self, py: Python<'_>) -> Output {
        neutral_status(py, self.outcome)
    }
    #[getter]
    fn message(&self) -> String {
        cause(self.outcome)
    }
}
#[pyclass(module = "epcsaft._core", dict)]
struct SechenovSecant(r::SechenovSecant, f64, Status, Status);
#[pymethods]
impl SechenovSecant {
    #[getter]
    fn domain_violations(slf: &Bound<'_, Self>) -> Output {
        domains::violations(slf.as_any())
    }
    #[getter]
    fn component_index(&self) -> usize {
        self.0.component_index
    }
    #[getter]
    fn status(&self, py: Python<'_>) -> Output {
        self.0.status.view(py)
    }
    #[getter]
    fn salt_free(&self) -> SechenovEndpoint {
        SechenovEndpoint {
            molality: 0.,
            log_henry_pm: self.0.salt_free_log_henry_pm,
            outcome: self.2,
        }
    }
    #[getter]
    fn brine(&self) -> SechenovEndpoint {
        SechenovEndpoint {
            molality: self.1,
            log_henry_pm: self.0.brine_log_henry_pm,
            outcome: self.3,
        }
    }
    #[getter]
    fn candidate(&self) -> Option<f64> {
        self.0.candidate
    }
    #[getter]
    fn uncertainty(&self) -> Option<f64> {
        self.0.uncertainty
    }
    #[getter]
    fn coefficient(&self) -> Option<f64> {
        self.0
            .candidate
            .filter(|_| self.0.status == r::SechenovStatus::Available)
    }
}
record!(
    OsmoticEndpoint,
    r::OsmoticEndpoint,
    [
        pure,
        osmotic_pressure_pa,
        residual_j_per_mol,
        projected_error_pa,
        pressure_tolerance_pa
    ]
);
domain_record!(OsmoticPressure,r::OsmoticPressure,[status,cause,solution,pure_at_solution_pressure,lower,upper,osmotic_pressure_constant_volume,chemical_tolerance_j_per_mol,trial_pressure_pa]
    #[getter]fn candidate(&self,py:Python<'_>)->Output{self.0.candidate().cloned().view(py)}
    #[getter]fn value(&self)->Option<f64>{self.0.value()}
);
fn cause(status: props::actions::PropertyActionStatus) -> String {
    if status == props::actions::PropertyActionStatus::Available {
        String::new()
    } else {
        format!("{status:?}")
    }
}
record!(ApparentValue,r::ApparentValue,[status,value,subtraction_error]
    #[getter]fn cause(&self)->String{cause(self.0.status)}
);
domain_record!(
    ApparentProperties,
    r::ApparentProperties,
    [
        background,
        solution,
        diluted,
        volume,
        isobaric_heat_capacity,
        enthalpy,
        enthalpy_limit,
        relative_enthalpy,
        dilution_enthalpy
    ]
);
domain_record!(AqueousPH,r::AqueousPH,[ph]
    #[getter]fn status(&self,py:Python<'_>)->Output{availability(self.0.ph).view(py)}
    #[getter]fn cause(&self)->&'static str{if self.0.hydrogen_activity==0. {"zero hydrogen activity"} else {""}}
    #[getter]fn activity(&self)->f64{self.0.hydrogen_activity}
);
#[pyfunction]
fn solvent_reference(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    solvent_fractions: Vec<f64>,
) -> Output {
    let v = model
        .inner
        .solvent_reference(temperature, pressure, &solvent_fractions)
        .map_err(native)?;
    model.point(
        py,
        WithReference::new(model, v, &solvent_fractions).view(py)?,
        &solvent_fractions,
        temperature,
        Some(pressure),
    )
}
#[pyfunction]
fn infinite_dilution_reference(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    solvent_fractions: Vec<f64>,
    ion_indices: [usize; 2],
    stoichiometry: [i32; 2],
) -> Output {
    let v = model
        .inner
        .infinite_dilution_reference(
            temperature,
            pressure,
            &solvent_fractions,
            Formula {
                ions: ion_indices,
                stoichiometry,
            },
        )
        .map_err(native)?;
    model.point(
        py,
        WithReference::new(model, v, &solvent_fractions).view(py)?,
        &solvent_fractions,
        temperature,
        Some(pressure),
    )
}
#[pyfunction]
fn solvent_activity(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    composition: Vec<f64>,
    reference: &InfiniteDilutionReference,
) -> Output {
    let v = model
        .inner
        .solvent_activity(temperature, pressure, &composition, &reference.0)
        .map_err(native)?;
    let v = AtPressure {
        model: Arc::clone(&model.inner),
        temperature,
        pressure,
        composition: Arc::from(composition.as_slice()),
        value: v,
    };
    model.point(py, v.view(py)?, &composition, temperature, Some(pressure))
}
#[pyfunction(signature=(model,temperature,pressure,solvent_fractions,ion_indices,stoichiometry,molality,reference,solute_molalities=None))]
fn electrolyte_activity(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    solvent_fractions: Vec<f64>,
    ion_indices: [usize; 2],
    stoichiometry: [i32; 2],
    molality: f64,
    reference: &InfiniteDilutionReference,
    solute_molalities: Option<Vec<f64>>,
) -> Output {
    if !reference
        .0
        .formula
        .is_some_and(|f| f.ions == ion_indices && f.stoichiometry == stoichiometry)
    {
        return Err(ParameterError::new_err("ionic reference formula mismatch"));
    }
    let v = match solute_molalities {
        None => model.inner.electrolyte_activity(
            temperature,
            pressure,
            &solvent_fractions,
            molality,
            &reference.0,
        ),
        Some(m) => model.inner.electrolyte_activity_with_molalities(
            temperature,
            pressure,
            &solvent_fractions,
            molality,
            &reference.0,
            &m,
        ),
    }
    .map_err(native)?;
    let v = WithReference::new(model, v, &solvent_fractions);
    model.point(
        py,
        v.view(py)?,
        &v.state.composition,
        temperature,
        Some(pressure),
    )
}
#[pyfunction]
fn electrolyte_input_action(
    py: Python<'_>,
    model: &Model,
    reference: &InfiniteDilutionReference,
    activity: &ElectrolyteActivity,
    molality: f64,
    temperature_direction: f64,
    pressure_direction: f64,
    molality_direction: f64,
) -> Output {
    let d = r::ElectrolyteInputDirection {
        temperature: temperature_direction,
        pressure: pressure_direction,
        molality: molality_direction,
    };
    model
        .inner
        .electrolyte_input_action(&reference.0, &activity.0, molality, d)
        .map_err(native)?
        .view(py)
}
fn probes(
    model: &Model,
    temperature: f64,
    pressure: f64,
    composition: &[f64],
    rows: Vec<r::HenryConstant>,
) -> Vec<AtPressure<r::HenryConstant>> {
    let composition: Arc<[f64]> = Arc::from(composition);
    rows.into_iter()
        .map(|value| AtPressure {
            model: Arc::clone(&model.inner),
            temperature,
            pressure,
            composition: Arc::clone(&composition),
            value,
        })
        .collect()
}
#[pyfunction]
fn henry_constants(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    solvent_fractions: Vec<f64>,
    solute_indices: Vec<usize>,
) -> Output {
    let v = model
        .inner
        .henry_constants(temperature, pressure, &solvent_fractions, &solute_indices)
        .map_err(native)?;
    let v = probes(model, temperature, pressure, &solvent_fractions, v);
    if v.iter().any(|v| v.henry_constant_px.is_some()) {
        model.point(
            py,
            v.view(py)?,
            &solvent_fractions,
            temperature,
            Some(pressure),
        )
    } else {
        v.view(py)
    }
}
#[pyfunction]
fn insert_probes(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    solvent_fractions: Vec<f64>,
    solute_indices: Vec<usize>,
    full: bool,
) -> Output {
    let v = model
        .inner
        .insert_probes(
            temperature,
            pressure,
            &solvent_fractions,
            &solute_indices,
            full,
        )
        .map_err(native)?;
    probes(model, temperature, pressure, &solvent_fractions, v).view(py)
}
#[pyfunction]
fn sechenov(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    solvent_fractions: Vec<f64>,
    solute_indices: Vec<usize>,
    ion_indices: [usize; 2],
    stoichiometry: [i32; 2],
    molality: f64,
) -> Output {
    let q = Formula {
        ions: ion_indices,
        stoichiometry,
    };
    let v = model
        .inner
        .sechenov(
            temperature,
            pressure,
            &solvent_fractions,
            &solute_indices,
            q,
            molality,
        )
        .map_err(native)?;
    let available = v.iter().any(|s| s.candidate.is_some());
    let x = model
        .inner
        .formula_composition(&solvent_fractions, q, molality)
        .map_err(native)?;
    // Secants retain logarithms. For a missing endpoint obtain its typed refusal
    // from the same native insertion operation that qualified the secant.
    let endpoint = |i, composition: &[f64], log: Option<f64>| -> PyResult<Status> {
        if let Some(v) = log {
            return Ok(availability(Some(v)));
        }
        let rows = model
            .inner
            .insert_probes(temperature, pressure, composition, &[i], false)
            .map_err(native)?;
        Ok(rows[0].status)
    };
    let obj = v
        .into_iter()
        .map(|s| {
            let zero = endpoint(
                s.component_index,
                &solvent_fractions,
                s.salt_free_log_henry_pm,
            )?;
            let salt = endpoint(s.component_index, &x, s.brine_log_henry_pm)?;
            Ok(SechenovSecant(s, molality, zero, salt))
        })
        .collect::<PyResult<Vec<_>>>()?
        .into_py_any(py)?;
    if model.bounds.is_some() && available {
        model.point(py, obj, &x, temperature, Some(pressure))
    } else {
        Ok(obj)
    }
}
#[pyfunction(signature=(model,temperature,pressure,background_moles,ion_indices,stoichiometry,increment_mol,final_increment_mol=None))]
fn apparent_properties(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    background_moles: Vec<f64>,
    ion_indices: [usize; 2],
    stoichiometry: [i32; 2],
    increment_mol: f64,
    final_increment_mol: Option<f64>,
) -> Output {
    let v = model
        .inner
        .apparent_formula_properties(
            temperature,
            pressure,
            &background_moles,
            Formula {
                ions: ion_indices,
                stoichiometry,
            },
            increment_mol,
            final_increment_mol,
        )
        .map_err(native)?;
    let points = [Some(&v.background), Some(&v.solution), v.diluted.as_ref()]
        .into_iter()
        .enumerate()
        .filter_map(|(i, r)| {
            r?.state
                .as_ref()
                .map(|s| (i, s.composition.as_slice(), temperature, Some(pressure)))
        });
    domains::report(py, model, v.view(py)?, points)
}
#[pyfunction]
fn aqueous_ph(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    composition: Vec<f64>,
    reference: &InfiniteDilutionReference,
    hydrogen_ion: usize,
    aqueous_solvent: usize,
    standard_molality: f64,
    gauge: &str,
) -> Output {
    let v = model
        .inner
        .aqueous_ph(
            temperature,
            pressure,
            &composition,
            &reference.0,
            hydrogen_ion,
            aqueous_solvent,
            standard_molality,
            gauge,
        )
        .map_err(native)?;
    model.point(py, v.view(py)?, &composition, temperature, Some(pressure))
}
#[pyfunction]
fn osmotic_pressure(
    py: Python<'_>,
    model: &Model,
    temperature: f64,
    pressure: f64,
    composition: Vec<f64>,
    solvent: usize,
    reference: &InfiniteDilutionReference,
    constant_volume_only: bool,
) -> Output {
    let s = &reference.0.solvent_state;
    if s.temperature != temperature
        || s.pressure != pressure
        || s.composition.get(solvent) != Some(&1.)
    {
        return Err(ParameterError::new_err("solvent reference mismatch"));
    }
    let request = if constant_volume_only {
        r::OsmoticRequest::ConstantVolume
    } else {
        r::OsmoticRequest::Exact
    };
    let v = model
        .inner
        .osmotic_pressure(temperature, pressure, &composition, solvent, request)
        .map_err(native)?;
    let points = [v.solution.as_ref(), v.candidate().map(|e| &e.pure)]
        .into_iter()
        .enumerate()
        .filter_map(|(i, s)| {
            s.map(|v| (i, v.composition.as_slice(), temperature, Some(v.pressure)))
        });
    domains::report(py, model, v.view(py)?, points)
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    enumeration(
        m,
        "NeutralReferenceStatus",
        "Available InvalidDeclaration NonNeutralDeclaration UnsupportedSourceBasis FreeTemperature FreePressure DensityUnavailable BranchChange Nonfinite",
    )?;
    enumeration(
        m,
        "MixingQuantity",
        "ExcessGibbs ExcessEnthalpy ExcessEntropy ExcessVolume ExcessIsobaricHeatCapacity MixingGibbs MixingEnthalpy MixingEntropy MixingVolume",
    )?;
    enumeration(
        m,
        "MixingStatus",
        "Absent Available MissingBranch ChargedSpecies DensityUnavailable BranchUnavailable UnstableReference MissingReference PropertyUnavailable",
    )?;
    enumeration(
        m,
        "SechenovStatus",
        "EndpointUnavailable Nonfinite Unresolved Available",
    )?;
    enumeration(
        m,
        "OsmoticPressureStatus",
        "Available ConstantVolumeOnly PressureLimit NoCrossing Unresolved",
    )?;
    classes!(
        m,
        ReferenceState,
        MixingReference,
        MixingValue,
        MixingProperties,
        ReferenceDerivative,
        ReactionDiagnostic,
        ReferenceTaylor,
        SpeciesActivities,
        InfiniteDilutionReference,
        SolventActivity,
        ElectrolyteActivity,
        ElectrolyteInputAction,
        HenryParameterColumn,
        HenryConstant,
        SechenovEndpoint,
        SechenovSecant,
        OsmoticEndpoint,
        OsmoticPressure,
        ApparentValue,
        ApparentProperties,
        AqueousPH
    );
    functions!(
        m,
        pure_reference,
        mixing_properties,
        reaction_references,
        reference_taylor,
        species_activities,
        solvent_reference,
        infinite_dilution_reference,
        solvent_activity,
        electrolyte_activity,
        electrolyte_input_action,
        henry_constants,
        insert_probes,
        sechenov,
        apparent_properties,
        aqueous_ph,
        osmotic_pressure
    );
    m.add(
        "apparent_formula_properties",
        m.getattr("apparent_properties")?,
    )
}

pub(crate) fn insertion_view(
    py: Python<'_>,
    model: Arc<props::HelmholtzModel>,
    temperature: f64,
    pressure: f64,
    composition: &[f64],
    value: r::HenryConstant,
) -> Output {
    AtPressure {
        model,
        temperature,
        pressure,
        composition: Arc::from(composition),
        value,
    }
    .view(py)
}
