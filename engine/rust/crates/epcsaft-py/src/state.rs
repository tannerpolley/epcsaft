//! Homogeneous states and the column-oriented, optional NumPy bridge.
use super::*;
use props::PropertyObservable as O;
use props::density as d;
use pyo3::exceptions::PyValueError;

record!(
    DensityPressureWitness,
    d::DensityPressureWitness,
    [
        precision_bits,
        lower_density,
        upper_density,
        lower_residual_pa,
        upper_residual_pa,
        pressure_uncertainty_pa,
        lower_log_packing,
        upper_log_packing
    ]
);
record!(
    DensityPressureClosure,
    d::DensityPressureClosure,
    [
        target_pressure_pa,
        achieved_pressure_pa,
        signed_residual_pa,
        relative_residual,
        relative_tolerance,
        requested_tolerance_met,
        witness
    ]
);
domain_record!(
    LogFugacityTerms,
    props::LogFugacityTerms,
    [
        hard_chain,
        dispersion,
        association,
        debye_huckel,
        msa,
        born,
        dipolar,
        cation_mixing,
        log_compressibility_factor
    ]
);
record!(
    NeutralPropertyDerivatives,
    props::NeutralPropertyDerivatives,
    [value, gradient, hessian]
);
record!(ChargeFormFactor,props::ChargeFormFactor,[omega,omega_derivatives]
    #[getter(Q)]fn q(&self)->f64{self.0.q}
    #[getter(Q_derivatives)]fn q_derivatives(&self)->Vec<f64>{self.0.q_derivatives.clone()}
);
record!(
    VirialParameterColumn,
    props::VirialParameterColumn,
    [status, second, third]
);
domain_record!(
    VirialCoefficients,
    props::VirialCoefficients,
    [second, third, fourth, parameter_columns]
);
domain_record!(
    VirialCoefficientActions,
    props::VirialCoefficientActions,
    [second, third, second_action, third_action]
);

output_enum!(
    register_state_status,
    props::StateStatus,
    "StateStatus",
    Available,
    ParameterError,
    DeclarationError,
    ConvergenceError,
    DensityStructureError,
    EosError,
    DomainError,
    PressurePrecisionLimited
);
output_enum!(
    register_virial_parameter_status,
    props::VirialParameterStatus,
    "VirialParameterStatus",
    Available,
    DipolarChainCap,
    UnlikeEnergyRoot,
    UndefinedLoading,
    Nonfinite
);
output_enum!(
    register_thermochemistry_status,
    props::ThermochemistryStatus,
    "ThermochemistryStatus",
    MissingRecord,
    Available,
    OutsideInterval,
    Nonfinite
);
#[pyclass(module = "epcsaft._core", dict)]
struct State(props::State);
view_as!(props::State, State);
pub fn owned(py: Python<'_>, value: props::State) -> Output {
    State(value).into_py_any(py)
}
#[pyclass(module = "epcsaft._core", dict)]
struct StateBatch(props::StateBatch);
pub fn batch(py: Python<'_>, model: &model::HelmholtzModel, b: props::StateBatch) -> Output {
    let widths = (b.components, b.sites, b.parameter_columns);
    let obj = Bound::new(py, StateBatch(b))?;
    obj.setattr("_axis_widths", widths)?;
    if model.bounds.is_none() {
        return Ok(obj.into_any().unbind());
    }
    let batch = obj.borrow();
    let points = batch.0.rows.iter().enumerate().filter_map(|(i, row)| {
        row.as_ref().map(|v| {
            (
                i,
                v.composition.as_slice(),
                v.temperature,
                v.requested_pressure.or(Some(v.pressure)),
            )
        })
    });
    domains::report(py, model, obj.clone().into_any().unbind(), points)
}
impl StateBatch {
    fn column(&self, py: Python<'_>, get: impl Fn(&props::State) -> Output) -> Output {
        let list = PyList::empty(py);
        for row in &self.0.rows {
            list.append(row.as_ref().map_or_else(|| Ok(py.None()), &get)?)?;
        }
        Ok(list.into_any().unbind())
    }
}
fn owned_array(
    slf: &Bound<'_, StateBatch>,
    name: &str,
    count: usize,
    width: Option<usize>,
) -> Output {
    let py = slf.py();
    let np = numpy_module(py)?;
    let shape = if let Some(w) = width {
        vec![count, w]
    } else {
        vec![count]
    };
    let array = np.call_method1("empty", (shape, "float64"))?;
    array.call_method1("fill", (f64::NAN,))?;
    for (i, row) in slf.getattr(name)?.try_iter()?.enumerate() {
        let row = row?;
        if !row.is_none() && (width.is_none() || Some(row.len()?) == width) {
            array.set_item(i, row)?;
        }
    }
    Ok(array.unbind())
}
macro_rules! columns{
    ($r:ident,[$($field:ident),*],[$($vector:ident:$width:ident),*],[$($other:ident),*],[$($key:ident=$expr:expr),*],[$($method:ident),*])=>{
        #[pymethods]
        impl State{
            $(#[getter]fn $field(&self,py:Python<'_>)->Output{self.0.$field.view(py)})*
            $(#[getter]fn $vector(&self,py:Python<'_>)->Output{self.0.$vector.view(py)})*
            $(#[getter]fn $other(&self,py:Python<'_>)->Output{self.0.$other.view(py)})*
            $(#[getter]fn $key(&self,py:Python<'_>)->Output{let $r=&self.0; ($expr).view(py)})*
            $(#[getter]fn $method(&self,py:Python<'_>)->Output{self.0.$method().view(py)})*
            #[getter]fn first_numerical_failure(&self,py:Python<'_>)->Output{self.0.first_numerical_failure.view(py)}
            #[getter]fn domain_violations(slf:&Bound<'_,Self>)->Output{domains::violations(slf.as_any())}
            #[pyo3(signature=(quantity,basis,mass=false))]
            fn caloric_on_basis(&self,quantity:Arg<props::CaloricQuantity>,basis:Arg<props::CaloricBasis>,mass:bool)->PyResult<f64>{self.0.caloric_on_basis(quantity.0,basis.0,mass).map_err(errors::native)}
            #[pyo3(signature=(component,partner=None))]
            fn diffusion(&self,component:&str,partner:Option<&str>)->PyResult<Option<f64>>{self.0.diffusion(component,partner).map_err(errors::native)}
            fn _mass_specific(&self,molar:Option<f64>)->Option<f64>{self.0.mass_specific(molar)}
            fn _free_energy(&self,energy:Option<f64>,entropy:Option<f64>)->Option<f64>{self.0.free_energy(energy,entropy)}
            fn __repr__(slf:&Bound<'_,Self>)->PyResult<String>{describe(slf.as_any(),"State",&["pressure","molar_density","compressibility_factor","density_branch","residual_helmholtz"])}
        }
        #[pymethods]
        impl StateBatch{
            $(#[getter]fn $field(&self,py:Python<'_>)->Output{self.column(py,|r|r.$field.view(py))})*
            $(#[getter]fn $vector(&self,py:Python<'_>)->Output{self.column(py,|r|r.$vector.view(py))})*
            $(#[getter]fn $other(&self,py:Python<'_>)->Output{self.column(py,|r|r.$other.view(py))})*
            $(#[getter]fn $key(&self,py:Python<'_>)->Output{self.column(py,|$r|($expr).view(py))})*
            $(#[getter]fn $method(&self,py:Python<'_>)->Output{self.column(py,|r|r.$method().view(py))})*
            #[getter]fn rows(&self,py:Python<'_>)->Output{self.0.rows.view(py)}
            #[getter]fn status(&self,py:Python<'_>)->Output{self.0.status.view(py)}
            #[getter]fn cause(&self,py:Python<'_>)->Output{self.0.cause.view(py)}
            #[getter]fn failure_record(&self,py:Python<'_>)->Output{self.0.failure_record.view(py)}
            #[getter]fn first_numerical_failure(&self,py:Python<'_>)->Output{
                self.0.rows.iter().zip(&self.0.failure_first).map(|(r,f)|r.as_ref().map_or(f,|s|&s.first_numerical_failure).clone()).collect::<Vec<_>>().view(py)
            }
            #[getter]fn domain_violations(slf:&Bound<'_,Self>)->Output{domains::violations(slf.as_any())}
            fn array(slf:&Bound<'_,Self>,name:&str)->Output{
                let b=slf.borrow();
                let count=b.0.rows.len();
                let width=match name {
                    $(stringify!($vector)=>Some(b.0.$width),)*
                    $(stringify!($field)|)*$(stringify!($key)|)* "molar_volume"|"mass_density"|"mass_residual_helmholtz"=>None,
                    _=>return Err(PyValueError::new_err("name must identify a numeric StateBatch column"))
                };
                owned_array(slf,name,count,width)
            }
        }
    }
}
columns!(r,
[hard_chain, dispersion, association, debye_huckel, msa, born, dipolar, cation_mixing,
    bulk_relative_permittivity, residual_helmholtz, compressibility_factor, pressure,
    molar_density, pressure_density_derivative, pathway_weight, stable_root_count,
    isothermal_compressibility, isobaric_expansivity, heat_capacity_ratio,
    isentropic_compressibility, speed_of_sound, joule_thomson_coefficient, total_helmholtz,
    total_gibbs, residual_gibbs, molar_mass, requested_pressure],
[site_fractions:sites, log_fugacity_parameter_derivative:parameter_columns,
    residual_chemical_potential_over_rt:components, log_fugacity_coefficient:components,
    partial_molar_volume:components, partial_molar_enthalpy:components,
    partial_molar_entropy:components, partial_molar_internal_energy:components,
    partial_molar_isobaric_heat_capacity:components,
    partial_molar_isochoric_heat_capacity:components, fugacity:components,
    fugacity_coefficient:components],
[component_property_status, density_convergence, density_pressure_closure, thermochemistry_status,
    density_branch, requested_density_branch, unavailable_properties, rank_records,
    solver_options],
[viscosity=r.transport(O::Viscosity).map_err(errors::native)?,
thermal_conductivity=r.transport(O::ThermalConductivity).map_err(errors::native)?,
self_diffusion=r.transport(O::SelfDiffusion).map_err(errors::native)?,
mass_volume=r.mass_specific(Some(r.molar_volume())),mass_total_helmholtz=r.mass_specific(r.total_helmholtz),mass_total_gibbs=r.mass_specific(r.total_gibbs),mass_residual_gibbs=r.mass_specific(r.residual_gibbs),
ideal_enthalpy=r.caloric(O::IdealEnthalpy),
ideal_internal_energy=r.caloric(O::IdealInternalEnergy),
ideal_entropy=r.caloric(O::IdealEntropy),
ideal_isobaric_heat_capacity=r.caloric(O::IdealIsobaricHeatCapacity),
ideal_isochoric_heat_capacity=r.caloric(O::IdealIsochoricHeatCapacity),
residual_enthalpy=r.caloric(O::ResidualEnthalpy),
mass_residual_enthalpy=r.mass_specific(r.caloric(O::ResidualEnthalpy)),
residual_internal_energy=r.caloric(O::ResidualInternalEnergy),
mass_residual_internal_energy=r.mass_specific(r.caloric(O::ResidualInternalEnergy)),
residual_entropy=r.caloric(O::ResidualEntropy),
mass_residual_entropy=r.mass_specific(r.caloric(O::ResidualEntropy)),
residual_isobaric_heat_capacity=r.caloric(O::ResidualIsobaricHeatCapacity),
mass_residual_isobaric_heat_capacity=r.mass_specific(r.caloric(O::ResidualIsobaricHeatCapacity)),
residual_isochoric_heat_capacity=r.caloric(O::ResidualIsochoricHeatCapacity),
mass_residual_isochoric_heat_capacity=r.mass_specific(r.caloric(O::ResidualIsochoricHeatCapacity)),
total_enthalpy=r.caloric(O::TotalEnthalpy),
mass_total_enthalpy=r.mass_specific(r.caloric(O::TotalEnthalpy)),
total_internal_energy=r.caloric(O::TotalInternalEnergy),
mass_total_internal_energy=r.mass_specific(r.caloric(O::TotalInternalEnergy)),
total_entropy=r.caloric(O::TotalEntropy),
mass_total_entropy=r.mass_specific(r.caloric(O::TotalEntropy)),
total_isobaric_heat_capacity=r.caloric(O::TotalIsobaricHeatCapacity),
mass_total_isobaric_heat_capacity=r.mass_specific(r.caloric(O::TotalIsobaricHeatCapacity)),
total_isochoric_heat_capacity=r.caloric(O::TotalIsochoricHeatCapacity),
mass_total_isochoric_heat_capacity=r.mass_specific(r.caloric(O::TotalIsochoricHeatCapacity))],[molar_volume,mass_density,mass_residual_helmholtz,returned_density_branch,density_branch_mismatch]);
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    register_state_status(m)?;
    register_thermochemistry_status(m)?;
    register_virial_parameter_status(m)?;
    classes!(
        m,
        State,
        StateBatch,
        DensityPressureWitness,
        DensityPressureClosure,
        LogFugacityTerms,
        NeutralPropertyDerivatives,
        ChargeFormFactor,
        VirialParameterColumn,
        VirialCoefficients,
        VirialCoefficientActions
    );
    Ok(())
}
