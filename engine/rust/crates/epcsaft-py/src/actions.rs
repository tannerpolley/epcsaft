//! Ordered physical directions, dense projections and pressure-chart evidence.
use super::*;
use a::PropertyObservable as Obs;
use props::{ParameterFamily, actions as a, density::DensityBranch as Branch};

named!(
    Obs,
    "PropertyObservable",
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
    LogFugacityCoefficient,
    MolarVolumeTemperatureDerivative,
    MolarVolumePressureDerivative,
    Pressure,
    CompressibilityFactor,
    IsothermalCompressibility,
    IsobaricExpansivity,
    SpeedOfSound,
    JouleThomsonCoefficient,
    TotalGibbs
);
impl View for a::PropertyActionStatus {
    fn view(&self, py: Python<'_>) -> Output {
        member(py, "PropertyActionStatus", &format!("{self:?}"))
    }
}
#[pyclass(module = "epcsaft._core", subclass, from_py_object)]
#[derive(Clone)]
struct ParameterActionDirection(a::ParameterActionDirection);
view_as!(a::ParameterActionDirection, ParameterActionDirection);
#[pymethods]
impl ParameterActionDirection {
    #[new]
    fn new(family: Arg<ParameterFamily>, indices: Vec<usize>, value: f64) -> Self {
        Self(a::ParameterActionDirection {
            coordinate: props::ActiveParameter {
                family: family.0,
                indices,
            },
            value,
        })
    }
    #[getter]
    fn family(&self, py: Python<'_>) -> Output {
        self.0.coordinate.family.view(py)
    }
    #[getter]
    fn indices(&self) -> Vec<usize> {
        self.0.coordinate.indices.clone()
    }
    #[getter]
    fn value(&self) -> f64 {
        self.0.value
    }
}
macro_rules! direction{
    ($name:ident,$input:ident)=>{
        #[pyclass(module="epcsaft._core",subclass,from_py_object)]
        #[derive(Clone)]
        pub struct $name(pub a::$name);
        view_as!(a::$name,$name);
        #[pymethods]
        impl $name{
            #[new]
            #[pyo3(signature=(temperature=0.,$input=0.,composition=Vec::new(),parameter=Vec::new()))]
            fn new(temperature:f64,$input:f64,composition:Vec<f64>,parameter:Vec<ParameterActionDirection>)->Self{
                Self(a::$name{temperature,$input,composition,parameter:parameter.into_iter().map(|v|v.0).collect()})
            }
            #[getter]fn temperature(&self)->f64{self.0.temperature}
            #[getter]fn $input(&self)->f64{self.0.$input}
            #[getter]fn composition(&self)->Vec<f64>{self.0.composition.clone()}
            #[getter]fn parameter(&self,py:Python<'_>)->Output{self.0.parameter.view(py)}
        }
    }
}
direction!(DensityActionDirection, molar_density);
direction!(PressureActionDirection, pressure);
record!(
    PropertyActionResult,
    a::PropertyActionResult,
    [observable, component, value, action, status, energy_order]
);
domain_record!(
    DenseDensityActions,
    a::DenseDensityActions,
    [axes, jacobian, hessian, units, formal_ionic]
);
domain_record!(
    DensePressureActions,
    a::DensePressureActions,
    [axes, jacobian, hessian, units, formal_ionic]
);
domain_record!(
    ThermodynamicFactor,
    a::ThermodynamicFactor,
    [
        axes,
        dependent,
        basis,
        chart,
        gamma,
        eos_gauge_rows,
        neutral_actions,
        row_status,
        neutral_status
    ]
);
record!(
    ResidualEnergyAction,
    a::ResidualEnergyAction,
    [action, status]
    #[getter]fn diagnostics(&self)->PropertyActionDiagnostics{PropertyActionDiagnostics(None)}
);
record!(
    ResidualEnergyGradient,
    a::ResidualEnergyGradient,
    [gradient, status]
);

#[pyclass(module = "epcsaft._core")]
pub struct PropertyActionDiagnostics(pub Option<props::density::DensityRoot>);
#[pymethods]
impl PropertyActionDiagnostics {
    #[getter]
    fn branch(&self, py: Python<'_>) -> Output {
        self.0
            .as_ref()
            .map_or(Branch::Unspecified, |r| r.branch)
            .view(py)
    }
    #[getter]
    fn returned_branch(&self, py: Python<'_>) -> Output {
        self.0
            .as_ref()
            .map_or(Branch::Unspecified, |r| {
                props::density::reported_density_branch(r.density_side())
            })
            .view(py)
    }
    #[getter]
    fn pressure_density_derivative(&self) -> f64 {
        self.0
            .as_ref()
            .map_or(0., |r| r.pressure_density_derivative)
    }
    #[getter]
    fn pressure_residual(&self) -> f64 {
        self.0.as_ref().map_or(0., |r| r.pressure_residual)
    }
    #[getter]
    fn stable_root_count(&self) -> Option<usize> {
        self.0.as_ref().and_then(|r| r.stable_root_count)
    }
    #[getter]
    fn first_numerical_failure(&self, py: Python<'_>) -> Output {
        self.0
            .as_ref()
            .and_then(|r| r.first_numerical_failure.clone())
            .view(py)
    }
}
#[pyclass(module = "epcsaft._core", dict)]
pub struct PropertyActionBatch(
    pub a::PropertyActionBatch,
    pub epcsaft_core::numerical_policy::SolverOptions,
);
#[pymethods]
impl PropertyActionBatch {
    #[getter]
    fn results(&self, py: Python<'_>) -> Output {
        self.0.results.view(py)
    }
    #[getter]
    fn maximum_energy_order(&self) -> usize {
        self.0.maximum_energy_order
    }
    #[getter]
    fn molar_density(&self) -> Option<f64> {
        self.0.molar_density
    }
    #[getter]
    fn density_action(&self) -> Vec<f64> {
        self.0.density_action.clone()
    }
    #[getter]
    fn density_mixed_action(&self) -> Option<f64> {
        self.0.density_mixed_action
    }
    #[getter]
    fn density_message(&self) -> &str {
        &self.0.density_message
    }
    #[getter]
    fn density_status(&self, py: Python<'_>) -> Output {
        self.0.density_status.view(py)
    }
    #[getter]
    fn density_convergence(&self, py: Python<'_>) -> Output {
        self.0
            .root
            .as_ref()
            .filter(|r| r.convergence.stop != epcsaft_core::convergence::Stop::Converged)
            .map(|r| r.convergence.clone())
            .view(py)
    }
    #[getter]
    fn density_pressure_closure(&self, py: Python<'_>) -> Output {
        self.0
            .root
            .as_ref()
            .map(|r| r.pressure_closure.clone())
            .view(py)
    }
    #[getter]
    fn diagnostics(&self) -> PropertyActionDiagnostics {
        PropertyActionDiagnostics(self.0.root.clone())
    }
    #[getter]
    fn solver_options(&self, py: Python<'_>) -> Output {
        self.1.view(py)
    }
    #[getter]
    fn domain_violations(slf: &Bound<'_, Self>) -> Output {
        domains::violations(slf.as_any())
    }
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    enumeration(
        m,
        "PropertyObservable",
        "IdealEnthalpy IdealInternalEnergy IdealEntropy IdealIsobaricHeatCapacity IdealIsochoricHeatCapacity ResidualEnthalpy ResidualInternalEnergy ResidualEntropy ResidualIsobaricHeatCapacity ResidualIsochoricHeatCapacity TotalEnthalpy TotalInternalEnergy TotalEntropy TotalIsobaricHeatCapacity TotalIsochoricHeatCapacity LogFugacityCoefficient MolarVolumeTemperatureDerivative MolarVolumePressureDerivative Pressure CompressibilityFactor IsothermalCompressibility IsobaricExpansivity SpeedOfSound JouleThomsonCoefficient TotalGibbs",
    )?;
    enumeration(
        m,
        "PropertyActionStatus",
        "Available MissingThermochemistry OutsideInterval ThermalBoundary SupportChange IonicInsertion AssociationSingular AssociationIllConditioned AssociationResidual DensityUnavailable PressureSingular CentralPropertyUnavailable Nonfinite MissingMolarMass EnergyOrderUnavailable UnlikeEnergyRoot",
    )?;
    classes!(
        m,
        ParameterActionDirection,
        DensityActionDirection,
        PressureActionDirection,
        PropertyActionResult,
        DenseDensityActions,
        DensePressureActions,
        ThermodynamicFactor,
        ResidualEnergyAction,
        ResidualEnergyGradient,
        PropertyActionDiagnostics,
        PropertyActionBatch
    );
    Ok(())
}
