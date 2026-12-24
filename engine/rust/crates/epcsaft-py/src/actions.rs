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
    TotalGibbs,
    Viscosity,
    ThermalConductivity,
    SelfDiffusion,
    MaxwellStefanDiffusion,
    IndependentIonConductivity,
    BulkRelativePermittivity
);
macro_rules! action_status {
    ($($v:ident),+) => {
        fn register_property_action_status(m: &Bound<'_, PyModule>) -> PyResult<()> {
            enumeration(m, "PropertyActionStatus", concat!($(stringify!($v), " ",)+
                "MissingTransport UnsupportedTransport InvalidTransportReference"))
        }
        named!(a::PropertyActionStatus, "PropertyActionStatus", $($v),+);
    };
}
action_status!(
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
    UnlikeEnergyRoot
);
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
    [
        observable,
        component,
        pair,
        unit,
        form,
        diagnostic,
        value,
        action,
        energy_order
    ]
    #[getter]
    fn diffusion_references(&self,py:Python<'_>)->Output{
        let rows=PyList::empty(py);
        for r in &self.0.diffusion_references{
            let item=PyDict::new(py);
            macro_rules! add { ($($key:ident),*)=>{$(item.set_item(stringify!($key),r.$key)?;)*} }
            add!(solvent,critical_temperature,critical_pressure,critical_density,critical_residual,critical_pivots,dilute_entropy,start,basin,log_temperature,gradient,curvature,minimum);
            rows.append(item)?;
        }
        Ok(rows.into_any().unbind())
    }
    #[getter]
    fn status(&self, py: Python<'_>) -> Output {
        use a::TransportIssue::*;
        match self.0.transport_refusal {
            Some(MissingTransport) => member(py, "PropertyActionStatus", "MissingTransport"),
            Some(UnsupportedTransport) => member(py, "PropertyActionStatus", "UnsupportedTransport"),
            Some(InvalidTransportReference) => member(py, "PropertyActionStatus", "InvalidTransportReference"),
            _ => self.0.status.view(py),
        }
    }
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
#[pyclass(module = "epcsaft._core")]
#[derive(Clone)]
pub struct ResidualEnergyAction(pub a::ResidualEnergyAction, pub PropertyActionDiagnostics);
#[pymethods]
impl ResidualEnergyAction {
    #[getter]
    fn action(&self) -> Option<f64> {
        self.0.action
    }
    #[getter]
    fn status(&self, py: Python<'_>) -> Output {
        self.0.status.view(py)
    }
    #[getter]
    fn diagnostics(&self) -> PropertyActionDiagnostics {
        self.1.clone()
    }
}
impl View for a::ResidualEnergyAction {
    fn view(&self, py: Python<'_>) -> Output {
        ResidualEnergyAction(self.clone(), PropertyActionDiagnostics::default()).into_py_any(py)
    }
}
impl View for ResidualEnergyAction {
    fn view(&self, py: Python<'_>) -> Output {
        self.clone().into_py_any(py)
    }
}
record!(
    ResidualEnergyGradient,
    a::ResidualEnergyGradient,
    [gradient, status]
);

#[pyclass(module = "epcsaft._core")]
#[derive(Clone, Default)]
pub struct PropertyActionDiagnostics(
    Option<props::density::DensityRoot>,
    Option<Arc<epcsaft_core::convergence::NumericalRank>>,
    Option<f64>,
    Option<epcsaft_core::convergence::Convergence>,
);
impl PropertyActionDiagnostics {
    pub fn reference(
        model: &props::HelmholtzModel,
        s: &props::reference::ReferenceState,
    ) -> PyResult<Self> {
        let mut out = Self(
            Some(s.root.clone()),
            None,
            None,
            s.root.first_numerical_failure.clone(),
        );
        if !model.parameters().fixed.site_component.is_empty() {
            // Reference snapshots retain the density but no site factor. Project
            // the native first-order factor at that same T, V and composition.
            let (rank, residual) = diagnostics::site_factor(model, s)?;
            out.1 = Some(Arc::new(rank));
            out.2 = Some(residual);
        }
        Ok(out)
    }
}
#[pymethods]
impl PropertyActionDiagnostics {
    #[getter]
    fn site_conditioning(&self, py: Python<'_>) -> Output {
        self.1.view(py)
    }
    #[getter]
    fn site_rank(&self) -> Option<usize> {
        self.1.as_ref().map(|r| r.rank)
    }
    #[getter]
    fn site_pivot_ratio(&self) -> Option<f64> {
        self.1.as_ref().map(|r| r.observation.condition)
    }
    #[getter]
    fn association_residual(&self) -> Option<f64> {
        self.2
    }
    #[getter]
    fn stability_determinant(&self) -> Option<f64> {
        // Density amplification is rho RT / (dP/drho).
        let root = self.0.as_ref()?;
        Some(root.molar_density / root.convergence.amplification?)
    }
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
        self.3.view(py)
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
        self.0.density_convergence.view(py)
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
        PropertyActionDiagnostics(
            self.0.root.clone(),
            self.0.site_conditioning.clone(),
            self.0.association_residual,
            self.0.first_numerical_failure.clone(),
        )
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
        "IdealEnthalpy IdealInternalEnergy IdealEntropy IdealIsobaricHeatCapacity IdealIsochoricHeatCapacity ResidualEnthalpy ResidualInternalEnergy ResidualEntropy ResidualIsobaricHeatCapacity ResidualIsochoricHeatCapacity TotalEnthalpy TotalInternalEnergy TotalEntropy TotalIsobaricHeatCapacity TotalIsochoricHeatCapacity LogFugacityCoefficient MolarVolumeTemperatureDerivative MolarVolumePressureDerivative Pressure CompressibilityFactor IsothermalCompressibility IsobaricExpansivity SpeedOfSound JouleThomsonCoefficient TotalGibbs Viscosity ThermalConductivity SelfDiffusion MaxwellStefanDiffusion IndependentIonConductivity BulkRelativePermittivity",
    )?;
    register_property_action_status(m)?;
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
