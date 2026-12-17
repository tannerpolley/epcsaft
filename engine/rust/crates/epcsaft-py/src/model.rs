//! The immutable native model owns all chart calculations.
use super::*;
use actions::{DensityActionDirection as DD, PressureActionDirection as PD, PropertyActionBatch};
use d::DensityBranch as Branch;
use diagnostics::scope;
use errors::native;
use parameters::{ActiveParameter, Parameters, ThermochemistryRecord};
use props::{PartialHeatCapacities as Heat, actions as a, density as d};
type Observables = Vec<Arg<a::PropertyObservable>>;

named!(Branch, "DensityBranch", Unspecified, Vapor, Liquid);
named!(
    props::NeutralProperty,
    "NeutralProperty",
    ResidualHelmholtz,
    Pressure
);
named!(
    props::DerivativeOrder,
    "DerivativeOrder",
    Value,
    Gradient,
    Hessian
);
named!(
    d::DensityEvaluationOrder,
    "DerivativeOrder",
    Gradient,
    PressureSlope,
    Hessian
);
record!(DensityInterval, d::DensityInterval, [lower, upper]);
record!(
    DensityDomain,
    d::DensityDomain,
    [
        geometric_cap,
        packing_coefficient,
        offered,
        intervals,
        unresolved,
        minimum_b
    ]
);
record!(
    DensityRoot,
    d::DensityRoot,
    [
        molar_density,
        pressure_residual,
        pressure_density_derivative,
        stable_root_count,
        branch,
        requested_branch,
        convergence,
        first_numerical_failure,
        rank_records,
        pressure_closure,
        pressure_replayed
    ]
);
record!(DensityDiagnosticPoint,d::DensityDiagnosticPoint,[molar_density,packing_fraction,pressure,pressure_density_derivative,lower,upper,residual,mechanical_sign,linked,declared,cause,stop,slope_sign_below,slope_sign_above,pressure_density_curvature,screening_cause]
    #[getter] fn physical_branch(&self)->&'static str{
        use d::DensityBranchScreening::*;
        match self.0.screening{Eligible=>"eligible",ScreenedSecondary=>"screened_secondary",MechanicallyUnstable=>"mechanically_unstable",Unclassified=>"",Unresolved=>"unresolved"}
    }
);
record!(
    DensityDiagnosticBracket,
    d::DensityDiagnosticBracket,
    [lower, upper, lower_residual, upper_residual]
);
record!(DensityLoopPair,d::DensityLoopPair,[downward_fold,upward_fold]
    #[getter] fn kind(&self)->String{format!("{:?}",self.0.kind).to_lowercase()}
);
record!(DensityDiagnostics,d::DensityDiagnostics,[solver_options,samples,pressure_roots,spinodals,declared_brackets,unresolved,evaluation_order,finite_domain,geometric_cap,declared_crossings,evaluations,stop,first_numerical_failure,high_density_spinodals,loop_pairs,screening_cause]
    #[getter]fn spinodal_sentinel(&self)->&'static str{use d::DensitySpinodalSentinel::*;match self.0.sentinel{
        OutsideDeclaredGrid=>"outside_declared_grid",NoSecondaryPairSampled=>"no_secondary_pair_sampled",SecondaryPairResolved=>"secondary_pair_resolved",Unresolved=>"unresolved"
    }}
);
macro_rules! request{
    ($($f:ident:$t:ty),*)=>{
        #[pyclass(module="epcsaft._core")]
        pub struct DensityDiagnosticRequest{$(#[pyo3(get,set)]$f:$t,)* order:d::DensityEvaluationOrder}
        #[pymethods]
        impl DensityDiagnosticRequest{
            #[new]fn new()->Self{let r=d::DensityDiagnosticRequest::default();Self{$($f:r.$f,)*order:r.evaluation_order}}
            #[getter]fn evaluation_order(&self,py:Python<'_>)->Output{self.order.view(py)}
            #[setter]fn set_evaluation_order(&mut self,v:Arg<d::DensityEvaluationOrder>){self.order=v.0;}
        }
        impl DensityDiagnosticRequest{
            pub fn native(&self)->d::DensityDiagnosticRequest{d::DensityDiagnosticRequest{$($f:self.$f.clone(),)*evaluation_order:self.order}}
        }
    }
}
request!(nodes:Vec<f64>,density_tolerance:f64,log_tolerance:f64,finite_upper:f64,max_evaluations:usize,max_seconds:Option<f64>,finite_anchor:Option<f64>,refine:bool,adaptive:bool);
record!(
    SweepCounters,
    props::SweepCounters,
    [
        forward,
        reverse,
        hessian_calls,
        recordings,
        directional_paths,
        maximum_energy_order
    ]
);

fn capacities(include: bool) -> Heat {
    if include { Heat::Include } else { Heat::Omit }
}
fn anchor(
    model: &props::HelmholtzModel,
    t: f64,
    p: f64,
    x: &[f64],
    branch: Branch,
    rho: Option<f64>,
) -> Result<Option<d::DensityRoot>, d::DensityError> {
    rho.map(|r| {
        model.density_root(
            t,
            p,
            x,
            d::DensityRequest {
                branch,
                start: d::DensityStart::Anchor(r),
                ..Default::default()
            },
        )
    })
    .transpose()
}

// All workers share the same resolved center and return contiguous input ranges.
fn first_actions(
    m: &props::HelmholtzModel,
    t: f64,
    p: f64,
    x: &[f64],
    branch: Branch,
    obs: &[a::PropertyObservable],
    dirs: &[a::PressureActionDirection],
    root: Option<d::DensityRoot>,
    workers: usize,
) -> Result<Vec<a::PropertyActionBatch>, epcsaft_core::Failure> {
    let count = workers.max(1).min(dirs.len());
    if count <= 1 {
        return match root {
            Some(r) => m.pressure_first_actions_at_root(t, p, x, obs, dirs, &r),
            None => m.pressure_first_actions(t, p, x, branch, obs, dirs),
        };
    }
    let root = match root {
        Some(r) => r,
        None => match m.density_root(
            t,
            p,
            x,
            d::DensityRequest {
                branch,
                ..Default::default()
            },
        ) {
            Ok(r) => r,
            // Let the property kernel retain unavailable rows and controlled pressure.
            Err(_) => return m.pressure_first_actions(t, p, x, branch, obs, dirs),
        },
    };
    let run = |chunk: &[a::PressureActionDirection]| {
        m.pressure_first_actions_at_root(t, p, x, obs, chunk, &root)
    };
    std::thread::scope(|scope| {
        let handles = dirs
            .chunks(dirs.len().div_ceil(count))
            .map(|chunk| scope.spawn(|| run(chunk)))
            .collect::<Vec<_>>();
        let mut output = Vec::with_capacity(dirs.len());
        for h in handles {
            output.extend(h.join().map_err(|_| {
                epcsaft_core::Failure::Arithmetic("pressure action worker panicked")
            })??);
        }
        Ok(output)
    })
}
#[pyclass(module = "epcsaft._core")]
pub struct HelmholtzModel {
    pub inner: Arc<props::HelmholtzModel>,
    pub bounds: Option<props::surface::DomainBounds>,

    baseline: props::SweepCounters,
}
impl HelmholtzModel {
    pub fn point(&self, py: Python<'_>, v: Object, x: &[f64], t: f64, p: Option<f64>) -> Output {
        domains::report(py, self, v, [(0, x, t, p)])
    }
    fn density_point(&self, py: Python<'_>, v: Object, x: &[f64], t: f64, rho: f64) -> Output {
        let p = self
            .bounds
            .as_ref()
            .filter(|b| b.pressure)
            .and_then(|_| self.inner.state_pressure(t, rho, x));
        self.point(py, v, x, t, p)
    }
    fn batch(&self, b: a::PropertyActionBatch) -> PropertyActionBatch {
        PropertyActionBatch(b, self.inner.solver_options().clone())
    }
}
#[pymethods]
impl HelmholtzModel {
    #[new]
    #[pyo3(signature=(parameters,active_parameters=Vec::new(),thermochemistry=None,solver_options=None,domains=None))]
    fn new(
        py: Python<'_>,
        parameters: &Parameters,
        active_parameters: Vec<ActiveParameter>,
        thermochemistry: Option<Py<ThermochemistryRecord>>,
        solver_options: Option<&Bound<'_, PyAny>>,
        domains: Option<&domains::DomainBounds>,
    ) -> PyResult<Self> {
        let active: Vec<_> = active_parameters.into_iter().map(|v| v.0).collect();
        let thermal = thermochemistry.as_ref().map(|v| v.borrow(py).native());
        let options = diagnostics::options(solver_options)?;
        let inner = scope("HelmholtzModel", || {
            // Retain the target family in native declaration errors. A missing
            // slot can otherwise be indistinguishable from an invalid index.
            let family = active
                .first()
                .filter(|_| active.len() == 1)
                .map(|a| a.family);
            props::HelmholtzModel::with_options(parameters.0.clone(), active, thermal, options)
                .map_err(|e| {
                    use epcsaft_core::Failure::Declaration;
                    use props::ParameterFamily::*;
                    if let Declaration(msg, None) = &e
                        && msg == "parameter index"
                    {
                        let name = match family {
                            Some(KijQQ | KijMuQ) => "undeclared polar pair",
                            Some(DipoleMoment | QuadrupoleMoment) => "undeclared polar moment",
                            Some(SigmaTermAmplitude) => "expected declared diameter term",
                            Some(PermittivityTermCoefficient) => {
                                "expected declared permittivity term"
                            }
                            _ => return e,
                        };
                        return Declaration(name.into(), None);
                    }
                    e
                })
        })?;
        Ok(Self {
            inner: Arc::new(inner),
            bounds: domains.map(|b| b.0.clone()),
            baseline: Default::default(),
        })
    }
    #[getter]
    fn active_parameter_values(&self) -> Vec<f64> {
        self.inner.active_parameter_values()
    }
    #[getter]
    fn solver_options(&self, py: Python<'_>) -> Output {
        self.inner.solver_options().view(py)
    }
    #[getter]
    fn thermochemistry(&self) -> Option<ThermochemistryRecord> {
        self.inner
            .thermochemistry()
            .map(ThermochemistryRecord::from_native)
    }
    fn counters(&self, py: Python<'_>) -> Output {
        let mut v = self.inner.counters();
        v.recordings -= self.baseline.recordings;
        v.forward -= self.baseline.forward;
        v.reverse -= self.baseline.reverse;
        v.directional_paths -= self.baseline.directional_paths;
        v.hessian_calls -= self.baseline.hessian_calls;
        v.view(py)
    }
    fn reset_counters(&mut self) {
        self.baseline = self.inner.counters();
    }
    fn charge_form_factor(
        &self,
        py: Python<'_>,
        k: f64,
        rho: f64,
        x: Vec<f64>,
        order: usize,
    ) -> Output {
        self.inner
            .charge_form_factor(k, rho, &x, order)
            .map_err(native)?
            .view(py)
    }
    fn bulk_relative_permittivity_series(
        &self,
        temperature: Vec<f64>,
        molar_density: Vec<f64>,
        composition: Vec<Vec<f64>>,
        direction: Vec<f64>,
    ) -> PyResult<Vec<f64>> {
        self.inner
            .bulk_relative_permittivity_series(
                &temperature,
                &molar_density,
                &composition,
                &direction,
            )
            .map_err(native)
    }
    #[pyo3(signature=(temperature,composition,fourth=false,parameter_columns=false))]
    fn virial_coefficients(
        &self,
        py: Python<'_>,
        temperature: f64,
        composition: Vec<f64>,
        fourth: bool,
        parameter_columns: bool,
    ) -> Output {
        let v = self
            .inner
            .virial_coefficients(temperature, &composition, fourth, parameter_columns)
            .map_err(native)?;
        self.point(py, v.view(py)?, &composition, temperature, None)
    }
    fn virial_coefficient_actions(
        &self,
        py: Python<'_>,
        temperature: f64,
        composition: Vec<f64>,
        temperature_direction: f64,
        composition_direction: Vec<f64>,
    ) -> Output {
        let v = self
            .inner
            .virial_coefficient_actions(
                temperature,
                &composition,
                temperature_direction,
                &composition_direction,
            )
            .map_err(native)?;
        self.point(py, v.view(py)?, &composition, temperature, None)
    }
    #[pyo3(signature=(temperature,molar_density,mole_fractions,derived_properties=false,partial_heat_capacities=false))]
    fn state(
        &self,
        py: Python<'_>,
        temperature: f64,
        molar_density: f64,
        mole_fractions: Vec<f64>,
        derived_properties: bool,
        partial_heat_capacities: bool,
    ) -> Output {
        let x = &mole_fractions;
        let v = scope("state", || {
            self.inner.validate_electroneutrality(x)?;
            self.inner.state(
                temperature,
                molar_density,
                x,
                derived_properties,
                capacities(partial_heat_capacities),
            )
        })?;
        let pressure = v.pressure;
        self.point(py, state::owned(py, v)?, x, temperature, Some(pressure))
    }
    #[pyo3(signature=(temperature,pressure,mole_fractions,branch,anchor_density=None,derived_properties=false,partial_heat_capacities=false))]
    fn state_at_pressure(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        mole_fractions: Vec<f64>,
        branch: Arg<Branch>,
        anchor_density: Option<f64>,
        derived_properties: bool,
        partial_heat_capacities: bool,
    ) -> Output {
        let x = &mole_fractions;
        self.inner.validate_electroneutrality(x).map_err(native)?;
        let v = self
            .inner
            .state_at_pressure(
                temperature,
                pressure,
                x,
                branch.0,
                anchor_density,
                derived_properties,
                false,
                capacities(partial_heat_capacities),
            )
            .map_err(errors::density)?;
        self.point(py, state::owned(py, v)?, x, temperature, Some(pressure))
    }
    #[pyo3(signature=(temperature,input,composition,at_pressure,branch,derived_properties,workers=1,partial_heat_capacities=false))]
    fn states(
        &self,
        py: Python<'_>,
        temperature: Vec<f64>,
        input: Vec<f64>,
        composition: Vec<Vec<f64>>,
        at_pressure: bool,
        branch: Arg<Branch>,
        derived_properties: bool,
        workers: usize,
        partial_heat_capacities: bool,
    ) -> Output {
        let m = Arc::clone(&self.inner);
        let batch = scope("states", || {
            py.detach(move || {
                m.states(
                    &temperature,
                    &input,
                    &composition,
                    at_pressure,
                    branch.0,
                    derived_properties,
                    workers,
                    capacities(partial_heat_capacities),
                )
            })
        })?;
        state::batch(py, self, batch)
    }
    fn log_fugacity_terms(
        &self,
        py: Python<'_>,
        temperature: f64,
        molar_density: f64,
        mole_fractions: Vec<f64>,
    ) -> Output {
        let v = self
            .inner
            .log_fugacity_terms(temperature, molar_density, &mole_fractions)
            .map_err(native)?;
        self.density_point(py, v.view(py)?, &mole_fractions, temperature, molar_density)
    }
    fn neutral_property(
        &self,
        py: Python<'_>,
        temperature: f64,
        molar_density: f64,
        property: Arg<props::NeutralProperty>,
        order: Arg<props::DerivativeOrder>,
    ) -> Output {
        self.inner
            .neutral_property(temperature, molar_density, property.0, order.0)
            .map_err(native)?
            .view(py)
    }
    fn density_bounds(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        composition: Vec<f64>,
    ) -> Output {
        self.inner
            .density_bounds(temperature, pressure, &composition)
            .map_err(native)?
            .view(py)
    }
    #[pyo3(signature=(temperature,pressure,composition,branch,anchor_density=None))]
    fn density_root(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        composition: Vec<f64>,
        branch: Arg<Branch>,
        anchor_density: Option<f64>,
    ) -> Output {
        let request = d::DensityRequest {
            branch: branch.0,
            start: anchor_density.map_or(d::DensityStart::Automatic, d::DensityStart::Anchor),
            ..Default::default()
        };
        self.inner
            .density_root(temperature, pressure, &composition, request)
            .map_err(errors::density)?
            .view(py)
    }
    fn density_diagnostics(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        composition: Vec<f64>,
        request: &DensityDiagnosticRequest,
    ) -> Output {
        self.inner
            .density_diagnostics(temperature, pressure, &composition, &request.native())
            .map_err(native)?
            .view(py)
    }
    fn packing_fraction_coefficient(
        &self,
        temperature: f64,
        composition: Vec<f64>,
    ) -> PyResult<f64> {
        scope("packing_fraction_coefficient", || {
            self.inner
                .packing_fraction_coefficient(temperature, &composition)
        })
    }
    fn molar_density_upper_bound(&self, temperature: f64, composition: Vec<f64>) -> PyResult<f64> {
        self.inner
            .molar_density_upper_bound(temperature, &composition)
            .map_err(native)
    }

    fn density_actions(
        &self,
        py: Python<'_>,
        temperature: f64,
        molar_density: f64,
        mole_fractions: Vec<f64>,
        observables: Observables,
        directions: Vec<DD>,
    ) -> Output {
        let x = &mole_fractions;
        let dirs: Vec<_> = directions.into_iter().map(|d| d.0).collect();
        if observables.is_empty() {
            return Err(errors::ParameterError::new_err(
                "density_actions requires an observable",
            ));
        }
        let result = scope("density_actions", || {
            self.inner.validate_electroneutrality(x)?;
            self.inner
                .density_actions(temperature, molar_density, x, &values(observables), &dirs)
        })?;
        let available = result.results.iter().any(|v| v.value.is_some());
        let obj = self.batch(result).into_py_any(py)?;
        if available {
            self.density_point(py, obj, x, temperature, molar_density)
        } else {
            Ok(obj)
        }
    }
    #[pyo3(signature=(temperature,pressure,mole_fractions,branch,observables,directions,anchor_density=None,*,active_parameter_values=None))]
    fn pressure_actions(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        mole_fractions: Vec<f64>,
        branch: Arg<Branch>,
        observables: Observables,
        directions: Vec<PD>,
        anchor_density: Option<f64>,
        active_parameter_values: Option<Vec<f64>>,
    ) -> Output {
        let x = &mole_fractions;
        let shifted = active_parameter_values
            .filter(|v| *v != self.inner.active_parameter_values())
            .map(|theta| self.inner.with_active_values(&theta))
            .transpose()
            .map_err(native)?;
        let m = shifted.as_ref().unwrap_or(&self.inner);
        let dirs: Vec<_> = directions.into_iter().map(|d| d.0).collect();
        let root = anchor(m, temperature, pressure, x, branch.0, anchor_density)
            .map_err(errors::density)?;
        let obs = values(observables);
        let b = scope("pressure_actions", || {
            m.validate_electroneutrality(x)?;
            match root {
                Some(r) => m.pressure_actions_at_root(temperature, pressure, x, &obs, &dirs, &r),
                None => m.pressure_actions(temperature, pressure, x, branch.0, &obs, &dirs),
            }
        })?;
        let available = b.molar_density.is_some();
        let obj = self.batch(b).into_py_any(py)?;
        if available {
            self.point(py, obj, x, temperature, Some(pressure))
        } else {
            Ok(obj)
        }
    }
    #[pyo3(signature=(temperature,pressure,mole_fractions,branch,observables,directions,anchor_density=None,workers=1))]
    fn pressure_first_actions(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        mole_fractions: Vec<f64>,
        branch: Arg<Branch>,
        observables: Observables,
        directions: Vec<PD>,
        anchor_density: Option<f64>,
        workers: usize,
    ) -> Output {
        let m = Arc::clone(&self.inner);
        let dirs: Vec<_> = directions.into_iter().map(|d| d.0).collect();
        let obs = values(observables);
        let x = &mole_fractions;
        let root = py
            .detach(|| anchor(&m, temperature, pressure, x, branch.0, anchor_density))
            .map_err(errors::density)?;
        let batches = scope("pressure_first_actions", || {
            py.detach(move || {
                m.validate_electroneutrality(x)?;
                first_actions(
                    &m,
                    temperature,
                    pressure,
                    x,
                    branch.0,
                    &obs,
                    &dirs,
                    root,
                    workers,
                )
            })
        })?;
        let available = batches.iter().any(|b| b.molar_density.is_some());
        let obj = batches
            .into_iter()
            .map(|b| self.batch(b))
            .collect::<Vec<_>>()
            .into_py_any(py)?;
        if available {
            self.point(py, obj, x, temperature, Some(pressure))
        } else {
            Ok(obj)
        }
    }
    fn pressure_action_difference(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        mole_fractions: Vec<f64>,
        branch: Arg<Branch>,
        observables: Observables,
        direction: PD,
        step: f64,
        tau: f64,
        kappa: f64,
    ) -> Output {
        self.inner
            .pressure_action_difference(
                temperature,
                pressure,
                &mole_fractions,
                branch.0,
                &values(observables),
                &direction.0,
                step,
                tau,
                kappa,
            )
            .map_err(native)?
            .view(py)
    }
    fn density_derivatives(
        &self,
        py: Python<'_>,
        temperature: f64,
        molar_density: f64,
        mole_fractions: Vec<f64>,
        observables: Observables,
        axes: Vec<DD>,
        hessian: bool,
    ) -> Output {
        let dirs: Vec<_> = axes.into_iter().map(|d| d.0).collect();
        let v = self
            .inner
            .density_derivatives(
                temperature,
                molar_density,
                &mole_fractions,
                &values(observables),
                &dirs,
                hessian,
            )
            .map_err(native)?;
        if v.jacobian.iter().flatten().any(|a| a.value.is_some()) {
            self.density_point(py, v.view(py)?, &mole_fractions, temperature, molar_density)
        } else {
            v.view(py)
        }
    }
    fn pressure_derivatives(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        mole_fractions: Vec<f64>,
        branch: Arg<Branch>,
        observables: Observables,
        axes: Vec<PD>,
        hessian: bool,
        anchor_density: Option<f64>,
    ) -> Output {
        // The dense kernels accept a side. Admit the local anchor before selecting it.
        let side = anchor(
            &self.inner,
            temperature,
            pressure,
            &mole_fractions,
            branch.0,
            anchor_density,
        )
        .map_err(errors::density)?
        .map_or(branch.0, |r| r.branch);
        let dirs: Vec<_> = axes.into_iter().map(|d| d.0).collect();
        let v = self
            .inner
            .pressure_derivatives(
                temperature,
                pressure,
                &mole_fractions,
                side,
                &values(observables),
                &dirs,
                hessian,
            )
            .map_err(native)?;
        if v.jacobian.iter().flatten().any(|a| a.value.is_some()) {
            self.point(
                py,
                v.view(py)?,
                &mole_fractions,
                temperature,
                Some(pressure),
            )
        } else {
            v.view(py)
        }
    }
    fn thermodynamic_factor(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        mole_fractions: Vec<f64>,
        branch: Arg<Branch>,
        amount_mol: f64,
        dependent: Vec<usize>,
        neutral_combinations: Vec<Vec<f64>>,
    ) -> Output {
        let v = self
            .inner
            .thermodynamic_factor(
                temperature,
                pressure,
                &mole_fractions,
                branch.0,
                amount_mol,
                &dependent,
                &neutral_combinations,
            )
            .map_err(native)?;
        if v.row_status
            .iter()
            .flatten()
            .any(|&a| a == a::PropertyActionStatus::Available)
        {
            self.point(
                py,
                v.view(py)?,
                &mole_fractions,
                temperature,
                Some(pressure),
            )
        } else {
            v.view(py)
        }
    }
    fn log_fugacity_amount_jacobian(
        &self,
        py: Python<'_>,
        temperature: f64,
        pressure: f64,
        mole_fractions: Vec<f64>,
        branch: Arg<Branch>,
        amount_mol: f64,
        anchor_density: Option<f64>,
    ) -> Output {
        // The dense kernels accept a side. Admit the local anchor before selecting it.
        let side = anchor(
            &self.inner,
            temperature,
            pressure,
            &mole_fractions,
            branch.0,
            anchor_density,
        )
        .map_err(errors::density)?
        .map_or(branch.0, |r| r.branch);
        let v = self
            .inner
            .log_fugacity_amount_jacobian(temperature, pressure, &mole_fractions, side, amount_mol)
            .map_err(native)?;
        if v.jacobian.iter().flatten().any(|a| a.value.is_some()) {
            self.point(
                py,
                v.view(py)?,
                &mole_fractions,
                temperature,
                Some(pressure),
            )
        } else {
            v.view(py)
        }
    }
    fn residual_energy_action(
        &self,
        py: Python<'_>,
        temperature: f64,
        volume: f64,
        amounts: Vec<f64>,
        directions: Vec<Vec<f64>>,
    ) -> Output {
        self.inner
            .residual_energy_action(temperature, volume, &amounts, &directions)
            .map_err(native)?
            .view(py)
    }
    fn contracted_energy_hessian(
        &self,
        py: Python<'_>,
        temperature: f64,
        volume: f64,
        amounts: Vec<f64>,
        fixed: Vec<Vec<f64>>,
        axes: Vec<Vec<f64>>,
    ) -> Output {
        self.inner
            .contracted_energy_hessian(temperature, volume, &amounts, &fixed, &axes)
            .map_err(native)?
            .view(py)
    }
    fn repeated_direction_energy_gradient(
        &self,
        py: Python<'_>,
        temperature: f64,
        volume: f64,
        amounts: Vec<f64>,
        direction: Vec<f64>,
        coordinates: Vec<usize>,
    ) -> Output {
        self.inner
            .repeated_direction_energy_gradient(
                temperature,
                volume,
                &amounts,
                &direction,
                &coordinates,
            )
            .map_err(native)?
            .view(py)
    }
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    enumeration(m, "DensityBranch", "Unspecified Vapor Liquid")?;
    enumeration(m, "DerivativeOrder", "Value Gradient PressureSlope Hessian")?;
    enumeration(m, "NeutralProperty", "ResidualHelmholtz Pressure")?;
    classes!(
        m,
        HelmholtzModel,
        SweepCounters,
        DensityDomain,
        DensityInterval,
        DensityRoot,
        DensityDiagnosticPoint,
        DensityDiagnosticBracket,
        DensityLoopPair,
        DensityDiagnosticRequest,
        DensityDiagnostics
    );
    Ok(())
}
