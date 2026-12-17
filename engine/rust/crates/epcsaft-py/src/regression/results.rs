use super::*;

use parameters::{ActiveParameter, Parameters as PyParameters};
view_as!(Parameters, PyParameters);
view_as!(props::ActiveParameter, ActiveParameter);
impl View for Matrix {
    fn view(&self, py: Python<'_>) -> Output {
        self.values().view(py)
    }
}
impl View for c::CalibrationLaws {
    fn view(&self, py: Python<'_>) -> Output {
        let dict = PyDict::new(py);
        for (k, l) in self {
            dict.set_item(
                k,
                records::ReactionLogPolynomial {
                    a: l.a,
                    b: l.b,
                    c: l.c,
                    d: l.d,
                    e: l.e,
                    f: l.f,
                    reference_temperature: l.reference_temperature,
                    temperature_min: l.temperature_min,
                    temperature_max: l.temperature_max,
                    standard_state_id: l.standard_state_id.clone(),
                },
            )?
        }
        Ok(dict.into_any().unbind())
    }
}
projection!(
    api::EvaluatedChart,
    EvaluatedCoordinates,
    [parameters, active, physical, map, holds, reaction_laws]
);
projection!(
    epcsaft_fit::hydration::HoldResult,
    HoldResult,
    [
        energy_error,
        correction,
        uncertainty,
        derivative,
        parameter_derivative,
        iterations
    ]
);
projection!(
    api::CheckResult,
    CheckResult,
    [
        name,
        unit,
        status,
        rows,
        failed_rows,
        errors,
        slopes,
        maximum,
        mean,
        argmax,
        maximum_threshold,
        mean_threshold,
        baseline_maximum,
        baseline_mean,
        report_only
    ]
);
projection!(
    api::NativeTrialFailure,
    TrialFailure,
    [
        trial,
        observation,
        optimizer,
        status,
        message,
        jacobian,
        parameter_actions,
        first_numerical_failure,
        central_value,
        convergence,
        virial_columns
    ]
);
projection!(
    obs::PredictionGradient,
    PredictionGradient,
    [
        value,
        raw_minimum,
        status,
        message,
        parameter_actions,
        first_numerical_failure,
        refusal_convergence,
        central_value,
        virial_columns
    ]
);
projection!(
    api::NativeStabilityTransition,
    StabilityTransition,
    [
        observation,
        previous_optimizer,
        optimizer,
        previous_trial,
        trial,
        previous_classification,
        classification,
        kind
    ]
);
projection!(
    api::MinimaxRow,
    MinimaxRow,
    [
        kind, row, group, metric, sign, threshold, scale, auxiliary, members
    ]
);
projection!(
    api::MinimaxResult,
    MinimaxResult,
    [
        availability,
        application_status,
        solver_status,
        linear_solver,
        feasible,
        stationary,
        t,
        target_maximum,
        gap,
        primal,
        stationarity,
        dual_sign,
        complementarity,
        point,
        lower,
        upper,
        values,
        physical_values,
        jacobian,
        multipliers,
        physical_multipliers,
        z_lower,
        z_upper,
        physical_z_lower,
        physical_z_upper,
        lower_distances,
        upper_distances,
        hold_multipliers,
        full_stationarity,
        root_errors,
        slack_groups,
        slack_rows,
        active_lower,
        active_upper,
        hold_causes,
        rows,
        frozen_checks,
        ipopt_diagnostics
    ]
);
projection!(
    meas::InputReconciliation,
    InputReconciliation,
    [
        values,
        corrections,
        penalties,
        jacobian,
        row_groups,
        column_groups,
        column_inputs,
        output_cost,
        input_cost
    ]
);
impl View for api::FitCovariance {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            FitCovariance,
            self,
            [
                rank,
                data_rank,
                singular_values,
                left_vectors,
                right_vectors,
                information_singular_values,
                information_margin,
                prior_variance_ratio,
                prior_contrast_variance_ratio,
                projected_gradient_norm,
                objective_rows,
                active_bounds,
                optimizer,
                base,
                physical,
                variance_factor,
                sandwich_optimizer,
                sandwich_physical,
                sandwich_se_ratio
            ],
            assumption = self
                .assumption
                .replace("no likelihood interpretation", "no likelihood meaning"),
            status = self.outcome.as_str()
        )
    }
}
impl View for api::PredictionUncertainty {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            PredictionUncertainty,
            self,
            [
                value,
                variance,
                observation_status,
                message,
                sandwich_variance
            ],
            status = self.outcome.as_str()
        )
    }
}
impl View for info::ProjectedInformation {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            ProjectedInformation,
            self,
            [
                interest,
                nuisance,
                scales,
                singular_values,
                right_vectors,
                information,
                nuisance_rank,
                rank,
                rank_floor
            ],
            status = label(self.status)
        )
    }
}
projection!(
    info::ConditionalInformation,
    ConditionalInformation,
    [data, tangent, augmented, augmented_tangent]
);

macro_rules! owned {
 ($name:ident,$native:ty,[$($f:ident),*] $($extras:tt)*)=>{
 #[pyclass(module="epcsaft._core",dict)]
 pub struct $name(pub $native);
 #[pymethods] impl $name{
 $(#[getter]fn $f(&self,py:Python<'_>)->Output{self.0.$f.view(py)})*
 $($extras)*
 }
 }
}
owned!(FitResult,ResultData,[stability_transitions,stability_predictions,data_cost,stability_cost,prior_cost,target_kind,robust_weights,objective_gradient,saturation_predictions,minimax,status,termination,chart,checks,acceptance,optimizer,usable,physical,predictions,residuals,weighted_residuals,physical_jacobian,optimizer_jacobian,statuses,failures,iterations,residual_evaluations,jacobian_evaluations,trial_failures,iteration_seconds,iteration_costs,initial_cost,final_cost,covariance,prediction_uncertainty,reconciliation,rank_records,first_numerical_failure]
 #[getter]fn message(&self)->&str{
 match self.0.message.as_str(){
 "BothMatrices"=>"cannot supply both correlation and covariance",
 "Numerical(Shape)" | "Kernel(Shape)"=>"invalid matrix or parameter dimension",
 other=>other
 }
 }
 #[getter]fn parameters(&self,py:Python<'_>)->Output{self.0.chart.parameters.view(py)}
 #[getter]fn solver_options(&self,py:Python<'_>)->Output{diagnostics::option_rows(py,&self.0.solver_options,&diagnostics::OPTIONS)}
 fn __repr__(slf:&Bound<'_,Self>)->PyResult<String>{describe(slf.as_any(),"FitResult",&["status","usable","final_cost","iterations","physical"])}
);
view_as!(ResultData, FitResult);

impl View for eq::DeclaredResult {
    fn view(&self, py: Python<'_>) -> Output {
        let state = self.state();
        let phases = state.map_or(&[][..], |s| s.phases.as_slice());
        let attempt = self
            .attempts()
            .last()
            .map(|a| member(py, "Attempt", &format!("{:?}", a.kind)))
            .transpose()?;
        output!(
            py,
            _SolvedObservation,
            self,
            [],
            success = self.success(),
            attempt = attempt,
            requested_tolerance_met = self.requested_tolerance_met(),
            residual_norm = self.residual_norm(),
            coordinates = self.coordinates(),
            temperature = state.map(|s| s.temperature),
            pressure = state.map(|s| s.pressure),
            amounts = phases.iter().map(|f| f.amount).collect::<Vec<_>>(),
            mole_fractions = phases
                .iter()
                .flat_map(|f| &f.composition)
                .copied()
                .collect::<Vec<_>>(),
            molar_densities = phases
                .iter()
                .map(equilibrium::solve::density)
                .collect::<Vec<_>>(),
            packing_fractions = phases.iter().map(|f| f.eta).collect::<Vec<_>>()
        )
    }
}
projection!(
    eq::LoadingNode,
    SaturationNode,
    [loading, mismatch, slope, state]
);
projection!(eq::LoadingCandidate, SaturationCandidate, [state]);
impl View for eq::LoadingReport {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            SaturationSearch,
            self,
            [nodes, candidates, accepted, groups, complete],
            brackets = self.brackets.len(),
            rejected_starts = self.rejected.view(py)?,
            causes = self
                .unresolved
                .iter()
                .map(|e| format!("{e:?}"))
                .collect::<Vec<_>>(),
            grid = self.nodes.iter().map(|v| v.loading).collect::<Vec<_>>()
        )
    }
}
#[pyclass(module = "epcsaft._core", dict)]
pub struct Prediction(
    pub obs::Prediction,
    pub SolverOptions,
    pub Option<(Arc<props::HelmholtzModel>, obs::Observation)>,
);
impl View for obs::Prediction {
    fn view(&self, py: Python<'_>) -> Output {
        Prediction(self.clone(), Default::default(), None).into_py_any(py)
    }
}
impl Prediction {
    fn mixing_result(&self, py: Python<'_>) -> Output {
        let Some((model, row)) = &self.2 else {
            return Ok(py.None());
        };
        if !obs::spec(row.kind).mixing || self.0.value.is_none() {
            return Ok(py.None());
        }
        let v = py
            .detach(|| {
                model.mixing_properties(
                    row.temperature,
                    row.pressure,
                    &row.composition,
                    row.branch,
                    &row.pure_branches,
                )
            })
            .map_err(errors::native)?;
        reference::mixing_view(
            py,
            &v,
            vec![
                member(py, "MixingQuantity", "ExcessEnthalpy")?,
                member(py, "MixingQuantity", "ExcessVolume")?,
            ],
        )
    }
    fn insertion_result(&self, py: Python<'_>) -> Output {
        let Some((model, row)) = &self.2 else {
            return Ok(py.None());
        };
        if !obs::spec(row.kind).insertion || self.0.value.is_none() {
            return Ok(py.None());
        }
        let mut values = py
            .detach(|| {
                model.henry_constants(
                    row.temperature,
                    row.pressure,
                    &row.composition,
                    &row.species,
                )
            })
            .map_err(errors::native)?;
        match values.pop() {
            Some(v) => reference::insertion_view(
                py,
                model.clone(),
                row.temperature,
                row.pressure,
                &row.composition,
                v,
            ),
            None => Ok(py.None()),
        }
    }
}
macro_rules! prediction {
    ($($f:ident),*) => {
        #[pymethods]
        impl Prediction {
            $(#[getter] fn $f(&self, py: Python<'_>) -> Output { self.0.$f.view(py) })*
            #[getter]
            fn solver_options(&self, py: Python<'_>) -> Output { self.1.view(py) }
            #[getter]
            fn stability(&self, py: Python<'_>) -> Output {
                self.0.stability.as_ref().map_or_else(|| Ok(py.None()), |v| stability::measure_view(py, v.clone()))
            }
            #[getter]
            fn supplied_stability(&self, py: Python<'_>) -> Output {
                self.0.supplied_stability.as_ref().map_or_else(|| Ok(py.None()), |v| stability::report_view(py, v.clone()))
            }
            #[getter]
            fn countercurrent_stages(&self) -> PyResult<Vec<Object>> {
                if self.2.as_ref().is_some_and(|(_,r)| r.countercurrent.is_some()) {
                    return Err(pyo3::exceptions::PyNotImplementedError::new_err(
                        "the native prediction keeps countercurrent stage results private"
                    ));
                }
                Ok(vec![])
            }
            #[getter]
            fn mixing(&self, py: Python<'_>) -> Output { self.mixing_result(py) }
            #[getter]
            fn insertion(&self, py: Python<'_>) -> Output { self.insertion_result(py) }
        }
    }
}
prediction!(
    analytical_osmotic_coefficient,
    analytical_osmotic_cause,
    value,
    unit,
    status,
    message,
    residual,
    convergence,
    branch,
    stable_root_count,
    requested_tolerance_met,
    first_numerical_failure,
    supplied_available,
    pressure_reference,
    stability_raw_gradient,
    saturation,
    saturation_loading,
    endpoint_loading,
    added_amount,
    cap_branch,
    solved,
    final_solved,
    component_ids,
    refusal_convergence,
    refused_operation
);

fn prediction_values(py: Python<'_>, v: &[boot::Prediction]) -> Output {
    let list = PyList::empty(py);
    for item in v {
        let mut v = api::PredictionUncertainty::default();
        match item {
            Ok(x) => {
                v.value = Some(*x);
                v.observation_status = api::ObservationStatus::Available
            }
            Err(reason) => v.message = reason.clone(),
        }
        list.append(v.view(py)?)?
    }
    Ok(list.into_any().unbind())
}
owned!(BootstrapRecord,boot::BootstrapRecord,[index,process_id,message,multiplicities,starts,selected_start]
 #[getter]fn status(&self)->String{label(self.0.outcome)}
 #[getter]fn predictions(&self,py:Python<'_>)->Output{prediction_values(py,&self.0.predictions)}
);
view_as!(boot::BootstrapRecord, BootstrapRecord);
owned!(BootstrapResult,boot::BootstrapResult,[start_rule,group_labels,missing,records,selected_counts,lower_mass,upper_mass,physical,predictions,physical_covariance,prediction_covariance,complete_predictions]
 #[getter]fn group_count(&self)->usize{self.0.group_labels.len()}
 #[getter]fn base_predictions(&self,py:Python<'_>)->Output{prediction_values(py,&self.0.base_predictions)}
);
projection!(
    boot::RefitStatistics,
    RefitStatistics,
    [missing, mean, standard_deviation, bias, ranges]
);
projection!(
    boot::RefitRange,
    RefitRange,
    [level, missing_cutoff, refit, outer]
);
impl View for boot::RefitStart {
    fn view(&self, py: Python<'_>) -> Output {
        let first = self.first_failure.as_ref().map(analysis::first_failure);
        output!(
            py,
            RefitStart,
            self,
            [
                status,
                termination,
                message,
                usable,
                cost,
                seconds,
                projected_gradient_norm,
                rank,
                iterations,
                residual_evaluations,
                jacobian_evaluations,
                optimizer,
                physical,
                active_lower,
                active_upper,
                stability_weighted_residuals,
                information_margin,
                negative_curvature
            ],
            first_failure = first.view(py)?,
            covariance_status = &self.covariance_outcome
        )
    }
}

impl View for epcsaft_eq::nlp::Iteration {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            IpoptIteration,
            self,
            [inf_pr, inf_du, mu, alpha_du, alpha_pr],
            mode = self.mode as usize,
            iteration = self.iter,
            line_search_trials = self.ls_trials,
            objective = self.obj_value,
            step_norm = self.d_norm,
            regularization = self.regularization_size
        )
    }
}
impl View for epcsaft_eq::nlp::Evidence {
    fn view(&self, py: Python<'_>) -> Output {
        use epcsaft_eq::nlp::Mode;
        let mut previous = Mode::Regular;
        let mut entries = 0;
        let mut first = None;
        for item in &self.iterations {
            if item.mode == Mode::Restoration && previous == Mode::Regular {
                entries += 1;
                first.get_or_insert(item.iter);
            }
            previous = item.mode;
        }
        output!(
            py,
            IpoptDiagnostics,
            self,
            [],
            last = self.iterations.last().cloned().view(py)?,
            first_restoration_iteration = first,
            application_return = self.application,
            restoration_entries = entries,
            callbacks = self.iterations.len()
        )
    }
}
