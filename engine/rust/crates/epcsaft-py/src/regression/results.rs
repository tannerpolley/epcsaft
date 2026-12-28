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
        rank,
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
        solved_observation(py, self, &[])
    }
}
fn solved_observation(
    py: Python<'_>,
    result: &eq::DeclaredResult,
    affinities: &[Option<f64>],
) -> Output {
    let state = result.state();
    let phases = state.map_or(&[][..], |s| s.phases.as_slice());
    let attempt = result
        .attempts()
        .last()
        .map(|a| member(py, "Attempt", &format!("{:?}", a.kind)))
        .transpose()?;
    output!(
        py,
        _SolvedObservation,
        result,
        [],
        success = result.success(),
        solid_affinity_decades = affinities,
        attempt = attempt,
        requested_tolerance_met = result.requested_tolerance_met(),
        residual_norm = result.residual_norm(),
        coordinates = result.coordinates(),
        temperature = state.map(|s| s.temperature),
        pressure = state.map(|s| s.pressure),
        amounts = phases.iter().map(|f| f.amount).collect::<Vec<_>>(),
        mole_fractions = phases
            .iter()
            .map(equilibrium::solve::mole_fractions)
            .collect::<PyResult<Vec<_>>>()?
            .concat(),
        molar_densities = phases
            .iter()
            .map(equilibrium::solve::density)
            .collect::<Vec<_>>(),
        packing_fractions = phases.iter().map(|f| f.eta).collect::<Vec<_>>()
    )
}
fn loading_error(py: Python<'_>, loading: f64, radius: f64) -> Output {
    class(py, "project_numerical_estimate")?
        .call1((loading, loading, radius, false, false))
        .map(Bound::unbind)
}
impl View for eq::LoadingNode {
    fn view(&self, py: Python<'_>) -> Output {
        let state = self.diagnostics().view(py)?;
        let estimates = state.getattr(py, "numerical_estimates")?;
        let e = &self.local_estimates;
        let local = output!(
            py,
            EquilibriumNumericalEstimates,
            e,
            [physical_scale, row_floor],
            basis = "equilibrated",
            cause = "",
            rank = e.coordinates.factor.rank,
            dimension = e.residual.len(),
            precision_bits = f64::MANTISSA_DIGITS,
            condition = e.coordinates.factor.condition,
            inverse_norm = e.coordinates.factor.inverse_norm,
            backward_error = e.coordinates.solve.backward_error,
            residuals = &e.residual,
            loading = loading_error(py, self.loading, self.loading_error)?
        )?;
        let a = &self.action;
        let d = output!(
            py,
            SolvedStateActionDiagnostics,
            a,
            [rank],
            equation_count = self.state.coordinates().len(),
            state_dimension = self.state.coordinates().len(),
            condition_estimate = a.condition,
            maximum_linear_residual = a.maximum_backward_error,
            central_residual = self.state.residual_norm(),
            central_floor = self.diagnostics().floor,
            state_factorizations = usize::from(a.rank.is_some())
        )?;
        output!(
            py,
            SaturationNode,
            self,
            [
                loading,
                mismatch,
                slope,
                prior_start,
                driver_attempts,
                action_seconds,
                estimate_seconds
            ],
            state = state,
            estimates = estimates,
            local_estimates = local,
            action_diagnostics = d,
            action_cause = ""
        )
    }
}
impl View for eq::LoadingCandidate {
    fn view(&self, py: Python<'_>) -> Output {
        let state = self.diagnostics().view(py)?;
        let estimates = state.getattr(py, "numerical_estimates")?;
        let operands = PyList::empty(py);
        if let Some(radius) = self.radius.get(self.loading_column) {
            let add = |name: &str, v: f64, error: Object| -> PyResult<()> {
                operands.append(output!(
                    py,
                    SaturationOperand,
                    self,
                    [],
                    quantity = member(py, "Quantity", name)?,
                    value = v,
                    error = error
                )?)
            };
            add(
                "Linear",
                self.loading,
                loading_error(py, self.loading, *radius)?,
            )?;
            for name in ["temperature", "pressure"] {
                add(
                    "Linear",
                    state.getattr(py, name)?.extract(py)?,
                    estimates.getattr(py, name)?,
                )?;
            }
            let append = |i: usize, field: &str, errors: &str, kind: &str| -> PyResult<()> {
                add(
                    kind,
                    state.getattr(py, field)?.bind(py).get_item(i)?.extract()?,
                    estimates
                        .getattr(py, errors)?
                        .bind(py)
                        .get_item(i)?
                        .unbind(),
                )
            };
            for i in 0..state.getattr(py, "amounts")?.bind(py).len()? {
                append(i, "molar_densities", "densities", "Positive")?;
                append(i, "packing_fractions", "packing", "Positive")?;
                append(i, "amounts", "amounts", "Linear")?;
            }
            for i in 0..state.getattr(py, "mole_fractions")?.bind(py).len()? {
                append(i, "mole_fractions", "composition", "Linear")?;
            }
        }
        output!(
            py,
            SaturationCandidate,
            self,
            [],
            state = state,
            operands = operands
        )
    }
}
impl View for eq::LoadingReport {
    fn view(&self, py: Python<'_>) -> Output {
        let a = &self.search.affine;
        let declaration = output!(
            py,
            AffineLoading,
            a,
            [initial, direction, lower, upper, seed],
            pressure = a.pressure_pa
        )?;
        let w = self.work_at_entry;
        let rejected = PyList::empty(py);
        for (state, &loading) in self.rejected.iter().zip(&self.rejected_loadings) {
            rejected.append(output!(
                py,
                SaturationNode,
                state,
                [],
                loading = loading,
                state = state.diagnostics().view(py)?,
                driver_attempts = state.work_consumed().attempts,
                action_cause = format!("{:?}", state.failure())
            )?)?;
        }
        let candidates = self.candidates.view(py)?;
        let comparisons = PyList::empty(py);
        for (i, _) in self
            .candidates
            .iter()
            .enumerate()
            .filter(|(_, c)| c.admitted)
        {
            let left = candidates.bind(py).get_item(i)?.getattr("operands")?;
            for (j, _) in self.candidates[..i]
                .iter()
                .enumerate()
                .filter(|(_, c)| c.admitted)
            {
                let right = candidates.bind(py).get_item(j)?.getattr("operands")?;
                let operands = PyList::empty(py);
                for (x, y) in left.try_iter()?.zip(right.try_iter()?) {
                    let (x, y) = (x?, y?);
                    operands.append(class(py, "compare_equilibrium_quantity")?.call1((
                        x.getattr("quantity")?,
                        x.getattr("value")?,
                        y.getattr("value")?,
                        0.,
                        x.getattr("error")?,
                        y.getattr("error")?,
                        class(py, "ComparisonEligibility")?.call0()?,
                        member(py, "ComparisonMode", "EstimatedError")?,
                    ))?)?;
                }
                let identity = if self.groups.iter().any(|g| g.contains(&i) && g.contains(&j)) {
                    "duplicate"
                } else if self.groups.iter().any(|g| g.contains(&i)) {
                    "distinct"
                } else {
                    "unresolved"
                };
                comparisons.append(output!(
                    py,
                    SaturationComparison,
                    c,
                    [],
                    left = i,
                    right = j,
                    identity = identity,
                    operands = operands
                )?)?;
            }
        }
        output!(
            py,
            SaturationSearch,
            self,
            [
                nodes,
                accepted,
                groups,
                complete,
                first_numerical_failure,
                refusal_convergence,
                refused_operation
            ],
            brackets = self.brackets.len(),
            events = self
                .brackets
                .iter()
                .map(|&[i, j]| (i, j))
                .collect::<Vec<_>>(),
            candidates = candidates,
            comparisons = comparisons,
            rejected_starts = rejected,
            causes = self
                .unresolved
                .iter()
                .map(|e| format!("{e:?}"))
                .collect::<Vec<_>>(),
            grid = &self.search.grid,
            loading_cap = self.search.loading_cap,
            declaration = declaration,
            iterations = self.work.iterations,
            evaluations = self.work.evaluations,
            hessian_calls = self.work.hessian_calls,
            attempts = self.work.attempts,
            work_at_entry = (w.iterations, w.evaluations, w.hessian_calls, w.attempts),
            uniqueness_scope = if self.search.loading_cap.is_some() {
                "first detected crossing through the source cap"
            } else {
                "unique within the declared search"
            },
            detection_limits = "unsampled tangencies, paired crossings or multiple roots in a cell, turns between nodes and undiscovered branches can escape detection"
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
        let Some(v) = &self.0.mixing else {
            return Ok(py.None());
        };
        reference::mixing_view(
            py,
            v,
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
        match self.0.insertion.as_deref().cloned() {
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
            fn solved(&self, py: Python<'_>) -> Output {
                self.0.solved.as_ref().map_or_else(|| Ok(py.None()), |s| solved_observation(py, s, &self.0.solid_affinity_decades))
            }
            #[getter]
            fn final_solved(&self,py:Python<'_>)->Output{
                if let Some(s)=&self.0.final_solved{return s.view(py)}
                if let Some(report)=&self.0.saturation && let Some(i)=report.accepted && self.0.cap_branch!="source_cap"{
                    return report.candidates[i].state.view(py)
                }
                Ok(py.None())
            }
            #[getter]
            fn countercurrent_stages(&self, py: Python<'_>) -> PyResult<Vec<Object>> {
                self.0.stages.iter().map(|s| s.solved.view(py)).collect()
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
