use super::*;
use epcsaft_fit::{lm, minimax, spectral::SpectralControls};
use std::time::Duration;

#[pyfunction(signature=(jacobian,column_scales,interest,nuisance,scales,active_bounds=Vec::new(),prior_jacobian=Vec::new()))]
fn project_information(
    py: Python<'_>,
    jacobian: Vec<f64>,
    column_scales: Vec<f64>,
    interest: Vec<usize>,
    nuisance: Vec<usize>,
    scales: Vec<f64>,
    active_bounds: Vec<usize>,
    prior_jacobian: Vec<f64>,
) -> Output {
    run(py, "project_information", move |_| {
        let width = column_scales.len();
        let matrix =
            |v: Vec<f64>| Matrix::new(v.len().checked_div(width).unwrap_or_default(), width, v);
        let j = matrix(jacobian)?;
        let prior = (!prior_jacobian.is_empty())
            .then(|| matrix(prior_jacobian))
            .transpose()?;
        let columns = info::Columns {
            column_scales: &column_scales,
            interest: &interest,
            nuisance: &nuisance,
            scales: &scales,
            active_bounds: &active_bounds,
        };
        let spectral = SpectralControls {
            relative_cutoff: policy::FIT_RANK_RECIPROCAL_CONDITION.value,
            tolerance: 8. * f64::EPSILON,
            max_sweeps: 100,
        };
        Ok(info::conditional_information(
            &j,
            prior.as_ref(),
            &columns,
            spectral,
        )?)
    })?
    .view(py)
}
#[pyfunction]
fn conditional_information(
    py: Python<'_>,
    result: &FitResult,
    interest: Vec<usize>,
    nuisance: Vec<usize>,
    scales: Vec<f64>,
) -> Output {
    let base = result.0.clone();
    run(py, "conditional_information", move |_| {
        driver::conditional_information_for_result(&base, &interest, &nuisance, &scales)
    })?
    .view(py)
}
#[pyfunction]
fn bootstrap_multiplicities(
    py: Python<'_>,
    groups: usize,
    draws: usize,
    seed: u64,
) -> PyResult<boot::Multiplicities> {
    run(py, "bootstrap_multiplicities", move |_| {
        boot::bootstrap_multiplicities(groups, draws, seed)
    })
}
#[pyfunction]
fn summarize_bootstrap(
    py: Python<'_>,
    source: &BootstrapResult,
    base: &FitResult,
    records: Vec<PyRef<'_, BootstrapRecord>>,
    levels: Vec<f64>,
) -> PyResult<BootstrapResult> {
    let data = boot::BootstrapResult {
        start_rule: source.0.start_rule.clone(),
        group_labels: source.0.group_labels.clone(),
        selected_counts: vec![0; source.0.selected_counts.len()],
        base_predictions: source.0.base_predictions.clone(),
        records: records.iter().map(|r| r.0.clone()).collect(),
        ..Default::default()
    };
    let start = boot::RefitStart {
        optimizer: base.0.optimizer.clone(),
        physical: base.0.physical.clone(),
        ..Default::default()
    };
    run(py, "summarize_bootstrap", move |_| {
        boot::summarize_bootstrap(data, &start, &levels)
    })
    .map(BootstrapResult)
}

#[pyfunction]
fn _profile_likelihood(py: Python<'_>, o: &Any<'_>) -> Output {
    let (p, r) = request(o)?;
    let base = get!(o, base, PyRef<FitResult>).0.clone();
    let grid = get!(o, grid, Vec<f64>);
    let thresholds = get!(o, thresholds, Vec<f64>)
        .into_iter()
        .map(profile::Threshold::Critical)
        .collect::<Vec<_>>();
    let noise = get!(o, noise_scale, Arg<profile::ProfileNoiseScale>).0;
    let iterations = get!(o, point_iterations, Vec<usize>);
    let seconds = get!(o, seconds, f64);
    let coordinate = get!(o, coordinate, usize);
    if coordinate >= r.coordinates.coordinates.len() {
        return Err(ParameterError::new_err(
            "profile coordinate must select a declared parameter, excluding dependent holds and measured inputs",
        ));
    }
    run(py, "profile_likelihood", move |poll| {
        driver::profile_likelihood(
            &p,
            &r,
            &base,
            driver::ProfileOptions {
                coordinate,
                grid: &grid,
                thresholds: &thresholds,
                noise,
                point_iterations: &iterations,
            },
            execution(&r, poll)?.with_limit(seconds)?,
        )
    })?
    .view(py)
}
impl View for profile::ProfilePoint {
    fn view(&self, py: Python<'_>) -> Output {
        let f = &self.fit;
        output!(
            py,
            ProfilePoint,
            f,
            [
                optimizer,
                physical,
                status,
                termination,
                message,
                usable,
                iterations,
                trial_failures,
                stability_cost
            ],
            q_k = self.q_k,
            F_PL = self.cost,
            delta = self.delta,
            delta_scaled = self.delta_scaled,
            stability_penalty_active = f.stability_cost != 0.
        )
    }
}
impl View for profile::ProfileLimit {
    fn view(&self, py: Python<'_>) -> Output {
        let status = match self.kind {
            profile::ProfileLimitKind::GridEnd => "open_at_grid_end".into(),
            profile::ProfileLimitKind::Unavailable => "unresolved".into(),
            other => label(other),
        };
        output!(
            py,
            ProfileLimit,
            self,
            [bracket, interpolated],
            status = status
        )
    }
}
projection!(
    profile::ProfileInterval,
    ProfileInterval,
    [threshold, lower, upper]
);
impl View for profile::ProfileResult {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            ProfileResult,
            self,
            [
                base_q,
                chi_square_calibrated,
                time_limit_reached,
                points,
                intervals,
                largest_delta,
                lower_minimum_point
            ],
            profile_kind = label(self.kind),
            lower_minimum_found = self.lower_minimum_point.is_some()
        )
    }
}
pub(super) fn status(name: &str) -> api::ObservationStatus {
    use api::ObservationStatus::*;
    [
        Available,
        ReferenceUnavailable,
        ThermochemistryUnavailable,
        DensityUnavailable,
        CentralSolveUnavailable,
        TopologyEvent,
        MissingMolarMass,
        NonpositiveLogArgument,
        ActionUnavailable,
        Nonfinite,
        InadmissibleTrial,
        PinnedSpecies,
    ]
    .into_iter()
    .find(|s| {
        name.split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .any(|v| v == s.as_str())
    })
    .unwrap_or(NotEvaluated)
}
pub(super) fn first_failure(cause: &lm::EvaluationError) -> api::NativeTrialFailure {
    let message = match cause {
        lm::EvaluationError::Rejected(m) | lm::EvaluationError::Failure(m) => m.clone(),
        lm::EvaluationError::Invalid(e) => format!("{e:?}"),
    };
    api::NativeTrialFailure {
        status: status(&message),
        message,
        ..Default::default()
    }
}
fn fit_summary(v: &boot::RefitStart, initial_cost: Option<f64>) -> ResultData {
    let mut out = ResultData {
        status: v.status.clone(),
        termination: v.termination.clone(),
        message: v.message.clone(),
        usable: v.usable,
        physical: v.physical.clone(),
        optimizer: v.optimizer.clone(),
        iterations: v.iterations,
        residual_evaluations: v.residual_evaluations,
        jacobian_evaluations: v.jacobian_evaluations,
        trial_failures: v.trial_failures,
        initial_cost: initial_cost.unwrap_or_default(),
        final_cost: v.cost,
        stability_cost: v.stability_cost,
        ..Default::default()
    };
    out.covariance.rank = v.rank;
    out.covariance.projected_gradient_norm = v.projected_gradient_norm;
    out.covariance.information_margin = v.information_margin;
    if let Some(cause) = &v.first_failure {
        out.failures.push(first_failure(cause));
    }
    out
}
impl View for global::GlobalSample {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            GlobalSample,
            self,
            [point],
            cost = self.evaluation.cost,
            cause = &self.evaluation.cause,
            status = status(&self.evaluation.status).view(py)?,
            stage = label(self.stage)
        )
    }
}
projection!(global::GlobalMinimum, GlobalMinimum, [members, best, cost]);
#[pyfunction]
fn _global_fit(py: Python<'_>, o: &Any<'_>) -> Output {
    let (p, r) = request(o)?;
    let x = o.getattr("controls")?;
    let de = get!(x, de, Option<Any>)
        .map(|v| -> PyResult<_> {
            Ok(read!(
                v,
                global::DifferentialEvolution,
                [population, generations, differential_weight, crossover]
            ))
        })
        .transpose()?;
    let controls = read!(
        x,
        global::GlobalFitControls,
        [
            sample_count,
            seed,
            polish_count,
            cluster_distance,
            screen_evaluation_budget,
            maximum_iterations,
            maximum_elapsed_time_seconds
        ],
        sampler = get!(x, sampler, Arg<global::GlobalSampler>).0,
        de = de
    );
    if controls.maximum_iterations == 0 {
        return Err(ParameterError::new_err(
            "positive maximum_iterations required",
        ));
    }
    if !controls.maximum_elapsed_time_seconds.is_finite()
        || !controls.maximum_elapsed_time_seconds.is_sign_positive()
        || controls.maximum_elapsed_time_seconds == 0.
    {
        return Err(ParameterError::new_err(
            "positive finite maximum_elapsed_time_seconds required",
        ));
    }
    if r.minimax.is_some() {
        return Err(ParameterError::new_err(
            "global fit does not accept minimax",
        ));
    }
    let v = run(py, "global_fit", move |poll| {
        driver::global_fit(&p, &r, &controls, execution(&r, poll)?)
    })?;
    let polished = PyList::empty(py);
    for entry in &v.polished {
        let fit = fit_summary(
            &entry.fit,
            entry.sample.and_then(|i| v.samples[i].evaluation.cost),
        );
        polished.append(output!(
            py,
            GlobalPolish,
            entry,
            [sample, declared_start],
            fit = FitResult(fit)
        )?)?;
    }
    let best = v
        .best
        .map(|i| polished.get_item(i)?.getattr("fit"))
        .transpose()?;
    output!(
        py,
        GlobalFitResult,
        v,
        [
            samples,
            generations,
            de_requested_population,
            successful_screen_samples,
            selected,
            minima,
            screen_evaluations,
            polish_evaluations,
            declared_start_guarantee_established
        ],
        polished = polished,
        best_index = v.best,
        best = best,
        de_status = label(v.de_status),
        budget_stop = label(v.budget_stop),
        reproducible = v.budget_stop != global::GlobalBudgetStop::Time
    )
}

#[pyfunction]
fn _pareto(py: Python<'_>, o: &Any<'_>) -> Output {
    let (p, r) = request(o)?;
    if r.observations
        .iter()
        .any(|row| row.kind == obs::ObservationKind::Stability)
    {
        return Err(ParameterError::new_err(
            "Pareto does not accept stability observations",
        ));
    }
    let m = o.getattr("method")?;
    let method = if m.is_instance(&class(py, "EpsilonConstraint")?)? {
        pareto::Method::EpsilonConstraint {
            primary: get!(m, primary),
            levels: get!(m, levels),
        }
    } else {
        pareto::Method::Augmented {
            weights: get!(m, weights),
            augmentation: get!(m, augmentation),
        }
    };
    let seconds = get!(o, shared_seconds, f64);
    let mut shared_time = Duration::try_from_secs_f64(seconds)
        .map_err(|_| ParameterError::new_err("invalid shared seconds"))?;
    // Duration rounds to nanoseconds, but a positive, sub-tick budget still
    // requests a timed run and must reach the native deadline check.
    if shared_time.is_zero() && seconds != 0. {
        shared_time = Duration::from_nanos(1);
    }
    let controls = minimax::Controls {
        start: vec![],
        bounds: vec![],
        tolerance: get!(o, tolerance),
        activity_distance: policy::FIT_ACTIVE_BOUND_DISTANCE.value,
        max_iterations: r.controls.maximum_iterations,
        time_limit: shared_time,
        curvature: epcsaft_eq::nlp::Curvature::LimitedMemory,
    };
    let sweep = pareto::Request {
        controls,
        anchor_controls: lm::LmControls::ceres(
            r.controls.maximum_iterations.try_into().unwrap_or_default(),
        ),
        groups: get!(o, objectives),
        weights: r.weights.clone(),
        method,
        shared_iterations: get!(o, shared_iterations),
        shared_time,
    };
    let v = run(py, "pareto", |_| {
        driver::pareto_fit(&p, &r, sweep).map_err(|e| match e {
            FitError::Invalid("Pareto requires ordinary least squares") => FitError::Invalid(
                "Pareto does not support robust loss, priors, uncertainty, minimax or stability",
            ),
            FitError::Defect(msg) => FitError::Defect(
                msg.replace(
                    "objective count or shared budget",
                    "at least two objectives and a positive shared budget required",
                )
                .replace(
                    "overlapping, empty or invalid objective groups",
                    "overlapping, empty or invalid objective groups, expected positive-weight rows",
                )
                .replace("invalid primary or level", "invalid primary or levels")
                .replace(
                    "invalid augmentation or objective weights",
                    "invalid augmentation or non-positive weight",
                )
                .replace(
                    "invalid fit controls, bounds or start",
                    "invalid tolerance, fit controls, bounds or start",
                ),
            ),
            other => other,
        })
    })?;
    let mut anchors = vec![];
    for a in v.anchors {
        let out = match a {
            Ok(s) => {
                let physical = r.coordinates.physical(&s.x).map_err(kernel)?;
                let cost = s.initial_cost;
                fit_summary(&boot::RefitStart::from_solution(s, 0, physical), Some(cost))
            }
            Err(e) => ResultData {
                message: format!("{e:?}"),
                ..Default::default()
            },
        };
        anchors.push(FitResult(out))
    }
    let points = PyList::empty(py);
    for x in &v.points {
        let d = x.solution.as_ref().and_then(|s| s.diagnostics.as_ref());
        let physical = if x.optimizer.is_empty() {
            vec![]
        } else {
            r.coordinates.physical(&x.optimizer).map_err(kernel)?
        };
        let costs = x.costs().cloned().unwrap_or_default();
        let solver = x
            .solution
            .as_ref()
            .map(|v| label(v.outcome.status))
            .unwrap_or_default();
        points.append(output!(
            py,
            ParetoPoint,
            x,
            [
                iterations,
                start,
                optimizer,
                dominated,
                ideal_improved,
                duplicate_of
            ],
            status = label(&x.status),
            message = x.rejection.as_deref().unwrap_or_default(),
            solver_status = solver,
            application_status = x
                .solution
                .as_ref()
                .and_then(|v| v.outcome.evidence.application),
            physical = physical,
            f = costs.f,
            normalized = costs.normalized,
            usable = x.usable(),
            nondominated = x.nondominated(),
            feasible = d.is_some_and(|v| v.feasible),
            stationary = d.is_some_and(|v| v.stationary),
            primal = d.map(|v| v.primal),
            stationarity = d.map(|v| v.stationarity),
            dual_sign = d.map(|v| v.dual_sign),
            complementarity = d.map(|v| v.complementarity),
            failures = PyList::empty(py)
        )?)?;
    }
    output!(
        py,
        ParetoResult,
        v,
        [payoff, scales, no_tradeoff],
        anchors = anchors,
        points = points,
        ideal_estimate = v.ideal,
        nadir_estimate = v.nadir,
        stop = v.stop.map_or_else(|| "none".into(), label)
    )
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    functions!(
        m,
        project_information,
        conditional_information,
        bootstrap_multiplicities,
        summarize_bootstrap,
        _global_fit,
        _profile_likelihood,
        _pareto
    );
    Ok(())
}
