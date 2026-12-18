use super::*;
use epcsaft_fit::point::NativeLogTargetEvaluator;

fn admit(
    model: &props::HelmholtzModel,
    row: &obs::Observation,
    laws: &c::CalibrationLaws,
) -> Native<()> {
    use obs::ObservationKind::*;
    let Err(cause) = obs::validate_declaration_with(row, model, laws) else {
        return Ok(());
    };
    if !matches!(
        cause,
        api::ObservationStatus::InadmissibleTrial | api::ObservationStatus::NonpositiveLogArgument
    ) {
        return Ok(());
    }
    let message = match row.kind {
        _ if row.form == obs::ResidualForm::LogRatio && !row.observed.is_sign_positive() => {
            "positive LogRatio observation required"
        }
        PhaseBulkRelativePermittivity if !model.parameters().fixed.permittivity_form.declared() => {
            "bulk relative permittivity requires a declared permittivity form"
        }
        EnthalpyOfVaporization => {
            let phases = row
                .problem
                .as_ref()
                .map(|p| p.topology().phases())
                .unwrap_or_default();
            if phases.iter().any(|p| p.support.len() != 1) {
                "enthalpy of vaporization requires a single supported component"
            } else if phases
                .get(row.phase)
                .is_none_or(|p| p.kind != eq::PhaseKind::Vapor)
                || phases
                    .get(row.denominator_phase)
                    .is_none_or(|p| p.kind != eq::PhaseKind::Liquid)
            {
                "enthalpy of vaporization requires vapor phase over liquid phase"
            } else {
                "enthalpy of vaporization requires a pure saturation declaration"
            }
        }
        SolidSaturationIndex => {
            "solid saturation index requires a Pinned(0) solid at fixed temperature"
        }
        MixtureOsmoticCoefficient
            if model.validate_electroneutrality(&row.composition).is_err() =>
        {
            "invalid or non-electroneutral mixture composition"
        }
        ExcessVolume | ExcessEnthalpy => "invalid mixture or pure branch declaration",
        HenryConstant | InfiniteDilutionActivityCoefficient
            if row.branch != props::density::DensityBranch::Liquid =>
        {
            "insertion requires a liquid background"
        }
        HenryConstant | InfiniteDilutionActivityCoefficient => {
            "insertion requires a single absent solute"
        }
        SecondVirial | ThirdVirial
            if model
                .parameters()
                .fixed
                .charge_number
                .iter()
                .any(|&z| z != 0) =>
        {
            "virial observations require a neutral model"
        }
        CellPotential if !laws.contains_key(&row.reaction) => {
            "cell potential requires a named calibration law"
        }
        CellPotential
            if !row.electron_count.is_normal() || row.electron_count.is_sign_negative() =>
        {
            "positive electron count required"
        }
        CellPotential => "cell potential requires charge-neutral activity terms",
        _ => {
            return Err(FitError::Defect(format!(
                "{:?}: {}",
                row.kind,
                cause.as_str()
            )));
        }
    };
    Err(FitError::Invalid(message))
}
#[pyfunction(signature=(model,observation,supplied_trials=None,component_ids=Vec::new(),*,start=None,work_limits=None,calibration_laws=None))]
fn predict(
    py: Python<'_>,
    model: &model::HelmholtzModel,
    observation: &Any<'_>,
    supplied_trials: Option<&stability::PreparedSuppliedTrials>,
    component_ids: Vec<String>,
    start: Option<&Prediction>,
    work_limits: Option<&Any<'_>>,
    calibration_laws: Option<&Any<'_>>,
) -> PyResult<Prediction> {
    let declaration = decl::Model::eos(model, component_ids.clone())?;
    let row = inputs::observation(&declaration, observation)?;
    let laws = laws(calibration_laws)?;
    let model = model.inner.clone();
    let previous = start.map(|p| p.0.clone());
    let supplied = supplied_trials.map(|v| Arc::new(v.0.clone()));
    let limits = work_limits.map(decl::limits).transpose()?;
    let options = model.solver_options().clone();
    let source = obs::spec(row.kind)
        .insertion
        .then(|| (model.clone(), row.clone()));
    let result = run(py, "predict", move |_| {
        admit(&model, &row, &laws)?;
        if row.kind == obs::ObservationKind::CellPotential
            && let Some(p) = &row.problem
            && p.inputs().reactions.is_empty()
            && p.inputs().solids.is_empty()
            && let Some(x) = p.feed_composition()
            && row
                .log_terms
                .iter()
                .any(|(_, t)| t.species.iter().any(|&i| x.get(i) == Some(&0.)))
        {
            return Err(FitError::Invalid("cell activity is nonpositive"));
        }
        let mut work = limits.as_ref().map(eq::DriverLimits::new);
        let opts = obs::PredictOptions {
            start: previous.as_ref().and_then(|p| p.solved.as_deref()),
            previous: previous.as_ref(),
            prepared: previous.as_ref().and_then(|p| p.compiled.clone()),
            supplied,
            component_ids,
            calibration_laws: Some(&laws),
            recover_bubble: true,
            ..Default::default()
        };
        let mut result = obs::predict_with(&model, &row, opts, None, work.as_mut());
        if row.kind == obs::ObservationKind::CellPotential
            && result.status == api::ObservationStatus::NonpositiveLogArgument
        {
            return Err(FitError::Invalid("cell activity is nonpositive"));
        }
        if result.status == api::ObservationStatus::ThermochemistryUnavailable
            && matches!(
                row.kind,
                obs::ObservationKind::SpeedOfSound
                    | obs::ObservationKind::JouleThomson
                    | obs::ObservationKind::IsochoricHeatCapacity
                    | obs::ObservationKind::IsobaricHeatCapacity
            )
        {
            let detail = model.thermochemistry().map_or(Some("missing_record"), |t| {
                t.component_intervals
                    .iter()
                    .zip(&row.composition)
                    .any(|(entries, &x)| {
                        x != 0. && props::ideal::interval(entries, row.temperature).is_none()
                    })
                    .then_some("outside_interval")
            });
            if let Some(reason) = detail {
                result.message.push_str(&format!(": {reason}"));
            }
        }
        Ok(result)
    })?;
    Ok(Prediction(result, options, source))
}
#[pyfunction(signature=(model,observation,calibration_laws=None))]
fn differentiate(
    py: Python<'_>,
    model: &model::HelmholtzModel,
    observation: &Any<'_>,
    calibration_laws: Option<&Any<'_>>,
) -> Output {
    let row = inputs::observation(&decl::Model::eos(model, vec![])?, observation)?;
    let model = model.inner.clone();
    let laws = laws(calibration_laws)?;
    run(py, "differentiate", move |_| {
        admit(&model, &row, &laws)?;
        let p = obs::predict_with(
            &model,
            &row,
            obs::PredictOptions {
                calibration_laws: Some(&laws),
                recover_bubble: true,
                ..Default::default()
            },
            None,
            None,
        );
        let mut gradient = obs::differentiate_with(&model, &row, &p, &laws);
        for (i, c) in gradient.virial_columns.iter().enumerate() {
            if c.status != props::VirialParameterStatus::Available {
                gradient
                    .message
                    .push_str(&format!(" column {i}: {:?}", c.status));
            }
        }
        Ok(gradient)
    })?
    .view(py)
}
#[pyfunction]
fn _fit(py: Python<'_>, o: &Any<'_>) -> Output {
    let (p, r) = request(o)?;
    let m = model(&p, &r)?;
    let rows = list(o, "prediction_rows", |v| observation(&m, v))?;
    let starts = get!(o, starts, Option<Vec<Vec<f64>>>);
    if let Some((base, draws, levels)) = get!(
        o,
        bootstrap,
        Option<(PyRef<FitResult>, Vec<Vec<usize>>, Vec<f64>)>
    ) {
        let base = base.0.clone();
        let draws = draws
            .into_iter()
            .map(boot::Resample::Multiplicities)
            .collect::<Vec<_>>();
        return BootstrapResult(run(py, "fit", move |poll| {
            driver::bootstrap_fit(
                &p,
                &r,
                &base,
                driver::BootstrapOptions {
                    draws: &draws,
                    levels: &levels,
                    starts: starts.as_deref(),
                    predictions: &rows,
                },
                execution(&r, poll)?,
            )
        })?)
        .into_py_any(py);
    }
    if let Some(starts) = starts {
        let iterations = get!(o, iterations, Option<i32>)
            .unwrap_or(r.controls.maximum_iterations)
            .try_into()
            .map_err(|_| ParameterError::new_err("shared iterations"))?;
        let seconds =
            get!(o, seconds, Option<f64>).unwrap_or(r.controls.maximum_elapsed_time_seconds);
        return run_owned(py, "fit", move |poll| {
            driver::fit_sequence_with_interrupt(&p, &r, &starts, iterations, seconds, &rows, poll)
        })?
        .view(py);
    }
    FitResult(run_owned(py, "fit", move |poll| {
        let mut result = driver::fit_start_with_interrupt(&p, &r,None, &rows, poll)?;
        if result.status == "invalid_setup" && !r.observations.is_empty() {
            if result.message.contains("observations and positive fit budgets required") {
                result.message = "fit controls: maximum_iterations and maximum_elapsed_time_seconds must be set and positive".into();
            } else if !p.fixed.permittivity_form.declared()
                && r.observations.iter().enumerate().any(|(i,row)|
                    row.kind == obs::ObservationKind::PhaseBulkRelativePermittivity &&
                    result.message == format!("observation {i}: inadmissible_trial")) {
                result.message.push_str(": bulk relative permittivity requires a declared permittivity form");
            }
        }
        Ok(result)
    })?)
    .into_py_any(py)
}
#[pyfunction]
fn _evaluate_minimax(py: Python<'_>, o: &Any<'_>) -> PyResult<FitResult> {
    let (p, r) = request(o)?;
    let x = get!(o, optimizer, Vec<f64>);
    run_owned(py, "evaluate_minimax", move |poll| {
        driver::fit_minimax_with_interrupt(&p, &r, Some(&x), poll)
    })
    .map(FitResult)
}
#[pyfunction]
fn _evaluate_checks(py: Python<'_>, o: &Any<'_>) -> Output {
    let (p, r) = request(o)?;
    run(py, "evaluate_checks", move |poll| {
        driver::evaluate_checks_with_interrupt(&r, &p, poll)
    })?
    .view(py)
}
// Return the exact manufactured experiment, including child declarations.
fn update_problem(item: &Any<'_>, p: &eq::DeclaredProblem) -> PyResult<()> {
    update_reactions(item, &p.inputs().reactions)?;
    let solids = get!(item, solids, Vec<Any>);
    for (solid, native) in solids.iter().zip(&p.inputs().solids) {
        update_law(solid, &native.dissolution)?;
    }
    item.setattr("solids", solids)
}
fn update_reactions(item: &Any<'_>, laws: &[eq::ReactionSpec]) -> PyResult<()> {
    let reactions = get!(item, reactions, Vec<Any>);
    for (reaction, native) in reactions.iter().zip(laws) {
        update_law(reaction, native)?;
    }
    item.setattr("reactions", reactions)
}
fn update_law(reaction: &Any<'_>, native: &eq::ReactionSpec) -> PyResult<()> {
    if let eq::ReactionLaw::Correlation(law) = &native.law {
        let [a, b, c, d, e, f] = law.coefficients;
        reaction.setattr("equilibrium_constant", reaction.py().None())?;
        reaction.setattr(
            "correlation",
            records::ReactionLogPolynomial {
                a,
                b,
                c,
                d,
                e,
                f,
                reference_temperature: law.reference_temperature,
                temperature_min: law.temperature_min,
                temperature_max: law.temperature_max,
                standard_state_id: law.standard_state_id.clone(),
            },
        )?;
    }
    Ok(())
}
fn update_observation(item: &Any<'_>, row: &obs::Observation) -> PyResult<()> {
    item.setattr("observed", row.observed)?;
    if row.problem.is_none() && !row.reactions.is_empty() {
        update_reactions(&item.getattr("problem")?, &row.reactions)?;
    }
    for (name, problem) in [
        ("problem", &row.problem),
        ("final_problem", &row.final_problem),
        ("pressure_reference", &row.pressure_reference),
    ] {
        if let Some(p) = problem {
            update_problem(&item.getattr(name)?, p)?;
        }
    }
    for ((_, term), (_, child)) in get!(item, log_terms, Vec<(f64, Any)>)
        .iter()
        .zip(&row.log_terms)
    {
        update_observation(term, child)?;
    }
    if let Some(c) = &row.countercurrent {
        for (stage, p) in get!(item.getattr("countercurrent")?, stages, Vec<Any>)
            .iter()
            .zip(&c.stages)
        {
            update_problem(stage, p)?;
        }
    }
    Ok(())
}
#[pyfunction]
fn _observations_at(py: Python<'_>, o: &Any<'_>) -> Output {
    let (p, r) = request(o)?;
    let x = get!(o, optimizer, Vec<f64>);
    let errors = get!(o, errors, Vec<f64>);
    let rows = run(py, "observations_at", move |poll| {
        driver::observations_at_with_interrupt(&p, &r, &x, &errors, poll)
    })?;
    let out = PyList::empty(py);
    let snapshot = class(py, "_snapshot")?;
    for (source, row) in get!(o, observations, Vec<Any>).iter().zip(rows) {
        let item = snapshot.call1((source,))?;
        update_observation(&item, &row)?;
        out.append(item)?;
    }
    Ok(out.into_any().unbind())
}
fn evaluate(
    py: Python<'_>,
    o: &Any<'_>,
    columns: bool,
) -> PyResult<(evaluator::ObservationEvaluation, SolverOptions)> {
    let (p, r) = request(o)?;
    let x = get!(o, optimizer, Vec<f64>);
    // Admit source slots before a trial overwrites them. In particular a
    // trial value cannot activate a polar term absent from the seed.
    let mut polar = false;
    for target in r.coordinates.active_parameters() {
        let family = match target.family {
            c::ParameterFamily::DipoleMoment => props::ParameterFamily::DipoleMoment,
            c::ParameterFamily::QuadrupoleMoment => props::ParameterFamily::QuadrupoleMoment,
            c::ParameterFamily::MsaDiameter => props::ParameterFamily::MsaDiameter,
            _ => continue,
        };
        polar |= family != props::ParameterFamily::MsaDiameter;
        props::ActiveParameter {
            family,
            indices: target.indices,
        }
        .validate(&p)
        .map_err(errors::native)?;
    }
    run(py, "evaluate_observations", move |poll| {
        if polar
            && matches!(
                r.coordinates.jacobian(),
                Err(epcsaft_fit::Error::InvalidInput)
            )
        {
            return Err(FitError::Invalid(
                "invalid polar chart: check the physical lower bound and coordinate targets",
            ));
        }
        let mut ev = evaluator::ObservationEvaluator::new(&p, &r)?;
        if r.observations.iter().any(|row| {
            matches!(
                row.kind,
                obs::ObservationKind::SolvationGibbsEnergy
                    | obs::ObservationKind::TransferGibbsEnergy
            ) && row.species.len() != 1
        }) {
            return Err(FitError::Invalid("observation selected ion"));
        }
        if let Err(e) = ev.evaluate_with(&x, columns, poll) {
            return Err(ev.failures.last().map_or(e, |f| {
                if f.message.contains("outside optimizer box") {
                    FitError::Invalid("optimizer point outside bounds")
                } else {
                    FitError::Defect(f.message.clone())
                }
            }));
        }
        // The one-shot Python request owns the evaluator and its accepted point.
        let v = ev
            .accepted
            .expect("successful evaluation retained its point");
        Ok((v, r.controls.solver_options))
    })
}
#[pyfunction]
fn _evaluate_coordinates(py: Python<'_>, o: &Any<'_>) -> Output {
    evaluate(py, o, false)?.0.chart.view(py)
}
// Resolve each run of identical statuses once, keeping the enum mapping in View.
fn status_list(py: Python<'_>, statuses: &[api::ObservationStatus]) -> Output {
    let list = PyList::empty(py);
    for run in statuses.chunk_by(|a, b| a == b) {
        let value = run[0].view(py)?;
        for _ in run {
            list.append(&value)?;
        }
    }
    Ok(list.into_any().unbind())
}
#[pyfunction]
fn _evaluate_observations(py: Python<'_>, o: &Any<'_>) -> Output {
    let (v, opts) = evaluate(py, o, true)?;
    let mut out = ResultData::default();
    driver::publish_candidate(&mut out, &v);
    let failure = v
        .centers
        .iter()
        .position(|p| p.first_numerical_failure.is_some())
        .unwrap_or(v.centers.len());
    // Measurement evidence is indexed by observation even when a row
    // does not carry a pressure-closed or equilibrium state.
    let mut densities = Vec::new();
    let mut references = Vec::new();
    if v.reconciliation.is_some() {
        for center in &v.centers {
            densities.push(
                center
                    .solved
                    .as_ref()
                    .and_then(|s| s.state())
                    .map(|s| {
                        s.phases
                            .iter()
                            .map(equilibrium::solve::density)
                            .collect::<Vec<_>>()
                    })
                    .unwrap_or_default(),
            );
            // The native observation center does not publish its reference cache.
            references.push(Vec::<f64>::new());
        }
    }
    output!(
        py,
        ObservationEvaluation,
        v,
        [
            predictions,
            gradient,
            optimizer_gradient,
            residual_optimizer_gradient,
            chart,
            reconciliation,
            data_cost,
            stability_cost
        ],
        statuses = status_list(py, &v.statuses)?,
        stability_predictions = out.stability_predictions.view(py)?,
        saturation_predictions = out.saturation_predictions.view(py)?,
        first_numerical_failure = out.first_numerical_failure.view(py)?,
        first_numerical_failure_observation = failure,
        state_densities = densities,
        reference_values = references,
        solver_options = diagnostics::option_rows(py, &opts, &diagnostics::OPTIONS)?
    )
}

#[pyclass(module = "epcsaft._core")]
struct Target(NativeLogTargetEvaluator);
#[pymethods]
impl Target {
    fn __call__(&mut self, py: Python<'_>, point: Vec<f64>) -> Output {
        run(py, "log_target", |poll| self.0.evaluate_with(&point, poll))?.view(py)
    }
}
#[pyfunction]
fn _log_target(py: Python<'_>, o: &Any<'_>) -> PyResult<Target> {
    let (p, r) = request(o)?;
    run(py, "log_target", move |_| {
        NativeLogTargetEvaluator::new(&p, &r)
    })
    .map(Target)
}
#[pyfunction]
fn _score_design(py: Python<'_>, o: &Any<'_>) -> Output {
    let (p, mut r) = request(o)?;
    let m = model(&p, &r)?;
    let convert = |x: &Any<'_>| {
        Ok(read!(
            x,
            driver::DesignCandidate,
            [weight, measurement_row],
            observation = observation(&m, &x.getattr("observation")?)?
        ))
    };
    let candidates = list(o, "candidates", convert)?;
    let predictions = if o.getattr("prediction_set")?.is_none() {
        None
    } else {
        Some(list(o, "prediction_set", convert)?)
    };
    collect_laws(
        &mut r,
        candidates
            .iter()
            .chain(predictions.iter().flatten())
            .map(|c| &c.observation),
    );
    let point = get!(o, point, Vec<f64>);
    let greedy = get!(o, greedy_count, usize);
    run(py, "score_design", move |poll| {
        driver::score_design_with_interrupt(
            &p,
            &r,
            &point,
            &candidates,
            predictions.as_deref(),
            greedy,
            poll,
        )
    })?
    .view(py)
}
fn design_status(
    outcome: design::DesignStatus,
    failure: Option<&String>,
) -> (String, Option<api::NativeTrialFailure>) {
    let Some(reason) = failure else {
        return (label(outcome), None);
    };
    let status = if outcome == design::DesignStatus::OutsideBounds {
        api::ObservationStatus::InadmissibleTrial
    } else {
        analysis::status(reason)
    };
    (
        if outcome == design::DesignStatus::EvaluationFailed {
            status.as_str().into()
        } else {
            label(outcome)
        },
        Some(api::NativeTrialFailure {
            message: reason.clone(),
            status,
            ..Default::default()
        }),
    )
}
impl View for design::LogTargetResult {
    fn view(&self, py: Python<'_>) -> Output {
        let (status, failure) = design_status(self.outcome, self.failure.as_ref());
        output!(
            py,
            LogTargetResult,
            self,
            [
                outcome,
                target_kind,
                data_term,
                prior_term,
                log_target,
                column_roles,
                gradient,
                base_gradient
            ],
            status = status,
            failure = failure.view(py)?
        )
    }
}
impl View for design::DesignScore {
    fn view(&self, py: Python<'_>) -> Output {
        let (status, failure) = design_status(self.outcome, self.failure.as_ref());
        output!(
            py,
            DesignScore,
            self,
            [outcome, row, delta_d, lambda_min, g],
            status = status,
            failure = failure.view(py)?
        )
    }
}
projection!(
    design::DesignStep,
    DesignStep,
    [candidate, log_determinant, lambda_min, g]
);
impl View for design::DesignResult {
    fn view(&self, py: Python<'_>) -> Output {
        output!(
            py,
            DesignResult,
            self,
            [
                outcome,
                failure,
                rank,
                log_determinant,
                lambda_min,
                g,
                candidates,
                predictions,
                greedy
            ],
            status = label(self.outcome)
        )
    }
}
pub fn register(m: &Bound<'_, PyModule>) -> PyResult<()> {
    functions!(
        m,
        predict,
        differentiate,
        _fit,
        _evaluate_coordinates,
        _evaluate_checks,
        _evaluate_minimax,
        _evaluate_observations,
        _observations_at,
        _log_target,
        _score_design
    );
    Ok(())
}

#[test]
fn packet_order_jacobian_and_validation_follow_each_call() {
    crate::equilibrium::binding_test(cr#"
doc = ParameterDocument()
doc.component_ids = ["a"]
doc.base_choice = "pc-saft"
doc.association_choice = doc.polar_choice = doc.electrolyte_choice = doc.permittivity_choice = "none"
entries = []
for field, value, unit in [("charge_number", 0., "elementary-charge"),
                           ("segment_count", 1., "dimensionless"),
                           ("sigma_constant", 3.7039, "angstrom"),
                           ("dispersion_energy_over_k", 150.03, "kelvin"),
                           ("molar_mass", 16.043, "gram / mole")]:
    e = ParameterEntry()
    e.field, e.identity, e.index, e.magnitude, e.unit = field, field, [0], value, unit
    entries.append(e)
doc.entries = entries
parameters = build_parameters(doc)
target = CoordinateTarget()
target.indices = [0]
coord = Coordinate()
coord.targets, coord.origin, coord.lower, coord.upper = [target], 1., .5, 1.5
def density_row(t):
    row = Observation()
    row.temperature, row.pressure, row.composition, row.branch = t, 1e5, [1.], DensityBranch.Vapor
    return row
def evaluate(rows):
    result = evaluate_observations(parameters, [coord], [0.], [], rows)
    assert result.statuses == [ObservationStatus.Available] * len(rows)
    return list(zip(result.predictions, result.optimizer_gradient, strict=True))
a, b = density_row(300.), density_row(320.)
x, y = evaluate([a, b])
assert x != y and x[1] != 0 and evaluate([b, a, b]) == [y, x, y]
a.temperature = b.temperature
assert evaluate([a, b]) == [y, y]
a.form = ResidualForm.LogRatio
a.observed = -1.
try:
    evaluate([b, a])
except ParameterError as error:
    assert "positive LogRatio observation" in str(error)
else:
    raise AssertionError("mutated invalid observation accepted")
"#);
}
