//! Native regression orchestration. The seed supplies immutable model structure,
//! while the request supplies the chart, observations and statistical assumptions.
use crate::{
    api::{
        CheckMetric, CheckResult, FitAcceptance, FitCandidate, FitCovarianceStatus as Cov,
        FitOutcome, FitTermination as Term, LossKind, MinimaxResult, MinimaxRow,
        NativeFitRequest as Request, NativeFitResult as Output, NativeStabilityTransition,
        ObservationStatus as Status,
    },
    bootstrap::{self, RefitStart, Resample},
    bounds::BoxChart,
    covariance, design,
    evaluator::{
        ObservationEvaluation as Evaluation, ObservationEvaluator as Evaluator, apply_laws, detail,
        invalid, overlay, parameter_values,
    },
    global_search::{self as global, GlobalFitControls, GlobalFitResult},
    information::{self, Columns, ConditionalInformation},
    linear::Matrix,
    lm::{self, EvaluationError, LeastSquaresProblem, LmControls},
    minimax as mm,
    observations::{
        self as obs, Observation, ObservationKind as K, PredictOptions, Prediction, ReferenceCache,
        ResidualForm,
    },
    pareto,
    point::FitPointEvaluator,
    profile,
    residual::check_error,
    spectral::{SpectralControls, svd},
    workers::{Execution, FitError, FitResult as Result, Task},
};
use epcsaft_core::{
    Parameters,
    convergence::{Convergence, NumericalRank, Stop},
    numerical_policy::{FIT_ACTIVE_BOUND_DISTANCE, FIT_RANK_RECIPROCAL_CONDITION, SolverOption},
};
use epcsaft_eq::{
    declared::{StabilityDescent, StabilityMeasure},
    nlp::{self, TrialOutcome},
};
use epcsaft_props::HelmholtzModel;
use std::{
    cell::RefCell,
    collections::{BTreeMap, BTreeSet},
    rc::Rc,
    time::{Duration, Instant},
};

const ACTIVE: f64 = FIT_ACTIVE_BOUND_DISTANCE.value;
const SPECTRAL: SpectralControls = SpectralControls {
    relative_cutoff: FIT_RANK_RECIPROCAL_CONDITION.value,
    tolerance: 8. * f64::EPSILON,
    max_sweeps: 100,
};
pub fn fit_deadline_after(seconds: f64) -> Result<Instant> {
    Execution::default()
        .with_limit(seconds)?
        .deadline
        .ok_or(invalid("deadline overflow"))
}
pub(crate) fn target_kind(r: &Request) -> &'static str {
    let l = r.controls.loss;
    match (
        l.kind == LossKind::Arctan || l.kind == LossKind::Cauchy && l.scale <= 1.,
        r.priors.is_empty(),
    ) {
        (true, true) => "robust_score",
        (true, false) => "generalized_posterior",
        (false, true) => "likelihood",
        (false, false) => "posterior",
    }
}
pub fn fit_start(seed: &Parameters, r: &Request) -> Result<Vec<f64>> {
    let mut x = r.coordinates.start(
        &parameter_values(&overlay(seed, &r.parameters)?),
        &r.calibration_laws,
    )?;
    if let Some(s) = &r.start {
        if s.len() < x.len() {
            return Err(invalid("fit start width"));
        }
        for (j, c) in r.coordinates.coordinates.iter().enumerate() {
            if c.reaction.as_ref().is_some_and(|t| t.shift())
                || c.reaction.is_none() && r.coordinates.dense.is_some() && c.targets.is_empty()
            {
                x[j] = s[j];
            }
        }
    }
    if !r.coordinates.within_bounds(&x) {
        return Err(invalid("start outside bounds"));
    }
    Ok(x)
}
pub(crate) fn declared_start(seed: &Parameters, r: &Request, e: &Evaluator) -> Result<Vec<f64>> {
    let mut x = fit_start(seed, r)?;
    if let Some(s) = &r.start
        && s.len() > x.len()
    {
        if s.len() != e.scales.len() {
            return Err(invalid("measured input width"));
        }
        x.extend_from_slice(&s[x.len()..]);
    }
    x.resize(e.scales.len(), 0.);
    box_chart(e)?.validate(&x)?;
    Ok(x)
}
fn box_chart(e: &Evaluator) -> Result<BoxChart> {
    Ok(BoxChart::new(
        e.bounds.0.clone(),
        e.bounds.1.clone(),
        ACTIVE,
    )?)
}
fn validate_checks(r: &Request) -> Result<()> {
    for g in &r.checks {
        if g.rows.is_empty()
            || !g.report_only && g.maximum.is_none() && g.mean.is_none()
            || g.baseline && r.baseline.is_none()
            || [g.maximum, g.mean]
                .into_iter()
                .flatten()
                .any(|v| !v.is_finite() || v < 0.)
        {
            return Err(invalid("check rules or baseline"));
        }
        let mut unit = None;
        for &i in &g.rows {
            let row = r.observations.get(i).ok_or(invalid("check index"))?;
            if !obs::is_electrolyte(row.kind) && row.kind != K::Density
                || row.kind == K::Density && g.metric != CheckMetric::AbsoluteDifference
            {
                return Err(invalid("check observation or metric"));
            }
            let current = match row.kind {
                K::Density if row.mass_basis => "mass",
                K::Density => "molar",
                K::SolvationGibbsEnergy | K::TransferGibbsEnergy => "energy",
                _ => "dimensionless",
            };
            if g.metric == CheckMetric::AbsoluteDifference
                && unit.replace(current).is_some_and(|v| v != current)
            {
                return Err(invalid("mixed check units"));
            }
        }
    }
    Ok(())
}
pub fn validate_fit_request(seed: &Parameters, r: &Request, optimizing: bool) -> Result<()> {
    let n = r.observations.len();
    let c = &r.controls;
    let robust = c.loss.kind != LossKind::None;
    let uncertainty = r.uncertainty.as_ref().is_some_and(|u| {
        !u.output_sigma.is_empty()
            || !u.groups.is_empty()
            || u.correlation.is_some()
            || u.covariance.is_some()
    });
    if robust && (!c.loss.scale.is_finite() || c.loss.scale <= 0.) {
        return Err(invalid("robust loss requires a positive finite scale"));
    }
    if robust && r.uncertainty.is_some() {
        return Err(invalid("robust loss with measurement uncertainty"));
    }
    if r.minimax.is_some() && (robust || !r.priors.is_empty() || uncertainty) {
        return Err(invalid(
            "loss, priors or measurement uncertainty with minimax",
        ));
    }
    if !r.multiplicities.is_empty() && (!robust || r.multiplicities.len() != n)
        || !r.groups.is_empty() && (r.groups.len() != n || uncertainty || r.minimax.is_some())
    {
        return Err(invalid(
            "incompatible loss, uncertainty, groups, priors or minimax",
        ));
    }
    if optimizing
        && (n == 0
            || c.maximum_iterations <= 0
            || !c.maximum_elapsed_time_seconds.is_finite()
            || c.maximum_elapsed_time_seconds <= 0.)
    {
        return Err(invalid("observations and positive fit budgets required"));
    }
    for cell in r.observations.iter().filter(|o| o.kind == K::CellPotential) {
        if r.observations
            .iter()
            .flat_map(|o| [&o.problem, &o.final_problem, &o.pressure_reference])
            .flatten()
            .any(|p| p.inputs().reactions.iter().any(|q| q.name == cell.reaction))
        {
            return Err(invalid(
                "calibration law collides with an equilibrium reaction",
            ));
        }
        if r.coordinates
            .coordinates
            .iter()
            .filter_map(|c| c.reaction.as_ref())
            .any(|t| t.shift() && t.multiplier(&cell.reaction) != 0.)
        {
            return Err(invalid("shift on a calibration law"));
        }
    }
    validate_checks(r)?;
    let evaluator = Evaluator::new(seed, r)?;
    declared_start(seed, r, &evaluator)?;
    let model = HelmholtzModel::with_options(
        overlay(seed, &r.parameters)?,
        vec![],
        r.thermochemistry.clone(),
        c.solver_options.clone(),
    )
    .map_err(detail)?;
    for (i, row) in r.observations.iter().enumerate() {
        if row.kind == K::Stability && (r.minimax.is_some() || r.weights.get(i) == Some(&0.)) {
            return Err(invalid("positive least squares stability weight required"));
        }
        let mut row = row.clone();
        apply_laws(&mut row, &r.calibration_laws, None)?;
        if optimizing {
            obs::validate_with(&row, &model, None, &r.calibration_laws)
        } else {
            obs::validate_declaration_with(&row, &model, &r.calibration_laws)
        }
        .map_err(|s| {
            let detail = if row.kind == K::AssociationSiteFraction {
                match row.site {
                    None => "missing site selector",
                    Some(k) if k >= model.parameters().fixed.site_component.len() => {
                        "site ordinal out of range"
                    }
                    Some(k)
                        if row
                            .problem
                            .as_ref()
                            .and_then(|p| p.topology().phases().get(row.phase))
                            .is_some_and(|ph| {
                                !ph.support.contains(
                                    &(model.parameters().fixed.site_component[k] as usize),
                                )
                            }) =>
                    {
                        "site outside phase support"
                    }
                    _ => s.as_str(),
                }
            } else {
                s.as_str()
            };
            FitError::Defect(format!("observation {i}: {detail}"))
        })?;
    }
    Ok(())
}
pub fn observations_at(
    seed: &Parameters,
    r: &Request,
    x: &[f64],
    errors: &[f64],
) -> Result<Vec<Observation>> {
    observations_at_with_interrupt(seed, r, x, errors, &|| false)
}
pub fn observations_at_with_interrupt(
    seed: &Parameters,
    r: &Request,
    x: &[f64],
    errors: &[f64],
    poll: &dyn Fn() -> bool,
) -> Result<Vec<Observation>> {
    if errors.len() != r.observations.len() {
        return Err(invalid("manufactured errors width"));
    }
    crate::finite(errors)?;
    let mut request = r.clone();
    request.weights.clear();
    request.multiplicities.clear();
    request.uncertainty = None;
    let mut e = Evaluator::new(seed, &request)?;
    let v = e.evaluate_with(x, false, poll)?;
    let mut rows = v.rows.clone();
    for ((row, &p), &error) in rows.iter_mut().zip(&v.predictions).zip(errors) {
        row.observed = match row.form {
            ResidualForm::Difference => p - error,
            ResidualForm::LogRatio if row.kind == K::LogLinear => {
                (p - error * std::f64::consts::LN_10).exp()
            }
            ResidualForm::LogRatio => p * 10_f64.powf(-error),
        };
    }
    Ok(rows)
}
fn predictions_at(
    p: &Parameters,
    r: &Request,
    rows: &[Observation],
    selected: &[bool],
    poll: &dyn Fn() -> bool,
) -> Result<Vec<Prediction>> {
    let m = HelmholtzModel::with_options(
        p.clone(),
        vec![],
        r.thermochemistry.clone(),
        r.controls.solver_options.clone(),
    )
    .map_err(detail)?;
    let mut cache = ReferenceCache::new(&m);
    rows.iter()
        .zip(selected)
        .map(|(row, &take)| {
            if poll() {
                return Err(FitError::Interrupted);
            }
            if !take || r.expired() {
                return Ok(Prediction::default());
            }
            let mut row = row.clone();
            apply_laws(&mut row, &r.calibration_laws, None)?;
            Ok(obs::predict_with(
                &m,
                &row,
                PredictOptions {
                    deadline: r.evaluation_deadline,
                    calibration_laws: Some(&r.calibration_laws),
                    ..Default::default()
                },
                Some(&mut cache),
                None,
            ))
        })
        .collect()
}
pub fn evaluate_checks(r: &Request, stored: &Parameters) -> Result<Vec<CheckResult>> {
    evaluate_checks_with_interrupt(r, stored, &|| false)
}
pub fn evaluate_checks_with_interrupt(
    r: &Request,
    stored: &Parameters,
    poll: &dyn Fn() -> bool,
) -> Result<Vec<CheckResult>> {
    validate_checks(r)?;
    let mut selected = vec![false; r.observations.len()];
    for &i in r.checks.iter().flat_map(|g| &g.rows) {
        selected[i] = true;
    }
    let candidate = predictions_at(stored, r, &r.observations, &selected, poll)?;
    let baseline = r
        .baseline
        .as_ref()
        .map(|b| predictions_at(&overlay(stored, b)?, r, &r.observations, &selected, poll))
        .transpose()?;
    let mut reports = vec![];
    for g in &r.checks {
        let mut report = CheckResult {
            name: g.name.clone(),
            rows: g.rows.clone(),
            report_only: g.report_only,
            argmax: g.rows[0],
            maximum_threshold: g.maximum,
            mean_threshold: g.mean,
            ..Default::default()
        };
        let mut maximum: f64 = 0.;
        let mut sum = 0.;
        for &i in &g.rows {
            let row = &r.observations[i];
            let error = |p: &Prediction| {
                p.residual?;
                check_error(
                    g.metric,
                    row.form,
                    row.kind == K::LogLinear,
                    p.value?,
                    row.observed,
                )
            };
            report.unit = if g.metric == CheckMetric::AbsoluteLog10Ratio {
                "decade"
            } else {
                candidate[i].unit
            }
            .into();
            let (v, slope) = error(&candidate[i]).unwrap_or((f64::NAN, f64::NAN));
            report.errors.push(v);
            report.slopes.push(slope);
            if !v.is_finite() {
                report.failed_rows.push(i);
            }
            if v.abs() > report.maximum {
                report.maximum = v.abs();
                report.argmax = i;
            }
            report.mean += v.abs();
            if g.baseline {
                if let Some((v, _)) = baseline.as_ref().and_then(|b| error(&b[i])) {
                    maximum = maximum.max(v.abs());
                    sum += v.abs();
                } else {
                    report.failed_rows.push(i);
                }
            }
        }
        report.mean /= g.rows.len() as f64;
        if g.baseline {
            let mean = sum / g.rows.len() as f64;
            report.baseline_maximum = Some(maximum);
            report.baseline_mean = Some(mean);
            report.maximum_threshold = g.maximum.map(|v| v.max(maximum));
            report.mean_threshold = g.mean.map(|v| v.max(mean));
        }
        report.status = if !report.failed_rows.is_empty() {
            "unavailable"
        } else {
            for (&i, &v) in g.rows.iter().zip(&report.errors) {
                if report.maximum_threshold.is_some_and(|t| v.abs() > t) {
                    report.failed_rows.push(i);
                }
            }
            if !report.failed_rows.is_empty()
                || report.mean_threshold.is_some_and(|t| report.mean > t)
            {
                "fail"
            } else {
                "pass"
            }
        }
        .into();
        reports.push(report);
    }
    Ok(reports)
}
pub fn finish_checks(
    out: &mut Output,
    r: &Request,
    reconciled: Option<&[Observation]>,
) -> Result<FitAcceptance> {
    finish_checks_with_interrupt(out, r, reconciled, &|| false)
}
fn finish_checks_with_interrupt(
    out: &mut Output,
    r: &Request,
    reconciled: Option<&[Observation]>,
    poll: &dyn Fn() -> bool,
) -> Result<FitAcceptance> {
    let mut r = r.clone();
    r.calibration_laws.clone_from(&out.chart.reaction_laws);
    out.checks = evaluate_checks_with_interrupt(&r, &out.chart.parameters, poll)?;
    let selected: Vec<_> = out
        .statuses
        .iter()
        .map(|s| *s == Status::NotEvaluated)
        .collect();
    if selected.contains(&true) {
        let refreshed = predictions_at(
            &out.chart.parameters,
            &r,
            reconciled.unwrap_or(&r.observations),
            &selected,
            poll,
        )?;
        for (i, p) in refreshed
            .into_iter()
            .enumerate()
            .filter(|(i, _)| selected[*i])
        {
            out.statuses[i] = p.status;
            out.predictions[i] = p.value.unwrap_or(f64::NAN);
            out.residuals[i] = p.residual.unwrap_or(f64::NAN);
            if r.required_predictions.get(i) == Some(&true) && p.status != Status::Available {
                out.failures.push(crate::api::NativeTrialFailure {
                    trial: out.residual_evaluations + out.jacobian_evaluations,
                    observation: i,
                    optimizer: out.optimizer.clone(),
                    status: p.status,
                    message: p.message,
                    central_value: p.value,
                    first_numerical_failure: p.first_numerical_failure,
                    convergence: p.refusal_convergence,
                    ..Default::default()
                });
                out.trial_failures += 1;
            }
        }
    }
    let mut a = FitAcceptance::Pass;
    for check in out.checks.iter().filter(|g| !g.report_only) {
        match check.status.as_str() {
            "pass" => {}
            "fail" => a = FitAcceptance::Fail,
            _ => return Ok(FitAcceptance::Unavailable),
        }
    }
    Ok(a)
}
pub fn stability_transition(
    i: usize,
    x: &[f64],
    a: &Prediction,
    y: &[f64],
    b: &Prediction,
) -> NativeStabilityTransition {
    let classify = |p: &Prediction| match p.stability.as_deref() {
        Some(s) if s.available => {
            if s.report.no_descent_in_trial_set {
                "no_witness"
            } else {
                "resolved_descent"
            }
        }
        _ => "unavailable",
    };
    let minimum = |p: &Prediction| {
        p.stability
            .as_ref()
            .and_then(|s| s.report.trials.get(s.minimizing_trial?).cloned())
    };
    let seeds = |s: &StabilityMeasure| {
        s.minima
            .iter()
            .filter_map(|&i| s.report.trials.get(i).map(|t| t.seed.clone()))
            .collect::<BTreeSet<_>>()
    };
    let previous_trial = minimum(a);
    let trial = minimum(b);
    let mut events = vec![];
    if classify(a) != classify(b) {
        events.push("classification");
    }
    if let (Some(u), Some(v)) = (&a.stability, &b.stability) {
        if u.report.completed
            && v.report.completed
            && u.report.no_descent_in_trial_set != v.report.no_descent_in_trial_set
        {
            events.push("resolution");
        }
        if u.available && v.available {
            if let (Some(l), Some(r)) = (&previous_trial, &trial)
                && (l.phase.support != r.phase.support
                    || l.phase.kind != r.phase.kind
                    || l.quantities.get("density_side") != r.quantities.get("density_side")
                    || seeds(u) != seeds(v))
            {
                events.push("minimizer");
            }
            let topology_changed = match (&a.compiled, &b.compiled) {
                (Some(a), Some(b)) => a
                    .phases()
                    .iter()
                    .map(|p| (&p.support, p.kind))
                    .ne(b.phases().iter().map(|p| (&p.support, p.kind))),
                _ => false,
            };
            if topology_changed
                || u.report
                    .present_phases
                    .iter()
                    .map(|p| p.get("density_side"))
                    .ne(v
                        .report
                        .present_phases
                        .iter()
                        .map(|p| p.get("density_side")))
            {
                events.push("parent branch");
            }
        }
    }
    let event;
    if a.stability.is_some()
        && let Some(s) = &b.stability
        && !s.event.is_empty()
    {
        event = format!("current point: {}", s.event);
        events.push(&event);
    }
    NativeStabilityTransition {
        observation: i,
        previous_optimizer: x.to_vec(),
        optimizer: y.to_vec(),
        previous_trial,
        trial,
        previous_classification: classify(a).into(),
        classification: classify(b).into(),
        kind: events.join("; "),
    }
}
pub fn reduce_stability_acceptance(out: &mut FitOutcome, p: &Prediction) {
    let unavailable = p.stability.as_ref().is_none_or(|s| !s.available);
    if unavailable {
        out.candidate = FitCandidate::Values;
    }
    if p.stability
        .as_ref()
        .is_some_and(|s| s.report.descent() == StabilityDescent::ResolvedDescent)
    {
        out.acceptance = FitAcceptance::Fail;
    } else if unavailable && out.acceptance != FitAcceptance::Fail {
        out.acceptance = FitAcceptance::Unavailable;
    }
}
pub fn publish_candidate(out: &mut Output, v: &Evaluation) {
    let n = v.rows.len();
    let k = v.point.len() - v.reconciliation.as_ref().map_or(0, |c| c.corrections.len());
    out.optimizer = v.point[..k].to_vec();
    out.chart = v.chart.clone();
    out.physical = v.chart.physical.clone();
    out.parameters = parameter_values(&v.chart.parameters);
    out.reconciliation = v.reconciliation.clone();
    out.predictions = v.predictions.clone();
    out.residuals = v.residuals.clone();
    out.statuses = v.statuses.clone();
    out.physical_jacobian = v.gradient.values().to_vec();
    out.optimizer_jacobian = Matrix::from_fn(n, k, |i, j| v.jacobian[(i, j)])
        .values()
        .to_vec();
    out.weighted_residuals = v.weighted[..n].to_vec();
    out.robust_weights = v.robust_weights.clone();
    out.objective_gradient = v.objective_gradient.clone();
    out.final_cost = v.cost;
    out.data_cost = v.data_cost;
    out.prior_cost = v.prior_cost;
    out.stability_cost = v.stability_cost;
    out.saturation_predictions = v
        .centers
        .iter()
        .map(|p| p.saturation.as_ref().map(|_| p.clone()))
        .collect();
    out.stability_predictions = v
        .centers
        .iter()
        .zip(&v.rows)
        .map(|(p, r)| (r.kind == K::Stability).then(|| p.clone()))
        .collect();
    out.first_numerical_failure = out.first_numerical_failure.take().or_else(|| {
        v.centers
            .iter()
            .find_map(|p| p.first_numerical_failure.clone())
    });
}

pub fn fit_jacobian_rank(singular: &[f64]) -> usize {
    let threshold = singular.first().copied().unwrap_or_default() * SPECTRAL.relative_cutoff;
    singular.iter().filter(|&&s| s > threshold).count()
}
fn select(a: &Matrix, ids: &[usize]) -> Matrix {
    Matrix::from_fn(ids.len(), a.cols(), |i, j| a[(ids[i], j)])
}
fn variance_scale(r: &Request, c: &crate::api::FitCovariance) -> Option<f64> {
    if r.controls.loss.kind != LossKind::None || !r.priors.is_empty() || r.uncertainty.is_some() {
        Some(1.)
    } else {
        c.variance_factor
    }
}
fn quadratic(a: &Matrix, x: &[f64]) -> crate::Result<f64> {
    Ok(a.apply(x)?.iter().zip(x).map(|(u, v)| u * v).sum())
}
fn negative_direction(mut p: Matrix, mut n: Matrix) -> crate::Result<bool> {
    let k = p.cols();
    for j in 0..k {
        let scale = [&p, &n]
            .into_iter()
            .map(|a| (0..a.rows()).map(|i| a[(i, j)].abs()).fold(0., f64::max))
            .fold(0., f64::max);
        if scale > 0. {
            for a in [&mut p, &mut n] {
                for i in 0..a.rows() {
                    a[(i, j)] /= scale;
                }
            }
        }
    }
    let g = p.transpose().product(&p)?;
    let h = n.transpose().product(&n)?;
    let eigen = crate::spectral::symmetric_eigen(
        &Matrix::from_fn(k, k, |i, j| g[(i, j)] - h[(i, j)]),
        SPECTRAL,
    )?;
    let norm = |a: &Matrix, absolute: bool| {
        (0..a.rows())
            .map(|i| {
                (0..k)
                    .map(|j| {
                        let z = a[(i, j)] * eigen.vectors[(j, k - 1)];
                        if absolute { z.abs() } else { z }
                    })
                    .sum::<f64>()
            })
            .fold(0., f64::hypot)
    };
    Ok(norm(&n, false) - norm(&p, false)
        > f64::EPSILON * (k + p.rows().max(n.rows())) as f64 * (norm(&p, true) + norm(&n, true)))
}
fn covariance_for(
    out: &mut Output,
    r: &Request,
    e: &Evaluator,
    v: &Evaluation,
    termination: Term,
) -> crate::Result<Cov> {
    let c = &mut out.covariance;
    let k = out.optimizer.len();
    let width = v.point.len();
    let n = v.rows.len();
    let robust = r.controls.loss.kind != LossKind::None;
    let prior = !r.priors.is_empty();
    let stability = v.rows.iter().any(|row| row.kind == K::Stability);
    c.assumption = if robust || prior {
        let interpretation = match target_kind(r) {
            "robust_score" | "generalized_posterior" => {
                "linearized inverse objective curvature has no likelihood meaning"
            }
            _ if prior => "linearized inverse information is a local Laplace posterior covariance",
            _ => "linearized inverse information for the declared proper residual likelihood",
        };
        let mut text = format!(
            "{interpretation}; assumes absolute inverse-variance weighting or declared absolute measurement uncertainties; residual second derivatives are omitted"
        );
        if robust || !r.groups.is_empty() {
            text.push_str("; linearized sandwich uses independent sampling groups and excludes the prior from the score");
        }
        text
    } else if let Some(u) = &r.uncertainty {
        let errors = if u.covariance.is_some() || u.correlation.is_some() {
            "joint Gaussian covariance"
        } else {
            "independent Gaussian sigmas"
        };
        format!(
            "known absolute {errors}; local Gaussian linearization, with reconciled inputs eliminated; no common variance estimate"
        )
    } else {
        "unit-variance weighted residuals, independent errors and a regular local linearization at an interior point; multiply by variance_factor for an unknown common variance; no claim under bounds, rank deficiency or model discrepancy".into()
    };
    let m = e.row_loss.len();
    c.column_scales.clone_from(&e.scales);
    c.prior_jacobian = v.jacobian.values()[m * width..].to_vec();
    c.data_rows = (0..m)
        .filter(|&i| i >= n || v.statuses[i] == Status::Available && v.rows[i].kind != K::Stability)
        .collect();
    c.objective_rows = (0..v.jacobian.rows())
        .filter(|&i| {
            i >= n
                || v.statuses[i] == Status::Available
                    && (!(robust || prior) || v.rows[i].kind != K::Stability)
        })
        .collect();
    if c.objective_rows.is_empty() {
        return Ok(Cov::RankDeficient);
    }
    let j = select(&v.jacobian, &c.objective_rows);
    let d = svd(&j, SPECTRAL)?;
    c.rank = fit_jacobian_rank(&d.singular_values);
    c.singular_values.clone_from(&d.singular_values);
    c.data_rank = if c.objective_rows == c.data_rows {
        c.rank
    } else if c.data_rows.is_empty() {
        0
    } else {
        svd(&select(&v.jacobian, &c.data_rows), SPECTRAL)?.rank
    };
    if r.singular_vectors {
        let thin = width.min(j.rows());
        c.right_vectors = Matrix::from_fn(width, thin, |i, j| d.v[(i, j)])
            .values()
            .to_vec();
        c.left_vectors = Matrix::from_fn(j.rows(), thin, |i, j| d.u[(i, j)])
            .values()
            .to_vec();
    }
    let record = NumericalRank {
        basis: "weighted optimizer observation Jacobian".into(),
        dimension: width,
        rank: c.rank,
        threshold: SPECTRAL.relative_cutoff * d.norm(),
        ..Default::default()
    };
    out.rank_records.push(record.clone());
    if c.rank < width {
        out.first_numerical_failure
            .get_or_insert_with(|| Convergence {
                stop: Stop::Singular,
                residual: f64::NAN,
                cause: "parameter Jacobian rank deficient".into(),
                rank: Some(record.into()),
                ..Default::default()
            });
    }
    c.active_bounds = (0..width)
        .filter(|&i| (v.point[i] - e.bounds.0[i]).min(e.bounds.1[i] - v.point[i]) < ACTIVE)
        .collect();
    if !matches!(termination, Term::Settled | Term::AllPinned) {
        return Ok(Cov::NotConverged);
    }
    if !robust && !prior && r.uncertainty.is_none() && j.rows() > c.rank {
        c.variance_factor = Some(2. * v.data_cost / (j.rows() - c.rank) as f64);
    }
    if !robust && c.rank < width {
        return Ok(Cov::RankDeficient);
    }
    if stability {
        c.assumption = if robust || prior {
            "requirement rows withhold statistical covariance"
        } else {
            "numerical rank includes requirement rows; no statistical covariance claim"
        }
        .into();
        c.variance_factor = None;
        return Ok(Cov::StabilityPenalty);
    }
    if !c.active_bounds.is_empty() {
        return Ok(Cov::ActiveBound);
    }
    let complete = if robust {
        let curvature = c
            .objective_rows
            .iter()
            .map(|&i| v.loss_curvature[i])
            .collect::<Vec<_>>();
        let block = |positive: bool| {
            let ids = (0..j.rows())
                .filter(|&i| {
                    if positive {
                        curvature[i] > 0.
                    } else {
                        curvature[i] < 0.
                    }
                })
                .collect::<Vec<_>>();
            Matrix::from_fn(ids.len(), width, |i, k| {
                curvature[ids[i]].abs().sqrt() * j[(ids[i], k)]
            })
        };
        let p = block(true);
        let neg = block(false);
        if neg.rows() > 0
            && !r.multiplicities.is_empty()
            && c.data_rows
                .iter()
                .all(|&i| v.rows[i].kind == K::LogEquilibriumConstant)
        {
            out.refit_negative_curvature =
                negative_direction(p.clone(), neg.clone()).unwrap_or(false);
        }
        if p.rows() == 0 {
            return Ok(if neg.values().iter().any(|&a| a != 0.) {
                Cov::IndefiniteInformation
            } else {
                Cov::SingularInformation
            });
        }
        let s = svd(&p, SPECTRAL)?;
        c.information_singular_values.clone_from(&s.singular_values);
        if neg.rows() > 0 && s.rank > 0 {
            let z = neg.product(&s.scaled_right())?;
            c.information_margin = Some(1. - svd(&z, SPECTRAL)?.norm().powi(2));
        }
        match covariance::inverse_information(&j, &curvature, SPECTRAL, f64::EPSILON) {
            Ok(a) => a,
            Err(crate::Error::Indefinite) => return Ok(Cov::IndefiniteInformation),
            Err(crate::Error::Singular) => return Ok(Cov::SingularInformation),
            Err(e) => return Err(e),
        }
    } else {
        c.information_singular_values.clone_from(&c.singular_values);
        let scaled = d.scaled_right();
        scaled.product(&scaled.transpose())?
    };
    let optimizer = Matrix::from_fn(k, k, |i, j| complete[(i, j)]);
    let map = Matrix::new(out.physical.len(), k, out.chart.map.clone())?;
    let physical = covariance::propagate(&optimizer, &map)?;
    let base = Matrix::from_fn(k, k, |i, j| optimizer[(i, j)] * e.scales[i] * e.scales[j]);
    crate::finite(base.values())?;
    c.base = base.values().to_vec();
    c.optimizer = optimizer.values().to_vec();
    c.physical = physical.values().to_vec();
    for b in &r.priors {
        let size = b.coordinates.len();
        let post = Matrix::from_fn(size, size, |i, j| {
            base[(b.coordinates[i], b.coordinates[j])]
        });
        let pre = Matrix::new(size, size, b.covariance.clone())?;
        c.prior_variance_ratio
            .push((0..size).map(|i| post[(i, i)] / pre[(i, i)]).collect());
        c.prior_contrast_variance_ratio.push(
            b.contrasts
                .iter()
                .map(|x| Ok(quadratic(&post, x)? / quadratic(&pre, x)?))
                .collect::<crate::Result<_>>()?,
        );
    }
    if (robust || !r.groups.is_empty()) && r.multiplicities.is_empty() {
        let mut groups = BTreeMap::new();
        for &i in &c.data_rows {
            let score = groups
                .entry(r.groups.get(i).copied().unwrap_or(i))
                .or_insert_with(|| vec![0.; k]);
            for (j, val) in score.iter_mut().enumerate() {
                *val += v.jacobian[(i, j)] * v.robust_weights[i] * v.weighted[i];
            }
        }
        let mut sandwich = Matrix::zeros(k, k);
        for score in groups.values() {
            let z = optimizer.apply(score)?;
            for i in 0..k {
                for j in 0..k {
                    sandwich[(i, j)] += z[i] * z[j];
                }
            }
        }
        let mapped = covariance::propagate(&sandwich, &map)?;
        c.sandwich_optimizer = sandwich.values().to_vec();
        c.sandwich_physical = mapped.values().to_vec();
        let factor = variance_scale(r, c).unwrap_or(0.);
        c.sandwich_se_ratio = (0..mapped.rows())
            .map(|i| {
                let ratio = (mapped[(i, i)] / (factor * physical[(i, i)])).sqrt();
                ratio.is_finite().then_some(ratio)
            })
            .collect();
    }
    Ok(Cov::Available)
}
pub fn conditional_information_for_result(
    out: &Output,
    interest: &[usize],
    nuisance: &[usize],
    scales: &[f64],
) -> Result<ConditionalInformation> {
    let c = &out.covariance;
    let width = c.column_scales.len();
    let k = out.optimizer.len();
    if width == 0 || width < k || interest.iter().chain(nuisance).any(|&i| i >= k) {
        return Err(invalid("conditional information coordinates"));
    }
    let mut nuisance = nuisance.to_vec();
    nuisance.extend(k..width);
    let values = out
        .reconciliation
        .as_ref()
        .and_then(|v| v.jacobian.as_ref())
        .map_or(out.optimizer_jacobian.as_slice(), Matrix::values);
    if c.data_rows.iter().any(|&i| i >= values.len() / width) {
        return Err(invalid("missing data row"));
    }
    let data = Matrix::from_fn(c.data_rows.len(), width, |i, j| {
        values[c.data_rows[i] * width + j]
    });
    let prior = Matrix::new(
        c.prior_jacobian.len() / width,
        width,
        c.prior_jacobian.clone(),
    )?;
    Ok(information::conditional_information(
        &data,
        (prior.rows() > 0).then_some(&prior),
        &Columns {
            column_scales: &c.column_scales,
            interest,
            nuisance: &nuisance,
            scales,
            active_bounds: &c.active_bounds,
        },
        SPECTRAL,
    )?)
}
fn predict_fit(
    seed: &Parameters,
    r: &Request,
    out: &mut Output,
    rows: &[Observation],
    poll: &dyn Fn() -> bool,
) -> Result<()> {
    let c = &out.covariance;
    let factor = variance_scale(r, c);
    let k = out.optimizer.len();
    for row in rows {
        if poll() {
            return Err(FitError::Interrupted);
        }
        let mut u = crate::api::PredictionUncertainty {
            outcome: if c.outcome == Cov::Available && factor.is_none() {
                Cov::MissingVarianceFactor
            } else {
                c.outcome
            },
            ..Default::default()
        };
        if !out.predictions.is_empty() {
            // Prediction uncertainty is for the raw observable. Its observed
            // value and residual transform are not part of the fit.
            let mut prediction = row.clone();
            prediction.observed = 0.;
            prediction.form = ResidualForm::Difference;
            prediction.scale = 1.;
            let mut point = Request {
                parameters: r.parameters.clone(),
                thermochemistry: r.thermochemistry.clone(),
                coordinates: r.coordinates.clone(),
                observations: vec![prediction],
                holds: r.holds.clone(),
                calibration_laws: r.calibration_laws.clone(),
                ..Default::default()
            };
            point.controls.solver_options = r.controls.solver_options.clone();
            let mut evaluate = || -> Result<()> {
                if row.reactions.iter().any(|reaction| {
                    matches!(
                        reaction.law,
                        epcsaft_eq::declared::ReactionLaw::EquilibriumConstant(_)
                    ) && r
                        .coordinates
                        .coordinates
                        .iter()
                        .filter_map(|c| c.reaction.as_ref())
                        .any(|c| {
                            c.name == reaction.name
                                && c.coefficient != crate::coordinates::ReactionCoefficient::A
                        })
                        && r.observations.iter().flat_map(|r| &r.reactions).any(|a| {
                            a.name == reaction.name
                                && matches!(
                                    a.law,
                                    epcsaft_eq::declared::ReactionLaw::Correlation(_)
                                )
                        })
                }) {
                    u.observation_status = Status::InadmissibleTrial;
                    return Err(invalid("scalar K admits only A"));
                }
                let mut evaluator = Evaluator::new(seed, &point)?;
                let columns = u.outcome == Cov::Available || !c.sandwich_optimizer.is_empty();
                match evaluator.evaluate_with(&out.optimizer, columns, poll) {
                    Ok(v) => {
                        u.value = Some(v.predictions[0]);
                        u.observation_status = Status::Available;
                        let variance = |values: &[f64], scale| {
                            covariance::prediction_uncertainty(
                                &Matrix::new(k, k, values.to_vec()).ok()?,
                                v.optimizer_gradient.values(),
                                scale,
                            )
                            .ok()
                            .map(|s| s * s)
                        };
                        if !c.sandwich_optimizer.is_empty() {
                            u.sandwich_variance = variance(&c.sandwich_optimizer, 1.);
                        }
                        if u.outcome == Cov::Available {
                            u.variance = factor.and_then(|s| variance(&c.optimizer, s));
                            if u.variance.is_none() {
                                u.outcome = Cov::Unavailable;
                            }
                        }
                    }
                    Err(e) => {
                        if let Some(f) = evaluator.failures.last() {
                            u.observation_status = f.status;
                            u.value = f.central_value;
                            u.message.clone_from(&f.message);
                        }
                        return Err(e);
                    }
                }
                Ok(())
            };
            if let Err(e) = evaluate() {
                if matches!(e, FitError::Interrupted) {
                    return Err(e);
                }
                if u.message.is_empty() {
                    u.message = format!("{e:?}");
                }
                if u.outcome == Cov::Available {
                    u.outcome = Cov::Unavailable;
                }
            }
        }
        out.prediction_uncertainty.push(u);
    }
    Ok(())
}

fn controls(r: &Request) -> Result<LmControls> {
    let c = &r.controls;
    let mut lm = LmControls::ceres(
        c.maximum_iterations
            .try_into()
            .map_err(|_| invalid("iterations"))?,
    );
    lm.time_limit =
        Some(Duration::try_from_secs_f64(c.maximum_elapsed_time_seconds).map_err(detail)?);
    lm.gradient_tolerance = c.solver_options.value(SolverOption::Gradient);
    lm.function_tolerance = c.solver_options.value(SolverOption::Function);
    lm.parameter_tolerance = c.solver_options.value(SolverOption::Parameter);
    Ok(lm)
}
struct Local<'a> {
    e: Evaluator,
    poll: &'a dyn Fn() -> bool,
    interrupted: bool,
}
impl LeastSquaresProblem for Local<'_> {
    fn evaluate(&mut self, x: &[f64]) -> std::result::Result<lm::Evaluation, EvaluationError> {
        let m = self.e.row_loss.len();
        // A trial must first supply valid residuals. Only request its columns
        // once the observation values are available, as for Ceres trial costs.
        let trial = self.e.accepted.as_ref().is_some_and(|a| a.point != x);
        let result = if trial {
            self.e.evaluate_with(x, false, self.poll).map(|_| ())
        } else {
            Ok(())
        };
        match result.and_then(|()| self.e.evaluate_with(x, true, self.poll)) {
            Ok(v) => Ok(lm::Evaluation {
                residuals: v.weighted[..m].to_vec(),
                jacobian: Matrix::from_fn(m, x.len(), |i, j| v.jacobian[(i, j)]),
            }),
            Err(FitError::Interrupted) => {
                self.interrupted = true;
                Err(EvaluationError::Failure("interrupted".into()))
            }
            Err(e) => Err(EvaluationError::Rejected(
                self.e
                    .failures
                    .last()
                    .map_or_else(|| format!("{e:?}"), |f| f.message.clone()),
            )),
        }
    }
}
impl profile::ProfileModel for Local<'_> {
    fn endpoint(&self, x: &[f64]) -> (Vec<f64>, f64) {
        self.e
            .accepted
            .as_ref()
            .filter(|v| v.point == x)
            .map(|v| (v.chart.physical.clone(), v.stability_cost))
            .unwrap_or_default()
    }
}
fn diagnostics(out: &mut Output, e: &Evaluator) {
    out.residual_evaluations = e.residual_evaluations;
    out.jacobian_evaluations = e.jacobian_evaluations;
    out.trial_failures = e.failures.len();
    out.failures.clone_from(&e.failures);
    out.stability_transitions.clone_from(&e.transitions);
    out.first_numerical_failure = e
        .failures
        .iter()
        .find_map(|f| f.first_numerical_failure.clone());
}
fn run_fit(
    seed: &Parameters,
    r: &Request,
    start: Option<&[f64]>,
    prediction_rows: &[Observation],
    poll: &dyn Fn() -> bool,
) -> Result<Output> {
    let mut out = Output {
        solver_options: r
            .controls
            .solver_options
            .resolved(&Default::default())
            .map_err(detail)?,
        target_kind: target_kind(r).into(),
        ..Default::default()
    };
    if poll() {
        return Err(FitError::Interrupted);
    }
    if r.controls.loss.kind == LossKind::None
        && r.uncertainty.as_ref().is_some_and(|u| {
            u.output_sigma.is_empty()
                && u.groups.is_empty()
                && u.correlation.is_none()
                && u.covariance.is_none()
        })
    {
        let mut canonical = r.clone();
        canonical.uncertainty = None;
        return run_fit(seed, &canonical, start, prediction_rows, poll);
    }
    if let Err(e) = validate_fit_request(seed, r, true) {
        if let FitError::Kernel(crate::Error::NotPositiveDefinite) = e {
            out.first_numerical_failure = Some(Convergence {
                stop: Stop::Infeasible,
                residual: f64::NAN,
                cause: "measurement matrix is not positive definite".into(),
                ..Default::default()
            });
        }
        out.message = match e {
            FitError::Defect(message) => message,
            other => format!("{other:?}"),
        };
        return Ok(out);
    }
    if r.minimax.is_some() {
        return minimax_at(seed, r, start, false, Rc::new(|| false));
    }
    let began = Instant::now();
    let e = Evaluator::new(seed, r)?;
    let mut x = declared_start(seed, r, &e)?;
    if let Some(s) = start {
        if s.len() != x.len() && s.len() != r.coordinates.coordinates.len() {
            out.message = "fit start width".into();
            return Ok(out);
        }
        x[..s.len()].copy_from_slice(s);
    }
    let bounds = box_chart(&e)?;
    if bounds.validate(&x).is_err() {
        out.message = "start outside bounds".into();
        return Ok(out);
    }
    let priors = e.priors();
    let losses = e.row_loss.clone();
    let mut local = Local {
        e,
        poll,
        interrupted: false,
    };
    let objective = lm::Objective {
        bounds: &bounds,
        rows: &losses,
        priors: &priors,
    };
    // The LM owner performs active-face restarts, cost-roundoff refinement,
    // and one final evaluation at the returned point, all on the same clock.
    let solution =
        lm::solve_with_clock(&mut local, &x, &objective, controls(r)?, || began.elapsed());
    if local.interrupted || poll() {
        return Err(FitError::Interrupted);
    }
    let e = local.e;
    if let Some(defect) = e.first_defect {
        return Err(detail(defect));
    }
    diagnostics(&mut out, &e);
    let s = match solution {
        Ok(s) => s,
        Err(err) => {
            out.message = out
                .failures
                .last()
                .map_or_else(|| format!("{err:?}"), |f| f.message.clone());
            out.statuses = e.trial_statuses.clone();
            if let Some(f) = out.failures.last()
                && f.observation < out.statuses.len()
            {
                out.statuses[f.observation] = f.status;
            }
            out.label(FitOutcome {
                termination: Term::StartRejected,
                ..Default::default()
            })?;
            return Ok(out);
        }
    };
    out.initial_cost = s.initial_cost;
    out.iterations = s.iterations.len();
    out.iteration_costs.push(s.initial_cost);
    out.iteration_seconds.push(0.);
    for i in &s.iterations {
        out.iteration_costs.push(i.cost);
        out.iteration_seconds.push(i.elapsed.as_secs_f64());
    }
    let termination = match s.termination {
        lm::Termination::Settled => Term::Settled,
        lm::Termination::AllPinned => Term::AllPinned,
        lm::Termination::Stalled => Term::CeresLimit,
        lm::Termination::IterationLimit if s.inner_iteration_limit => Term::CeresLimit,
        lm::Termination::IterationLimit => Term::IterationLimit,
        lm::Termination::TimeLimit => Term::TimeLimit,
        lm::Termination::Failure => Term::Failure,
    };
    let mut outcome = FitOutcome {
        termination,
        ..Default::default()
    };
    if let Some(v) = e.accepted.as_ref().filter(|v| {
        v.point == s.x
            && e.failures.last().is_none_or(|f| {
                f.optimizer != s.x || f.trial < e.jacobian_evaluations + e.residual_evaluations
            })
    }) {
        publish_candidate(&mut out, v);
        outcome.candidate = FitCandidate::Values;
        if termination != Term::Failure {
            outcome.candidate = FitCandidate::Usable;
            // The reference reports the projected displacement, except
            // after refinement where the small score is clamped directly.
            out.covariance.projected_gradient_norm =
                if s.iterations.last().is_some_and(|i| i.radius == 0.) {
                    bounds.projected_norm(&v.point, &v.objective_gradient)
                } else {
                    v.point
                        .iter()
                        .zip(&v.objective_gradient)
                        .enumerate()
                        .map(|(i, (&x, &g))| {
                            (x - (x - g).clamp(e.bounds.0[i], e.bounds.1[i])).abs()
                        })
                        .fold(0., f64::max)
                };
            out.covariance.outcome =
                covariance_for(&mut out, r, &e, v, termination).unwrap_or(Cov::Unavailable);
            outcome.acceptance = finish_checks_with_interrupt(&mut out, r, Some(&v.rows), poll)?;
        }
        let stability = v
            .rows
            .iter()
            .map(|row| row.kind == K::Stability)
            .collect::<Vec<_>>();
        if stability.contains(&true) {
            let mut fitted = r.clone();
            fitted.calibration_laws.clone_from(&v.chart.reaction_laws);
            for (i, p) in predictions_at(&v.chart.parameters, &fitted, &v.rows, &stability, poll)?
                .into_iter()
                .enumerate()
                .filter(|(i, _)| stability[*i])
            {
                let t = stability_transition(i, &s.x, &v.centers[i], &s.x, &p);
                if !t.kind.is_empty() {
                    out.stability_transitions.push(t);
                }
                reduce_stability_acceptance(&mut outcome, &p);
                out.stability_predictions[i] = Some(p);
            }
        }
    } else if let Some(f) = out.failures.last() {
        out.message.clone_from(&f.message);
    }
    out.label(outcome)?;
    predict_fit(seed, r, &mut out, prediction_rows, poll)?;
    Ok(out)
}
pub fn fit(seed: &Parameters, r: &Request, prediction_rows: &[Observation]) -> Result<Output> {
    run_fit(seed, r, None, prediction_rows, &|| false)
}
pub fn fit_start_with_interrupt(
    seed: &Parameters,
    r: &Request,
    start: Option<&[f64]>,
    rows: &[Observation],
    poll: Rc<dyn Fn() -> bool>,
) -> Result<Output> {
    if r.minimax.is_some() {
        minimax_at(seed, r, start, false, poll)
    } else {
        run_fit(seed, r, start, rows, poll.as_ref())
    }
}
pub fn fit_with_interrupt(
    seed: &Parameters,
    r: &Request,
    prediction_rows: &[Observation],
    poll: &dyn Fn() -> bool,
) -> Result<Output> {
    run_fit(seed, r, None, prediction_rows, poll)
}
pub fn fit_from_start(seed: &Parameters, r: &Request, start: &[f64]) -> Result<Output> {
    run_fit(seed, r, Some(start), &[], &|| false)
}
pub fn fit_sequence(
    seed: &Parameters,
    r: &Request,
    starts: &[Vec<f64>],
    iterations: usize,
    seconds: f64,
    prediction_rows: &[Observation],
) -> Result<Vec<Output>> {
    fit_sequence_with_interrupt(
        seed,
        r,
        starts,
        iterations,
        seconds,
        prediction_rows,
        Rc::new(|| false),
    )
}
pub fn fit_sequence_with_interrupt(
    seed: &Parameters,
    r: &Request,
    starts: &[Vec<f64>],
    mut iterations: usize,
    seconds: f64,
    prediction_rows: &[Observation],
    poll: Rc<dyn Fn() -> bool>,
) -> Result<Vec<Output>> {
    if iterations == 0 {
        return Err(invalid("shared iterations"));
    }
    let end = fit_deadline_after(seconds)?;
    let mut results = vec![];
    for s in starts {
        let remaining = end.saturating_duration_since(Instant::now());
        if remaining.is_zero() || iterations == 0 {
            break;
        }
        let mut trial = r.clone();
        let c = &mut trial.controls;
        c.maximum_iterations = c
            .maximum_iterations
            .min(iterations.try_into().unwrap_or(i32::MAX));
        c.maximum_elapsed_time_seconds =
            c.maximum_elapsed_time_seconds.min(remaining.as_secs_f64());
        // A supplied start can lie in the box even when a source-law
        // coefficient does not. Shifts still act on the unmodified law.
        for (c, &x) in trial.coordinates.coordinates.iter().zip(s) {
            if let Some(t) = &c.reaction
                && !t.shift()
                && let Some(law) = trial.calibration_laws.get_mut(&t.name)
            {
                let mut values = law.source_coefficients();
                values[t.coefficient as usize] = c.affine().decode(x);
                law.set_source_coefficients(values);
            }
        }
        let out = fit_start_with_interrupt(seed, &trial, Some(s), &[], poll.clone())?;
        iterations = iterations.saturating_sub(out.iterations);
        results.push(out);
    }
    for out in &mut results {
        predict_fit(seed, r, out, prediction_rows, poll.as_ref())?;
    }
    Ok(results)
}

struct Constrained {
    poll: Rc<dyn Fn() -> bool>,
    e: Rc<RefCell<Evaluator>>,
    residuals: bool,
}
impl mm::Model for Constrained {
    fn evaluate(&mut self, x: &[f64], columns: bool) -> nlp::Trial<mm::Rows> {
        let mut e = self.e.borrow_mut();
        match e.evaluate_with(x, columns, self.poll.as_ref()) {
            Ok(v) => Ok(TrialOutcome::Accept(mm::Rows {
                values: if self.residuals {
                    v.residuals.clone()
                } else {
                    v.predictions.clone()
                },
                actions: if !columns {
                    vec![]
                } else if self.residuals {
                    v.residual_optimizer_gradient.values().to_vec()
                } else {
                    v.optimizer_gradient.values().to_vec()
                },
            })),
            Err(err) => {
                if let Some(defect) = &e.first_defect {
                    return Err(defect.clone());
                }
                Ok(TrialOutcome::RejectBacktrack(
                    e.failures
                        .last()
                        .map_or_else(|| format!("{err:?}"), |f| f.message.clone()),
                ))
            }
        }
    }
    fn check_work(&mut self) -> std::result::Result<Option<nlp::Stop>, nlp::DriverDefect> {
        if (self.poll)() {
            return Ok(Some(nlp::Stop::Cancelled));
        }
        Ok(self
            .e
            .borrow()
            .deadline
            .filter(|&d| Instant::now() >= d)
            .map(|_| nlp::Stop::WorkLimit))
    }
}
fn constrained_controls(
    r: &Request,
    e: &Evaluator,
    start: Vec<f64>,
    tolerance: f64,
    activity_distance: f64,
) -> Result<mm::Controls> {
    Ok(mm::Controls {
        start,
        bounds: e
            .bounds
            .0
            .iter()
            .copied()
            .zip(e.bounds.1.iter().copied())
            .collect(),
        tolerance,
        activity_distance,
        max_iterations: r.controls.maximum_iterations,
        time_limit: Duration::try_from_secs_f64(r.controls.maximum_elapsed_time_seconds)
            .map_err(detail)?,
        curvature: nlp::Curvature::LimitedMemory,
    })
}
/// With a supplied point report the epigraph and its exact actions without solving.
pub fn fit_minimax(seed: &Parameters, r: &Request, point: Option<&[f64]>) -> Result<Output> {
    fit_minimax_with_interrupt(seed, r, point, Rc::new(|| false))
}
pub fn fit_minimax_with_interrupt(
    seed: &Parameters,
    r: &Request,
    point: Option<&[f64]>,
    poll: Rc<dyn Fn() -> bool>,
) -> Result<Output> {
    minimax_at(seed, r, point, point.is_some(), poll)
}
fn minimax_at(
    seed: &Parameters,
    r: &Request,
    start: Option<&[f64]>,
    point_only: bool,
    poll: Rc<dyn Fn() -> bool>,
) -> Result<Output> {
    let mut output = Output::default();
    let setup = || -> Result<_> {
        validate_fit_request(seed, r, !point_only)?;
        let spec = r
            .minimax
            .as_ref()
            .ok_or(invalid("missing minimax request"))?;
        let mut used = BTreeSet::new();
        if spec.targets.is_empty()
            || spec
                .targets
                .iter()
                .any(|&i| i >= r.observations.len() || !used.insert(i))
            || spec.group_scales.len() != r.checks.len()
            || [spec.margin, spec.q, spec.activity_distance, spec.tolerance]
                .iter()
                .any(|&v| !v.is_finite() || v <= 0.)
        {
            return Err(invalid("minimax controls or targets"));
        }
        let e = Evaluator::new(seed, r)?;
        let point = start.map_or_else(|| declared_start(seed, r, &e), |s| Ok(s.to_vec()))?;
        box_chart(&e)?.validate(&point)?;
        let baseline = overlay(seed, r.baseline.as_ref().unwrap_or(&r.parameters))?;
        let frozen = evaluate_checks_with_interrupt(r, &baseline, poll.as_ref())?;
        for (g, &scale) in frozen.iter().zip(&spec.group_scales) {
            if !g.report_only && (g.status == "unavailable" || !scale.is_finite() || scale <= 0.) {
                return Err(invalid("minimax guard unavailable or scale"));
            }
        }
        Ok((point, frozen))
    };
    match setup() {
        Ok((point, frozen)) if point_only => minimax_point(seed, r, &point, frozen, poll.as_ref()),
        Ok((point, frozen)) => solve_minimax_with_interrupt(seed, r, &point, &frozen, poll),
        Err(FitError::Interrupted) => Err(FitError::Interrupted),
        Err(e) => {
            output.message = format!("{e:?}");
            Ok(output)
        }
    }
}
pub fn solve_minimax(
    seed: &Parameters,
    r: &Request,
    start: &[f64],
    frozen: &[CheckResult],
) -> Result<Output> {
    solve_minimax_with_interrupt(seed, r, start, frozen, Rc::new(|| false))
}
pub fn solve_minimax_with_interrupt(
    seed: &Parameters,
    r: &Request,
    start: &[f64],
    frozen: &[CheckResult],
    poll: Rc<dyn Fn() -> bool>,
) -> Result<Output> {
    let spec = r
        .minimax
        .as_ref()
        .ok_or(invalid("missing minimax request"))?;
    if frozen.len() != r.checks.len() || spec.group_scales.len() != frozen.len() {
        return Err(invalid("frozen check width"));
    }
    let evaluator = minimax_evaluator(seed, r, spec)?;
    let controls = constrained_controls(
        r,
        &evaluator,
        start.to_vec(),
        spec.tolerance,
        spec.activity_distance,
    )?;
    let observations = r
        .observations
        .iter()
        .map(|row| match (row.kind, row.form) {
            (K::LogLinear, ResidualForm::Difference) => {
                mm::Observation::LogWithLogTarget(row.observed)
            }
            (K::LogLinear, ResidualForm::LogRatio) => {
                mm::Observation::LogWithLinearTarget(row.observed)
            }
            _ => mm::Observation::Linear(row.observed),
        })
        .collect();
    let checks = r
        .checks
        .iter()
        .zip(frozen)
        .zip(&spec.group_scales)
        .map(|((g, f), &scale)| mm::FrozenCheck {
            rows: g.rows.clone(),
            metric: g.metric.into(),
            maximum: f.maximum_threshold,
            mean: f.mean_threshold,
            scale,
            report_only: g.report_only,
            available: f.status == "pass" || f.status == "fail",
        })
        .collect();
    let e = Rc::new(RefCell::new(evaluator));
    let solved = mm::solve(
        mm::Request {
            controls,
            observations,
            targets: spec.targets.clone(),
            checks,
            q: spec.q,
            margin: spec.margin,
        },
        Constrained {
            poll: poll.clone(),
            e: e.clone(),
            residuals: false,
        },
    );
    if poll() {
        return Err(FitError::Interrupted);
    }
    let mut out = Output {
        solver_options: r.controls.solver_options.clone(),
        initial_cost: f64::NAN,
        final_cost: f64::NAN,
        ..Default::default()
    };
    out.covariance.outcome = Cov::MinimaxUnavailable;
    let mut e = e.borrow_mut();
    let fit = match solved {
        Ok(TrialOutcome::Accept(f)) => f,
        Ok(TrialOutcome::RejectBacktrack(s)) => {
            out.message = s;
            diagnostics(&mut out, &e);
            out.label(FitOutcome {
                termination: Term::StartRejected,
                ..Default::default()
            })?;
            return Ok(out);
        }
        Err(d) if matches!(d.cause, nlp::Cause::InvalidInput(_)) => {
            out.message = format!("{:?}", d.cause);
            return Ok(out);
        }
        Err(d) => return Err(detail(d)),
    };
    let mut outcome = FitOutcome {
        termination: if fit.success() {
            Term::IpoptSuccess
        } else {
            Term::IpoptStop
        },
        ..Default::default()
    };
    let solution = &fit.solution;
    let evidence = &solution.outcome.evidence;
    let mut m = MinimaxResult {
        availability: solution
            .unavailable
            .clone()
            .unwrap_or_else(|| "available".into()),
        solver_status: evidence
            .solver_return
            .clone()
            .unwrap_or_else(|| format!("{:?}", solution.outcome.status)),
        application_status: format!("{:?}", solution.outcome.status),
        linear_solver: "Pounce".into(),
        frozen_checks: frozen.to_vec(),
        ipopt_diagnostics: Some(evidence.clone()),
        ..Default::default()
    };
    // The constrained objective is the epigraph variable. Its history stays
    // in ipopt_diagnostics, separate from least-squares iteration costs.
    out.iterations = evidence
        .iterations
        .last()
        .map_or(0, |i| i.iter.max(0) as usize);
    (m.lower, m.upper) = solution.bounds.iter().copied().unzip();
    if let Some(v) = &solution.evaluation {
        m.t = v.detail.t;
        m.target_maximum = v.detail.target_maximum;
        m.gap = v.detail.gap;
        m.values.clone_from(&v.values);
        m.physical_values.clone_from(&v.detail.physical_values);
        m.jacobian.clone_from(&v.jacobian);
    }
    if let Some(d) = &solution.diagnostics {
        m.feasible = d.feasible;
        m.stationary = d.stationary;
        m.primal = d.primal;
        m.stationarity = d.stationarity;
        m.dual_sign = d.dual_sign;
        m.complementarity = d.complementarity;
        m.lower_distances.clone_from(&d.lower_distances);
        m.upper_distances.clone_from(&d.upper_distances);
        m.active_lower.clone_from(&d.active_lower);
        m.active_upper.clone_from(&d.active_upper);
    }
    if let Some(d) = fit.physical_dual {
        m.physical_multipliers = d.lambda;
        m.physical_z_lower = d.z_l;
        m.physical_z_upper = d.z_u;
    }
    for row in fit.rows {
        let (kind, group, members) = match row.kind {
            mm::Kind::Target => ("target", r.checks.len(), vec![]),
            mm::Kind::Maximum(i) => ("maximum", i, vec![]),
            mm::Kind::Link(i) => {
                if row.sign > 0. {
                    m.slack_groups.push(i);
                    m.slack_rows.push(row.row);
                }
                ("link", i, vec![])
            }
            mm::Kind::Mean { group, members } => ("mean", group, members),
        };
        m.rows.push(MinimaxRow {
            kind: kind.into(),
            group,
            members,
            row: row.row,
            metric: match row.metric {
                mm::Metric::Difference => CheckMetric::AbsoluteDifference,
                mm::Metric::Decades => CheckMetric::AbsoluteLog10Ratio,
            },
            sign: row.sign,
            threshold: row.threshold,
            scale: row.scale,
            auxiliary: row.auxiliary,
        });
    }
    if let Some(end) = &evidence.endpoint {
        m.point.clone_from(&end.x);
        m.multipliers.clone_from(&end.dual.lambda);
        m.z_lower.clone_from(&end.dual.z_l);
        m.z_upper.clone_from(&end.dual.z_u);
        if let Some(x) = end.x.get(..start.len())
            && let Some(v) = match e.evaluate_with(x, true, poll.as_ref()) {
                Ok(v) => Some(v),
                Err(FitError::Interrupted) => return Err(FitError::Interrupted),
                Err(_) => None,
            }
        {
            if solution.diagnostics.is_some() {
                physical_stationarity(&mut m, v, r, spec.q)?;
            }
            publish_candidate(&mut out, v);
            out.optimizer_jacobian = v.optimizer_gradient.values().to_vec();
            out.weighted_residuals.clear();
            out.objective_gradient.clear();
            out.robust_weights.clear();
            out.final_cost = f64::NAN;
            outcome.candidate = if solution.diagnostics.is_some() {
                FitCandidate::Usable
            } else {
                FitCandidate::Values
            };
            outcome.acceptance = finish_checks_with_interrupt(&mut out, r, None, poll.as_ref())?;
        }
    }
    diagnostics(&mut out, &e);
    out.minimax = Some(m);
    out.label(outcome)?;
    Ok(out)
}

pub fn pareto_fit(
    seed: &Parameters,
    r: &Request,
    sweep: pareto::Request,
) -> Result<pareto::Frontier> {
    pareto_fit_with_interrupt(seed, r, sweep, Rc::new(|| false))
}
pub fn pareto_fit_with_interrupt(
    seed: &Parameters,
    r: &Request,
    mut sweep: pareto::Request,
    poll: Rc<dyn Fn() -> bool>,
) -> Result<pareto::Frontier> {
    validate_fit_request(seed, r, true)?;
    if r.minimax.is_some()
        || r.uncertainty.is_some()
        || !r.priors.is_empty()
        || r.controls.loss.kind != LossKind::None
        || r.observations.iter().any(|row| row.kind == K::Stability)
    {
        return Err(invalid("Pareto requires ordinary least squares"));
    }
    let mut request = r.clone();
    request.weights = vec![0.; r.observations.len()];
    for &i in sweep.groups.iter().flatten() {
        *request
            .weights
            .get_mut(i)
            .ok_or(invalid("Pareto row index"))? = 1.;
    }
    // A declared inner solve must be reentrant on the NLP callback thread.
    request.controls.workers = 1;
    let mut e = Evaluator::new(seed, &request)?;
    e.separate_objectives = true;
    sweep.controls = constrained_controls(
        r,
        &e,
        declared_start(seed, r, &e)?,
        sweep.controls.tolerance,
        sweep.controls.activity_distance,
    )?;
    sweep.anchor_controls = controls(r)?;
    sweep.weights = if r.weights.is_empty() {
        vec![1.; r.observations.len()]
    } else {
        r.weights.clone()
    };
    let shared = Rc::new(RefCell::new(e));
    let frontier = pareto::solve_with_evidence(
        sweep,
        Constrained {
            poll: poll.clone(),
            e: shared.clone(),
            residuals: true,
        },
        |point| {
            let mut e = shared.borrow_mut();
            point.failures = std::mem::take(&mut e.failures);
            point.first_numerical_failure = point
                .failures
                .iter()
                .find_map(|f| f.first_numerical_failure.clone());
            if !point.optimizer.is_empty()
                && let Ok(chart) = e.chart(&point.optimizer)
            {
                point.physical = chart.physical;
            }
        },
    )
    .map_err(detail);
    if poll() {
        return Err(FitError::Interrupted);
    }
    frontier
}

fn joint_point(out: &Output) -> Vec<f64> {
    let mut point = out.optimizer.clone();
    if let Some(rec) = &out.reconciliation {
        point.extend_from_slice(&rec.corrections);
    }
    point
}
fn refit(out: &Output, e: &Evaluator) -> RefitStart {
    let optimizer = joint_point(out);
    let mut result = RefitStart {
        status: out.status.clone(),
        termination: out.termination.clone(),
        message: out.message.clone(),
        usable: out.usable,
        cost: out.final_cost,
        projected_gradient_norm: out.covariance.projected_gradient_norm,
        rank: out.covariance.rank,
        iterations: out.iterations,
        residual_evaluations: out.residual_evaluations,
        jacobian_evaluations: out.jacobian_evaluations,
        optimizer,
        physical: out.physical.clone(),
        first_failure: out
            .failures
            .first()
            .map(|f| EvaluationError::Rejected(f.message.clone())),
        trial_failures: out.trial_failures,
        stability_cost: out.stability_cost,
        covariance_outcome: out.covariance.outcome.as_str().into(),
        information_margin: out.covariance.information_margin,
        negative_curvature: out.refit_negative_curvature,
        seconds: out.iteration_seconds.last().copied().unwrap_or_default(),
        ..Default::default()
    };
    for (i, &v) in result.optimizer.iter().enumerate() {
        if v - e.bounds.0[i] < ACTIVE {
            result.active_lower.push(i);
        }
        if e.bounds.1[i] - v < ACTIVE {
            result.active_upper.push(i);
        }
    }
    for (i, p) in out.stability_predictions.iter().enumerate() {
        if p.is_some() {
            result
                .stability_weighted_residuals
                .push((i, out.weighted_residuals[i]));
        }
    }
    result
}
impl global::GlobalEvaluator for FitPointEvaluator {
    fn evaluate(&mut self, x: &[f64]) -> global::GlobalCost {
        match self.evaluate(x, false) {
            Ok(v) if v.outside_bounds => {
                global::GlobalCost::refused("outside_bounds", "outside optimizer box")
            }
            Ok(v) => {
                if let Some(f) = v.failure {
                    global::GlobalCost::refused(f.status.as_str(), f.message)
                } else {
                    global::GlobalCost::available(v.cost)
                }
            }
            Err(e) => global::GlobalCost::refused("evaluation_failed", format!("{e:?}")),
        }
    }
}
impl global::GlobalOptimizer for FitPointEvaluator {
    type Evidence = Box<Output>;
    fn polish(
        &mut self,
        x: &[f64],
        iterations: usize,
        task: &Task<'_>,
    ) -> Result<(RefitStart, Box<Output>)> {
        let mut r = self.request.clone();
        r.controls.maximum_iterations = iterations.try_into().map_err(detail)?;
        r.evaluation_deadline = task.run.deadline;
        let out = run_fit(&self.seed, &r, Some(x), &[], task.run.interrupt)?;
        Ok((refit(&out, &self.evaluator), Box::new(out)))
    }
}
pub fn global_screen(
    seed: &Parameters,
    r: &Request,
    c: &GlobalFitControls,
    run: Execution<'_>,
) -> Result<GlobalFitResult> {
    let mut e = FitPointEvaluator::prepare(seed, r, false, true)?;
    let run = run.with_limit(c.maximum_elapsed_time_seconds)?;
    e.evaluator.deadline = run.deadline;
    global::global_screen(&e.declared_start()?, e.bounds(), c, run, |_| e.clone())
}
pub fn global_fit(
    seed: &Parameters,
    r: &Request,
    c: &GlobalFitControls,
    run: Execution<'_>,
) -> Result<GlobalFitResult<Box<Output>>> {
    let mut e = FitPointEvaluator::prepare(seed, r, false, true)?;
    let run = run.with_limit(c.maximum_elapsed_time_seconds)?;
    e.evaluator.deadline = run.deadline;
    global::global_fit(&e.declared_start()?, e.bounds(), c, run, |_| e.clone())
}

pub struct ProfileOptions<'a> {
    pub coordinate: usize,
    pub grid: &'a [f64],
    pub thresholds: &'a [profile::Threshold],
    pub noise: profile::ProfileNoiseScale,
    pub point_iterations: &'a [usize],
}
pub fn profile_likelihood(
    seed: &Parameters,
    r: &Request,
    out: &Output,
    options: ProfileOptions<'_>,
    run: Execution<'_>,
) -> Result<profile::ProfileResult> {
    validate_fit_request(seed, r, true)?;
    if r.minimax.is_some() {
        return Err(invalid(
            "profile requires least squares, minimax is unsupported",
        ));
    }
    let mut e = Evaluator::new(seed, r)?;
    if let Some(end) = run.deadline {
        e.deadline = Some(e.deadline.map_or(end, |d| d.min(end)));
    }
    let c = r
        .coordinates
        .coordinates
        .get(options.coordinate)
        .ok_or(invalid("profile coordinate"))?;
    let base = refit(out, &e);
    let priors = e.priors();
    let req = profile::ProfileRequest {
        base: &base,
        coordinate: options.coordinate,
        coordinate_count: r.coordinates.coordinates.len(),
        lower: &e.bounds.0,
        upper: &e.bounds.1,
        offset: c.origin,
        scale: c.scale,
        active_distance: ACTIVE,
        grid: options.grid,
        thresholds: options.thresholds,
        noise: options.noise,
        variance_factor: out.covariance.variance_factor,
        rows: &e.row_loss,
        priors: &priors,
        robust_score: target_kind(r) == "robust_score",
        controls: controls(r)?,
        point_iterations: options.point_iterations,
    };
    profile::profile_likelihood(&req, run, |_| Local {
        e: e.clone(),
        poll: &|| false,
        interrupted: false,
    })
}

pub struct BootstrapOptions<'a> {
    pub draws: &'a [Resample],
    pub levels: &'a [f64],
    pub starts: Option<&'a [Vec<f64>]>,
    pub predictions: &'a [Observation],
}
struct Bootstrap<'a> {
    seed: &'a Parameters,
    r: &'a Request,
    e: &'a Evaluator,
    predictions: &'a [Observation],
}
impl bootstrap::BootstrapModel for Bootstrap<'_> {
    fn refit(&mut self, draw: &Resample, start: &[f64], task: &Task<'_>) -> Result<RefitStart> {
        let mut r = self.r.clone();
        r.evaluation_deadline = task.run.deadline;
        match draw {
            Resample::Observations(y) => {
                for (row, &v) in r.observations.iter_mut().zip(y) {
                    row.observed = v;
                }
            }
            Resample::Multiplicities(m) if r.controls.loss.kind != LossKind::None => {
                r.multiplicities.clone_from(m)
            }
            Resample::Multiplicities(m) => {
                if r.weights.is_empty() {
                    r.weights = vec![1.; m.len()];
                }
                for (w, &v) in r.weights.iter_mut().zip(m) {
                    *w *= v as f64;
                }
            }
        }
        let out = run_fit(self.seed, &r, Some(start), &[], task.run.interrupt)?;
        Ok(refit(&out, self.e))
    }
    fn predict(&mut self, x: &[f64]) -> Vec<bootstrap::Prediction> {
        self.predictions
            .iter()
            .map(|row| {
                let mut prediction = row.clone();
                prediction.observed = 0.;
                prediction.form = ResidualForm::Difference;
                prediction.scale = 1.;
                let mut r = self.r.clone();
                r.observations = vec![prediction];
                r.weights.clear();
                r.multiplicities.clear();
                r.required_predictions.clear();
                r.groups.clear();
                r.uncertainty = None;
                let mut e = Evaluator::new(self.seed, &r).map_err(|e| format!("{e:?}"))?;
                e.evaluate(&x[..r.coordinates.coordinates.len()], false)
                    .map(|v| v.predictions[0])
                    .map_err(|e| format!("{e:?}"))
            })
            .collect()
    }
}
pub fn bootstrap_fit(
    seed: &Parameters,
    r: &Request,
    out: &Output,
    options: BootstrapOptions<'_>,
    run: Execution<'_>,
) -> Result<bootstrap::BootstrapResult> {
    if r.minimax.is_some() {
        return Err(invalid("bootstrap excludes minimax"));
    }
    if r.uncertainty.is_some() {
        return Err(invalid("bootstrap excludes measurement uncertainty"));
    }
    validate_fit_request(seed, r, true)?;
    let e = Evaluator::new(seed, r)?;
    if e.chart(&out.optimizer)?.physical != out.physical {
        return Err(invalid(
            "fit bootstrap base physical coordinates differ from the fitted chart",
        ));
    }
    let base = refit(out, &e);
    let groups = r
        .observations
        .iter()
        .enumerate()
        .map(|(i, row)| {
            (row.kind != K::Stability && r.weights.get(i) != Some(&0.))
                .then_some(r.groups.get(i).copied().unwrap_or(i))
        })
        .collect::<Vec<_>>();
    bootstrap::bootstrap_fit(
        &bootstrap::BootstrapRequest {
            base: &base,
            groups: &groups,
            draws: options.draws,
            levels: options.levels,
            starts: options.starts,
        },
        run,
        |_| Bootstrap {
            seed,
            r,
            e: &e,
            predictions: options.predictions,
        },
    )
}
pub struct DesignCandidate {
    pub observation: Observation,
    pub weight: f64,
    pub measurement_row: Option<usize>,
}
pub fn score_design(
    seed: &Parameters,
    r: &Request,
    x: &[f64],
    candidates: &[DesignCandidate],
    predictions: Option<&[DesignCandidate]>,
    greedy_count: usize,
) -> Result<design::DesignResult> {
    score_design_with_interrupt(seed, r, x, candidates, predictions, greedy_count, &|| false)
}
pub fn score_design_with_interrupt(
    seed: &Parameters,
    r: &Request,
    x: &[f64],
    candidates: &[DesignCandidate],
    predictions: Option<&[DesignCandidate]>,
    greedy_count: usize,
    poll: &dyn Fn() -> bool,
) -> Result<design::DesignResult> {
    let mut e = FitPointEvaluator::prepare(seed, r, true, false)?;
    let point = e.evaluate_with(x, false, poll)?;
    if point.outside_bounds || point.failure.is_some() {
        return Ok(design::DesignResult {
            failure: point.failure,
            outcome: if point.outside_bounds {
                design::DesignStatus::OutsideBounds
            } else {
                design::DesignStatus::EvaluationFailed
            },
            ..Default::default()
        });
    }
    let j = e.information_rows()?;
    let k = r.coordinates.coordinates.len();
    let scales = e.scales();
    let columns = Columns {
        column_scales: &scales,
        interest: &(0..k).collect::<Vec<_>>(),
        nuisance: &(k..x.len()).collect::<Vec<_>>(),
        scales: &scales[..k],
        active_bounds: &[],
    };
    let actions = |items: &[DesignCandidate]| {
        items
            .iter()
            .map(|c| {
                if poll() {
                    return Err(FitError::Interrupted);
                }
                let row = if let Some(i) = c.measurement_row
                    && !e.independent_measurement(i)?
                {
                    Err(design::Refusal {
                        outcome: design::DesignStatus::CandidateNotIndependent,
                        cause: "shared measurement".into(),
                    })
                } else {
                    match e.design_row(c.observation.clone(), c.weight, x) {
                        Ok(v) => match v.failure {
                            Some(f) => Err(design::Refusal {
                                outcome: design::DesignStatus::EvaluationFailed,
                                cause: f.message,
                            }),
                            None => Ok(v.gradient),
                        },
                        Err(err) => Err(design::Refusal {
                            outcome: design::DesignStatus::EvaluationFailed,
                            cause: format!("{err:?}"),
                        }),
                    }
                };
                Ok(design::DesignCandidate {
                    row,
                    weight: 1.,
                    measurement_row: None,
                })
            })
            .collect::<Result<Vec<_>>>()
    };
    let prediction_rows = predictions.map(actions).transpose()?;
    design::score_with_interrupt(
        &j,
        &columns,
        SPECTRAL,
        None,
        &actions(candidates)?,
        prediction_rows.as_deref(),
        greedy_count,
        poll,
    )?
    .ok_or(FitError::Interrupted)
}

// Reconstruct stationarity in the full equality-constrained physical chart.
// Each dependent diameter contributes a multiplier and a root uncertainty.
fn physical_stationarity(m: &mut MinimaxResult, v: &Evaluation, r: &Request, q: f64) -> Result<()> {
    let k = v.point.len();
    let independent = v.chart.active.len() - v.chart.holds.len();
    let mut full = vec![0.; v.chart.physical.len()];
    for (row, &multiplier) in m.rows.iter().zip(&m.physical_multipliers) {
        let mut error = 0.;
        if row.members.is_empty() {
            let observation = &v.rows[row.row];
            let (_, slope) = check_error(
                row.metric,
                observation.form,
                observation.kind == K::LogLinear,
                v.predictions[row.row],
                observation.observed,
            )
            .ok_or(invalid("minimax slope"))?;
            for (i, g) in full.iter_mut().enumerate() {
                *g += multiplier * row.sign * slope * v.gradient[(row.row, i)];
            }
            for (h, hold) in v.chart.holds.iter().enumerate() {
                error += (slope * v.gradient[(row.row, independent + h)] / row.scale).abs()
                    * hold.uncertainty;
            }
        }
        m.root_errors.push(error);
    }
    for (h, (hold, decl)) in v.chart.holds.iter().zip(&r.holds).enumerate() {
        let regular = hold.derivative.is_finite()
            && hold.derivative != 0.
            && hold.diameter > decl.lower
            && hold.diameter < decl.upper;
        let nu = if regular {
            -full[independent + h] / hold.derivative
        } else {
            f64::NAN
        };
        m.hold_multipliers.push(nu);
        m.hold_causes.push(
            if regular {
                "available"
            } else {
                "singular_or_bracket_boundary"
            }
            .into(),
        );
        for (g, partial) in full.iter_mut().zip(&hold.parameter_derivative) {
            *g += nu * partial;
        }
    }
    for j in 0..k {
        let projected = full
            .iter()
            .enumerate()
            .map(|(i, g)| g * v.chart.map[i * k + j])
            .sum::<f64>();
        m.full_stationarity
            .push(projected + q * (m.z_upper[j] - m.z_lower[j]));
    }
    m.full_stationarity
        .extend_from_slice(&full[independent..v.chart.active.len()]);
    Ok(())
}

fn minimax_evaluator(
    seed: &Parameters,
    r: &Request,
    spec: &crate::api::MinimaxRequest,
) -> Result<Evaluator> {
    let mut request = r.clone();
    request.controls.workers = 1;
    request.weights = vec![0.; r.observations.len()];
    for &i in spec.targets.iter().chain(
        r.checks
            .iter()
            .filter(|g| !g.report_only)
            .flat_map(|g| &g.rows),
    ) {
        *request
            .weights
            .get_mut(i)
            .ok_or(invalid("minimax row index"))? = 1.;
    }
    Evaluator::new(seed, &request)
}

// The constrained driver's formulation is private. Point-only publication
// uses the observation owner's signed error and never starts an NLP.
fn minimax_point(
    seed: &Parameters,
    r: &Request,
    x: &[f64],
    frozen: Vec<CheckResult>,
    poll: &dyn Fn() -> bool,
) -> Result<Output> {
    let spec = r.minimax.as_ref().ok_or(invalid("minimax declaration"))?;
    let mut e = minimax_evaluator(seed, r, spec)?;
    let mut m = MinimaxResult {
        availability: "values_only".into(),
        frozen_checks: frozen,
        point: x.to_vec(),
        lower: e.bounds.0.clone(),
        upper: e.bounds.1.clone(),
        ..Default::default()
    };
    let v = e.evaluate_with(x, true, poll)?;
    let error = |i: usize, metric| {
        let row = &v.rows[i];
        check_error(
            metric,
            row.form,
            row.kind == K::LogLinear,
            v.predictions[i],
            row.observed,
        )
        .ok_or(invalid("minimax error domain"))
    };
    let pair = |rows: &mut Vec<MinimaxRow>, mut row: MinimaxRow| {
        for sign in [1., -1.] {
            row.sign = sign;
            rows.push(row.clone());
        }
    };
    for &i in &spec.targets {
        m.target_maximum = m
            .target_maximum
            .max(error(i, CheckMetric::AbsoluteLog10Ratio)?.0.abs());
        pair(
            &mut m.rows,
            MinimaxRow {
                kind: "target".into(),
                row: i,
                group: r.checks.len(),
                metric: CheckMetric::AbsoluteLog10Ratio,
                scale: spec.q,
                auxiliary: Some(x.len()),
                ..Default::default()
            },
        );
    }
    m.t = m.target_maximum + spec.margin * spec.q;
    m.gap = m.t - m.target_maximum;
    m.point.push(m.t);
    for (group, g) in r.checks.iter().enumerate().filter(|(_, g)| !g.report_only) {
        let mut members = vec![];
        let scale = spec.group_scales[group];
        let metric = g.metric;
        for &i in &g.rows {
            if let Some(threshold) = m.frozen_checks[group].maximum_threshold {
                pair(
                    &mut m.rows,
                    MinimaxRow {
                        kind: "maximum".into(),
                        row: i,
                        group,
                        metric,
                        threshold,
                        scale,
                        ..Default::default()
                    },
                );
            }
            if m.frozen_checks[group].mean_threshold.is_some() {
                let s = m.point.len();
                members.push(s);
                m.slack_rows.push(i);
                m.slack_groups.push(group);
                m.point
                    .push(error(i, metric)?.0.abs() + spec.margin * scale);
                pair(
                    &mut m.rows,
                    MinimaxRow {
                        kind: "link".into(),
                        row: i,
                        group,
                        metric,
                        auxiliary: Some(s),
                        scale,
                        ..Default::default()
                    },
                );
            }
        }
        if let Some(threshold) = m.frozen_checks[group].mean_threshold {
            m.rows.push(MinimaxRow {
                kind: "mean".into(),
                members,
                group,
                metric,
                threshold,
                scale,
                ..Default::default()
            });
        }
    }
    m.lower.resize(m.point.len(), 0.);
    m.upper.resize(m.point.len(), f64::INFINITY);
    for row in &m.rows {
        let mut value = -row.threshold;
        let mut action = vec![0.; m.point.len()];
        if row.members.is_empty() {
            let (err, slope) = error(row.row, row.metric)?;
            value += row.sign * err;
            for (j, z) in action[..x.len()].iter_mut().enumerate() {
                *z = row.sign * slope * v.optimizer_gradient[(row.row, j)] / row.scale;
            }
            if let Some(s) = row.auxiliary {
                value -= m.point[s];
                action[s] = -1. / row.scale;
            }
        } else {
            for &s in &row.members {
                value += m.point[s] / row.members.len() as f64;
                action[s] = 1. / (row.members.len() as f64 * row.scale);
            }
        }
        m.values.push(value / row.scale);
        m.physical_values.push(value);
        m.jacobian.extend(action);
    }
    let mut out = Output {
        solver_options: r.controls.solver_options.clone(),
        minimax: Some(m),
        initial_cost: f64::NAN,
        ..Default::default()
    };
    publish_candidate(&mut out, v);
    out.optimizer_jacobian = v.optimizer_gradient.values().to_vec();
    out.weighted_residuals.clear();
    out.robust_weights.clear();
    out.objective_gradient.clear();
    out.final_cost = f64::NAN;
    out.covariance.outcome = Cov::MinimaxUnavailable;
    diagnostics(&mut out, &e);
    let acceptance = finish_checks_with_interrupt(&mut out, r, None, poll)?;
    out.label(FitOutcome {
        termination: Term::PointOnly,
        candidate: FitCandidate::Usable,
        acceptance,
    })?;
    Ok(out)
}
