use super::{
    a::{Output, Parameters, Request},
    b, inference,
};
use crate::stage2::rows::Rows;
use epcsaft_fit::{
    api::{FitCovariance, FitLoss, LossKind, MinimaxRequest, ObservationStatus},
    evaluator::ObservationEvaluator,
    fit::{conditional_information_for_result, fit, fit_sequence},
    fit_measurement::{MeasuredInput, MeasuredInputKind, MeasurementGroup},
    information::ProjectedInformation,
    point::NativeLogTargetEvaluator,
};
use std::time::Instant;

pub(super) const SECONDS: f64 = 30.;
pub(super) const ITERATIONS: usize = 100;
pub(super) fn evaluate(a: &mut Rows<'_>, op: &str, f: &str, x: f64) {
    let p = b::neutral(3);
    let mut q = b::intercept(
        &[300., 320., 340.],
        &[1.47, 1.51, 1.64],
        &[0.02; 3],
        0.0045,
        1e-12,
    );
    let trial = matches!(op, "point" | "design" | "target");
    if !trial {
        q.calibration_laws.get_mut("reaction_a").unwrap().a = x;
    }
    if matches!(op, "measurement" | "information" | "target") {
        q.uncertainty.as_mut().unwrap().groups = (0..3)
            .map(|i| MeasurementGroup {
                rows: vec![i],
                inputs: vec![MeasuredInput {
                    kind: MeasuredInputKind::Temperature,
                    species: 0,
                    sigma: 2.,
                    lower: 250.,
                    upper: 450.,
                    unit: "K".into(),
                }],
                ..Default::default()
            })
            .collect()
    } else {
        q.uncertainty = None
    }
    q.controls.maximum_elapsed_time_seconds = SECONDS;
    q.controls.maximum_iterations = if f == "limit" { 1 } else { ITERATIONS as i32 };
    if f == "expired" {
        q.evaluation_deadline = Some(Instant::now())
    }
    if op == "solve" {
        a.tag("expired", usize::from(q.expired()))
    }
    if !trial {
        a.tag("iteration_budget", q.controls.maximum_iterations as usize);
        a.exact("time_budget", q.controls.maximum_elapsed_time_seconds, "s");
        a.tag("workers", q.controls.workers as usize);
    }
    if matches!(op, "prior" | "information" | "target") {
        q.priors.push(b::prior(0, 0., 0.25))
    }
    if f == "overflow" {
        q.observations[1].observed = f64::MAX;
        q.observations[1].scale = 0.5;
    }
    if op == "bootstrap" {
        q.groups = vec![0, 1, 2]
    }
    if op == "measurement" {
        point(a, "point.", &p, &q, &[x, 0.25, 0., -0.5])
    }
    if op == "minimax" {
        q.minimax = Some(MinimaxRequest {
            targets: vec![0, 1, 2],
            group_scales: vec![],
            q: 0.01,
            tolerance: 1e-8,
            activity_distance: 1e-6,
            margin: 0.1,
        })
    }
    match op {
        "point" => {
            point(a, "point.", &p, &q, &[x]);
            target(a, "objective.", &p, &q, &[x])
        }
        "target" => target(a, "target.", &p, &q, &[x, 0.25, 0., -0.5]),
        "design" => inference::design(a, &p, &q, x),
        "sequence" => {
            let results =
                fit_sequence(&p, &q, &[vec![x], vec![-0.5]], ITERATIONS, SECONDS, &[]).unwrap();
            a.tag("fits", results.len());
            for (i, r) in results.iter().enumerate() {
                endpoint(a, &format!("fit.{i}."), &p, &q, r)
            }
        }
        "screen" | "global" => inference::search(a, &p, &q, op == "screen"),
        "pareto" => inference::frontier(a, &p, &q),
        "loss" => {
            for kind in [
                LossKind::Huber,
                LossKind::SoftLOne,
                LossKind::Cauchy,
                LossKind::Arctan,
            ] {
                q.controls.loss = FitLoss { kind, scale: 0.05 };
                let k = format!("loss.{}.", kind as usize);
                target(a, &format!("{k}initial."), &p, &q, &[x]);
                endpoint(a, &k, &p, &q, &fit(&p, &q, &[]).unwrap())
            }
        }
        _ => {
            let r = fit(&p, &q, &[]).unwrap();
            endpoint(a, "fit.", &p, &q, &r);
            match op {
                "minimax" => {
                    if let Some(m) = &r.minimax {
                        a.chunks("availability", &m.availability);
                        a.solver("application_status", &m.application_status);
                        a.solver("solver_status", &m.solver_status);
                        a.tag("feasible", m.feasible as usize);
                        a.tag("stationary", m.stationary as usize);
                        for (k, v) in [
                            ("t", m.t),
                            ("target_maximum", m.target_maximum),
                            ("gap", m.gap),
                        ] {
                            a.number(k, v, "decades")
                        }
                        for (k, v) in [
                            ("primal", m.primal),
                            ("stationarity", m.stationarity),
                            ("dual_sign", m.dual_sign),
                            ("complementarity", m.complementarity),
                        ] {
                            a.number(k, v, "1");
                            // Reduced KKT equations vanish at a stationary solution.
                            if m.stationary && m.feasible {
                                a.zero_scale(1.);
                            }
                        }
                        a.floats("point", &m.point);
                        a.floats("values", &m.values);
                        a.vector("physical_values", &m.physical_values, "decades");
                        a.floats("jacobian", &m.jacobian);
                        a.tag("multipliers.size", m.multipliers.len());
                        for (i, &lambda) in m.multipliers.iter().enumerate() {
                            a.val(&format!("multipliers.{i}"), lambda, "1");
                            // Strictly slack rows have zero KKT multiplier.
                            if m.stationary
                                && m.feasible
                                && m.values[i] < -q.minimax.as_ref().unwrap().activity_distance
                            {
                                a.zero_scale(1.);
                            }
                        }
                        a.tags("active_lower", &m.active_lower);
                        a.tags("active_upper", &m.active_upper);
                    }
                }
                "covariance" | "prior" => covariance(a, &r.covariance),
                "information" if r.usable => {
                    let i = conditional_information_for_result(&r, &[0], &[], &[1.]).unwrap();
                    information(a, "data.", &i.data);
                    information(a, "tangent.", &i.tangent);
                    if let Some(v) = i.augmented {
                        information(a, "augmented.", &v)
                    }
                    if let Some(v) = i.augmented_tangent {
                        information(a, "augmented_tangent.", &v)
                    }
                }
                "profile" if r.usable => inference::profile(a, &p, &q, &r),
                "bootstrap" if r.usable => inference::bootstrap(a, &p, &q, &r),
                _ => {}
            }
        }
    }
}
pub(super) fn target(a: &mut Rows<'_>, k: &str, p: &Parameters, q: &Request, x: &[f64]) {
    target_at(a, k, p, q, x, false)
}

fn target_at(a: &mut Rows<'_>, k: &str, p: &Parameters, q: &Request, x: &[f64], stationary: bool) {
    let mut e = NativeLogTargetEvaluator::new(p, q).unwrap();
    let r = e.evaluate(x).unwrap();
    a.tag(&format!("{k}outcome"), r.outcome as usize);
    a.chunks(&format!("{k}kind"), &r.target_kind);
    if let Some(msg) = r.failure {
        a.chunks(&format!("{k}failure.message"), &msg)
    }
    for (name, v) in [
        ("data_term", r.data_term),
        ("prior_term", r.prior_term),
        ("log_target", r.log_target),
    ] {
        a.number(&format!("{k}{name}"), v, "1")
    }
    a.tags(
        &format!("{k}roles"),
        &r.column_roles
            .into_iter()
            .map(|c| c as usize)
            .collect::<Vec<_>>(),
    );
    // Interior settled fits target zero score in standardized optimizer
    // coordinates. Convert that scale back to the input basis for base scores.
    score(a, &format!("{k}gradient"), &r.gradient, stationary, &[]);
    score(
        a,
        &format!("{k}base_gradient"),
        &r.base_gradient,
        stationary,
        &e.0.scales(),
    )
}
fn score(a: &mut Rows<'_>, k: &str, v: &[f64], stationary: bool, scales: &[f64]) {
    a.tag(&format!("{k}.size"), v.len());
    for (i, &x) in v.iter().enumerate() {
        a.number(&format!("{k}.{i}"), x, "1");
        if stationary {
            a.zero_scale(if scales.is_empty() {
                1.
            } else {
                1. / scales[i].abs()
            });
        }
    }
}
fn statuses(a: &mut Rows<'_>, k: &str, s: &[ObservationStatus]) {
    a.tags(
        &format!("{k}statuses"),
        &s.iter().map(|&v| v as usize).collect::<Vec<_>>(),
    )
}
pub(super) fn point(a: &mut Rows<'_>, k: &str, p: &Parameters, q: &Request, x: &[f64]) {
    let mut e = ObservationEvaluator::new(p, q).unwrap();
    let ok = e.evaluate(x, true).is_ok();
    a.tag(&format!("{k}available"), ok as usize);
    a.tag(&format!("{k}jacobian_evaluations"), e.jacobian_evaluations);
    a.tag(&format!("{k}residual_evaluations"), e.residual_evaluations);
    if let Some(v) = &e.accepted {
        a.floats(&format!("{k}predictions"), &v.predictions);
        statuses(a, k, &v.statuses);
        a.floats(&format!("{k}residuals"), &v.residuals);
        a.floats(&format!("{k}physical_J"), v.gradient.values());
        a.floats(&format!("{k}prediction_J"), v.optimizer_gradient.values());
        a.floats(
            &format!("{k}residual_J"),
            v.residual_optimizer_gradient.values(),
        );
        // Input columns are standardized by the reported measurement scales.
        let width = q.coordinates.coordinates.len();
        let mut input = vec![];
        for i in 0..v.rows.len() {
            for j in width..v.optimizer_gradient.cols() {
                input.push(v.optimizer_gradient[(i, j)] / e.scales[j])
            }
        }
        a.vector(&format!("{k}input_J"), &input, "per_K");
    }
    a.failures(k, &e.failures);
    a.convergence(
        &format!("{k}first_failure"),
        e.accepted.as_ref().and_then(|v| {
            v.centers
                .iter()
                .find_map(|c| c.first_numerical_failure.as_ref())
        }),
        "1",
    );
}
fn covariance(a: &mut Rows<'_>, c: &FitCovariance) {
    a.chunks("assumption", &c.assumption);
    a.tag("data_rank", c.data_rank);
    a.floats("singular_values", &c.singular_values);
    a.floats("right_vectors", &c.right_vectors);
    a.floats("left_vectors", &c.left_vectors);
    a.floats(
        "information_singular_values",
        &c.information_singular_values,
    );
    a.number("information_margin", c.information_margin, "1");
    a.tags("objective_rows", &c.objective_rows);
    a.tags("data_rows", &c.data_rows);
    a.floats("column_scales", &c.column_scales);
    a.floats("prior_jacobian", &c.prior_jacobian);
    a.floats("cov.optimizer", &c.optimizer);
    a.floats("cov.base", &c.base);
    a.floats("cov.physical", &c.physical);
    a.number("variance_factor", c.variance_factor, "1");
}
fn information(a: &mut Rows<'_>, k: &str, i: &ProjectedInformation) {
    a.tag(&format!("{k}outcome"), i.status as usize);
    a.tag(&format!("{k}rank"), i.rank);
    a.tag(&format!("{k}nuisance_rank"), i.nuisance_rank);
    a.number(&format!("{k}rank_floor"), i.rank_floor, "1");
    a.tags(&format!("{k}interest"), &i.interest);
    a.tags(&format!("{k}nuisance"), &i.nuisance);
    for (name, v) in [
        ("scales", i.scales.as_slice()),
        ("singular_values", &i.singular_values),
        ("right_vectors", i.right_vectors.values()),
        ("information", i.information.values()),
    ] {
        a.floats(&format!("{k}{name}"), v)
    }
}
pub(super) fn endpoint(a: &mut Rows<'_>, k: &str, p: &Parameters, q: &Request, r: &Output) {
    let stationary =
        r.settled() && r.covariance.active_bounds.is_empty() && r.reconciliation.is_some();
    a.chunks(&format!("{k}status"), &r.status);
    a.solver(&format!("{k}termination"), &r.termination);
    a.tag(&format!("{k}termination_kind"), r.termination_kind as usize);
    a.chunks(&format!("{k}acceptance"), &r.acceptance);
    a.chunks(&format!("{k}target_kind"), &r.target_kind);
    a.tag(&format!("{k}usable"), r.usable as usize);
    if !r.usable {
        a.chunks(&format!("{k}message"), &r.message)
    }
    for (name, v) in [
        ("iterations", r.iterations),
        ("residual_evaluations", r.residual_evaluations),
        ("jacobian_evaluations", r.jacobian_evaluations),
        ("trial_failures", r.trial_failures),
    ] {
        a.tag(&format!("{k}{name}"), v)
    }
    a.failures(k, &r.failures);
    a.convergence(
        &format!("{k}first_failure"),
        r.first_numerical_failure.as_ref(),
        "1",
    );
    a.floats(&format!("{k}optimizer"), &r.optimizer);
    a.floats(&format!("{k}physical"), &r.physical);
    statuses(a, k, &r.statuses);
    for (name, v) in [
        ("predictions", &r.predictions),
        ("residuals", &r.residuals),
        ("weighted", &r.weighted_residuals),
        ("robust_weights", &r.robust_weights),
    ] {
        a.floats(&format!("{k}{name}"), v)
    }
    score(
        a,
        &format!("{k}gradient"),
        &r.objective_gradient,
        stationary,
        &[],
    );
    for (name, v) in [
        ("physical_J", &r.physical_jacobian),
        ("optimizer_J", &r.optimizer_jacobian),
        ("iteration_costs", &r.iteration_costs),
    ] {
        a.floats(&format!("{k}{name}"), v)
    }
    let c = &r.covariance;
    a.tag(&format!("{k}covariance"), c.outcome as usize);
    a.tag(&format!("{k}rank"), c.rank);
    a.tags(&format!("{k}active_bounds"), &c.active_bounds);
    a.number(
        &format!("{k}projected_gradient_norm"),
        c.projected_gradient_norm,
        "1",
    );
    if stationary {
        a.zero_scale(1.)
    }
    for (name, v) in [
        ("initial_cost", r.initial_cost),
        ("final_cost", r.final_cost),
        ("data_cost", r.data_cost),
        ("prior_cost", r.prior_cost),
    ] {
        a.scalar(
            &format!("{k}{name}"),
            (!r.predictions.is_empty()).then_some(v),
            "1",
            "no_candidate",
            0,
        )
    }
    if !r.usable {
        return;
    }
    let mut x = r.optimizer.clone();
    if let Some(c) = &r.reconciliation {
        a.vector(&format!("{k}measured"), &c.values, "K");
        a.floats(&format!("{k}corrections"), &c.corrections);
        a.floats(&format!("{k}penalties"), &c.penalties);
        a.floats(
            &format!("{k}joint_J"),
            c.jacobian.as_ref().map_or(&[], |j| j.values()),
        );
        a.tags(&format!("{k}row_groups"), &c.row_groups);
        a.tags(&format!("{k}column_groups"), &c.column_groups);
        a.tags(&format!("{k}column_inputs"), &c.column_inputs);
        a.number(&format!("{k}input_cost"), c.input_cost, "1");
        a.number(&format!("{k}output_cost"), c.output_cost, "1");
        x.extend(&c.corrections);
    }
    let reevaluated = format!("{k}reevaluated.");
    if q.minimax.is_some() {
        point(a, &reevaluated, p, q, &x)
    } else {
        target_at(a, &reevaluated, p, q, &x, stationary)
    }
}
