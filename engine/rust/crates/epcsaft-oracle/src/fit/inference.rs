use super::{
    a::{Output, Parameters, Request},
    regression::{ITERATIONS, SECONDS, endpoint, point, target},
};
use crate::stage2::rows::Rows;
use epcsaft_fit::{
    api::{FitCovarianceStatus as Cov, ObservationStatus as Status},
    bootstrap::{Resample, bootstrap_multiplicities},
    fit::*,
    global_search::{DifferentialEvolution, GlobalFitControls, GlobalSampler},
    lm::LmControls,
    minimax::Controls,
    pareto,
    profile::{ProfileLimitKind, ProfileNoiseScale, Threshold},
    workers::Execution,
};
use std::time::Duration;
const SEED: u64 = 42;
pub(super) fn design(a: &mut Rows<'_>, p: &Parameters, q: &Request, x: f64) {
    let candidates = [0, 1].map(|i| DesignCandidate {
        observation: q.observations[i].clone(),
        weight: (i + 1) as f64,
        measurement_row: None,
    });
    let r = score_design(p, q, &[x], &candidates, Some(&candidates), 2).unwrap();
    a.tag("outcome", r.outcome as usize);
    a.tag("rank", r.rank);
    a.number("log_determinant", r.log_determinant, "1");
    a.number("lambda_min", r.lambda_min, "1");
    a.number("g", r.g, "1");
    for (name, scores) in [("candidate", r.candidates), ("prediction", r.predictions)] {
        a.tag(&format!("{name}.size"), scores.len());
        for (i, s) in scores.iter().enumerate() {
            let k = format!("{name}.{i}.");
            a.tag(&format!("{k}outcome"), s.outcome as usize);
            if let Some(f) = &s.failure {
                a.chunks(&format!("{k}failure.message"), f)
            }
            a.floats(&format!("{k}row"), &s.row);
            a.number(&format!("{k}delta_d"), s.delta_d, "1");
            a.number(&format!("{k}lambda_min"), s.lambda_min, "1");
            a.number(&format!("{k}g"), s.g, "1");
        }
    }
    a.tag("steps", r.greedy.len());
    for (i, s) in r.greedy.iter().enumerate() {
        let k = format!("greedy.{i}.");
        a.tag(&format!("{k}candidate"), s.candidate);
        a.number(&format!("{k}log_determinant"), s.log_determinant, "1");
        a.number(&format!("{k}lambda_min"), s.lambda_min, "1");
        a.number(&format!("{k}g"), s.g, "1");
    }
}
pub(super) fn search(a: &mut Rows<'_>, p: &Parameters, q: &Request, screen: bool) {
    let controls = GlobalFitControls {
        sampler: if screen {
            GlobalSampler::LatinHypercube
        } else {
            GlobalSampler::Sobol
        },
        sample_count: 7,
        seed: SEED,
        de: (!screen).then_some(DifferentialEvolution {
            population: 4,
            generations: 1,
            differential_weight: 0.8,
            crossover: 0.9,
        }),
        polish_count: if screen { 0 } else { 2 },
        cluster_distance: 0.,
        screen_evaluation_budget: if screen { 8 } else { 12 },
        maximum_iterations: ITERATIONS,
        maximum_elapsed_time_seconds: SECONDS,
    };
    let r = global_fit(p, q, &controls, Execution::default()).unwrap();
    a.tag("seed", controls.seed as usize);
    a.tag("sampler", controls.sampler as usize);
    a.tag("evaluation_budget", controls.screen_evaluation_budget);
    a.tag("budget_stop", r.budget_stop as usize);
    a.tag("screen_evaluations", r.screen_evaluations);
    a.tag("polish_evaluations", r.polish_evaluations);
    a.tag("guarantee", r.declared_start_guarantee_established as usize);
    a.tag("de_status", r.de_status as usize);
    a.tag("requested_population", r.de_requested_population);
    a.tag("successful", r.successful_screen_samples);
    a.floats("generations", &r.generations);
    a.tags("selected", &r.selected);
    a.number("best", r.best.map(|v| v as f64), "1");
    a.tag("samples", r.samples.len());
    for (i, s) in r.samples.iter().enumerate() {
        let k = format!("sample.{i}.");
        a.floats(&format!("{k}point"), &s.point);
        a.tag(&format!("{k}stage"), s.stage as usize);
        let e = &s.evaluation;
        if e.status == "available" {
            a.tag(&format!("{k}status"), Status::Available as usize)
        } else {
            a.chunks(&format!("{k}status"), &e.status)
        }
        a.chunks(&format!("{k}cause"), &e.cause);
        a.scalar(&format!("{k}cost"), e.cost, "1", &e.status, 0);
    }
    a.tag("polishes", r.polished.len());
    for (i, s) in r.polished.iter().enumerate() {
        let k = format!("polish.{i}.");
        a.number(&format!("{k}sample"), s.sample.map(|v| v as f64), "1");
        a.tag(&format!("{k}declared"), s.declared_start as usize);
        // GlobalPolish retains a compact RefitStart. Recover the full diagnostics
        // by replaying the same native start, and verify the retained endpoint.
        let replay = fit_from_start(p, q, &r.samples[s.sample.unwrap()].point).unwrap();
        assert_eq!(replay.optimizer, s.fit.optimizer);
        assert_eq!(replay.final_cost.to_bits(), s.fit.cost.to_bits());
        assert_eq!(replay.termination, s.fit.termination);
        endpoint(a, &k, p, q, &replay);
    }
    a.tag("minima", r.minima.len());
    for (i, m) in r.minima.iter().enumerate() {
        let k = format!("minimum.{i}.");
        a.tags(&format!("{k}members"), &m.members);
        a.tag(&format!("{k}best"), m.best);
        a.number(&format!("{k}cost"), m.cost, "1");
    }
}
pub(super) fn profile(a: &mut Rows<'_>, p: &Parameters, q: &Request, base: &Output) {
    let options = ProfileOptions {
        coordinate: 0,
        grid: &[-0.75, 0., 0.25, 0.75],
        thresholds: &[Threshold::Delta(0.05)],
        noise: ProfileNoiseScale::Known,
        point_iterations: &[],
    };
    let r = profile_likelihood(
        p,
        q,
        base,
        options,
        Execution::default().with_limit(SECONDS).unwrap(),
    )
    .unwrap();
    a.tag("kind", r.kind as usize);
    a.tag("chi_square_calibrated", r.chi_square_calibrated as usize);
    a.tag("time_limit", r.time_limit_reached as usize);
    a.number("base_q", r.base_q, "1");
    a.number("largest_delta", r.largest_delta, "1");
    a.number(
        "lower_minimum",
        r.lower_minimum_point.map(|v| v as f64),
        "1",
    );
    a.tag("points", r.points.len());
    for (i, t) in r.points.iter().enumerate() {
        let k = format!("point.{i}.");
        let f = &t.fit;
        a.number(&format!("{k}q"), t.q_k, "1");
        a.number(&format!("{k}cost"), t.cost, "1");
        a.number(&format!("{k}delta"), t.delta, "1");
        a.number(&format!("{k}delta_scaled"), t.delta_scaled, "1");
        a.floats(&format!("{k}optimizer"), &f.optimizer);
        a.floats(&format!("{k}physical"), &f.physical);
        a.chunks(&format!("{k}status"), &f.status);
        a.chunks(&format!("{k}termination"), &f.termination);
        a.tag(&format!("{k}usable"), f.usable as usize);
        a.tag(&format!("{k}iterations"), f.iterations);
        a.tag(&format!("{k}trial_failures"), f.trial_failures);
        if f.usable {
            target(a, &format!("{k}reevaluated."), p, q, &f.optimizer)
        } else {
            a.chunks(&format!("{k}message"), &f.message)
        }
    }
    let t = &r.intervals[0];
    a.number("threshold", t.threshold, "1");
    for (k, b) in [("lower.", &t.lower), ("upper.", &t.upper)] {
        a.tag(
            &format!("{k}kind"),
            match b.kind {
                ProfileLimitKind::Crossed => 0,
                ProfileLimitKind::GridEnd => 1,
                ProfileLimitKind::OpenAtBound => 2,
                ProfileLimitKind::Unavailable => 3,
            },
        );
        if let Some(v) = b.bracket {
            a.floats(&format!("{k}bracket"), &v)
        }
        a.number(&format!("{k}interpolated"), b.interpolated, "1")
    }
}
pub(super) fn bootstrap(a: &mut Rows<'_>, p: &Parameters, q: &Request, base: &Output) {
    let draws = bootstrap_multiplicities(3, 6, SEED)
        .unwrap()
        .into_iter()
        .map(Resample::Multiplicities)
        .collect::<Vec<_>>();
    let options = BootstrapOptions {
        draws: &draws,
        levels: &[0.5],
        starts: Some(&[base.optimizer.clone(), vec![-0.5]]),
        predictions: &q.observations[..1],
    };
    let r = bootstrap_fit(p, q, base, options, Execution::default()).unwrap();
    a.tag("seed", SEED as usize);
    a.tag("missing", r.missing);
    a.chunks("start_rule", &r.start_rule);
    a.tags("labels", &r.group_labels);
    a.tags("selected_counts", &r.selected_counts);
    a.floats("lower_mass", &r.lower_mass);
    a.floats("upper_mass", &r.upper_mass);
    a.floats("physical_covariance", &r.physical_covariance);
    a.floats("prediction_covariance", &r.prediction_covariance);
    a.tag("complete_predictions", r.complete_predictions);
    a.tag("draws", r.records.len());
    for d in &r.records {
        let k = format!("draw.{}.", d.index);
        a.tag(&format!("{k}outcome"), d.outcome as usize);
        a.chunks(&format!("{k}message"), &d.message);
        a.tags(&format!("{k}multiplicities"), &d.multiplicities);
        a.number(
            &format!("{k}selected"),
            d.selected_start.map(|v| v as f64),
            "1",
        );
        a.tag(&format!("{k}starts"), d.starts.len());
        for (i, s) in d.starts.iter().enumerate() {
            let k = format!("{k}start.{i}.");
            a.chunks(&format!("{k}status"), &s.status);
            a.chunks(&format!("{k}termination"), &s.termination);
            a.tag(&format!("{k}usable"), s.usable as usize);
            a.number(&format!("{k}cost"), s.cost, "1");
            a.number(
                &format!("{k}projected_gradient_norm"),
                s.projected_gradient_norm,
                "1",
            );
            a.tag(&format!("{k}rank"), s.rank);
            a.tag(
                &format!("{k}negative_curvature"),
                s.negative_curvature as usize,
            );
            let cov = [
                Cov::NotEvaluated,
                Cov::Available,
                Cov::NotConverged,
                Cov::RankDeficient,
                Cov::StabilityPenalty,
                Cov::ActiveBound,
                Cov::Unavailable,
                Cov::MinimaxUnavailable,
                Cov::MissingVarianceFactor,
                Cov::SingularInformation,
                Cov::IndefiniteInformation,
            ]
            .into_iter()
            .find(|c| c.as_str() == s.covariance_outcome)
            .unwrap();
            a.tag(&format!("{k}covariance"), cov as usize);
            a.tag(&format!("{k}iterations"), s.iterations);
            a.tag(&format!("{k}residual_evaluations"), s.residual_evaluations);
            a.tag(&format!("{k}jacobian_evaluations"), s.jacobian_evaluations);
            a.floats(&format!("{k}optimizer"), &s.optimizer);
            a.floats(&format!("{k}physical"), &s.physical);
            a.tags(&format!("{k}active_lower"), &s.active_lower);
            a.tags(&format!("{k}active_upper"), &s.active_upper);
            if let Some(err) = &s.first_failure {
                a.chunks(&format!("{k}failure.message"), &format!("{err:?}"))
            }
        }
        if let Some(i) = d.selected_start {
            let mut refit = q.clone();
            refit.weights = d.multiplicities.iter().map(|&n| n as f64).collect();
            target(
                a,
                &format!("{k}reevaluated."),
                p,
                &refit,
                &d.starts[i].optimizer,
            )
        }
        if let Some(pred) = d.predictions.first() {
            let status = if pred.is_ok() {
                Status::Available
            } else {
                Status::NotEvaluated
            };
            a.tag(&format!("{k}prediction_status"), status as usize);
            a.scalar(
                &format!("{k}prediction"),
                pred.as_ref().ok().copied(),
                "1",
                status.as_str(),
                0,
            );
            a.chunks(
                &format!("{k}prediction_message"),
                pred.as_ref().err().map_or("", String::as_str),
            )
        }
    }
    for (k, s) in [
        ("physical.", &r.physical[0]),
        ("prediction.", &r.predictions[0]),
    ] {
        a.tag(&format!("{k}missing"), s.missing);
        a.number(&format!("{k}mean"), s.mean, "1");
        a.number(&format!("{k}sd"), s.standard_deviation, "1");
        a.number(&format!("{k}bias"), s.bias, "1");
        let range = &s.ranges[0];
        a.number(&format!("{k}level"), range.level, "1");
        a.number(&format!("{k}missing_cutoff"), range.missing_cutoff, "1");
        for (name, range) in [("refit", range.refit), ("outer", range.outer)] {
            if let Some((l, u)) = range {
                a.floats(&format!("{k}{name}"), &[l, u])
            }
        }
    }
}
pub(super) fn frontier(a: &mut Rows<'_>, p: &Parameters, q: &Request) {
    let groups = vec![vec![0, 2], vec![1]];
    let time = Duration::from_secs_f64(SECONDS);
    let sweep = pareto::Request {
        controls: Controls {
            start: vec![],
            bounds: vec![],
            tolerance: 1e-7,
            activity_distance: 1e-6,
            max_iterations: ITERATIONS as i32,
            time_limit: time,
            curvature: epcsaft_eq::nlp::Curvature::LimitedMemory,
        },
        anchor_controls: LmControls::ceres(ITERATIONS),
        groups: groups.clone(),
        weights: vec![],
        method: pareto::Method::EpsilonConstraint {
            primary: 0,
            levels: vec![0.25, 0.5, 0.75],
        },
        shared_iterations: ITERATIONS as i32,
        shared_time: time,
    };
    let r = pareto_fit(p, q, sweep).unwrap();
    a.tag("stop", r.stop.map_or(0, |s| s as usize + 1));
    a.floats("ideal", &r.ideal);
    a.floats("nadir", &r.nadir);
    a.floats("scales", &r.scales);
    a.tags("no_tradeoff", &r.no_tradeoff);
    a.tag("anchors", r.anchors.len());
    for (i, anchor) in r.anchors.iter().enumerate() {
        let mut weighted = q.clone();
        weighted.weights = vec![0.; 3];
        for &j in &groups[i] {
            weighted.weights[j] = 1.
        }
        // The frontier stores compact LM solutions. Re-evaluate all
        // diagnostics at the actual anchor, retaining its own trace.
        let mut result = fit(p, &weighted, &[]).unwrap();
        if let Ok(s) = anchor {
            let mut evaluator =
                epcsaft_fit::evaluator::ObservationEvaluator::new(p, &weighted).unwrap();
            publish_candidate(&mut result, evaluator.evaluate(&s.x, true).unwrap());
            finish_checks(&mut result, &weighted, None).unwrap();
            result.iterations = s.iterations.len();
            result.final_cost = s.cost;
            result.initial_cost = s.initial_cost;
            result.objective_gradient.clone_from(&s.gradient);
            result.covariance.projected_gradient_norm = s.projected_gradient;
            result.iteration_costs = std::iter::once(s.initial_cost)
                .chain(s.iterations.iter().map(|t| t.cost))
                .collect();
        }
        endpoint(a, &format!("anchor.{i}."), p, &weighted, &result);
        a.floats(
            &format!("payoff.{i}"),
            r.payoff[i].as_deref().unwrap_or_default(),
        );
    }
    a.tag("points", r.points.len());
    for (i, t) in r.points.iter().enumerate() {
        let k = format!("point.{i}.");
        let s = t.solution.as_ref();
        let d = s.and_then(|v| v.diagnostics.as_ref());
        a.tag(
            &format!("{k}status"),
            match t.status {
                pareto::PointStatus::NotRun => 0,
                pareto::PointStatus::Solved => 1,
                pareto::PointStatus::Stopped => 2,
                pareto::PointStatus::Unavailable => 3,
            },
        );
        a.chunks(&format!("{k}message"), t.rejection.as_deref().unwrap_or(""));
        a.chunks(
            &format!("{k}solver"),
            s.and_then(|v| v.outcome.evidence.solver_return.as_deref())
                .unwrap_or(""),
        );
        a.tag(&format!("{k}iterations"), t.iterations as usize);
        a.tag(
            &format!("{k}failures"),
            s.map_or(0, |s| s.outcome.evidence.rejected.len()),
        );
        a.convergence(&format!("{k}first_failure"), None, "1");
        a.floats(&format!("{k}start"), &t.start);
        a.floats(&format!("{k}optimizer"), &t.optimizer);
        let phys = if t.optimizer.is_empty() {
            vec![]
        } else {
            q.coordinates.physical(&t.optimizer).unwrap()
        };
        a.floats(&format!("{k}physical"), &phys);
        a.floats(&format!("{k}f"), t.costs().map_or(&[], |c| &c.f));
        a.floats(
            &format!("{k}normalized"),
            t.costs().map_or(&[], |c| &c.normalized),
        );
        for (name, v) in [
            ("primal", d.map(|d| d.primal)),
            ("stationarity", d.map(|d| d.stationarity)),
            ("dual_sign", d.map(|d| d.dual_sign)),
            ("complementarity", d.map(|d| d.complementarity)),
        ] {
            a.number(&format!("{k}{name}"), v, "1")
        }
        for (name, v) in [
            ("usable", t.usable()),
            ("stationary", d.is_some_and(|d| d.stationary)),
            ("feasible", d.is_some_and(|d| d.feasible)),
            ("dominated", t.dominated),
            ("ideal_improved", t.ideal_improved),
        ] {
            a.tag(&format!("{k}{name}"), v as usize)
        }
        a.scalar(
            &format!("{k}duplicate"),
            t.duplicate_of.map(|v| v as f64),
            "1",
            "unique",
            0,
        );
        if t.usable() {
            point(a, &format!("{k}reevaluated."), p, q, &t.optimizer)
        }
    }
}
