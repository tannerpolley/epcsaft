mod support_a;
use epcsaft_core::numerical_policy::FIT_PARAMETER_TOLERANCE;
use epcsaft_fit::{
    api::FitCovarianceStatus,
    bootstrap::{
        BootstrapRecord, BootstrapResult, RefitClass, RefitStart, Resample,
        bootstrap_multiplicities, classify_refit, refit_statistics, summarize_bootstrap,
    },
    fit::{BootstrapOptions, bootstrap_fit, fit_sequence, observations_at},
    workers::{Execution, FitResult},
};
use support_a::*;
fn location(y: &[f64]) -> Request {
    let mut r = law(&vec![300.; y.len()], y);
    r.groups = (0..y.len()).collect();
    r.controls
        .solver_options
        .set(SolverOption::Parameter, FIT_PARAMETER_TOLERANCE.value)
        .unwrap();
    r
}
fn weighted() -> Request {
    let mut r = location(&[
        -0.62, -0.41, -0.35, -0.18, -0.09, -0.02, 0.05, 0.16, 0.28, 0.35, 0.51, 0.76,
    ]);
    r.weights = vec![4., 1., 2., 3., 1., 2., 2., 1., 4., 1., 3., 2.];
    r
}
fn draws() -> Vec<Vec<usize>> {
    let mut a = vec![vec![1; 12]; 5];
    for (m, (i, j)) in a[1..].iter_mut().zip([(1, 2), (1, 5), (4, 3), (8, 10)]) {
        m[i] = 0;
        m[j] = 2;
    }
    a
}
fn density_fit() -> (Parameters, Request) {
    let p = neutral(&NEUTRAL[..2]);
    let s = p.sigma_constant[0];
    let mut r = request(
        vec![coordinate(F::SigmaConstant, &[0], s, 0.1, s - 0.4, s + 0.4)],
        vec![
            density(270., 8e5, &[0.5, 0.5], DensityBranch::Vapor, false),
            density(300., 1.2e6, &[0.7, 0.3], DensityBranch::Vapor, false),
        ],
    );
    r.observations = observations_at(&p, &r, &[2.], &[0.; 2]).unwrap();
    r.groups = vec![0, 1];
    (p, r)
}
fn run(
    p: &Parameters,
    r: &Request,
    b: &Output,
    m: &[Vec<usize>],
    starts: Option<&[Vec<f64>]>,
    predictions: &[Observation],
) -> FitResult<BootstrapResult> {
    bootstrap_fit(
        p,
        r,
        b,
        BootstrapOptions {
            draws: &m
                .iter()
                .cloned()
                .map(Resample::Multiplicities)
                .collect::<Vec<_>>(),
            levels: &[0.5],
            starts,
            predictions,
        },
        Execution {
            workers: r.controls.workers as usize,
            ..Default::default()
        },
    )
}
fn same(a: &RefitStart, b: &Output) {
    assert!(!a.optimizer.is_empty());
    assert_eq!(a.optimizer.len(), b.optimizer.len());
    for (x, y) in a.optimizer.iter().zip(&b.optimizer) {
        assert_eq!(x.to_bits(), y.to_bits());
    }
    assert_eq!(a.cost.to_bits(), b.final_cost.to_bits());
    assert_eq!(a.iterations, b.iterations);
}
#[test]
fn check_bootstrap_location() {
    let p = neutral(&NEUTRAL);
    let r = weighted();
    let pred = &r.observations[..1];
    let b = fit(&p, &r, pred).unwrap();
    assert!(b.usable && b.status == "converged");
    assert_eq!(b.covariance.outcome, FitCovarianceStatus::Available);
    let d = draws();
    let out = run(&p, &r, &b, &d, None, pred).unwrap();
    let mut expected = d
        .iter()
        .map(|m| {
            let w = m
                .iter()
                .zip(&r.weights)
                .map(|(&n, w)| n as f64 * w)
                .collect::<Vec<_>>();
            w.iter()
                .zip(&r.observations)
                .map(|(w, y)| w * y.observed)
                .sum::<f64>()
                / w.iter().sum::<f64>()
        })
        .collect::<Vec<_>>();
    let tol = FIT_PARAMETER_TOLERANCE.value;
    agree(b.optimizer[0], expected[0], tol, 0.);
    let variance = r
        .weights
        .iter()
        .zip(&r.observations)
        .map(|(w, y)| (w * (y.observed - expected[0])).powi(2))
        .sum::<f64>()
        / r.weights.iter().sum::<f64>().powi(2);
    for v in [
        b.covariance.sandwich_optimizer[0],
        b.prediction_uncertainty[0].sandwich_variance.unwrap(),
    ] {
        agree(v, variance, 0., 32. * f64::EPSILON);
    }
    let mut g = location(&[1., 1., -1., -1.]);
    g.groups = vec![0, 0, 1, 1];
    agree(
        fit(&p, &g, &[]).unwrap().covariance.sandwich_optimizer[0],
        0.5,
        0.,
        32. * f64::EPSILON,
    );
    assert_eq!((out.records.len(), out.missing), (5, 0));
    for a in &out.records {
        assert_eq!(
            (a.outcome, a.selected_start),
            (RefitClass::Estimate, Some(0))
        );
        for x in [
            a.starts[0].optimizer[0],
            *a.predictions[0].as_ref().unwrap(),
        ] {
            agree(x, expected[a.index], tol, 0.);
        }
    }
    let mean = expected.iter().sum::<f64>() / 5.;
    let ss = expected.iter().map(|x| (x - mean).powi(2)).sum::<f64>();
    expected.sort_by(f64::total_cmp);
    let s = &out.physical[0];
    let range = &s.ranges[0];
    assert_eq!(range.refit, range.outer);
    let (lo, hi) = range.refit.unwrap();
    for (x, y) in [
        (s.mean.unwrap(), mean),
        (s.standard_deviation.unwrap(), (ss / 4.).sqrt()),
        (lo, expected[1]),
        (hi, expected[3]),
    ] {
        agree(x, y, tol, 0.);
    }
}
#[test]
fn check_bootstrap_weighted_fit() {
    let p = neutral(&NEUTRAL);
    let mut r = weighted();
    let b = fit(&p, &r, &[]).unwrap();
    let d = &draws()[1..2];
    let out = run(&p, &r, &b, d, None, &[]).unwrap();
    for (w, &n) in r.weights.iter_mut().zip(&d[0]) {
        *w *= n as f64;
    }
    same(
        &out.records[0].starts[0],
        &fit_sequence(&p, &r, std::slice::from_ref(&b.optimizer), 100, 1200., &[]).unwrap()[0],
    );
    r.uncertainty = Some(Default::default());
    let err = run(&p, &r, &b, d, None, &[]).unwrap_err();
    assert!(
        format!("{err:?}").contains("measurement uncertainty"),
        "{err:?}"
    );
    r.uncertainty = None;
    r.minimax = Some(Default::default());
    assert!(format!("{:?}", run(&p, &r, &b, d, None, &[]).unwrap_err()).contains("minimax"));
    let p = water_isobutanol();
    let mut r = location(&[0.2, -0.3]);
    let problem = problem(&p, 293.15, Intensive::Fixed(1e5), &[0.6, 0.4], Some(Liquid));
    let stability = Observation {
        kind: K::Stability,
        problem: Some(problem.clone()),
        scale: 0.1,
        ..Default::default()
    };
    let witness = predict(&model(&p), &stability);
    assert!(
        witness.value.is_some_and(|v| v < 0.),
        "{witness:?} {:?}",
        witness.stability
    );
    for row in &mut r.observations {
        row.reactions.truncate(1);
        row.reactions[0].stoichiometry = vec![-1., 1.];
    }
    r.observations.push(stability.clone());
    r.weights = vec![2., 1., 4.];
    r.groups = vec![0, 1, 2];
    let b = fit(&p, &r, &[]).unwrap();
    assert!(b.usable && b.status == "converged", "{b:?}");
    let out = run(&p, &r, &b, &[vec![2, 0]], None, &[]).unwrap();
    assert_eq!(
        (out.group_labels.len(), out.records[0].selected_start),
        (2, Some(0))
    );
    let (i, res) = out.records[0].starts[0].stability_weighted_residuals[0];
    assert_eq!(i, 2);
    agree(
        res,
        2. * witness.value.unwrap() / stability.scale,
        witness.stability.unwrap().uncertainty.unwrap() * 2. / stability.scale,
        0.,
    );
    // Prepared banks are separate from ObservationTrials in the declared Rust API.
    let bank = epcsaft_eq::declared::prepare_supplied_trials(
        &epcsaft_eq::declared::CompiledModel::Helmholtz(model(&p)),
        293.15,
        problem.topology().phases(),
    )
    .unwrap();
    assert!(!bank.is_empty());
    r.controls.workers = 2;
    let mut refused = stability;
    refused.stability_options.trials = Some(vec![]);
    let out = run(&p, &r, &b, &[vec![2, 0], vec![2, 0]], None, &[refused]).unwrap();
    assert_eq!(out.records[0].outcome, RefitClass::Estimate);
    refusal(&out, 0);
}
fn refusal(out: &BootstrapResult, i: usize) {
    let a = &out.base_predictions[i];
    assert!(a.is_err());
    assert_eq!(a, &out.records[0].predictions[i]);
    assert_eq!(out.predictions[i].missing, 2);
    assert!(out.predictions[i].ranges[0].refit.is_none());
}
#[test]
fn check_bootstrap_starts() {
    let (p, mut r) = density_fit();
    let b = fit(&p, &r, &[]).unwrap();
    assert!(b.usable && b.status == "converged");
    let starts = [vec![-3.], vec![-3.]];
    let out = run(&p, &r, &b, &[vec![2, 0]], Some(&starts), &[]).unwrap();
    let a = &out.records[0];
    assert_eq!(
        (a.outcome, a.selected_start, a.starts.len()),
        (RefitClass::Estimate, Some(0), 2)
    );
    r.weights = vec![2., 0.];
    let expected = &fit_sequence(&p, &r, &starts[..1], 100, 1200., &[]).unwrap()[0];
    let original = fit(&p, &r, &[]).unwrap();
    assert!(expected.iterations != original.iterations || expected.optimizer != original.optimizer);
    for s in &a.starts {
        same(s, expected);
    }
}
#[test]
fn check_bootstrap_ranges() {
    let a = refit_statistics(vec![1., 2., 3., 4.], 5, Some(2.), &[0.5]).unwrap();
    assert_eq!(a.ranges[0].refit, Some((1.75, 3.25)));
    assert_eq!(a.ranges[0].outer, Some((1., 4.)));
    for n in [5, 6] {
        let s = refit_statistics((1..=n).map(f64::from).collect(), 7, None, &[0.4]).unwrap();
        assert_eq!(s.ranges[0].outer.is_some(), n == 6);
        assert!(s.ranges[0].refit.is_some());
    }
    let b = refit_statistics(
        (1..=20).map(f64::from).collect(),
        21,
        None,
        &[0.9, 0.9_f64.next_up()],
    )
    .unwrap();
    assert_eq!(b.ranges[0].outer, Some((1., 20.)));
    assert!(b.ranges[1].outer.is_none());
    let all = summarize_bootstrap(
        BootstrapResult {
            records: vec![BootstrapRecord::default(); 7],
            ..Default::default()
        },
        &RefitStart {
            physical: vec![0.],
            ..Default::default()
        },
        &[0.4],
    )
    .unwrap();
    assert_eq!((all.records.len(), all.missing), (7, 7));
    let s = &all.physical[0];
    assert!(
        s.mean.is_none()
            && s.standard_deviation.is_none()
            && s.bias.is_none()
            && s.ranges[0].outer.is_none()
            && s.ranges[0].refit.is_none()
    );
}
#[test]
fn check_bootstrap_prediction_refusal() {
    let (p, mut r) = density_fit();
    let b = fit(&p, &r, &[]).unwrap();
    assert!(b.usable && b.status == "converged");
    let declared = solved(
        K::PhaseDensity,
        problem(&p, 270., Intensive::Fixed(8e5), &[0.5, 0.5], Some(Vapor)),
    );
    // DeclaredProblem excludes discovery and spinodal specifications by construction.
    let mut absent = declared.clone();
    absent.problem = None;
    let mut outside = declared.clone();
    outside.phase = 1;
    let pred = [declared, absent, outside];
    let d = [vec![1, 1], vec![1, 1]];
    let serial = run(&p, &r, &b, &d, None, &pred).unwrap();
    r.controls.workers = 2;
    let out = run(&p, &r, &b, &d, None, &pred).unwrap();
    assert_eq!(out.records[0].outcome, RefitClass::Estimate);
    assert!(out.base_predictions[0].is_ok());
    assert_eq!(
        out.records[0].predictions[0].as_ref().unwrap().to_bits(),
        serial.records[0].predictions[0].as_ref().unwrap().to_bits()
    );
    for i in [1, 2] {
        refusal(&out, i);
    }
}
#[test]
fn check_bootstrap_undecided() {
    let mut r = location(&[0.2, -0.3, 0.4]);
    for a in &mut r.observations[1..] {
        a.reaction = "reaction_b".into();
    }
    let p = neutral(&NEUTRAL);
    let b = fit(&p, &r, &[]).unwrap();
    let d = [vec![1, 1, 1], vec![0, 3, 0], vec![2, 1, 0], vec![0, 1, 2]];
    let out = run(&p, &r, &b, &d, None, &[]).unwrap();
    assert_eq!(out.missing, 2);
    for a in out.records {
        assert_eq!(a.outcome == RefitClass::RankDeficient, d[a.index][0] == 0);
    }
    let (p, mut r) = density_fit();
    let b = fit(&p, &r, &[]).unwrap();
    let compare = |r: &Request| run(&p, r, &b, &[vec![2, 0]], Some(&[vec![-3.]]), &[]).unwrap();
    let normal = compare(&r);
    assert_eq!(normal.records[0].outcome, RefitClass::Estimate);
    assert!(normal.records[0].starts[0].iterations >= 2);
    r.controls.maximum_iterations = 1;
    let short = compare(&r);
    assert_eq!(
        (short.records[0].outcome, short.missing),
        (RefitClass::Limit, 1)
    );
    assert!(!short.records[0].starts[0].optimizer.is_empty());
    let mut a = BootstrapRecord {
        starts: vec![
            RefitStart {
                status: "initial_evaluation_failed".into(),
                ..Default::default()
            },
            RefitStart {
                status: "converged".into(),
                optimizer: vec![0.25],
                message: "stability replay unavailable".into(),
                ..Default::default()
            },
        ],
        ..Default::default()
    };
    classify_refit(&mut a, 1);
    assert_eq!((a.outcome, a.selected_start), (RefitClass::Unusable, None));
    assert_eq!(a.starts[1].optimizer, [0.25]);
    assert_eq!(a.starts[1].message, "stability replay unavailable");
    a.starts[0].status = "limit_reached".into();
    classify_refit(&mut a, 1);
    assert_eq!((a.outcome, a.selected_start), (RefitClass::Limit, None));
}
#[test]
fn check_bootstrap_draws() {
    let d = bootstrap_multiplicities(12, 20, 356).unwrap();
    assert_eq!(d, bootstrap_multiplicities(12, 20, 356).unwrap());
    assert_ne!(d, bootstrap_multiplicities(12, 20, 357).unwrap());
    assert_eq!(d.len(), 20);
    for m in d {
        assert_eq!(m.iter().sum::<usize>(), 12);
    }
}
