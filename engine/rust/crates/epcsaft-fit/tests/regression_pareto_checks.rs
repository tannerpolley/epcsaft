#![forbid(unsafe_code)]
mod support_b;
use epcsaft_eq::nlp::Curvature;
use epcsaft_fit::{
    fit::{ProfileOptions, global_fit, pareto_fit, profile_likelihood},
    global_search::{DifferentialEvolution, GlobalFitControls, GlobalSampler},
    lm::LmControls,
    minimax::Controls,
    pareto::{self, Method, PointStatus, SweepStop},
    profile::{ProfileNoiseScale, Threshold},
    workers::{Execution, FitBatch, run_fit_candidates},
};
use std::{
    sync::{Condvar, Mutex},
    thread,
    time::Duration,
};
use support_b::*;
const TOL: f64 = 1e-7;
fn pair() -> Request {
    let mut r = intercept(&[300., 350.], &[0., 1.], &[], 0., 1e-12);
    r.coordinates.coordinates[0].upper = 2.;
    r
}
fn epsilon(levels: &[f64]) -> Method {
    Method::EpsilonConstraint {
        primary: 0,
        levels: levels.to_vec(),
    }
}
fn sweep(method: Method) -> pareto::Request {
    pareto::Request {
        controls: Controls {
            start: vec![],
            bounds: vec![],
            tolerance: TOL,
            activity_distance: 1e-6,
            max_iterations: 100,
            time_limit: Duration::from_secs(30),
            curvature: Curvature::LimitedMemory,
        },
        anchor_controls: LmControls::ceres(100),
        groups: vec![vec![0], vec![1]],
        weights: vec![],
        method,
        shared_iterations: 300,
        shared_time: Duration::from_secs(30),
    }
}
/// native.regression.candidate-workers
#[test]
fn check_candidates() {
    let p = neutral(3);
    let mut r = pair();
    let base = settled(fit(&p, &r, &[]).unwrap());
    let search = GlobalFitControls {
        sampler: GlobalSampler::Sobol,
        sample_count: 7,
        seed: 42,
        de: Some(DifferentialEvolution {
            population: 4,
            generations: 1,
            differential_weight: 0.8,
            crossover: 0.9,
        }),
        polish_count: 3,
        cluster_distance: 0.,
        screen_evaluation_budget: 12,
        maximum_iterations: 100,
        maximum_elapsed_time_seconds: 30.,
    };
    for workers in [1, 2, 4] {
        r.controls.workers = workers as i32;
        let run = Execution {
            workers,
            ..Default::default()
        };
        let global = global_fit(&p, &r, &search, run).unwrap();
        assert_eq!((global.polished.len(), global.generations.len()), (4, 1));
        let scan = profile_likelihood(
            &p,
            &r,
            &base,
            ProfileOptions {
                coordinate: 0,
                grid: &[-0.5, 0.25, 0.75, 1.25],
                thresholds: &[Threshold::Delta(1.)],
                noise: ProfileNoiseScale::Known,
                point_iterations: &[],
            },
            run.with_limit(30.).unwrap(),
        )
        .unwrap();
        assert!(!scan.time_limit_reached);
        let front = pareto_fit(&p, &r, sweep(epsilon(&[0.25]))).unwrap();
        assert_eq!(front.stop, None);
        for batch in [
            FitBatch::Screen,
            FitBatch::Evolution,
            FitBatch::Polish,
            FitBatch::Profile,
            FitBatch::Anchor,
        ] {
            let ids = Mutex::new(Vec::new());
            let ready = Condvar::new();
            let caller = thread::current().id();
            let result = run_fit_candidates(
                batch,
                4,
                run,
                |_| (),
                |_, task| {
                    assert_eq!(task.run.workers, 1);
                    let id = thread::current().id();
                    let mut v = ids.lock().unwrap();
                    v.push(id);
                    ready.notify_all();
                    if workers == 1 {
                        assert_eq!(id, caller);
                    } else {
                        let (v, t) = ready
                            .wait_timeout_while(v, Duration::from_secs(5), |v| {
                                v.iter().all(|&x| x == id)
                            })
                            .unwrap();
                        assert!(!t.timed_out() && v.len() >= 2);
                    }
                    Ok(task.index)
                },
            )
            .unwrap();
            assert_eq!(result.values, [0, 1, 2, 3]);
        }
    }
}
/// native.regression.pareto-front
#[test]
fn check_front() {
    for (method, expected) in [
        (epsilon(&[0.25, 0.5625, 0.25]), [0.5, 0.25, 0.5]),
        (
            Method::Augmented {
                weights: vec![vec![1., 4.], vec![9., 1.], vec![1., 4.]],
                augmentation: 0.,
            },
            [2. / 3., 0.25, 2. / 3.],
        ),
    ] {
        let f = pareto_fit(&neutral(3), &pair(), sweep(method)).unwrap();
        assert_eq!(f.stop, None);
        assert_eq!(f.points.len(), expected.len());
        for (i, (v, y)) in f.points.iter().zip(expected).enumerate() {
            let d = v.solution.as_ref().unwrap().diagnostics.as_ref().unwrap();
            assert!(
                v.nondominated() && d.feasible && d.stationary && !v.ideal_improved,
                "{v:?}"
            );
            agree(v.optimizer[0], y, TOL, 0.);
            if i > 0 {
                assert_eq!(v.start, f.points[i - 1].optimizer);
            }
        }
        assert_eq!(f.points[2].duplicate_of, Some(0));
    }
}
/// native.regression.pareto-deadline
#[test]
fn check_deadline() {
    let p = neutral(3);
    for (complete, shared) in [(false, true), (true, true), (false, false)] {
        let mut r = pair();
        let cross = if complete { 1 } else { 2 };
        for (i, t) in [(3 - cross, 400.), (3, 410.)] {
            r.observations.insert(
                i,
                density(
                    t,
                    1e5,
                    &[0.2, 0.3, 0.5],
                    epcsaft_props::density::DensityBranch::Vapor,
                ),
            );
        }
        r.weights = vec![4., 0., 0., 0.];
        r.weights[cross] = 9.;
        r.checks.push(epcsaft_fit::api::CheckGroup {
            name: "late density".into(),
            rows: vec![3],
            maximum: Some(1.),
            ..Default::default()
        });
        let mut s = sweep(epsilon(&[0.25]));
        s.groups[1][0] = cross;
        if shared {
            s.shared_time = Duration::from_nanos(1);
        } else {
            r.controls.maximum_elapsed_time_seconds = 1e-9;
        }
        let f = pareto_fit(&p, &r, s).unwrap();
        assert_eq!(
            f.stop,
            Some(if shared {
                SweepStop::Time
            } else {
                SweepStop::AnchorFailure
            })
        );
        assert_eq!(f.points[0].status, PointStatus::NotRun);
        if shared {
            assert!(f.payoff[0].is_none());
            assert!(f.payoff[1].is_none());
        } else {
            assert_eq!(f.anchors.len(), 2);
            assert_eq!(f.payoff[0], Some(vec![0., 4.5]));
        }
    }
}
/// native.regression.pareto-unavailable
#[test]
fn check_unavailable_payoff() {
    let mut r = pair();
    r.observations[1].observed = f64::MAX;
    r.observations[1].scale = 0.5;
    let f = pareto_fit(&neutral(3), &r, sweep(epsilon(&[0.25]))).unwrap();
    assert_eq!(f.stop, Some(SweepStop::AnchorFailure));
    assert_eq!(f.anchors.len(), 2);
    assert!(
        f.anchors[0].is_ok() && f.payoff[0].is_none() && f.anchors[1].is_err(),
        "{f:?}"
    );
}
/// native.regression.pareto-gradient
#[test]
fn check_actions() {
    let mut r = pair();
    r.weights = vec![4., 9.];
    r.coordinates.coordinates[0].scale = 2.;
    for method in [
        Method::EpsilonConstraint {
            primary: 1,
            levels: vec![0.4],
        },
        Method::Augmented {
            weights: vec![vec![2., 3.]],
            augmentation: 0.3,
        },
    ] {
        let f = pareto_fit(&neutral(3), &r, sweep(method.clone())).unwrap();
        let sol = f.points[0].solution.as_ref().unwrap();
        let data = sol.evaluation.as_ref().unwrap();
        let x = &sol.outcome.evidence.endpoint.as_ref().unwrap().x;
        let objective = |x: &[f64]| {
            let v = columns(&neutral(3), &r, &x[..1]);
            let cost = |i: usize| 0.5 * v.weighted[i].powi(2);
            match &method {
                Method::EpsilonConstraint { primary, .. } => cost(*primary) / f.scales[*primary],
                Method::Augmented {
                    weights,
                    augmentation,
                } => {
                    x[1] + augmentation
                        * (0..2)
                            .map(|i| weights[0][i] * (cost(i) - f.ideal[i]) / f.scales[i])
                            .sum::<f64>()
                }
            }
        };
        assert_eq!(data.gradient.len(), x.len());
        for (c, &g) in data.gradient.iter().enumerate() {
            let h = f64::EPSILON.cbrt();
            let value = |d: f64| {
                let mut z = x.clone();
                z[c] += d;
                objective(&z)
            };
            let coarse = (value(h) - value(-h)) / (2. * h);
            let fine = (value(h / 2.) - value(-h / 2.)) / h;
            agree(
                g,
                (4. * fine - coarse) / 3.,
                1e-7 * g.abs() + 48. * f64::EPSILON * objective(x).abs() / h,
                0.,
            );
        }
    }
}
/// native.regression.pareto-flags
#[test]
fn check_flags() {
    let mut s = sweep(epsilon(&[0.25; 9]));
    s.shared_iterations = 900;
    let mut v = pareto_fit(&neutral(3), &pair(), s).unwrap().points;
    for (p, [a, b]) in v.iter_mut().zip([
        [1., 3.],
        [2., 2.],
        [3., 1.],
        [2., 3.],
        [2., 2.],
        [2., 3.],
        [2., 2. + TOL / 2.],
        [0.5, 5.],
        [0., 0.],
    ]) {
        let costs = &mut p
            .solution
            .as_mut()
            .unwrap()
            .evaluation
            .as_mut()
            .unwrap()
            .detail;
        costs.f = vec![a, b];
        costs.normalized = vec![a - (0.5 + 2. * TOL), b];
        p.status = PointStatus::Solved;
    }
    v[8].status = PointStatus::Unavailable;
    let orig = v[7].costs().unwrap().normalized.clone();
    pareto::classify(&mut v, TOL);
    assert!(v[..3].iter().all(|p| p.nondominated()));
    assert!(v[3].dominated && v[3].duplicate_of.is_none());
    assert!(v[4].nondominated() && v[4].duplicate_of == Some(1));
    assert!(v[5].dominated && v[5].duplicate_of == Some(3));
    assert!(v[6].dominated && v[6].duplicate_of == Some(1));
    assert!(v[7].ideal_improved && v[7].costs().unwrap().normalized == orig);
    assert!(!v[8].nondominated() && !v[8].dominated);
}
