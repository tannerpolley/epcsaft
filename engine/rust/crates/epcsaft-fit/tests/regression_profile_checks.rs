#![forbid(unsafe_code)]
mod support_b;
use epcsaft_core::Parameters;
use epcsaft_fit::{
    fit::{ProfileOptions, global_fit, observations_at, profile_likelihood},
    global_search::{GlobalFitControls, GlobalSampler},
    observations::ResidualForm,
    profile::{
        ProfileKind as P, ProfileLimitKind as B, ProfileNoiseScale as N, ProfileResult, Threshold,
    },
    workers::{Execution, FitError},
};
use support_b::*;
const CHI: f64 = 3.841459;
fn laws(t: &[f64], y: &[f64]) -> Request {
    let mut r = intercept(t, y, &[], 0., 1e-15);
    r.coordinates.coordinates[0].lower = -20.;
    r.coordinates.coordinates[0].upper = 20.;
    r
}
fn scan(p: &Parameters, r: &Request, o: &Output, j: usize, grid: &[f64]) -> ProfileResult {
    profile_likelihood(
        p,
        r,
        o,
        ProfileOptions {
            coordinate: j,
            grid,
            thresholds: &[Threshold::Delta(CHI)],
            noise: N::Known,
            point_iterations: &[],
        },
        Execution::default().with_limit(30.).unwrap(),
    )
    .unwrap()
}
fn limits(s: &ProfileResult, b: B) {
    let i = &s.intervals[0];
    assert_eq!((i.lower.kind, i.upper.kind), (b, b));
}
/// native.regression.profile-linear
#[test]
fn check_linear() {
    let p = neutral(3);
    let (a, b, sigma) = (0.25, -30., 0.2);
    let t = [250., 250., 300., 300., 375., 375.];
    let (mut sx, mut sxx) = (0., 0.);
    let y = t
        .iter()
        .enumerate()
        .map(|(i, t)| {
            let x = 1. / t;
            sx += x;
            sxx += x * x;
            a + b * x + if i % 2 == 1 { 0.01 } else { -0.01 }
        })
        .collect::<Vec<_>>();
    let det = 6. * sxx - sx * sx;
    let caa: f64 = sigma * sigma * sxx / det;
    let cab = -sigma * sigma * sx / det;
    let mut r = laws(&t, &y);
    for row in &mut r.observations {
        row.scale = sigma;
    }
    let l = r.calibration_laws.get_mut("reaction_a").unwrap();
    l.a = a;
    l.b = b;
    r.coordinates.coordinates.push(Coordinate {
        scale: 300.,
        ..rc("reaction_a", RC::B)
    });
    let o = settled(fit(&p, &r, &[]).unwrap());
    let sd = caa.sqrt();
    let grid = [a + 3. * sd, a - sd, a, a - 3. * sd, a + sd];
    let s = scan(&p, &r, &o, 0, &grid);
    assert_eq!(s.kind, P::Likelihood);
    assert!(s.chi_square_calibrated && s.lower_minimum_point.is_none() && !s.time_limit_reached);
    for (v, q) in s.points.iter().zip(grid) {
        assert!(v.fit.converged() && v.fit.usable);
        assert_eq!(v.q_k, q);
        let cost = v.cost.unwrap();
        let diff = q - a;
        agree(
            v.delta.unwrap(),
            diff * diff / caa,
            1e-10 * cost.max(1.),
            0.,
        );
        agree(
            v.fit.physical[1],
            b + cab / caa * diff,
            sigma * (32. * f64::EPSILON * cost / sxx).sqrt(),
            0.,
        );
    }
    for limit in [&s.intervals[0].lower, &s.intervals[0].upper] {
        assert_eq!(limit.kind, B::Crossed);
        let [near, far] = limit.bracket.unwrap();
        let actual = 1.959964 * sd;
        assert!((near - a).abs() < actual && actual < (far - a).abs());
        agree(
            limit.interpolated.unwrap(),
            near + (far - near) * (CHI - 1.) / 8.,
            1e-12,
            1e-10,
        );
    }
    let run = |noise, thresholds: &[Threshold], point_iterations: &[usize], deadline| {
        profile_likelihood(
            &p,
            &r,
            &o,
            ProfileOptions {
                coordinate: 0,
                grid: &grid,
                thresholds,
                noise,
                point_iterations,
            },
            Execution {
                deadline,
                ..Default::default()
            },
        )
        .unwrap()
    };
    let levels = [Threshold::Delta(CHI), Threshold::Delta(10000.)];
    let est = run(N::Estimated, &levels[..1], &[], None);
    assert_eq!(est.kind, P::Objective);
    assert!(!est.chi_square_calibrated);
    agree(
        est.points[0].delta_scaled.unwrap(),
        9. / o.covariance.variance_factor.unwrap(),
        1e-12,
        1e-10,
    );
    let gaps = run(N::Known, &levels, &[100, 1, 100, 100, 100], None);
    let v = &gaps.points[1];
    assert_eq!(v.fit.iterations, 1);
    assert_eq!(v.fit.status, "limit_reached");
    assert!(v.cost.is_some() && v.delta.is_none() && gaps.points[3].delta.is_some());
    let i = &gaps.intervals[0];
    assert_eq!(i.lower.kind, B::Unavailable);
    assert!(i.lower.bracket.is_none());
    assert_eq!(i.upper.kind, B::Crossed);
    let stop = run(N::Known, &levels[..1], &[], Some(std::time::Instant::now()));
    assert!(stop.time_limit_reached && stop.points.len() == grid.len());
    for v in &stop.points {
        assert_eq!(v.fit.termination, "time_limit");
        assert!(!v.fit.usable && v.delta.is_none() && v.fit.iterations == 0);
    }
    limits(&stop, B::Unavailable);
    let bound = profile_likelihood(
        &p,
        &r,
        &o,
        ProfileOptions {
            coordinate: 0,
            grid: &[-20., 20.],
            thresholds: &levels[1..],
            noise: N::Known,
            point_iterations: &[],
        },
        Default::default(),
    )
    .unwrap();
    limits(&bound, B::OpenAtBound);
}
/// native.regression.profile-labels
#[test]
fn check_flat_and_labels() {
    let p = neutral(3);
    let mut r = laws(&[300., 320.], &[-0.2, 0.2]);
    let mut c = rc("", RC::LogShift);
    c.reaction.as_mut().unwrap().log_shifts =
        [("reaction_a".into(), 1.), ("reaction_b".into(), 1.)].into();
    r.coordinates.coordinates.push(c);
    let solve = |r: &Request| settled(fit(&p, r, &[]).unwrap());
    let o = solve(&r);
    assert!(o.covariance.data_rank == 1 && o.covariance.active_bounds.is_empty());
    let s = scan(&p, &r, &o, 1, &[-0.5, 0., 0.5]);
    assert!(s.kind == P::Likelihood && !s.chi_square_calibrated);
    limits(&s, B::GridEnd);
    for v in s.points {
        assert_eq!(v.fit.physical[1], v.q_k);
        agree(v.delta.unwrap(), 0., 1e-10, 0.);
    }
    r.coordinates.coordinates.pop();
    r.coordinates.coordinates[0].lower = 0.;
    let o = solve(&r);
    let s = scan(&p, &r, &o, 0, &[0., 0.5]);
    assert!(s.kind == P::Likelihood && !s.chi_square_calibrated);
    assert!(s.points.iter().all(|v| v.fit.termination == "convergence"));
    assert_eq!(o.covariance.active_bounds, [0]);
    assert_eq!(o.covariance.data_rank, 1);
    r.coordinates.coordinates[0].lower = -20.;
    for (kind, scale, label) in [
        (L::Huber, 1., P::NonGaussianLikelihood),
        (L::SoftLOne, 1., P::NonGaussianLikelihood),
        (L::Cauchy, 1.25, P::NonGaussianLikelihood),
        (L::Cauchy, 1., P::RobustScore),
        (L::Cauchy, 0.9, P::RobustScore),
        (L::Arctan, 1., P::RobustScore),
    ] {
        r.controls.loss = FitLoss { kind, scale };
        let s = scan(&p, &r, &solve(&r), 0, &[-0.5, 0.5]);
        assert_eq!(s.kind, label);
        assert!(
            !s.chi_square_calibrated && s.points[0].delta.is_some() && s.points[1].delta.is_some()
        );
    }
    r.priors = vec![prior(0, 0., 1.)];
    for kind in [L::None, L::Huber, L::Cauchy] {
        r.controls.loss = FitLoss { kind, scale: 1. };
        let s = scan(&p, &r, &solve(&r), 0, &[-0.5, 0.5]);
        assert!(s.kind == P::Penalized && !s.chi_square_calibrated);
    }
    let mut r = laws(&[300., 320.], &[-3_f64.sqrt(), 3_f64.sqrt()]);
    r.controls.loss = FitLoss {
        kind: L::Cauchy,
        scale: 1.,
    };
    let s = scan(&p, &r, &solve(&r), 0, &[2_f64.sqrt()]);
    assert_eq!(s.lower_minimum_point, Some(0));
    assert!(s.points[0].delta.unwrap() < 0.);
}
/// native.regression.profile-stability
#[test]
fn check_stability_profile() {
    let p = water();
    let k = p.k_ij[1];
    let mut r = stability(&p, 0.01);
    r.weights = vec![1., 1e-4];
    let at = columns(&p, &r, &[0.]);
    r.observations[0].observed = at.predictions[0]
        + 1000. * r.weights[1] * at.weighted[1] * at.residual_optimizer_gradient[(1, 0)]
            / at.residual_optimizer_gradient[(0, 0)];
    let o = settled(fit(&p, &r, &[]).unwrap());
    assert!(
        o.stability_cost > 0.
            && o.covariance.data_rank == 1
            && o.covariance.active_bounds.is_empty()
    );
    let s = scan(&p, &r, &o, 0, &[k]);
    assert!(s.kind == P::Objective && !s.chi_square_calibrated);
    let v = &s.points[0];
    assert!(
        v.fit.usable
            && v.fit.converged()
            && v.fit.stability_cost > 0.
            && v.cost.is_some()
            && v.delta.is_none()
    );
    limits(&s, B::Unavailable);
    r.coordinates.coordinates[0].lower = k;
    r.coordinates.coordinates[0].upper = k;
    let controls = GlobalFitControls {
        sampler: GlobalSampler::Sobol,
        sample_count: 0,
        seed: 42,
        de: None,
        polish_count: 0,
        cluster_distance: 0.,
        screen_evaluation_budget: 0,
        maximum_iterations: 1,
        maximum_elapsed_time_seconds: 30.,
    };
    assert!(matches!(
        global_fit(
            &p,
            &r,
            &controls,
            Execution {
                interrupt: &|| true,
                ..Default::default()
            }
        ),
        Err(FitError::Interrupted)
    ));
}
/// native.regression.profile-propane
#[test]
fn check_propane() {
    let p = pure(true);
    let m = model(&p);
    let mut r = request();
    r.coordinates.coordinates = vec![
        coordinate(F::SigmaConstant, &[0], 3.6184, 0.1, 3.4184, 3.8184),
        coordinate(F::DispersionEnergyOverK, &[0], 208.11, 10., 188.11, 228.11),
    ];
    for (t, guess) in [(260., 3e5), (290., 8e5), (320., 1.6e6)] {
        r.observations.push(Observation {
            kind: K::EquilibriumPressure,
            problem: Some(saturation(&m, t, guess)),
            form: ResidualForm::LogRatio,
            scale: 1e4,
            observed: 1.,
            ..Default::default()
        });
    }
    r.observations = observations_at(&p, &r, &[0., 0.], &[0.; 3]).unwrap();
    let o = settled(fit(&p, &r, &[]).unwrap());
    assert!(o.covariance.data_rank == 2 && o.covariance.active_bounds.is_empty());
    let q = 3.6184;
    let h = 0.001;
    let s = scan(&p, &r, &o, 0, &[q - h, q, q + h]);
    assert!(s.chi_square_calibrated);
    let d = s
        .points
        .iter()
        .map(|v| v.delta.unwrap())
        .collect::<Vec<_>>();
    assert!(d[0] > 0. && d[1] == 0. && d[2] > 0.);
    eprintln!(
        "propane profile curvature {} vs {}",
        (d[0] + d[2]) / (h * h),
        2. / o.covariance.physical[0]
    );
}
