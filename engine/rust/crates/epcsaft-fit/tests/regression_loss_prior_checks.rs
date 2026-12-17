#![forbid(unsafe_code)]
mod support_b;
use epcsaft_fit::{
    api::FitCovarianceStatus as C,
    bootstrap::Resample,
    fit::{BootstrapOptions, bootstrap_fit},
    fit_measurement::{MeasuredInput, MeasuredInputKind, MeasurementGroup, MeasurementUncertainty},
    observations::predict,
};
use support_b::*;
const LOSSES: [L; 4] = [L::Huber, L::SoftLOne, L::Cauchy, L::Arctan];
fn laws(y: &[f64], x: &[f64]) -> Request {
    let mut t = vec![300.; y.len()];
    for (a, b) in t.iter_mut().zip(x) {
        *a /= 1. - b / 16.;
    }
    let mut r = intercept(&t, y, &[], 0., 1e-15);
    r.coordinates.coordinates[0].lower = -20.;
    r.coordinates.coordinates[0].upper = 20.;
    if !x.is_empty() {
        let mut slope = rc("reaction_a", RC::EnthalpyShift);
        slope.scale = 16. * epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K * 300.;
        slope.reaction.as_mut().unwrap().pivot_temperature = 300.;
        r.coordinates.coordinates.push(slope);
    }
    r
}
fn solve(r: &Request) -> Output {
    settled(fit(&neutral(3), r, &[]).unwrap())
}
fn start(r: &Request, x: &[f64]) -> Output {
    settled(fit_from_start(&neutral(3), r, x).unwrap())
}
#[track_caller]
fn close(a: f64, b: f64) {
    agree(a, b, 1e-12, 1e-10)
}
fn score(k: L, z: f64) -> (f64, f64) {
    let s = z * z;
    match k {
        L::Huber => (
            z.clamp(-1., 1.),
            if s <= 1. { s } else { 2. * z.abs() - 1. },
        ),
        L::SoftLOne => (z / (1. + s).sqrt(), 2. * ((1. + s).sqrt() - 1.)),
        L::Cauchy => (z / (1. + s), s.ln_1p()),
        L::Arctan => (z / (1. + s * s), s.atan()),
        L::None => (z, s),
    }
}
/// native.regression.robust-location
#[test]
fn check_robust_location() {
    let mut r = laws(&[0., 0., 0., 0., 10.], &[]);
    for kind in LOSSES {
        r.controls.loss = FitLoss { kind, scale: 1. };
        let o = solve(&r);
        let c = &o.covariance;
        assert_eq!(c.outcome, C::Available);
        assert!(c.variance_factor.is_none());
        assert_eq!(o.weighted_residuals.len(), 5);
        // At this interior scalar optimum projection leaves the score unchanged.
        assert_eq!(c.projected_gradient_norm, o.objective_gradient[0].abs());
        assert_eq!(o.robust_weights.len(), 5);
        let mut cost = 0.;
        for (&z, &w) in o.weighted_residuals.iter().zip(&o.robust_weights) {
            let (psi, rho) = score(kind, z);
            cost += 0.5 * rho;
            if z != 0. {
                close(w, psi / z);
            }
        }
        close(o.final_cost, cost);
        close(o.data_cost, cost);
        if kind == L::Huber {
            close(o.optimizer[0], 0.25);
            close(c.optimizer[0], 0.25);
            close(c.sandwich_optimizer[0], 0.078125);
            close(
                c.sandwich_se_ratio[0].unwrap(),
                (0.078125_f64 / 0.25).sqrt(),
            );
            close(o.robust_weights[4], 1. / 9.75);
        }
        if matches!(kind, L::Cauchy | L::Arctan) {
            let (mut lo, mut hi) = (0., 0.25);
            for _ in 0..52 {
                let m = (lo + hi) / 2.;
                if 4. * score(kind, m).0 + score(kind, m - 10.).0 > 0. {
                    hi = m
                } else {
                    lo = m
                }
            }
            close(o.optimizer[0], (lo + hi) / 2.);
        }
    }
    r.weights = vec![1., 1., 1., 1., 4.];
    r.controls.loss.kind = L::Huber;
    let o = solve(&r);
    close(o.optimizer[0], 0.5);
    close(o.weighted_residuals[4], -19.);
    close(o.final_cost, 19.);
    let mut r = laws(&[0.1, 0.2, 0.5, 0.3], &[]);
    let ls = start(&r, &[0.274]);
    close(ls.optimizer[0], 0.275);
    for kind in LOSSES {
        r.controls.loss = FitLoss { kind, scale: 1e8 };
        let o = solve(&r);
        close(o.optimizer[0], ls.optimizer[0]);
        close(o.final_cost, ls.final_cost);
    }
}
/// native.regression.robust-leverage
#[test]
fn check_robust_leverage() {
    let x = [-2., -1., 0., 0., 1., 2.];
    for i in [5, 2] {
        let mut y = [0.; 6];
        y[i] = 10.;
        let mut r = laws(&y, &x);
        let ls = start(&r, &[1.666667, x[i] * 1.0000001]);
        close(ls.optimizer[0], 5. / 3.);
        close(ls.optimizer[1], x[i]);
        r.controls.loss = FitLoss {
            kind: L::Huber,
            scale: 1.,
        };
        let o = solve(&r);
        let (a, b, ratio) = if i == 5 {
            (5. / 13., 6. / 13., 3. / 13.)
        } else {
            (0.2, 0., 3. / 25.)
        };
        close(o.optimizer[0], a);
        close(o.optimizer[1], b);
        close(o.optimizer[0] / ls.optimizer[0], ratio);
        for kind in &LOSSES[1..] {
            r.controls.loss.kind = *kind;
            let o = solve(&r);
            let (mut a, mut b) = (0., 0.);
            for (&z, t) in o.weighted_residuals.iter().zip(x) {
                let psi = score(*kind, z).0;
                a += psi;
                b += psi * t;
            }
            close(a, 0.);
            close(b, 0.);
        }
    }
}
/// native.regression.signed-information
#[test]
fn check_signed_information() {
    let z = 3_f64.sqrt();
    let mut r = laws(&[-z, z], &[]);
    r.controls.loss = FitLoss {
        kind: L::Cauchy,
        scale: 1.,
    };
    let o = solve(&r);
    assert_eq!(o.optimizer, [0.]);
    let c = o.covariance;
    assert_eq!(c.rank, 1);
    assert_eq!(c.outcome, C::IndefiniteInformation);
    assert!(c.optimizer.is_empty() && c.physical.is_empty() && c.sandwich_optimizer.is_empty());
    r.priors = vec![prior(0, 0., 1.)];
    let o = solve(&r);
    assert_eq!(o.target_kind, "generalized_posterior");
    let c = o.covariance;
    assert_eq!(c.outcome, C::Available);
    close(c.prior_variance_ratio[0][0], 4. / 3.);
    close(c.information_margin.unwrap(), 0.75);
    r.observations = laws(&[-z / 4., z / 4.], &[]).observations;
    for row in &mut r.observations {
        row.scale = 0.25;
    }
    let mut unused = r.coordinates.coordinates[0].clone();
    unused.reaction.as_mut().unwrap().name = "reaction_b".into();
    r.coordinates.coordinates.push(unused);
    let c = solve(&r).covariance;
    assert_eq!(c.outcome, C::IndefiniteInformation);
    assert_eq!(c.rank, 1);
    assert!(
        c.optimizer.is_empty()
            && c.physical.is_empty()
            && c.sandwich_optimizer.is_empty()
            && c.sandwich_physical.is_empty()
    );
    close(c.information_singular_values[0], 1.);
    close(c.information_margin.unwrap(), -3.);
    r.priors[0].covariance[0] = 0.2;
    let c = solve(&r).covariance;
    assert_eq!(c.outcome, C::SingularInformation);
    assert!(c.optimizer.is_empty());
    let mut r = laws(&[-2., 2.], &[]);
    r.controls.loss = FitLoss {
        kind: L::Huber,
        scale: 1.,
    };
    let c = solve(&r).covariance;
    assert_eq!(c.outcome, C::SingularInformation);
    assert_eq!(c.rank, 1);
    assert!(c.optimizer.is_empty());
    let mut r = laws(&[0., 0.], &[-1., 1.]);
    r.coordinates.coordinates[1].scale *= 1e-8;
    let c = solve(&r).covariance;
    assert_eq!(c.outcome, C::Available);
    assert_eq!(c.rank, 2);
    close(
        c.information_singular_values[1] / c.information_singular_values[0],
        1e-8,
    );
    close(c.optimizer[3], 5e15);
    let mut r = laws(&[-z, z], &[]);
    r.controls.loss = FitLoss {
        kind: L::Cauchy,
        scale: 1.,
    };
    let o = start(&r, &[0.1]);
    assert_eq!(o.covariance.outcome, C::Available);
    close(o.covariance.optimizer[0], 1.5);
    close(o.optimizer[0], 2_f64.sqrt());
}
/// native.regression.gaussian-prior
#[test]
fn check_gaussian_prior() {
    let mut r = laws(&[0.25, 0.5, 0.75], &[]);
    r.weights = vec![4.; 3];
    r.priors = vec![prior(0, 0.1, 0.25)];
    let o = solve(&r);
    assert_eq!(o.target_kind, "posterior");
    assert_eq!(o.covariance.outcome, C::Available);
    close(o.optimizer[0], 0.4);
    close(o.covariance.physical[0], 1. / 16.);
    close(o.prior_cost, 0.18);
    close(o.final_cost, o.data_cost + o.prior_cost);
    assert!(o.covariance.variance_factor.is_none());
    let mut b = r.coordinates.coordinates[0].clone();
    b.reaction.as_mut().unwrap().name = "reaction_b".into();
    b.origin = -1.;
    b.scale = 3.;
    r.coordinates.coordinates[0].origin = 0.25;
    r.coordinates.coordinates[0].scale = 2.;
    r.coordinates.coordinates.push(b);
    r.weights.fill(0.);
    r.priors = vec![GaussianPrior {
        coordinates: vec![1, 0],
        mean: vec![0.25, 0.75],
        covariance: vec![4., 0.5, 0.5, 2.],
        contrasts: vec![vec![1., -2.]],
    }];
    let o = solve(&r);
    let c = o.covariance;
    assert_eq!((c.rank, c.data_rank), (2, 0));
    assert_eq!(o.weighted_residuals, [0.; 3]);
    assert_eq!(o.optimizer_jacobian, [0.; 6]);
    close(o.physical[0], 0.75);
    close(o.physical[1], 0.25);
    close(c.physical[0], 2.);
    close(c.physical[1], 0.5);
    close(c.physical[3], 4.);
    close(c.prior_contrast_variance_ratio[0][0], 1.);
    let mut r = laws(&[0.25; 4], &[]);
    let mut s = rc("", RC::LogShift);
    s.reaction.as_mut().unwrap().log_shifts =
        [("reaction_a".into(), 1.), ("reaction_b".into(), 1.)].into();
    r.coordinates.coordinates.push(s);
    assert_eq!(solve(&r).covariance.outcome, C::RankDeficient);
    r.priors = vec![GaussianPrior {
        coordinates: vec![0, 1],
        mean: vec![0.; 2],
        covariance: vec![1., 0., 0., 1.],
        contrasts: vec![vec![1., -1.], vec![1., 1.]],
    }];
    let c = solve(&r).covariance;
    assert_eq!(c.outcome, C::Available);
    assert_eq!((c.rank, c.data_rank), (2, 1));
    close(c.prior_contrast_variance_ratio[0][0], 1.);
    close(c.prior_contrast_variance_ratio[0][1], 1. / 9.);
    for &v in &c.prior_variance_ratio[0] {
        close(v, 5. / 9.);
    }
}
/// native.regression.robust-replication
#[test]
fn check_robust_replication() {
    let mut r = laws(&[0., 0., 0., 0., 10.], &[]);
    r.controls.loss = FitLoss {
        kind: L::Huber,
        scale: 1.,
    };
    r.priors = vec![prior(0, 0., 1.)];
    r.groups = (0..5).collect();
    let base = solve(&r);
    let draws = vec![1, 1, 1, 1, 2];
    let boot = bootstrap_fit(
        &neutral(3),
        &r,
        &base,
        BootstrapOptions {
            draws: &[Resample::Multiplicities(draws.clone())],
            levels: &[0.9],
            starts: Some(&[vec![0.4]]),
            predictions: &[],
        },
        Default::default(),
    )
    .unwrap();
    let mut d = r.clone();
    d.observations.push(d.observations[4].clone());
    d.groups.push(5);
    let o = start(&d, &[0.4]);
    let b = &boot.records[0].starts[0];
    assert!(b.usable && b.status == "converged");
    close(b.optimizer[0], o.optimizer[0]);
    close(b.cost, o.final_cost);
    r.groups.clear();
    r.multiplicities = draws;
    let c = start(&r, &[0.4]).covariance;
    close(c.optimizer[0], o.covariance.optimizer[0]);
    assert!(c.sandwich_optimizer.is_empty());
    d.groups[5] = 4;
    let g = start(&d, &[0.4]);
    close(
        g.covariance.sandwich_optimizer[0] - o.covariance.sandwich_optimizer[0],
        2. * o.covariance.optimizer[0].powi(2),
    );
}
/// native.regression.robust-gradient-and-hold
#[test]
fn check_robust_gradient_and_hold() {
    let p = water();
    let k = p.k_ij[1];
    let mut r = stability(&p, 0.);
    r.controls.loss = FitLoss {
        kind: L::Cauchy,
        scale: 1.,
    };
    r.observations[0].observed = predict(&model(&p), &r.observations[0]).value.unwrap() + 1500.;
    r.weights = vec![1., 2.];
    r.priors = vec![prior(0, k + 0.01, 0.25)];
    let cost = |delta: f64| {
        let mut q = p.clone();
        q.k_ij[1] = k + delta;
        q.k_ij[2] = k + delta;
        let mut a = r.clone();
        a.coordinates.coordinates[0].lower = k + delta;
        a.coordinates.coordinates[0].upper = k + delta;
        settled(fit(&q, &a, &[]).unwrap())
    };
    let c = cost(0.);
    assert!(c.stability_cost > 0. && c.prior_cost > 0. && c.data_cost > 0.);
    let h = 1e-4;
    let coarse = (cost(h).final_cost - cost(-h).final_cost) / (2. * h);
    let (a, b) = (cost(h / 2.), cost(-h / 2.));
    let fine = (a.final_cost - b.final_cost) / h;
    assert!((a.stability_cost - b.stability_cost).abs() > 1e-8);
    agree(
        c.objective_gradient[0],
        (4. * fine - coarse) / 3.,
        16. * f64::EPSILON * (a.final_cost + b.final_cost) / h,
        1e-7,
    );
}
#[test]
fn check_robust_fixed_coordinate_hold() {
    let mut r = laws(&[-1., 1.], &[1., 2.]);
    r.coordinates.coordinates[0].lower = 0.;
    r.coordinates.coordinates[0].upper = 0.;
    let o = solve(&r);
    assert_eq!(o.optimizer[0], 0.);
    assert_eq!(o.covariance.active_bounds, [0]);
    close(o.optimizer[1], 0.2);
    close(o.final_cost, 0.9);
    let s = 0.2 / (1. + 1e-4);
    close(o.iteration_costs[1], 1. - s + 2.5 * s * s);
}
/// native.regression.robust-prior-refusals
#[test]
fn check_robust_prior_refusals() {
    let mut r = laws(&[0.25, 0.5], &[]);
    let reject = |r: &Request, cause: &str| {
        let o = fit(&neutral(3), r, &[]).unwrap();
        assert!(
            !o.usable && o.status == "invalid_setup" && o.message.contains(cause),
            "{cause}: {} {}",
            o.status,
            o.message
        );
    };
    r.controls.loss = FitLoss {
        kind: L::Huber,
        scale: 0.,
    };
    reject(&r, "positive finite scale");
    r.controls.loss.scale = f64::NAN;
    reject(&r, "positive finite scale");
    r.controls.loss.scale = 1.;
    r.uncertainty = Some(Default::default());
    reject(&r, "robust loss with measurement uncertainty");
    r.uncertainty = None;
    r.minimax = Some(Default::default());
    reject(&r, "with minimax");
    r.controls.loss = Default::default();
    r.priors = vec![prior(0, 0., 1.)];
    reject(&r, "with minimax");
    r.minimax = None;
    r.priors.push(r.priors[0].clone());
    reject(&r, "listed twice");
    r.priors.pop();
    r.priors[0].covariance = vec![-1.];
    reject(&r, "positive definite");
    r.priors[0] = prior(1, 0., 1.);
    r.uncertainty = Some(MeasurementUncertainty {
        output_sigma: vec![1., 1.],
        groups: vec![MeasurementGroup {
            rows: vec![0],
            inputs: vec![MeasuredInput {
                kind: MeasuredInputKind::Temperature,
                species: 0,
                sigma: 0.1,
                lower: 290.,
                upper: 310.,
                unit: "K".into(),
            }],
            ..Default::default()
        }],
        ..Default::default()
    });
    reject(&r, "declared base coordinate");
}
