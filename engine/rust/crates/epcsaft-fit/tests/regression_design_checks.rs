mod support_a;
use epcsaft_fit::{
    api::GaussianPrior,
    design::{DesignStatus, TargetColumnRole},
    fit::{DesignCandidate, observations_at, score_design, score_design_with_interrupt},
    point::NativeLogTargetEvaluator,
};
use support_a::*;
fn design(t: &[f64], y: &[f64]) -> Request {
    let mut r = law(t, y);
    r.controls
        .solver_options
        .set(SolverOption::Parameter, 1e-12)
        .unwrap();
    let a = r.calibration_laws.get_mut("reaction_a").unwrap();
    a.temperature_min = 140.;
    a.temperature_max = 610.;
    r.coordinates.coordinates.push(Coordinate {
        scale: 1. / 2_f64.ln(),
        reaction: Some(ReactionCoordinate {
            name: "reaction_a".into(),
            coefficient: ReactionCoefficient::C,
            ..Default::default()
        }),
        ..Default::default()
    });
    r
}
#[test]
fn check_target() {
    let p = neutral(&NEUTRAL);
    let mut r = design(&[150., 600.], &[0.5, 0.25]);
    r.priors.push(GaussianPrior {
        coordinates: vec![0],
        mean: vec![0.],
        covariance: vec![2.],
        contrasts: vec![],
    });
    let x = [0.25, 0.125];
    let mut e = NativeLogTargetEvaluator::new(&p, &r).unwrap();
    let a = e.evaluate(&x).unwrap();
    assert_eq!(a.outcome, DesignStatus::Available);
    assert_eq!(a.target_kind, "posterior");
    assert_eq!(a.column_roles, [TargetColumnRole::Coordinate; 2]);
    assert_eq!(
        a.log_target.unwrap(),
        a.data_term.unwrap() + a.prior_term.unwrap()
    );
    for (v, b) in [
        (a.log_target.unwrap(), -0.09375),
        (a.gradient[0], 0.125),
        (a.gradient[1], -0.5),
    ] {
        agree(v, b, 1e-14, 0.);
    }
    assert_eq!(
        a.base_gradient[1],
        a.gradient[1] / r.coordinates.coordinates[1].scale
    );
    r.controls.workers = 2;
    let b = NativeLogTargetEvaluator::new(&p, &r)
        .unwrap()
        .evaluate(&x)
        .unwrap();
    assert_eq!((b.log_target, b.gradient), (a.log_target, a.gradient));
    let o = e.evaluate(&[2., 0.]).unwrap();
    assert!(
        o.outcome == DesignStatus::OutsideBounds && o.log_target.is_none() && o.gradient.is_empty()
    );
    let f = fit(&p, &r, &[]).unwrap();
    assert!(f.usable);
    assert_eq!(
        e.evaluate(&f.optimizer).unwrap().log_target,
        Some(-f.final_cost)
    );
}
#[test]
fn check_design() {
    let p = neutral(&NEUTRAL);
    let r = design(&[150., 600.], &[0.; 2]);
    let candidates = design(&[150., 300., 600.], &[0.; 3])
        .observations
        .into_iter()
        .map(|observation| DesignCandidate {
            observation,
            weight: 1.,
            measurement_row: None,
        })
        .collect::<Vec<_>>();
    let a = score_design(&p, &r, &[0.; 2], &candidates, None, 4).unwrap();
    assert_eq!((a.outcome, a.rank), (DesignStatus::Available, 2));
    agree(2. * a.g.unwrap(), 2., 1e-14, 0.);
    agree(a.lambda_min, 2., 1e-14, 0.);
    assert_eq!(
        a.greedy.iter().map(|s| s.candidate).collect::<Vec<_>>(),
        [0, 2, 0, 2]
    );
    // After identical candidate evaluations, interrupt at the first replicate.
    let count = std::cell::Cell::new(0);
    let score = |steps, limit| {
        count.set(0);
        score_design_with_interrupt(&p, &r, &[0.; 2], &candidates, None, steps, &|| {
            count.set(count.get() + 1);
            count.get() > limit
        })
    };
    assert!(score(0, usize::MAX).unwrap().greedy.is_empty());
    assert!(matches!(
        score(4, count.get()),
        Err(epcsaft_fit::workers::FitError::Interrupted)
    ));
    for s in a.candidates {
        let (x, y) = (s.row[0], s.row[1]);
        let l = (2. + x * x).sqrt();
        let d = (2. + y * y - (x * y / l).powi(2)).sqrt();
        agree(
            s.delta_d.unwrap(),
            2. * (l.ln() + d.ln()) - 4_f64.ln(),
            1e-14,
            0.,
        );
    }
    let q = 2_f64.sqrt();
    let mut r = design(&[300. / q, 300. * q], &[0.; 2]);
    let b = score_design(&p, &r, &[0.; 2], &candidates, None, 0).unwrap();
    agree(2. * b.g.unwrap(), 5., 1e-13, 0.);
    r.observations.clear();
    let z = score_design(&p, &r, &[0.; 2], &candidates[1..2], None, 3).unwrap();
    assert_eq!(
        (z.outcome, z.rank, z.lambda_min),
        (DesignStatus::SingularBaseInformation, 0, 0.)
    );
    let s = &z.candidates[0];
    assert_eq!(s.lambda_min, Some(0.));
    assert_eq!(s.row, [1., 0.]);
    assert!(s.delta_d.is_none() && z.g.is_none() && z.greedy.is_empty());
}
#[test]
fn check_eos() {
    let p = neutral(&NEUTRAL[2..]);
    let rows = [(260., 3e5), (290., 8e5)].map(|(t, g)| Observation {
        form: ResidualForm::Difference,
        scale: 1e4,
        ..solved(K::EquilibriumPressure, saturation(&p, t, g))
    });
    let mut r = request(
        vec![coordinate(
            F::SigmaConstant,
            &[0],
            3.6184,
            0.1,
            3.4184,
            3.8184,
        )],
        rows.into(),
    );
    r.observations = observations_at(&p, &r, &[0.], &[1000., -1500.]).unwrap();
    let mut e = NativeLogTargetEvaluator::new(&p, &r).unwrap();
    let a = e.evaluate(&[0.]).unwrap();
    agree(a.log_target.unwrap(), -0.01625, 1e-12, 0.);
    let h = 1e-5;
    let [l, u] = [-h, h].map(|v| e.evaluate(&[v]).unwrap().log_target.unwrap());
    agree(a.gradient[0], (u - l) / (2. * h), 1e-7, 1e-7);
    let c = &mut r.coordinates.coordinates[0];
    c.lower = c.origin;
    c.upper = c.origin;
    let f = fit(&p, &r, &[]).unwrap();
    assert!(f.usable);
    assert_eq!(a.log_target, Some(-f.final_cost));
}
