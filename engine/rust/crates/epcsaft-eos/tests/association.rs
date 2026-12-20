#![forbid(unsafe_code)]
use epcsaft_core::{
    Base, Failure, Jet, Parameters, Scalar, Taylor, WiderFloat,
    convergence::{Stop, WorkLimit},
    implicit::Lanes,
    numerical_policy::*,
    parameters::*,
    physical_constants::{NUMBER_DENSITY_PER_ANGSTROM3 as UNIT, PI},
};
use epcsaft_eos::{
    association::*,
    association_plan::{Plan, Strategy, classify},
    geometry::{self, Geometry, Mode},
};
use std::sync::Arc;

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 * b.abs().max(1.), "{a} vs {b}")
}
fn pair<S: Scalar>() -> Parameters<S> {
    let c = S::from_f64;
    let mut p = Parameters::default();
    let f = Arc::make_mut(&mut p.fixed);
    f.site_component = vec![0, 0];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, 1, 1, 0];
    f.charge_number = vec![0, 0];
    p.segment_count = vec![c(1.), c(2.457)];
    p.sigma_constant = vec![c(3.7039), c(3.6184)];
    p.dispersion_energy_over_k = vec![c(150.03), c(267.11)];
    p.l_ij = vec![S::ZERO; 4];
    p.association_energy_over_k = vec![S::ZERO, c(2425.7), c(2425.7), S::ZERO];
    p.association_volume = vec![S::ZERO, c(0.0451), c(0.0451), S::ZERO];
    p
}
fn run<S: Lanes>(p: &Parameters<S>, t: S, rho: S, x: &[S], w: &mut Work<S>) -> AssociationResult<S>
where
    S::Real: SiteBase,
{
    let mut g = Geometry::default();
    geometry::prepare(t, rho, x, p, Mode::Physical, &mut g).unwrap();
    evaluate(
        &g,
        p,
        &classify(&p.fixed, &[]),
        |_, _| Err(Failure::Shape("ion pair")),
        w,
    )
    .unwrap()
}
fn center<'a>(p: &'a FixedParameters, x: &'a [f64], delta: &'a [f64]) -> Center<'a> {
    Center {
        p,
        x,
        delta,
        mode: Mode::Physical,
        t: 300.,
        rho: 10000.,
        r: 10000. * UNIT,
        eta: 0.,
    }
}
fn solve(c: &Center<'_>, plan: &Plan, start: Option<&[f64]>) -> (Vec<f64>, Diagnostics) {
    let mut w = Work::<f64>::default();
    let y = solve_sites(c, plan, &SolverOptions::default(), start, false, &mut w).unwrap();
    (y, w.diagnostics)
}

#[test]
fn physical_binary_and_closed_limits() {
    let mut p = pair();
    let mut w = Work::default();
    let pure = [1., 0.];
    let rho = 15000.;
    let a = run(&p, 300., rho, &[0.4, 0.6], &mut w);
    assert!(a.sites.iter().all(|&v| v > 0. && v <= 1.));
    assert!(
        a.products
            .residuals
            .iter()
            .all(|v| v.abs() <= ASSOCIATION_RESIDUAL.value)
    );
    let b = run(&p, 300., rho, &pure, &mut w);
    let k = rho * UNIT * b.delta[1];
    let x = 2. / (1. + (1. + 4. * k).sqrt());
    close(b.sites[0], x);
    close(b.sites[1], x);
    close(b.energy, 2. * x.ln() + 1. - x);
    Arc::make_mut(&mut p.fixed).site_multiplicity = vec![2, 3];
    let u = run(&p, 300., rho, &pure, &mut w);
    let bonds = 12. * k / (1. + 5. * k + ((1. + 5. * k).powi(2) - 24. * k * k).sqrt());
    let (a, b) = (1. - bonds / 2., 1. - bonds / 3.);
    close(u.sites[0], a);
    close(u.sites[1], b);
    close(
        u.energy,
        2. * (a.ln() + 0.5 * (1. - a)) + 3. * (b.ln() + 0.5 * (1. - b)),
    );
    Arc::make_mut(&mut p.fixed).site_multiplicity.reverse();
    let reverse = run(&p, 300., rho, &pure, &mut w);
    close(reverse.sites[0], u.sites[1]);
    close(reverse.energy, u.energy);
    let tiny = run(&p, 300., f64::MIN_POSITIVE, &pure, &mut w);
    assert_eq!(tiny.sites, [1.; 2]);
    close(tiny.energy, 0.);
    p.association_energy_over_k.fill(0.);
    let zero = run(&p, 300., rho, &pure, &mut w);
    assert_eq!(zero.sites, [1.; 2]);
    assert_eq!(zero.energy, 0.);
    let empty = Geometry {
        t: 300.,
        ..Default::default()
    };
    assert!(matches!(
        evaluate(
            &empty,
            &Parameters::default(),
            &Plan::default(),
            |_, _| Ok(0.),
            &mut w
        ),
        Err(Failure::Domain(_))
    ));
}
#[test]
fn unit_ceiling_capture() {
    let mole_fractions = [
        0.9967664629120051,
        9.581789719163911e-29,
        0.003232311646483076,
        6.310494279431576e-07,
        5.712187821800883e-10,
        5.938208650913641e-07,
    ];
    let strength = [
        0.0,
        15964.491628191587,
        0.0,
        1986249.8013975348,
        0.0,
        4550137.1076187035,
        0.0,
        0.0,
        15964.491628191587,
        0.0,
        1986249.8013975348,
        0.0,
        4550137.1076187035,
        0.0,
        0.0,
        0.0,
        0.0,
        1986249.8013975348,
        0.0,
        286578809.8455787,
        0.0,
        633297185.5581268,
        0.0,
        61842.874171620366,
        1986249.8013975348,
        0.0,
        286578809.8455787,
        0.0,
        633297185.5581268,
        0.0,
        61842.874171620366,
        0.0,
        0.0,
        4550137.1076187035,
        0.0,
        633297185.5581268,
        0.0,
        1412151858.732317,
        0.0,
        0.0,
        4550137.1076187035,
        0.0,
        633297185.5581268,
        0.0,
        1412151858.732317,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        61842.874171620366,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
        61842.874171620366,
        0.0,
        0.0,
        0.0,
        0.0,
        0.0,
    ];
    let p = FixedParameters {
        site_component: vec![0, 0, 1, 1, 2, 2, 3, 3],
        site_multiplicity: vec![1; 8],
        ..Default::default()
    };
    let rho = 52992.32016447701;
    let r = rho * UNIT;
    let eta = PI / 6. * r * mole_fractions.iter().sum::<f64>() * 1.2047 * 2.7927f64.powi(3);
    let c = Center {
        t: 298.15,
        rho,
        r,
        eta,
        ..center(&p, &mole_fractions, &strength)
    };
    let (sites, d) = solve(&c, &Plan::default(), None);
    assert!(sites.iter().all(|&v| v > 0. && v <= 1.));
    assert!(d.record.iterations <= ASSOCIATION_MAX_ITERATIONS.value as usize);
    let mut rows = Products::default();
    products(r, c.x, &p, &sites, c.delta, &mut rows);
    assert!(
        rows.residuals
            .iter()
            .all(|v| v.abs() <= ASSOCIATION_RESIDUAL.value)
    );
}
#[test]
fn multiplicity_table() {
    let phi = (5f64.sqrt() - 1.) / 2.;
    let t = 2. / (3. + 13f64.sqrt());
    for (m, expected) in [
        (vec![1], vec![phi]),
        (vec![1, 1], vec![phi, phi]),
        (vec![2], vec![0.5]),
        (vec![2, 2], vec![0.5, 0.5]),
        (vec![2, 1], vec![1. / 2f64.sqrt(), 2f64.sqrt() - 1.]),
        (vec![3, 1], vec![1. / (1. + t), t]),
    ] {
        let n = m.len();
        let p = FixedParameters {
            site_component: vec![0; n],
            site_multiplicity: m,
            association_active: if n == 1 { vec![1] } else { vec![0, 1, 1, 0] },
            ..Default::default()
        };
        let strength = p
            .association_active
            .iter()
            .map(|&v| v as f64 / (10000. * UNIT))
            .collect::<Vec<_>>();
        let c = center(&p, &[1., 0.], &strength);
        let (y, _) = solve(&c, &classify(&p, &[]), None);
        for (got, reference) in y.into_iter().zip(expected) {
            close(got, reference);
        }
    }
}
#[test]
fn balanced_square_and_rejected_candidate() {
    let mut p = pair::<f64>();
    let f = Arc::make_mut(&mut p.fixed);
    f.site_component = vec![0, 1, 1, 0];
    f.site_multiplicity = vec![1; 4];
    f.association_active = vec![0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0];
    p.association_energy_over_k = vec![0.; 16];
    p.association_volume = vec![0.; 16];
    let plan = classify(f, &[]);
    assert_eq!(plan.strategy, Strategy::BalancedBinary);
    assert_eq!(classify(f, &[false, true]).strategy, Strategy::General);
    let mut bad = f.clone();
    bad.temperature_law_slot = vec![[3, 1, 0]];
    assert_eq!(classify(&bad, &[]).strategy, Strategy::General);
    bad.temperature_law_slot.extend([[3, 1, 1], [3, 11, 1]]);
    assert_eq!(classify(&bad, &[]).strategy, Strategy::General);
    p.association_volume[1] = 1.;
    assert_eq!(plan.checked(&p).strategy, Strategy::General);
    let seed = [0.56, 0.31, 0.28, 0.52];
    let r = 10000. * UNIT;
    for (a, b, c, d) in [(0.5, 3., 2., 8.), (0.5, 3., 1.5, 9.), (2., 0., 0., 12.)] {
        let x0 = if b != 0. { c / (b + c) } else { 0.4 };
        let x = [x0, 1. - x0];
        let mut delta = [0.; 16];
        for (i, j, v) in [
            (0, 3, a / (r * x[0])),
            (1, 2, d / (r * x[1])),
            (0, 1, b / (r * x[1])),
            (2, 3, b / (r * x[1])),
        ] {
            delta[4 * i + j] = v;
            delta[4 * j + i] = v;
        }
        let state = center(&p.fixed, &x, &delta);
        let (y, diag) = solve(&state, &plan, Some(&seed));
        let (general, _) = solve(&state, &Plan::default(), Some(&seed));
        for ((&v, ref_y), z) in y.iter().zip([0.5, 0.25, 0.25, 0.5]).zip(general) {
            close(v, ref_y);
            close(v, z);
        }
        let action = diag.accepted.unwrap();
        let mut w = Work::<f64>::default();
        factor(&state, &y, &mut w).unwrap();
        let mut out = [0.; 4];
        let rhs = [1., 2., 2., 1.];
        assert!(action.symmetric_tangent(&rhs, &mut out));
        for (v, z) in out.into_iter().zip(w.jacobian.unwrap().solve(&rhs)) {
            close(v, z);
        }
        assert!(!action.symmetric_tangent(&[1., 2., 3., 1.], &mut out));
        if d == 8. {
            delta[1] *= 1.1;
            let state = center(&p.fixed, &x, &delta);
            let (fallback, bad) = solve(&state, &plan, Some(&seed));
            let (expected, good) = solve(&state, &Plan::default(), Some(&seed));
            assert!(bad.accepted.is_none());
            assert_eq!(bad.record.evaluations, good.record.evaluations + 1);
            assert_eq!(fallback, expected);
        }
    }
}

#[test]
fn absent_cross_and_implicit_insertion() {
    let mut p = pair::<f64>();
    let f = Arc::make_mut(&mut p.fixed);
    f.site_component = vec![0, 1];
    f.site_multiplicity = vec![1, 2];
    p.association_energy_over_k = vec![0., 2400., 2400., 0.];
    p.association_volume = vec![0., 0.04, 0.04, 0.];
    p.l_ij = vec![0., 0.12, 0.12, 0.];
    let mut w = Work::default();
    let x = [0.25, 0.75];
    let r = 9000. * UNIT;
    let cross = run(&p, 320., 9000., &x, &mut w);
    let d = [0, 1].map(|i| {
        p.sigma_constant[i] * (1. - 0.12 * (-3. * p.dispersion_energy_over_k[i] / 320.).exp())
    });
    let moment = |k| PI / 6. * r * (x[0] * d[0].powi(k) + x[1] * 2.457 * d[1].powi(k));
    let h = d[0] * d[1] / (d[0] + d[1]);
    let u = 1. - moment(3);
    let a = h * moment(2);
    let contact = 1. / u + 3. * a / u.powi(2) + 2. * a * a / u.powi(3);
    let expected = contact
        * ((2400f64 / 320.).exp() - 1.)
        * (0.5 * (3.7039f64 + 3.6184) * 0.88).powi(3)
        * 0.04;
    close(cross.delta[1], expected);
    close(cross.delta[2], expected);
    close(
        cross.sites[0] * (1. + r * x[1] * 2. * expected * cross.sites[1]),
        1.,
    );
    close(
        cross.sites[1] * (1. + r * x[0] * expected * cross.sites[0]),
        1.,
    );
    let absent = run(&p, 320., 9000., &[0., 1.], &mut w);
    assert_eq!(absent.diagnostics.record.iterations, 0);
    close(absent.sites[0], 1. / (1. + 2. * r * absent.delta[1]));
    assert_eq!(absent.sites[1], 1.);
    // Insert the missing species with fixed strength. Eliminate X_1 to
    // obtain the independent quadratic t X_0² + (3-t) X_0 - 1 = 0.
    type J = Jet<f64, 32>;
    let z = J::seed(0., &[1.; 5]);
    let one = J::ONE;
    let delta = [0., 1., 1., 0.];
    let c = Center {
        r: 1.,
        ..center(&p.fixed, &[0., 1.], &delta)
    };
    let mut work = Work::<J>::default();
    let y = [1. / 3., 1.];
    factor(&c, &y, &mut work).unwrap();
    let inputs = Inputs {
        t: J::from_f64(300.),
        rho: one,
        r: one,
        eta: J::ZERO,
        mode: Mode::Physical,
        x: &[z, one],
        p: &p.fixed,
        delta: &delta.map(J::from_f64),
    };
    lift_sites(&inputs, &y, &mut work).unwrap();
    let b = J::from_f64(3.) - z;
    let expected = J::from_f64(2.) / (b + (b * b + J::from_f64(4.) * z).sqrt());
    for lane in 0..32 {
        close(work.sites[0].get(lane), expected.get(lane));
        close(
            work.sites[1].get(lane),
            (one / (one + z * expected)).get(lane),
        );
    }
    assert_eq!(work.diagnostics.available_order, 5);
    let lu = work.jacobian.unwrap();
    let (v, u) = ([1., -2.], [0.3, 0.9]);
    let dot = |x: Vec<f64>, y: [f64; 2]| x[0] * y[0] + x[1] * y[1];
    close(dot(lu.solve(&v), u), dot(lu.solve_transpose(&u), v));
    for wrong in [-expected.mixed(), expected.get(15), expected.mixed() / 120.] {
        let mut bad = work.sites.clone();
        bad[0].set(31, wrong);
        let mut rows = Products::default();
        products(one, inputs.x, inputs.p, &bad, inputs.delta, &mut rows);
        assert!(
            matches!(check_action(31,&rows.residuals,1.,&mut Defect::default()),Err(Failure::Unavailable{order:5,cause}) if cause.contains("association_action_residual"))
        );
    }
}
#[test]
fn absent_self_and_all_absent_factor() {
    let p = FixedParameters {
        site_component: vec![1],
        site_multiplicity: vec![1],
        association_active: vec![1],
        ..Default::default()
    };
    let c = center(&p, &[1., 0.], &[500.]);
    let (y, _) = solve(&c, &classify(&p, &[]), None);
    assert_eq!(y, [1.]);
    let mut w = Work::<f64>::default();
    factor(&c, &y, &mut w).unwrap();
    let lu = w.jacobian.unwrap();
    assert_eq!(lu.solve(&[2.]), [2.]);
    assert_eq!(lu.solve_transpose(&[-3.]), [-3.]);
    let mut rows = Products::default();
    products(c.r, c.x, &p, &y, c.delta, &mut rows);
    assert_eq!(energy(c.x, &p, &y, &rows, [0.; 2]), 0.);
}
#[test]
fn off_root_reactive_gradient_and_pathway_weight() {
    let mut p = pair::<f64>();
    let f = Arc::make_mut(&mut p.fixed);
    f.site_correction = vec![1, 0];
    f.site_pathway = vec![1, 1];
    let mut rows = Products::default();
    let x = [1., 0.];
    let y = [0.4, 0.55];
    let delta = [0., 2., 2., 0.];
    let weights = [0.3, 0.7];
    products(1., &x, f, &y, &delta, &mut rows);
    let ell = |i: usize| y[i].ln() + 1. - y[i] - y[i] * y[1 - i];
    close(
        energy(&x, f, &y, &rows, weights),
        0.3 * ((1. - y[0]) * ell(0) + ell(1)),
    );
    let gradient = site_gradient(3., 1., &x, f, &y, &delta, weights);
    for (i, &value) in gradient.iter().enumerate() {
        type J = Jet<f64, 2>;
        let mut active = y.map(J::from_f64);
        active[i].set(1, 1.);
        let mut prod = Products::default();
        let x = x.map(J::from_f64);
        products(J::ONE, &x, f, &active, &delta.map(J::from_f64), &mut prod);
        close(
            value,
            3. * energy(&x, f, &active, &prod, weights.map(J::from_f64)).mixed(),
        );
    }
    f.site_pathway = vec![2, 2];
    close(
        energy(&x, f, &y, &rows, weights),
        0.7 * ((1. - y[0]) * ell(0) + ell(1)),
    );
}
#[test]
fn thermal_rules_group_mapping_and_domains() {
    let mut p = pair::<f64>();
    let f = Arc::make_mut(&mut p.fixed);
    f.site_component = vec![0, 1];
    f.association_active = vec![1; 4];
    f.temperature_law_slot = vec![[3, 0, 0], [4, 3, 1]];
    f.temperature_law_reference_k = vec![300.; 4];
    f.temperature_law_term_law = vec![0, 1, 2, 3];
    f.temperature_law_term_power = vec![0; 4];
    p.temperature_law_coefficient = vec![600., 0.04, 0.1, 0.25];
    p.association_energy_over_k = vec![0., 0., 0., 300.];
    p.association_volume = vec![0.01, 0., 0., 0.];
    p.l_ij = vec![0., 0.1, 0.1, 0.];
    f.association_thermal_rule = vec![AssociationThermalRule {
        edge: 1,
        mirror: 2,
        first_self: 0,
        second_self: 3,
        volume_correction: 2,
        energy_correction: 3,
        volume_source: 0,
        ..Default::default()
    }];
    let mut w = Work::default();
    let strength = |p: &Parameters<f64>, w: &mut Work<f64>| {
        let mut g = Geometry::default();
        geometry::prepare(300., 0., &[0.5; 2], p, Mode::Vacuum, &mut g)?;
        edges(300., p, &g, w)?;
        delta(
            p,
            &g,
            &w.edges,
            |_, _| Err(Failure::Shape("unexpected ion")),
            &mut w.delta,
        )?;
        assert_eq!(w.delta[1], w.delta[2]);
        Ok::<_, Failure>((w.delta[1], g))
    };
    let (a, g) = strength(&p, &mut w).unwrap();
    let mean = 0.5 * (g.sigma[0] + g.sigma[1]);
    let geom = (g.sigma[0] * g.sigma[1]).sqrt();
    close(a, (1.125f64.exp() - 1.) * (mean * 0.9).powi(3) * 0.018);
    let f = Arc::make_mut(&mut p.fixed);
    f.association_active = vec![1, 2, 2, 1];
    f.association_thermal_rule[0].kind = AssociationRuleKind::SizeCorrected;
    close(
        strength(&p, &mut w).unwrap().0,
        (1.125f64.exp() - 1.) * (geom * 0.9).powi(3) * 0.018,
    );
    let f = Arc::make_mut(&mut p.fixed);
    f.association_thermal_rule[0].kind = AssociationRuleKind::Induced;
    f.association_volume_scale = AssociationVolumeScale::DiameterCubed;
    let expected = (0.75f64.exp() - 1.) * (0.5 * (g.d[0] + g.d[1]) * geom / mean).powi(3) * 0.009;
    close(strength(&p, &mut w).unwrap().0, expected);
    Arc::make_mut(&mut p.fixed).association_thermal_rule[0].volume_source = 3;
    close(strength(&p, &mut w).unwrap().0, 2. * expected);
    p.temperature_law_coefficient[2] = 1.1;
    assert!(matches!(strength(&p, &mut w), Err(Failure::Domain(_))));
    p.temperature_law_coefficient[2] = 0.1;
    let f = Arc::make_mut(&mut p.fixed);
    f.association_thermal_rule[0].kind = AssociationRuleKind::GeometricMeanStrength;
    f.association_active = vec![1, 3, 3, 1];
    let (value, _) = strength(&p, &mut w).unwrap();
    close(value, (w.delta[0] * w.delta[3]).sqrt());
    p.temperature_law_coefficient[0] = 0.;
    assert!(matches!(strength(&p, &mut w), Err(Failure::Domain(_))));
    p.temperature_law_coefficient[0] = 600.;
    let f = Arc::make_mut(&mut p.fixed);
    f.groups = Some(Arc::new(SegmentGroups {
        site_rows: vec![1, 0],
        rows: vec![
            SegmentRow {
                component: 1,
                m: 1.,
                sigma: 2.,
                epsilon: 200.,
                ..Default::default()
            },
            SegmentRow {
                component: 0,
                m: 1.,
                sigma: 4.,
                epsilon: 300.,
                ..Default::default()
            },
        ],
        ..Default::default()
    }));
    let (_, g) = strength(&p, &mut w).unwrap();
    close(w.delta[0], 2f64.exp_m1() * g.d[1].powi(3) * 0.01);
    // The next packet has no laws or combining rules. Its explicit slots
    // must replace both the thermal self values and the mixed edge.
    let f = Arc::make_mut(&mut p.fixed);
    f.temperature_law_slot.clear();
    f.association_thermal_rule.clear();
    f.association_active.fill(1);
    p.association_energy_over_k[1..=2].fill(300.);
    p.association_volume[1..=2].fill(0.02);
    let (explicit, _) = strength(&p, &mut w).unwrap();
    assert_eq!(w.delta[0], 0.);
    close(
        explicit,
        1f64.exp_m1() * (0.5 * (g.d[0] + g.d[1])).powi(3) * 0.02,
    );
}
#[test]
fn ion_contact_and_missing_data() {
    type J = Jet<f64, 2>;
    let mut p = pair::<J>();
    Arc::make_mut(&mut p.fixed).association_active = vec![0, 4, 4, 0];
    let mut g = Geometry::default();
    geometry::prepare(
        J::from_f64(300.),
        J::seed(10000., &[1.]),
        &[J::ONE, J::ZERO],
        &p,
        Mode::Physical,
        &mut g,
    )
    .unwrap();
    let mut w = Work::default();
    let plan = classify(&p.fixed, &[]);
    let result = evaluate(
        &g,
        &p,
        &plan,
        |slot, c| {
            assert!(matches!(slot, 1 | 2));
            assert!(c.mixed() > 0.);
            Ok(c * J::from_f64(3.))
        },
        &mut w,
    )
    .unwrap();
    assert!(result.sites[0].mixed() < 0.);
    assert_eq!(result.delta[1].mixed(), result.delta[2].mixed());
    assert!(matches!(
        evaluate(
            &g,
            &p,
            &plan,
            |_, _| Err(Failure::Shape("screening")),
            &mut w
        ),
        Err(Failure::Shape("screening"))
    ));
}

#[test]
fn growth_bound_overshoot_and_refusal() {
    let p = FixedParameters {
        site_ids: vec!["a".into(), "b".into()],
        site_component: vec![0, 1],
        site_multiplicity: vec![1, 1],
        ..Default::default()
    };
    let mut w = Work::<f64>::default();
    // An absent site sees a large field. The supported block is 1x1 and
    // perfectly conditioned. Admission must still check the entire Jacobian.
    for (k, status) in [(1e14, Stop::IllConditioned), (1e18, Stop::Singular)] {
        let d = [0., k, k, 0.];
        let c = Center {
            r: 1.,
            ..center(&p, &[1., 0.], &d)
        };
        let y = [1., 1. / (1. + k)];
        let Err(Failure::Convergence(r)) = factor(&c, &y, &mut w) else {
            panic!("expected refusal")
        };
        assert_eq!(r.stop, status);
        assert_eq!(
            r.rank.unwrap().rank,
            if status == Stop::Singular { 1 } else { 2 }
        );
    }
    let c = Center {
        r: 1.,
        ..center(&p, &[1., 0.], &[0., 1e13, 1e13, 0.])
    };
    let Err(Failure::Convergence(exhausted)) = solve_sites(
        &c,
        &Plan::default(),
        &SolverOptions::default(),
        Some(&[1., 1.]),
        false,
        &mut w,
    ) else {
        panic!("pivot refusal must exhaust substitution")
    };
    assert_eq!(exhausted.stop, Stop::BudgetExhausted);
    assert_eq!(exhausted.limit, WorkLimit::Iterations);
    assert_eq!(
        exhausted.iterations,
        ASSOCIATION_MAX_ITERATIONS.value as usize
    );
    // The supported site stays at one. Substitution halves the absent
    // site's initial defect of 1e13 on each refused linearization.
    close(
        exhausted.residual,
        1e13 * 0.5f64.powi(exhausted.iterations as i32),
    );
    assert_eq!(w.diagnostics.partial_attempts, 0);
    assert!(w.diagnostics.full_attempts > 0);
    let first = w.diagnostics.first.as_ref().unwrap();
    let warning = first
        .rank
        .as_ref()
        .unwrap()
        .first_conditioning_warning
        .as_ref()
        .unwrap();
    assert_eq!(warning.cause, "association_pivot_refusal");
    assert_eq!(warning.iteration, 0);
    assert_eq!(warning.coordinates, [1., 1.]);
    assert_eq!(warning.controls, [300., 10000., 1., 0.]);
    assert_eq!(w.diagnostics.substitutions, exhausted.iterations);
    // Below the pivot cutoff but outside the partial growth bound, a
    // full Newton step is admitted and reaches the original rows.
    let stiff = Center {
        delta: &[0., 2e12, 2e12, 0.],
        ..c
    };
    let (y, diag) = solve(&stiff, &Plan::default(), None);
    assert_eq!(diag.partial_attempts, 0);
    assert!(diag.full_attempts > 0);
    assert_eq!(diag.substitutions, 0);
    close(y[1] * (1. + 2e12), 1.);
    for (k, pair_start) in [(1e15, false), (4., true)] {
        let d = [0., k, k, 0.];
        let state = Center { delta: &d, ..c };
        let solution = solve_sites(
            &state,
            &Plan::default(),
            &SolverOptions::default(),
            None,
            pair_start,
            &mut w,
        )
        .unwrap();
        assert_eq!(w.diagnostics.record.iterations, 1);
        assert_eq!(
            (w.diagnostics.partial_attempts, w.diagnostics.full_attempts),
            (0, 0)
        );
        close(solution[1] * (1. + k), 1.);
    }
    // A manufactured negative self strength keeps J positive but demands
    // X>1. Reject the partial step, retry full, then refuse substitution.
    let bad = Center {
        delta: &[-0.1, 0., 0., 0.],
        ..c
    };
    let Err(Failure::Convergence(record)) = solve_sites(
        &bad,
        &Plan::default(),
        &SolverOptions::default(),
        None,
        false,
        &mut w,
    ) else {
        panic!()
    };
    assert_eq!(record.stop, Stop::Nonfinite);
    assert_eq!(
        (
            w.diagnostics.partial_attempts,
            w.diagnostics.full_attempts,
            w.diagnostics.substitutions
        ),
        (1, 1, 1)
    );
    let bad = Center {
        delta: &[f64::NAN, 0., 0., 0.],
        ..c
    };
    assert!(
        matches!(solve_sites(&bad,&Plan::default(),&SolverOptions::default(),None,false,&mut w),Err(Failure::Convergence(r)) if r.stop==Stop::Nonfinite && r.iterations==1)
    );
}
#[test]
fn restart_floor() {
    let p = FixedParameters {
        site_component: vec![0],
        site_multiplicity: vec![1],
        ..Default::default()
    };
    let mut options = SolverOptions::default();
    options.set(SolverOption::Association, 1e-30).unwrap();
    let mut w = Work::<f64>::default();
    // At k=0.7 the last two binary64 iterates straddle the root. The
    // same evaluation count in both passes detects restarting at the floor.
    let c = Center {
        r: 1.,
        ..center(&p, &[1.], &[0.7])
    };
    let Err(Failure::Convergence(r)) =
        solve_sites(&c, &Plan::default(), &options, Some(&[0.75]), false, &mut w)
    else {
        panic!("exhausted floor accepted")
    };
    let first = w.diagnostics.first.unwrap();
    assert_eq!(first.stop, Stop::ConvergedToFloor);
    assert_eq!(first.iterations, ASSOCIATION_MAX_ITERATIONS.value as usize);
    assert_eq!(r.limit, WorkLimit::Iterations);
    assert_eq!(r.stop, Stop::ConvergedToFloor);
    assert_eq!(r.iterations, 2 * first.iterations);
    assert_eq!(r.evaluations, 2 * first.evaluations);
    assert_eq!(r.residual, f64::EPSILON);
    assert_eq!(r.criterion.unwrap().value, 1e-30);
    assert_eq!(w.diagnostics.full_attempts, first.iterations);
}
#[test]
fn wider_repeatability() {
    type T = Taylor<WiderFloat, 3>;
    let c = T::from_f64;
    let mut p = pair::<T>();
    let f = Arc::make_mut(&mut p.fixed);
    p.segment_count = vec![c(1.2047), c(1.), c(1.)];
    p.sigma_constant = vec![c(2.7927), c(2.8232), c(2.756)];
    p.dispersion_energy_over_k = vec![c(353.95), c(230.), c(170.)];
    f.sigma_term_component = vec![0, 0];
    p.sigma_term_amplitude = vec![c(10.11), c(-1.417)];
    f.sigma_term_exponent = vec![-0.01775, -0.01146];
    f.charge_number = vec![0, 1, -1];
    p.packing_diameter_angstrom = vec![c(0.), c(2.484416), c(2.42528)];
    p.l_ij = vec![c(0.); 9];
    p.association_volume = vec![c(0.), c(0.04509), c(0.04509), c(0.)];
    let mut w = Work::default();
    let mut state = |t, rho, x: [f64; 3]| {
        let r = WiderFloat::from_f64(rho);
        let result = run(
            &p,
            c(t),
            T::from_coefficients([r, -r, r]),
            &x.map(c),
            &mut w,
        );
        let record = result.diagnostics.refinement.unwrap();
        assert!(matches!(
            record.stop,
            Stop::Converged | Stop::ConvergedToFloor
        ));
        assert!(record.criterion.is_some() && record.residual <= record.floor.unwrap());
        result
            .sites
            .iter()
            .map(|s| *s.coefficients())
            .collect::<Vec<_>>()
    };
    let a = state(298.15, 54000., [0.95, 0.025, 0.025]);
    let b = state(330., 43000., [0.75, 0.125, 0.125]);
    assert_ne!(a, b);
    assert_eq!(a, state(298.15, 54000., [0.95, 0.025, 0.025]));
}

#[test]
fn active_site_strength_and_pathway() {
    type J = Jet<f64, 32>;
    let mut p = pair::<J>();
    let e = J::seed(2425.7, &[1., 0., 1., 0., 1.]);
    let v = J::seed(0.0451, &[0., 0.01, 0., 0.01, 0.]);
    for i in [1, 2] {
        p.association_energy_over_k[i] = e;
        p.association_volume[i] = v;
    }
    let x = [J::from_f64(0.4), J::from_f64(0.6)];
    let t = J::from_f64(300.);
    let rho = J::from_f64(15000.);
    let mut w = Work::default();
    let plain = run(&p, t, rho, &x, &mut w);
    let prefactor = plain.delta[1].center() / ((2425.7f64 / 300.).exp_m1() * 0.0451);
    let k = J::from_f64(prefactor * 15000. * UNIT * 0.4) * (e / t).expm1() * v;
    let expected = J::from_f64(2.) / (J::ONE + (J::ONE + J::from_f64(4.) * k).sqrt());
    for lane in 1..32 {
        close(plain.sites[0].get(lane), expected.get(lane));
    }
    let f = Arc::make_mut(&mut p.fixed);
    f.site_pathway = vec![1, 1];
    let z = J::seed(0., &[1.; 5]);
    p.pathway_weight = vec![z, J::ZERO, J::ZERO];
    let weighted = run(&p, t, rho, &x, &mut w);
    let reference = plain.energy / (J::ONE + (-z).exp());
    for lane in 0..32 {
        close(weighted.energy.get(lane), reference.get(lane));
    }
}

#[test]
fn structural_signatures_and_isolated_sites() {
    assert_eq!(classify(&FixedParameters::default(), &[]), Plan::default());
    let mut p = FixedParameters {
        site_component: vec![0, 1, 0],
        site_multiplicity: vec![1; 3],
        charge_number: vec![0, 0],
        association_active: vec![0, 0, 1, 0, 0, 0, 1, 0, 0],
        ..Default::default()
    };
    let pair = classify(&p, &[]);
    assert_eq!(pair.strategy, Strategy::ReciprocalPair);
    assert!(!pair.one_partner_per_site);
    assert_eq!(pair.sites, [0, 2, 0, 0]);
    p.site_component = vec![0, 1, 1, 0];
    p.site_multiplicity = vec![1; 4];
    p.association_active = vec![0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0, 1, 1, 0, 1, 0];
    let first = AssociationThermalRule {
        edge: 1,
        mirror: 4,
        first_self: 3,
        second_self: 6,
        energy_correction: 0,
        volume_correction: 1,
        volume_source: -1,
        ..Default::default()
    };
    let second = AssociationThermalRule {
        edge: 11,
        mirror: 14,
        first_self: 6,
        second_self: 3,
        ..first
    };
    p.association_thermal_rule = vec![first, second];
    assert_eq!(classify(&p, &[]).strategy, Strategy::BalancedBinary);
    p.association_thermal_rule[1].volume_source = 3;
    assert_eq!(classify(&p, &[]).strategy, Strategy::General);
    p.association_thermal_rule[1] = AssociationThermalRule {
        mirror: 11,
        ..second
    };
    assert_eq!(classify(&p, &[]).strategy, Strategy::General);
}

#[test]
fn wider_symmetric_volume_tangent() {
    type T = Taylor<WiderFloat, 2>;
    // At this density re-expanding the mass-action products used to stall
    // above the two-site floor after 50 corrections.
    let p = pair::<T>();
    let r = WiderFloat::from_f64(21270.);
    let rho = T::seed(r, -r);
    let result = run(
        &p,
        T::from_f64(300.),
        rho,
        &[T::ONE, T::ZERO],
        &mut Work::default(),
    );
    // For identical complementary sites X + K X² = 1, K = r Δ.
    let k = rho * T::from_f64(UNIT) * result.delta[1];
    let x = T::from_f64(2.) / (T::ONE + (T::ONE + T::from_f64(4.) * k).sqrt());
    for site in &result.sites {
        close(
            site.derivative(1).binary().unwrap(),
            x.derivative(1).binary().unwrap(),
        );
    }
    let record = result.diagnostics.refinement.unwrap();
    let floor = 2. * WiderFloat::EPSILON.binary().unwrap();
    assert_eq!(record.floor, Some(floor));
    assert!(record.residual <= floor);
    for row in result.products.residuals {
        assert!(row.get(1).binary().unwrap().abs() <= floor);
    }
}

#[test]
fn energy_only_matches_full_mixed_and_series_site_lifts() {
    fn compare<S: Lanes>()
    where
        S::Real: SiteBase,
    {
        // Two distinct site owners, unequal multiplicities and reciprocal
        // self/cross strengths give a nonsymmetric mass-action Jacobian.
        let seed = |v: f64, slope: f64| {
            let mut z = S::from_f64(v);
            for k in 1..S::COUNT {
                z.set(k, S::Real::from_f64(slope / k as f64));
            }
            z
        };
        let mut p = pair::<S>();
        let f = Arc::make_mut(&mut p.fixed);
        f.site_component = vec![0, 1];
        f.site_multiplicity = vec![1, 2];
        f.association_active.fill(1);
        p.association_energy_over_k = [1300., 1450., 1450., 1570.].map(|v| seed(v, 8.)).to_vec();
        p.association_volume = vec![seed(0.03, 0.001); 4];
        let t = seed(320., -12.);
        let rho = seed(8500., 250.);
        let x0 = seed(0.35, -0.025);
        let x = [x0, S::ONE - x0];
        let mut w = Work::default();
        for tol in [ASSOCIATION_RESIDUAL.value, 0.1] {
            w.criterion = Some(Tolerance {
                value: tol,
                ..ASSOCIATION_RESIDUAL
            });
            let full = run(&p, t, rho, &x, &mut w);
            assert_eq!(full.diagnostics.available_order, S::DEGREE);
            if tol == 0.1 {
                assert!(full.diagnostics.record.residual > 1e-5);
            }
            w.request_energy_only(
                std::sync::Weak::new(),
                320.,
                1. / 8500.,
                &[0.35, 0.65],
                None,
            );
            let reduced = run(&p, t, rho, &x, &mut w);
            assert_eq!(
                reduced.diagnostics.available_order,
                usize::from(S::DEGREE >= 2)
            );
            assert!(
                reduced.diagnostics.adjoint_residual.unwrap() <= ASSOCIATION_ACTION_RESIDUAL.value
            );
            for k in 0..S::COUNT {
                let (a, b) = (full.energy.get(k), reduced.energy.get(k));
                // G2's tighter cross-method check on nonzero energy lanes.
                assert!(
                    (a - b).abs() < S::Real::from_f64(1e-14) * a.abs(),
                    "{} lane {k} tolerance {tol}: {a:?} vs {b:?}",
                    std::any::type_name::<S>()
                );
            }
        }
    }
    compare::<Jet<f64, 2>>();
    compare::<Jet<f64, 4>>();
    compare::<Jet<f64, 8>>();
    compare::<Taylor<f64, 4>>();
    compare::<Jet<WiderFloat, 4>>();
    compare::<Jet<WiderFloat, 8>>();
    compare::<Taylor<WiderFloat, 4>>();
}

#[test]
fn isothermal_edges_match_unabridged_contact_products() {
    fn check<S: Lanes<Real = f64>>() {
        let mut p = pair::<S>();
        let t = S::from_f64(300.);
        let mut rho = S::from_f64(11000.);
        rho.set(1, 1.);
        let x = [S::from_f64(0.4), S::from_f64(0.6)];
        let mut w = Work::default();
        let mut g = Geometry::default();
        for (energy, volume, sigma) in [(0., 0., 0.), (2., 0., 0.), (0., 0.01, 0.), (0., 0., 0.3)] {
            // A higher-only parameter direction must not be dropped.
            for k in [1, 2] {
                p.association_energy_over_k[k].set(S::COUNT - 1, energy);
                p.association_volume[k].set(S::COUNT - 1, volume);
            }
            p.sigma_constant[0].set(S::COUNT - 1, sigma);
            geometry::prepare(t, rho, &x, &p, Mode::Physical, &mut g).unwrap();
            edges(t, &p, &g, &mut w).unwrap();
            let mut expected = Vec::new();
            delta(&p, &g, &w.edges, |_, _| unreachable!(), &mut expected).unwrap();
            let actual = run(&p, t, rho, &x, &mut w);
            for k in 0..S::COUNT {
                assert_eq!(
                    actual.delta[1].get(k).to_bits(),
                    expected[1].get(k).to_bits()
                );
            }
        }
    }
    check::<Jet<f64, 8>>();
    check::<Taylor<f64, 4>>();
    check::<epcsaft_core::jet::StateJet<f64, 10>>();
}
