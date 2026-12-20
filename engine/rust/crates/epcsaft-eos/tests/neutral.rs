//! Independent neutral energy, support, limit and derivative witnesses.
use epcsaft_core::{
    Base, Failure, Jet, Parameters, Scalar, Taylor, WiderFloat,
    implicit::Lanes,
    numerical_policy::CLOSE_PACKING_FRACTION,
    parameters::*,
    physical_constants::{
        GAS_CONSTANT_J_PER_MOL_K as R, NUMBER_DENSITY_PER_ANGSTROM3 as DENSITY, PI,
    },
};
use epcsaft_eos::{
    dispersion,
    geometry::{self, Geometry, Mode},
    hard_chain,
    ideal::{self, Anchor, Correlation, Form::*, Interval},
    multipole::{self, PolarWork},
};
use std::sync::Arc;
type J = Jet<f64, 4>;
fn close(a: f64, b: f64, tol: f64) {
    assert!(
        (a - b).abs() <= tol * a.abs().max(b.abs()),
        "{a} vs {b} at {tol}"
    )
}
fn check(a: f64, b: f64) {
    close(a, b, 1e-12)
}
fn params<S: Scalar>(m: &[f64], s: &[f64], e: &[f64]) -> Parameters<S> {
    let list = |a: &[f64]| a.iter().copied().map(S::from_f64).collect();
    let n = m.len();
    let mut p = Parameters {
        segment_count: list(m),
        sigma_constant: list(s),
        dispersion_energy_over_k: list(e),
        k_ij: vec![S::ZERO; n * n],
        l_ij: vec![S::ZERO; n * n],
        packing_diameter_angstrom: vec![S::ZERO; n],
        ..Default::default()
    };
    Arc::make_mut(&mut p.fixed).charge_number = vec![0; n];
    p
}
fn binary<S: Scalar>() -> Parameters<S> {
    params(&[1., 2.457], &[3.7039, 3.6184], &[150.03, 267.11])
}
fn prepare<S: Lanes>(p: &Parameters<S>, t: S, rho: S, x: &[S]) -> Geometry<S> {
    let mut g = Geometry::default();
    geometry::prepare(t, rho, x, p, Mode::Physical, &mut g).unwrap();
    g
}
fn energy<S: Lanes>(p: &Parameters<S>, t: S, rho: S, x: &[S]) -> [S; 2] {
    let g = prepare(p, t, rho, x);
    [
        hard_chain::evaluate(x, p, &g).unwrap().chain,
        dispersion::evaluate(t, x, p, &g).unwrap().energy,
    ]
}
#[test]
fn monomer_and_binary_reference() {
    let p = params(&[1.], &[3.7039], &[150.03]);
    for rho in [1e3, 8e3, 2e4] {
        let g = prepare(&p, 250., rho, &[1.]);
        let e = g.eta;
        check(
            hard_chain::evaluate(&[1.], &p, &g).unwrap().chain,
            (4. * e - 3. * e * e) / (1. - e).powi(2),
        );
        let d = dispersion::evaluate(250., &[1.], &p, &g).unwrap();
        check(
            d.c1,
            (1. - e).powi(4) / (1. + 4. * e + 4. * e * e - 4. * e.powi(3) + e.powi(4)),
        );
        let sum = |v: [f64; 7]| {
            v.iter()
                .enumerate()
                .map(|(i, a)| a * e.powi(i as i32))
                .sum()
        };
        check(
            d.i1,
            sum([
                0.9105631445,
                0.6361281449,
                2.6861347891,
                -26.547362491,
                97.759208784,
                -159.59154087,
                91.297774084,
            ]),
        );
        check(
            d.i2,
            sum([
                0.7240946941,
                2.2382791861,
                -4.0025849485,
                -21.003576815,
                26.855641363,
                206.55133841,
                -355.60235612,
            ]),
        );
    }
    let x = [0.4, 0.6];
    let p = binary();
    let [h, d] = energy(&p, 300., 12000., &x);
    check(h, 3.2311322600846055);
    check(d, -6.390063657181498);
    let g = prepare(&p, 300., 12000., &x);
    assert_eq!(
        multipole::evaluate(300., &x, &p, &g, &mut Default::default())
            .unwrap()
            .total(),
        0.
    );
    let reversed = params(&[2.457, 1.], &[3.6184, 3.7039], &[267.11, 150.03]);
    let [hr, dr] = energy(&reversed, 300., 12000., &[0.6, 0.4]);
    check(hr, h);
    check(dr, d);
    let mut prev = 1.;
    for rho in [10., 1., 0.1, 0.01] {
        let [h, d] = energy(&p, 300., rho, &x);
        let a = (h + d).abs();
        assert!(a < prev);
        if rho < 10. {
            close(a * 10., prev, 1e-3)
        }
        prev = a;
    }
}
#[test]
fn monomer_count_action_retains_contact_and_rejects_overflow() {
    let mut p = params(&[1.], &[3.7], &[150.]);
    let x = [J::ONE];
    let mut g = prepare(&p, J::constant(300.), J::constant(12000.), &x);
    // Hold the sphere geometry fixed and differentiate only the bond weight.
    p.segment_count[0].set(1, 1.);
    let chain = hard_chain::evaluate(&x, &p, &g).unwrap().chain;
    let e = g.eta.center();
    check(chain.get(1), -((1. - e / 2.) / (1. - e).powi(3)).ln());
    p.segment_count[0] = J::ONE;
    g.d[0] = J::constant(1e200);
    assert!(matches!(
        hard_chain::evaluate(&x, &p, &g),
        Err(Failure::Arithmetic(_))
    ));
}

#[test]
fn density_and_temperature_actions() {
    let x = [0.4, 0.6];
    let t = J::seed(300., &[1., 0.]);
    let rho = J::seed(12000., &[0., 1.]);
    let [h, d] = energy(&binary(), t, rho, &x.map(J::constant));
    let value = |t, rho| energy(&binary(), t, rho, &x).iter().sum::<f64>();
    let sum = h + d;
    check(sum.center(), value(300., 12000.));
    for (lane, dt, dr) in [(1, 0.0003, 0.), (2, 0., 0.012)] {
        let fd = (value(300. + dt, 12000. + dr) - value(300. - dt, 12000. - dr)) / (2. * (dt + dr));
        close(sum.get(lane), fd, 1e-7)
    }
}
#[test]
fn grouped_rows_bonds_and_signed_moments() {
    let mut p = binary();
    let x = [0.4, 0.6];
    let expected = energy(&p, 300., 12000., &x);
    let row = |component, m, sigma, epsilon| SegmentRow {
        component,
        m,
        sigma,
        epsilon,
        ..Default::default()
    };
    let mut groups = SegmentGroups {
        rows: vec![
            row(0, 1., 3.7039, 150.03),
            row(1, 1., 3.6184, 267.11),
            row(1, 1.457, 3.6184, 267.11),
        ],
        bonds: vec![SegmentBond {
            first: 1,
            second: 2,
            count: 1.457,
        }],
        site_rows: vec![2],
        ..Default::default()
    };
    Arc::make_mut(&mut p.fixed).groups = Some(Arc::new(groups.clone()));
    let actual = energy(&p, 300., 12000., &x);
    for (a, b) in actual.into_iter().zip(expected) {
        check(a, b)
    }
    assert_eq!(geometry::segment_view(&p).site(0), 2);
    groups.rows[2].sigma = 3.9;
    groups.phi = vec![1., 0.75];
    groups
        .pairs
        .insert((0, 2), SegmentPair { k: 0.02, l: 0.04 });
    Arc::make_mut(&mut p.fixed).groups = Some(Arc::new(groups.clone()));
    let g = prepare(&p, 300., 12000., &x);
    let h = g.d[1] * g.d[2] / (g.d[1] + g.d[2]);
    let d = hard_chain::contact_departure(h, g.zeta[2], g.eta);
    let hc = hard_chain::evaluate(&x, &p, &g).unwrap();
    check(
        hc.chain,
        g.mean_count * hc.sphere - x[1] * 1.457 * d.ln_1p(),
    );
    let a = dispersion::moments(300., &x, &p, &g).unwrap();
    groups.phi.clear();
    Arc::make_mut(&mut p.fixed).groups = Some(Arc::new(groups.clone()));
    let b = dispersion::moments(300., &x, &p, &g).unwrap();
    assert!(a[0] < b[0] && a[1] < b[1]);
    groups.rows[2].m = -10.;
    Arc::make_mut(&mut p.fixed).groups = Some(Arc::new(groups));
    assert!(geometry::prepare(300., 0., &x, &p, Mode::Vacuum, &mut Geometry::default()).is_err());
}
#[test]
fn packing_bound_and_vacuum_replay() {
    let p = binary();
    let x = [0.4, 0.6];
    let mut g = prepare(&p, 300., 1000., &x);
    let e = g.eta;
    let rho = CLOSE_PACKING_FRACTION.value / e * 1000.;
    for r in [0., -1., f64::NAN, f64::INFINITY, rho.next_up().next_up()] {
        assert!(geometry::prepare(300., r, &x, &p, Mode::Physical, &mut g).is_err())
    }
    geometry::prepare(
        300.,
        rho.next_down().next_down(),
        &x,
        &p,
        Mode::Physical,
        &mut g,
    )
    .unwrap();
    geometry::prepare(300., 0., &x, &p, Mode::Vacuum, &mut g).unwrap();
    assert_eq!(hard_chain::evaluate(&x, &p, &g).unwrap().chain, 0.);
    assert_eq!(dispersion::evaluate(300., &x, &p, &g).unwrap().energy, 0.);
    geometry::prepare(300., 2000., &x, &p, Mode::Physical, &mut g).unwrap();
    assert_eq!(g.eta, 2. * e);
    // Choose M3 so that the last product is exactly the admitted ceiling.
    let mut unit = params(&[CLOSE_PACKING_FRACTION.value], &[1.], &[0.]);
    Arc::make_mut(&mut unit.fixed).charge_number = vec![1];
    unit.packing_diameter_angstrom = vec![1.];
    let r = 1. / DENSITY / (PI / 6.);
    assert_eq!(PI / 6. * r * DENSITY, 1.);
    for mode in [Mode::Physical, Mode::Vacuum] {
        assert!(geometry::prepare(300., r, &[1.], &unit, mode, &mut g).is_err())
    }
}
#[test]
fn ion_exclusions_and_zero_roots() {
    let mut p = binary();
    Arc::make_mut(&mut p.fixed).charge_number[1] = 1;
    // A positive neutral packing moment cannot admit a zero ionic diameter.
    assert!(matches!(
        geometry::prepare(
            300.,
            12000.,
            &[1., 0.],
            &p,
            Mode::Physical,
            &mut Geometry::default()
        ),
        Err(Failure::Domain(_))
    ));
    p.packing_diameter_angstrom[1] = 3.;
    let pure = [0., 1.];
    let half = [0.5, 0.5];
    let all = energy(&p, 300., 12000., &half)[1];
    assert!(energy(&p, 300., 12000., &pure)[1] < 0.);
    Arc::make_mut(&mut p.fixed).ionic_dispersion = IonicDispersion::ExcludeSameSign.into();
    assert_eq!(energy(&p, 300., 12000., &pure)[1], 0.);
    assert_ne!(energy(&p, 300., 12000., &half)[1], all);
    assert_eq!(prepare(&p, 300., 12000., &half).d[1], 3.);
    Arc::make_mut(&mut p.fixed).molecular_ion = vec![0, 1];
    assert_ne!(prepare(&p, 300., 12000., &half).d[1], 3.);
    assert!(energy(&p, 300., 12000., &pure)[1] < 0.);
    let z = J::seed(0., &[1., 0.]);
    assert_eq!(dispersion::geometric_energy(z, z, true).unwrap().get(1), 1.);
    assert!(dispersion::geometric_energy(z, J::ONE, false).is_err());
    assert_eq!(
        dispersion::geometric_energy(J::ZERO, J::ONE, false)
            .unwrap()
            .get(1),
        0.
    );
}
#[test]
fn laws_and_ordered_logistic() {
    let mut p = binary();
    p.k_ij_reciprocal_temperature_slope = vec![0., 10., 10., 0.];
    p.k_ij[1] = 0.3;
    Arc::make_mut(&mut p.fixed).k_ij_reference_temperature_k = vec![0., 300., 300., 0.];
    let k = |p: &Parameters<f64>, laws: &[f64]| {
        geometry::pair_correction(TemperatureLaw::Kij, 0, 1, 350., p, laws).unwrap()
    };
    check(k(&p, &[]), 0.3 + 10. * (1. / 350. - 1. / 300.));
    let f = Arc::make_mut(&mut p.fixed);
    f.temperature_law_reference_k = vec![300., 300.];
    f.temperature_law_term_law = vec![0, 0, 0, 0, 0, 1];
    f.temperature_law_term_power = vec![0, 1, 2, 3, -1, 0];
    f.temperature_law_slot = vec![[1, 1, 0], [1, 1, 1], [2, 1, 1], [3, 0, 1], [4, 0, 1]];
    p.temperature_law_coefficient = vec![0.1, 0.002, 1e-6, 1e-8, 2., 1.];
    let laws = geometry::law_values(350., &p).unwrap();
    check(k(&p, &laws), 0.20375 + 2. * (1. / 350. - 1. / 300.));
    check(
        geometry::pair_correction(TemperatureLaw::Kij, 1, 0, 350., &p, &laws).unwrap(),
        laws[0],
    );
    assert!(geometry::pair_correction(TemperatureLaw::Lij, 1, 0, 350., &p, &laws).is_err());
    for target in [
        TemperatureLaw::AssociationVolume,
        TemperatureLaw::AssociationEnergyOverK,
    ] {
        assert!(geometry::law_value(target, 0, 2, &[0., -1.], &p, 350.).is_err())
    }
    for sign in [-1., 1.] {
        p.pathway_weight = vec![sign * 600., 0., 0.];
        let pair = geometry::pathway_weights(300., &[0., 1.], &p).unwrap();
        check(pair[usize::from(sign > 0.)], (-600f64).exp());
        assert_eq!(pair[usize::from(sign < 0.)], 1.);
    }
    let mut p = binary::<J>();
    Arc::make_mut(&mut p.fixed).pathway_loading = [0, 1];
    p.pathway_weight = vec![J::ZERO, J::seed(0., &[1., 0.]), J::ZERO];
    assert!(geometry::pathway_weights(J::ONE, &[J::ONE, J::ZERO], &p).is_err());
    let [a, b] = geometry::pathway_weights(J::ONE, &[J::ONE, J::ONE], &p).unwrap();
    check(a.get(1), 0.125);
    check(b.get(1), -0.125);
}
fn anchor(t: f64) -> Anchor {
    Anchor { t, h: 0., s: 0. }
}
fn correlation(form: ideal::Form) -> Correlation {
    Correlation {
        form,
        source_pressure: 1e5,
    }
}
fn heat_cases() -> Vec<(ideal::Form, [f64; 3])> {
    let r = Anchor {
        t: 400.,
        h: 1000.,
        s: 2.,
    };
    vec![
        (
            OscillatorSum(
                vec![8.314462618, 4., 31.94, 800., 29.98, 2382.],
                anchor(298.15),
            ),
            [319.7257589393277, 65226.86014667446, 148.75989998768905],
        ),
        (
            ScaledPolynomial(
                [
                    4. * R,
                    21.5 * R,
                    1068.68,
                    0.0977518,
                    -16.3067,
                    26.2524,
                    -12.6785,
                ],
                anchor(400.),
            ),
            [82.32457870228408, 11_057.432_361_367_02, 17.56448833516814],
        ),
        (Polynomial(vec![25.], r), [25., 4750., 4.198196956319387]),
        (
            Polynomial(vec![20., 0.03, -1e-4], r),
            [22.25, 4225., 3.0642238294077453],
        ),
        (
            ScaledTemperatureEight([20., 3., -1., 0.2, 4., 2., 3., 4.], 1000.),
            [34.60391549586777, 3130.139706439393, -19.821614918023606],
        ),
        (
            DimensionlessSeven([3.5, 1e-3, -2e-6, 4e-9, -1e-12, 2., 3.]),
            [33.415773296966506, 17034.45396995443, 206.5148184322377],
        ),
        (
            DimensionlessNine([1e5, -20., 3.5, 1e-3, -2e-6, 4e-9, -1e-12, 2., 3.]),
            [35.862011885447956, 14473.461900968241, 205.44287118559976],
        ),
        (
            HyperbolicFive([15., 22., 700., 8., 500.], r),
            [31.34268666475855, 5422.806964662188, 5.5912660099491704],
        ),
    ]
}
fn integrate(a: f64, b: f64, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / 2000.;
    (f(a)
        + f(b)
        + (1..2000)
            .map(|i| f(a + f64::from(i) * h) * if i % 2 == 0 { 2. } else { 4. })
            .sum::<f64>())
        * h
        / 3.
}
#[test]
fn absolute_thermal_values_integrals_and_derivatives() {
    for (form, [cp, h, s]) in heat_cases() {
        let c = correlation(form);
        let value = |t| ideal::thermal(&c, t, 2e5).unwrap();
        let v = ideal::thermal(&c, J::seed(550., &[1., 0.]), 2e5).unwrap();
        check(v.cp.center(), cp);
        check(v.h.center(), h);
        check(v.s.center(), s);
        check(v.h.get(1), cp);
        check(v.s.get(1), cp / 550.);
        check(ideal::thermal(&c, 550., 1e5).unwrap().s - s, R * 2f64.ln());
        let a = value(450.);
        let b = value(650.);
        close(b.h - a.h, integrate(450., 650., |t| value(t).cp), 1e-10);
        close(b.s - a.s, integrate(450., 650., |t| value(t).cp / t), 1e-10);
    }
}
#[test]
fn anchored_limits_and_repeated_series() {
    let osc = correlation(OscillatorSum(vec![2., 0., 3., 800.], anchor(1.)));
    let l = 2f64.ln();
    let v = ideal::thermal(&osc, 800. / l, 1e5).unwrap();
    check(v.cp, 12. * l * l);
    check(v.h, 4800.);
    check(v.s, 12. * l);
    let zero = correlation(HyperbolicFive([3., 4., 0., 5., 0.], anchor(250.)));
    let v = ideal::thermal(&zero, 500., 1e5).unwrap();
    check(v.cp, 7.);
    check(v.h, 1750.);
    check(v.s, 7. * l);
    let six = correlation(ScaledPolynomial(
        [0., 1., 1., 1., 1., 1., 1.],
        anchor(0.0005),
    ));
    let v = ideal::thermal(&six, 0.001, 1e5).unwrap();
    let cp = |t: f64| (t / (1. + t)).powi(6);
    close(v.h, integrate(0.0005, 0.001, cp), 1e-10);
    close(v.s, integrate(0.0005, 0.001, |t| cp(t) / t), 1e-10);
    for (form, _) in heat_cases().into_iter().take(2) {
        let c = correlation(form);
        for t in [450., 1068.68, 2000., 1068.679, 1068.681, 450.] {
            let v = ideal::thermal(&c, Taylor::<f64, 6>::seed(t, t), 1e5).unwrap();
            let mut entropy = 0.;
            for k in 1..=5 {
                entropy = (v.cp.get(k - 1) - (k - 1) as f64 * entropy) / k as f64;
                close(v.h.get(k), t * v.cp.get(k - 1) / k as f64, 1e-10);
                close(v.s.get(k), entropy, 1e-10);
            }
        }
    }
}
#[test]
fn entropy_switches_and_degree_sixty() {
    let mut a = vec![0.; 61];
    a[60] = 200f64.powi(-60);
    let c = correlation(Polynomial(a, anchor(400.)));
    for u in [-0.51, -0.5, -0.49, 0.49, 0.5, 0.51] {
        let t = 400. * (1. + u);
        let s = ideal::thermal(&c, t, 1e5).unwrap().s;
        let expected = (0..400)
            .map(|j| (2. * u).powi(60) * u * (-u).powi(j) / f64::from(61 + j))
            .sum::<f64>();
        close(s, expected, 1e-12);
    }
    for k in [1, 3, 12, 60] {
        let mut a = vec![0.; k + 1];
        a[k] = 400f64.powi(-(k as i32));
        let c = correlation(Polynomial(a, anchor(400.)));
        for boundary in [400. * (1. - (-1. / k as f64).exp()), 800.] {
            for t in [boundary.next_down(), boundary, boundary.next_up()] {
                let v = ideal::thermal(&c, J::seed(t, &[1., 0.]), 1e5).unwrap();
                close(v.s.get(1), v.cp.center() / t, 1e-10);
            }
        }
    }
}
#[test]
fn ideal_admission_and_mechanical_support() {
    let a = Interval {
        lower: 200.,
        upper: 400.,
        lower_inclusive: true,
        upper_inclusive: false,
        correlation: correlation(Polynomial(vec![30.], anchor(250.))),
    };
    let mut b = Interval {
        lower: 400.,
        upper: 600.,
        correlation: correlation(Polynomial(vec![40.], anchor(450.))),
        ..a.clone()
    };
    let intervals = [b.clone(), a.clone()];
    ideal::validate_intervals(&intervals).unwrap();
    assert_eq!(ideal::interval(&intervals, 400.).unwrap().lower, 400.);
    assert!(ideal::interval(&intervals, 600.).is_none());
    for (lower, owned) in [(399., true), (401., true), (400., false)] {
        b.lower = lower;
        b.lower_inclusive = owned;
        assert!(ideal::validate_intervals(&[a.clone(), b.clone()]).is_err());
    }
    assert!(ideal::validate_intervals(&[]).is_err());
    for form in [
        Polynomial(vec![], anchor(300.)),
        Polynomial(vec![30.], anchor(400.)),
        OscillatorSum(vec![1., 0., 2., 0.], anchor(300.)),
        OscillatorSum(vec![1., 0., 2.], anchor(300.)),
        ScaledPolynomial([1., 2., 0., 0., 0., 0., 0.], anchor(300.)),
        ScaledTemperatureEight([0.; 8], f64::NAN),
    ] {
        assert!(
            ideal::validate_intervals(&[Interval {
                correlation: correlation(form),
                ..a.clone()
            }])
            .is_err()
        );
    }
    assert!(matches!(
        ideal::thermal(
            &correlation(Polynomial(vec![1., f64::MAX], anchor(1.))),
            10.,
            1.
        ),
        Err(Failure::Arithmetic(_))
    ));
    let n = [0.25, 0.6, 0.];
    let v = 0.003;
    let r = 1.7;
    let expected = n[..2]
        .iter()
        .map(|&a: &f64| a * ((a / (v * r)).ln() - 1.))
        .sum();
    check(ideal::mechanical(&n, v, r, true).unwrap(), expected);
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(ideal::mechanical(&n, bad, r, true).is_err())
    }
    assert!(ideal::mechanical(&[-1.], v, r, false).is_err());
    let tiny = f64::MIN_POSITIVE / 1024.;
    for clamp in [true, false] {
        let arg = if clamp { f64::MIN_POSITIVE } else { tiny };
        assert_eq!(
            ideal::mechanical(&[tiny], 1., 1., clamp).unwrap(),
            tiny * (arg.ln() - 1.)
        );
    }
    assert!(matches!(
        ideal::mechanical(&[J::seed(0., &[1., 0.])], J::ONE, J::ONE, true),
        Err(Failure::Unavailable { .. })
    ));
}
fn polar<S: Scalar>(n: usize) -> Parameters<S> {
    let mut p = params(
        &[1.25, 1.75, 1.][..n],
        &[3.2, 3.9, 3.5][..n],
        &[220., 270., 300.][..n],
    );
    let f = Arc::make_mut(&mut p.fixed);
    f.dipole_count = vec![1., 0., 1.][..n].to_vec();
    f.quadrupole_count = vec![0., 1., 1.][..n].to_vec();
    p.dipole_moment_dipole_unit = [1.5, 0., 1.].map(S::from_f64)[..n].to_vec();
    p.quadrupole_moment_dipole_unit_angstrom = [0., 3.1, 2.].map(S::from_f64)[..n].to_vec();
    p
}
fn terms<S: Lanes>(p: &Parameters<S>, t: S, rho: S, x: &[S]) -> multipole::PolarTerms<S> {
    let g = prepare(p, t, rho, x);
    multipole::evaluate(t, x, p, &g, &mut Default::default()).unwrap()
}
#[test]
fn polar_family_references_and_modifiers() {
    let mut p = params(&[2.7447], &[3.2742], &[232.99]);
    p.dipole_moment_dipole_unit = vec![2.88];
    Arc::make_mut(&mut p.fixed).dipole_count = vec![1.];
    check(terms(&p, 300., 13300., &[1.]).dd.value, -1.0058669706645276);
    Arc::make_mut(&mut p.fixed).dipole_chain_policy = DipoleChainPolicy::RequireAtMostTwo;
    assert!(
        multipole::evaluate(
            300.,
            &[1.],
            &p,
            &prepare(&p, 300., 13300., &[1.]),
            &mut Default::default()
        )
        .is_err()
    );
    let mut p = params(&[2.2463], &[3.7852], &[296.24]);
    p.quadrupole_moment_dipole_unit_angstrom = vec![5.5907];
    Arc::make_mut(&mut p.fixed).quadrupole_count = vec![1.];
    check(terms(&p, 400., 9000., &[1.]).qq.value, -0.12881001685751126);
    let mut p = params(&[1.5131, 1.1504], &[3.1869, 3.3848], &[163.33, 91.4]);
    p.quadrupole_moment_dipole_unit_angstrom = vec![4.4, 1.43];
    Arc::make_mut(&mut p.fixed).quadrupole_count = vec![1., 1.];
    let reference = terms(&p, 240., 15000., &[0.7, 0.3]).qq;
    check(reference.value, -0.34307990637160435);
    p.k_ij_qq = vec![0., 0.1, 0.1, 0.];
    assert_eq!(
        terms(&p, 240., 15000., &[0.7, 0.3]).qq.value,
        reference.value
    );
    Arc::make_mut(&mut p.fixed).k_ij_qq_declared = vec![0, 1, 1, 0];
    let modified = terms(&p, 240., 15000., &[0.7, 0.3]).qq;
    assert_ne!(modified.a2, reference.a2);
    assert_eq!(modified.a3, reference.a3);
    let mut p = polar(2);
    let eval = |p: &Parameters<f64>| terms(p, 330., 8000., &[0.2, 0.8]).dq;
    let initial = eval(&p);
    Arc::make_mut(&mut p.fixed).k_ij_mu_q_declared = vec![0, 1, 1, 0];
    p.k_ij_mu_q = vec![0., 0., 0.2, 0.];
    assert_eq!(eval(&p).value, initial.value);
    p.k_ij_mu_q[1] = 0.25;
    check(eval(&p).a2, 0.75 * initial.a2);
    assert_eq!(eval(&p).a3, initial.a3);
}
#[test]
fn ordered_cross_reference_grid() {
    // FeOs 0.10.1 DQ35 matched-arithmetic rows from properties_multipole_checks.cpp.
    let cases = [
        (
            1.25,
            &[0.2, 0.8][..],
            100.,
            [
                -0.00017541401779075431,
                -1.096718744435258e-5,
                -0.0007008162646312566,
                -0.0007015215478279366,
            ],
        ),
        (
            1.25,
            &[0.2, 0.8][..],
            8000.,
            [
                -0.015897633720265432,
                -0.001072299945225214,
                -0.05283522479977702,
                -0.0583397658682029,
            ],
        ),
        (
            1.25,
            &[0.8, 0.2][..],
            100.,
            [
                -0.0001752401593575791,
                -1.0965631486496259e-5,
                -0.0006976535963067028,
                -0.0007009282649031769,
            ],
        ),
        (
            1.25,
            &[0.8, 0.2][..],
            8000.,
            [
                -0.012141077118070897,
                -0.000894544119995675,
                -0.030490293331035836,
                -0.04788765362803566,
            ],
        ),
        (
            3.0,
            &[0.2, 0.8][..],
            100.,
            [
                -6.292655279910253e-5,
                -3.93150071919323e-6,
                -0.00025185520426532063,
                -0.00025191827469596916,
            ],
        ),
        (
            3.0,
            &[0.2, 0.8][..],
            8000.,
            [
                -0.004897720099936746,
                -0.0003067003620338074,
                -0.019798723054939935,
                -0.019240135937907882,
            ],
        ),
        (
            3.0,
            &[0.8, 0.2][..],
            100.,
            [
                -6.297512420907366e-5,
                -3.933410445539264e-6,
                -0.00025249819982542946,
                -0.00025195355134399364,
            ],
        ),
        (
            3.0,
            &[0.8, 0.2][..],
            8000.,
            [
                -0.0048581840405355105,
                -0.0003000324114866623,
                -0.0204926239616995,
                -0.019361657636393737,
            ],
        ),
        (
            1.25,
            &[0.2, 0.5, 0.3][..],
            100.,
            [
                -0.0002872977402527798,
                -1.7985131467635648e-5,
                -0.0011436137753185226,
                -0.001147380380546415,
            ],
        ),
        (
            1.25,
            &[0.2, 0.5, 0.3][..],
            8000.,
            [
                -0.025272214093059357,
                -0.001863721940993091,
                -0.06969569682563431,
                -0.08717947660859086,
            ],
        ),
        (
            3.0,
            &[0.2, 0.5, 0.3][..],
            100.,
            [
                -0.00017576486117688327,
                -1.0996477124092532e-5,
                -0.0007012146271875521,
                -0.0007020530996854799,
            ],
        ),
        (
            3.0,
            &[0.2, 0.5, 0.3][..],
            8000.,
            [
                -0.016664813318675014,
                -0.0011810540422088442,
                -0.05135830156076209,
                -0.056753274489459236,
            ],
        ),
    ];
    for (m, x, rho, [full, half, twice_d, twice_q]) in cases {
        let mut p = polar(x.len());
        p.segment_count[0] = m;
        let value = terms(&p, 330., rho, x);
        close(value.dq.value, full, 1e-10);
        let ratio = 16. * half / full;
        let z = (1. - ratio) / (1. - ratio / 4.);
        close(value.dq.a2, full * (1. - z), 1e-10);
        close(value.dq.a3, z * full * (1. - z), 1e-10);
        for (d, q, expected) in [(0.5, 0.5, half), (2., 1., twice_d), (1., 2., twice_q)] {
            let mut other = p.clone();
            for v in &mut other.dipole_moment_dipole_unit {
                *v *= d
            }
            for v in &mut other.quadrupole_moment_dipole_unit_angstrom {
                *v *= q
            }
            close(terms(&other, 330., rho, x).dq.value, expected, 1e-10);
            let f = Arc::make_mut(&mut other.fixed);
            for v in &mut f.dipole_count {
                *v *= d * d
            }
            for v in &mut f.quadrupole_count {
                *v *= q * q
            }
            other
                .dipole_moment_dipole_unit
                .clone_from(&p.dipole_moment_dipole_unit);
            other
                .quadrupole_moment_dipole_unit_angstrom
                .clone_from(&p.quadrupole_moment_dipole_unit_angstrom);
            close(terms(&other, 330., rho, x).dq.value, expected, 1e-10);
        }
        let mut reverse = x.to_vec();
        reverse.reverse();
        let f = Arc::make_mut(&mut p.fixed);
        for a in [
            &mut p.segment_count,
            &mut p.sigma_constant,
            &mut p.dispersion_energy_over_k,
            &mut p.dipole_moment_dipole_unit,
            &mut p.quadrupole_moment_dipole_unit_angstrom,
            &mut f.dipole_count,
            &mut f.quadrupole_count,
        ] {
            a.reverse()
        }
        check(terms(&p, 330., rho, &reverse).total(), value.total());
    }
}
#[test]
fn individual_entrants_and_reuse() {
    let p = polar::<J>(3);
    let t = J::constant(330.);
    let rho = J::constant(8000.);
    let mut work = PolarWork::default();
    for host in [0, 1] {
        let mut x = [J::ZERO; 3];
        x[host] = J::ONE;
        let g = prepare(&p, t, rho, &x);
        assert_eq!(
            multipole::evaluate(t, &x, &p, &g, &mut work)
                .unwrap()
                .dq
                .value
                .center(),
            0.
        );
        for entrant in [1 - host, 2] {
            let mut moving = x;
            moving[entrant] = J::seed(0., &[1., 0.]);
            moving[host] -= moving[entrant];
            let g = prepare(&p, t, rho, &moving);
            let value = multipole::evaluate(t, &moving, &p, &g, &mut work)
                .unwrap()
                .dq
                .value;
            assert_eq!(work.guards.last().unwrap().entrant, Some(entrant));
            let slope = |h: f64| {
                let mut y = [0.; 3];
                y[host] = 1. - h;
                y[entrant] = h;
                terms(&polar(3), 330., 8000., &y).dq.value / h
            };
            close(value.get(1), 2. * slope(2.5e-5) - slope(5e-5), 1e-7);
        }
        x[1 - host] = J::seed(0., &[1., 0.]);
        x[2] = J::seed(0., &[0., 1.]);
        assert!(matches!(
            multipole::evaluate(t, &x, &p, &prepare(&p, t, rho, &x), &mut work),
            Err(Failure::Unavailable { .. })
        ));
    }
    let mut p = polar::<J>(2);
    let x = [J::ONE, J::ZERO];
    let g = prepare(&p, t, rho, &x);
    p.dipole_moment_dipole_unit[0] = J::ZERO;
    assert_eq!(
        multipole::evaluate(t, &x, &p, &g, &mut work)
            .unwrap()
            .dd
            .value
            .center(),
        0.
    );
    p.dipole_moment_dipole_unit[0] = J::seed(0., &[1., 0.]);
    assert!(multipole::evaluate(t, &x, &p, &g, &mut work).is_err());
    assert_eq!(
        work.guards[0].cause,
        Some(multipole::GuardCause::SimultaneousZero)
    );
}
const MASS: f64 = 0.0180153;
fn mixing<S: Scalar>() -> Parameters<S> {
    let mut p = Parameters {
        cation_pair_mixing: vec![S::from_f64(-0.2)],
        cation_triple_mixing: vec![S::from_f64(0.02)],
        ..Default::default()
    };
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number = vec![0, 1, 2, -1, 0];
    f.molar_mass_kg_per_mol = vec![MASS, 0.00694, 0.024305, 0.035453, 0.17034];
    f.cation_mixing = vec![IonMixing::new(0, 1, 2, 3)];
    p
}
fn mix<S: Lanes>(p: &Parameters<S>, x: &[S]) -> Result<S, Failure> {
    dispersion::cation_mixing(
        S::from_f64(298.15),
        x,
        p,
        &Geometry::default(),
        |_, _, _| unreachable!(),
        |_, _, _| unreachable!(),
    )
}
#[test]
fn overlapping_pairs_and_one_kg_four_ion_chart() {
    let mut p = mixing::<J>();
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number[4] = 1;
    f.cation_mixing.push(IonMixing::new(0, 2, 4, 3));
    p.cation_pair_mixing.push(J::constant(-0.3));
    p.cation_triple_mixing.push(J::ZERO);
    for (i, mu) in [0.05248 * MASS, -0.1512, -0.1356, 0.0016, -0.24]
        .into_iter()
        .enumerate()
    {
        let mut n = [1. / MASS, 0.2, 0.4, 1.1, 0.1].map(J::constant);
        n[i].set(1, 1.);
        check(mix(&p, &n).unwrap().get(1), mu)
    }
    let mut p = mixing::<J>();
    p.cation_pair_mixing[0] = J::constant(-0.2205);
    p.cation_triple_mixing[0] = J::constant(0.024);
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number[4] = -2;
    f.molar_mass_kg_per_mol[4] = 0.09606;
    let gradient = [0.032976 * MASS, -0.17064, -0.08532, 0.00192, 0.];
    let hessian = [
        [
            -0.063648 * MASS * MASS,
            0.16488 * MASS,
            0.08244 * MASS,
            -0.00384 * MASS,
            0.,
        ],
        [0.16488 * MASS, 0., -0.4266, 0.0096, 0.],
        [0.08244 * MASS, -0.4266, 0., 0.0048, 0.],
        [-0.00384 * MASS, 0.0096, 0.0048, 0., 0.],
        [0.; 5],
    ];
    for i in 0..5 {
        for j in 0..5 {
            let mut n = [1. / MASS, 0.2, 0.4, 0.6, 0.2].map(J::constant);
            n[i].set(1, 1.);
            n[j].set(2, 1.);
            let value = mix(&p, &n).unwrap();
            check(value.center(), -0.034128);
            check(value.get(1), gradient[i]);
            check(value.mixed(), hessian[i][j]);
        }
    }
}
#[test]
fn dry_and_wet_support_and_spectator() {
    let mut p = mixing::<f64>();
    let supports = [
        [0., 0., 0., 0., 1.],
        [0., 0.1, 0., 0.1, 0.8],
        [0., 0., 0.1, 0.2, 0.7],
        [0.9, 0.02, 0.02, 0.06, 0.],
    ];
    for i in [3, 0, 3, 0, 1, 2, 3, 2, 0] {
        let a = mix(&p, &supports[i]).unwrap();
        if i == 3 {
            assert!(a < 0.);
            continue;
        }
        assert_eq!(a, 0.);
        let mut v = supports[i].map(J::constant);
        v[if i == 1 { 2 } else { 1 }].set(1, 1.);
        assert!(matches!(
            mix(&mixing(), &v),
            Err(Failure::Unavailable { .. })
        ));
    }
    for amount in [0.1, 1e-200] {
        assert!(mix(&p, &[0., amount, amount, 0.3, 0.5]).is_err())
    }
    for solvent in [1., 1e-20] {
        for missing in [1, 2] {
            let mut n = [solvent, 0.1, 0.2, 0.3, 0.4].map(J::constant);
            n[missing] = J::ZERO;
            n[1].set(1, 1.);
            n[2].set(2, 1.);
            let w = MASS * solvent;
            let cross = -0.4 / w + 0.02 * 0.3 / (w * w);
            let v = mix(&mixing(), &n).unwrap();
            check(v.get(missing), n[3 - missing].center() * cross);
            check(v.mixed(), cross);
        }
    }
    p.cation_pair_mixing[0] = -0.2205;
    p.cation_triple_mixing[0] = 0.024;
    for amount in [1., 2.] {
        for mass in [0.17034, 0.34068] {
            Arc::make_mut(&mut p.fixed).molar_mass_kg_per_mol[4] = mass;
            let x = [1. / MASS, 0.2, 0.4, 1.35, amount];
            close(mix(&p, &x).unwrap(), -0.032688, 1e-15);
            let n = x.iter().sum::<f64>();
            check(mix(&p, &x.map(|a| a / n)).unwrap() * n, -0.032688);
        }
    }
    Arc::make_mut(&mut p.fixed).cation_mixing[0].additional_solvents = vec![4];
    let w = 1. + 0.34068;
    check(
        mix(&p, &[1. / MASS, 0.2, 0.4, 1.35, 1.]).unwrap(),
        0.08 * (-0.441 / w + 0.024 * 1.35 / (w * w)),
    );
}
#[test]
fn flattened_triples_and_unequal_charge_callback() {
    let mut p = mixing();
    let f = Arc::make_mut(&mut p.fixed);
    f.cation_mixing[0].form = ElectrostaticMixing::Unsymmetrical;
    f.cation_mixing[0].slope_law = 0;
    let mut liquid = IonMixing::new(0, 1, 2, 3);
    liquid.kernel = IonMixingKernel::L;
    liquid.counter_ions = vec![3, 4];
    f.cation_mixing.insert(0, liquid.clone());
    f.cation_mixing.push(liquid);
    p.cation_pair_mixing = vec![0., -0.2, 0.];
    p.cation_triple_mixing = vec![19., 23., 0.02, 29., 31.];
    let mut offsets = vec![];
    let g = Geometry {
        laws: vec![0.75],
        ..Default::default()
    };
    let value = dispersion::cation_mixing(
        298.15,
        &[1. / MASS, 0.2, 0.4, 1., 0.],
        &p,
        &g,
        |r, first, mass| {
            check(mass, 1.);
            offsets.push((r, first));
            Ok(0.5)
        },
        |r, slope, ionic| {
            assert_eq!(r, 1);
            check(slope, 0.75);
            check(ionic, 1.4);
            Ok(0.01)
        },
    )
    .unwrap();
    assert_eq!(offsets, [(0, 0), (2, 3)]);
    check(value, 1. + 0.08 * (-0.38 + 0.02));
    // A skipped dry legacy record still consumes its triple slot.
    let dry = dispersion::cation_mixing(
        298.15,
        &[0., 0.2, 0., 1., 0.],
        &p,
        &g,
        |_, first, _| Ok(first as f64),
        |_, _, _| unreachable!(),
    )
    .unwrap();
    check(dry, 3.);
}
fn repeated<S: Lanes>(t: S) -> [S; 5] {
    let c = S::from_f64;
    let p = polar(2);
    let x = [c(0.2), c(0.8)];
    let rho = c(8000.);
    let [h, d] = energy(&p, t, rho, &x);
    let v = terms(&p, t, rho, &x);
    [h, d, v.dd.value, v.qq.value, v.dq.value]
}
fn compare_width<B: Base, const N: usize, const K: usize>() {
    let t = B::from_f64(330.);
    let dt = B::from_f64(40.);
    let jet = repeated(Jet::<B, N>::seed(t, &vec![dt; K - 1]));
    let series = repeated(Taylor::<B, K>::seed(t, dt));
    for (a, b) in jet.iter().zip(series) {
        let expected = b.derivative(K - 1);
        let error = (a.mixed() - expected).abs();
        assert!(
            expected != B::ZERO && error <= B::from_f64(1e-12) * expected.abs(),
            "{error:?} relative to {expected:?}"
        );
    }
}
#[test]
fn repeated_labels_match_series_both_bases() {
    fn all<B: Base>() {
        compare_width::<B, 2, 2>();
        compare_width::<B, 4, 3>();
        compare_width::<B, 8, 4>();
        compare_width::<B, 16, 5>();
        compare_width::<B, 32, 6>()
    }
    all::<f64>();
    all::<WiderFloat>();
}

#[test]
fn chain_cap_ties_and_virial_limit() {
    let x = [0.2, 0.8].map(J::constant);
    let t = J::constant(330.);
    let rho = J::constant(8000.);
    for (length, family) in [(4., "pair"), (8., "triplet"), (2., "carrier")] {
        let mut p = polar::<J>(2);
        if length != 2. {
            p.segment_count[1] = J::ONE;
            p.dipole_moment_dipole_unit[1] = J::ONE;
            Arc::make_mut(&mut p.fixed).dipole_count[1] = 1.;
        }
        p.segment_count[0] = J::constant(length);
        assert!(terms(&p, t, rho, &x).total().is_finite());
        p.segment_count[0].set(1, 1.);
        let g = prepare(&p, t, rho, &x);
        assert!(
            matches!(multipole::evaluate(t,&x,&p,&g,&mut Default::default()),Err(Failure::Unavailable{cause,..}) if cause.contains(family))
        );
    }
    // Independent DD coefficient at zero density, including the uncapped
    // unlike mean sqrt(3) and the capped first pure chain.
    type Series = Taylor<f64, 3>;
    let mut p = polar::<Series>(2);
    p.segment_count = [3., 1.].map(Series::constant).to_vec();
    p.dipole_moment_dipole_unit[1] = Series::ONE;
    Arc::make_mut(&mut p.fixed).dipole_count[1] = 1.;
    let mut g = Geometry::default();
    let t = Series::constant(330.);
    let x = [0.2, 0.8].map(Series::constant);
    geometry::prepare(t, Series::seed(0., 1.), &x, &p, Mode::Vacuum, &mut g).unwrap();
    let dd = multipole::evaluate(t, &x, &p, &g, &mut Default::default())
        .unwrap()
        .dd;
    let mut expected = 0.;
    for i in 0..2 {
        for j in 0..2 {
            let m = p.segment_count[i].center() * p.segment_count[j].center();
            let length = m.sqrt().min(2.);
            let f = (length - 1.) / length;
            let h = f * (length - 2.) / length;
            let j2 = 0.3043504 + 0.9534641 * f - 1.1610080 * h
                + (0.2187939 - 0.5873164 * f + 3.4869576 * h)
                    * (p.dispersion_energy_over_k[i].center()
                        * p.dispersion_energy_over_k[j].center())
                    .sqrt()
                    / 330.;
            let size = (p.sigma_constant[i].center() + p.sigma_constant[j].center()) / 2.;
            let scale = epcsaft_core::physical_constants::DIPOLE_UNIT_SQUARED_J_ANGSTROM3
                / epcsaft_core::physical_constants::PARTICLE_THERMAL_ENERGY_J_PER_K;
            expected -= PI * DENSITY * x[i].center() * x[j].center() * j2 / size.powi(3)
                * (p.dipole_moment_dipole_unit[i].center()
                    * p.dipole_moment_dipole_unit[j].center()
                    * scale
                    / 330.)
                    .powi(2)
                / m;
        }
    }
    check(dd.value.get(1), expected);
    check(dd.value.get(2), dd.a2.get(2) + dd.a3.get(2));
}

#[test]
fn quadrupole_pole_brackets() {
    use epcsaft_core::physical_constants::{
        DIPOLE_UNIT_SQUARED_J_ANGSTROM3, PARTICLE_THERMAL_ENERGY_J_PER_K,
    };
    let mut p = params(&[1., 1.], &[3.5, 3.5], &[330., 330.]);
    p.quadrupole_moment_dipole_unit_angstrom =
        vec![
            (4. * 330. * PARTICLE_THERMAL_ENERGY_J_PER_K * 3.5f64.powi(5)
                / DIPOLE_UNIT_SQUARED_J_ANGSTROM3)
                .sqrt();
            2
        ];
    p.k_ij_qq = vec![0., 1.92, 1.92, 0.];
    let f = Arc::make_mut(&mut p.fixed);
    f.k_ij_qq_declared = vec![0, 1, 1, 0];
    f.quadrupole_count = vec![1., 1.];
    let x = [0.5, 0.5];
    let packing = prepare(&p, 330., 1., &x).eta;
    for eta in [0.002, 0.05, 0.096, 0.19] {
        let q = terms(&p, 330., eta / packing, &x).qq;
        assert_eq!(q.a2 > q.a3, eta == 0.05);
    }
}

#[test]
fn declared_cross_actions_and_ionic_packing() {
    let t = J::constant(330.);
    let rho = J::constant(8000.);
    let x = [0.2, 0.8].map(J::constant);
    let mut p = polar::<J>(2);
    let f = Arc::make_mut(&mut p.fixed);
    f.quadrupole_count[0] = 1.;
    p.quadrupole_moment_dipole_unit_angstrom[0] = J::constant(2.3);
    p.k_ij_qq = vec![
        J::ZERO,
        J::seed(0., &[1., 0.]),
        J::seed(0., &[1., 0.]),
        J::ZERO,
    ];
    p.k_ij_mu_q = vec![J::ZERO, J::seed(0., &[0., 1.]), J::ZERO, J::ZERO];
    let undeclared = terms(&p, t, rho, &x);
    assert_eq!(undeclared.qq.a2.get(1), 0.);
    assert_eq!(undeclared.dq.a2.get(2), 0.);
    let f = Arc::make_mut(&mut p.fixed);
    f.k_ij_qq_declared = vec![0, 1, 1, 0];
    f.k_ij_mu_q_declared = vec![0, 1, 1, 0];
    let declared = terms(&p, t, rho, &x);
    assert_eq!(declared.total().center(), undeclared.total().center());
    // Switching off the selected pair changes only its second-order summand.
    p.k_ij_qq[1] = J::ONE;
    p.k_ij_qq[2] = J::ONE;
    p.k_ij_mu_q[1] = J::ONE;
    let removed = terms(&p, t, rho, &x);
    for (term, off, lane) in [(declared.qq, removed.qq, 1), (declared.dq, removed.dq, 2)] {
        check(term.a2.get(lane), off.a2.center() - term.a2.center());
        assert_eq!(term.a3.get(lane), 0.);
        let a = term.a2.center();
        let b = term.a3.center();
        check(
            term.value.get(lane),
            term.a2.get(lane) * a * (a - 2. * b) / (a - b).powi(2),
        );
    }
    let mut p = binary::<J>();
    Arc::make_mut(&mut p.fixed).charge_number[1] = 1;
    p.packing_diameter_angstrom[1] = J::seed(3., &[1., 1.]);
    let g = prepare(&p, t, rho, &x);
    check(g.m_moments[3].get(1), 0.8 * 2.457 * 3. * 9.);
    check(g.m_moments[3].mixed(), 0.8 * 2.457 * 6. * 3.);
    Arc::make_mut(&mut p.fixed).molecular_ion = vec![0, 1];
    assert_eq!(prepare(&p, t, rho, &x).m_moments[3].get(1), 0.);
}

#[test]
fn fixed_isotherm_reuses_only_density_independent_factors() {
    use epcsaft_eos::{State, helmholtz::VolumePath, multipole::PolarPath};
    type V = Taylor<f64, 4>;
    type D = Taylor<f64, 5>;
    let t = V::from_f64(340.);
    let x = vec![V::from_f64(0.3), V::from_f64(0.7)];
    let p = polar(2);
    let mut path = VolumePath::new(t, x.clone(), p.clone());
    let mut guard = PolarPath::new(
        D::from_f64(340.),
        vec![D::from_f64(0.3), D::from_f64(0.7)],
        polar(2),
    );
    for density in [10., 12500., 1000.] {
        let volume = V::seed(1. / density, 1.);
        let state = State::new(t, volume, x.clone());
        let fresh = epcsaft_eos::energy(&state, &p, &mut Default::default()).unwrap();
        assert_eq!(
            path.residual(volume).unwrap().coefficients(),
            fresh.residual.coefficients()
        );
        let rho = D::seed(density, density / 2.);
        let (polar_terms, _) = guard.at(rho).unwrap();
        let reference = terms(
            &polar(2),
            D::from_f64(340.),
            rho,
            &[D::from_f64(0.3), D::from_f64(0.7)],
        );
        for (a, b) in [
            (polar_terms.dd, reference.dd),
            (polar_terms.qq, reference.qq),
            (polar_terms.dq, reference.dq),
        ] {
            assert_eq!(a.a2.coefficients(), b.a2.coefficients());
            assert_eq!(a.a3.coefficients(), b.a3.coefficients());
        }
        assert!(matches!(
            path.residual(V::seed(1. / 1e6, 1.)),
            Err(Failure::Domain(_))
        ));
        assert!(matches!(
            guard.at(D::seed(1e6, 1.)),
            Err(Failure::Domain(_))
        ));
    }
}
