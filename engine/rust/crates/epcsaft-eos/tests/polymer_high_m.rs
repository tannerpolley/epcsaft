//! Synthetic long-chain qualification, #468 A5, A13 and A14.
use epcsaft_core::{
    Parameters, Scalar, Taylor,
    convergence::difference_check,
    numerical_policy::{ASSOCIATION_ACTION_RESIDUAL, ASSOCIATION_RESIDUAL, DENSITY_ROOT_RESIDUAL},
    physical_constants::NUMBER_DENSITY_PER_ANGSTROM3 as UNIT,
};
use epcsaft_eos::{
    State, Workspace,
    association::{Center, Work, solve_sites},
    association_plan::classify,
    dispersion, energy,
    geometry::{self, Geometry, Mode},
};
use std::sync::Arc;

fn polymer<S: Scalar>(m: f64, binary: bool, nu: i32, self_bond: bool) -> Parameters<S> {
    let c = S::from_f64;
    let mut p = Parameters::default();
    if binary {
        p.segment_count.push(c(3.0576));
        p.sigma_constant.push(c(3.7983));
        p.dispersion_energy_over_k.push(c(236.77));
    }
    p.segment_count.push(c(m));
    p.sigma_constant.push(c(3.8));
    p.dispersion_energy_over_k.push(c(200.));
    let n = p.segment_count.len();
    p.l_ij = vec![S::ZERO; n * n];
    p.k_ij = if binary {
        vec![S::ZERO, c(0.05), c(0.05), S::ZERO]
    } else {
        vec![S::ZERO]
    };
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number = vec![0; n];
    if nu > 0 {
        let sites = if self_bond { 1 } else { 2 };
        f.site_component = vec![(n - 1) as i32; sites];
        f.site_multiplicity = vec![nu; sites];
        f.association_active = if self_bond { vec![1] } else { vec![0, 1, 1, 0] };
        let pair = |value| {
            f.association_active
                .iter()
                .map(|&a| c(value * f64::from(a)))
                .collect()
        };
        p.association_energy_over_k = pair(2000.);
        p.association_volume = pair(0.02);
    }
    p
}

// At one mol/m³ the packing fraction is the molar packing coefficient.
fn volume(p: &Parameters, t: f64, x: &[f64], eta: f64) -> f64 {
    let mut g = Geometry::default();
    geometry::prepare(t, 1., x, p, Mode::Physical, &mut g).unwrap();
    g.eta / eta
}

#[test]
fn dispersion_cancellation() {
    let mut max_ratio = 0f64;
    for m in [64., 100., 1000., 10000.] {
        let p = polymer(m, false, 0, false);
        for t in [300., 450.] {
            for eta in [0.05, 0.30, 0.50] {
                let v = volume(&p, t, &[1.], eta);
                let mut w = Workspace::default();
                let a = energy(&State::new(t, v, vec![1.]), &p, &mut w).unwrap();
                let c1 = dispersion::evaluate(t, &[1.], &p, &w.geometry).unwrap().c1;
                let e = w.geometry.eta;
                let u = 1. - e;
                let ma = m * (8. * e - 2. * e * e) / u.powi(4);
                let mb = (1. - m) * (20. * e - 27. * e * e + 12. * e.powi(3) - 2. * e.powi(4))
                    / (u * (2. - e)).powi(2);
                let ratio = (1. + ma.abs() + mb.abs()) / (1. + ma + mb).abs();
                max_ratio = max_ratio.max(ratio);
                println!(
                    "A13 m={m} T={t} eta={eta} Ares/RT={} C1={c1} cancellation={ratio}",
                    a.residual
                );
                assert!(a.residual.is_finite() && c1 > 0.);
                assert!((c1 * (1. + ma + mb) - 1.).abs() <= DENSITY_ROOT_RESIDUAL.value);
            }
        }
    }
    println!("A13 max_cancellation={max_ratio}");
}

fn site_error(q: f64, x: &[f64]) -> f64 {
    let exact = 2. / (1. + (1. + 4. * q).sqrt());
    assert!(!x.is_empty() && x.iter().all(|&v| v > 0. && v <= 1.));
    x.iter().map(|v| (v - exact).abs()).fold(0., f64::max)
}

#[test]
fn site_kernel() {
    for self_bond in [false, true] {
        for nu in [1, 100, 1000, 10000] {
            let p = polymer::<f64>(100., false, nu, self_bond);
            let r = 10. * UNIT;
            for q in [1e-2, 1e4, 1e8] {
                let delta: Vec<_> = p
                    .fixed
                    .association_active
                    .iter()
                    .map(|&a| f64::from(a) * q / (r * f64::from(nu)))
                    .collect();
                let center = Center {
                    p: &p.fixed,
                    x: &[1.],
                    delta: &delta,
                    mode: Mode::Physical,
                    t: 400.,
                    rho: 10.,
                    r,
                    eta: 0.,
                };
                let mut w = Work::<f64>::default();
                let x = solve_sites(
                    &center,
                    &classify(&p.fixed, &[]),
                    &Default::default(),
                    None,
                    false,
                    &mut w,
                )
                .unwrap();
                assert_eq!(x.len(), p.site_count());
                let err = site_error(q, &x);
                println!(
                    "A14 kernel self={self_bond} nu={nu} q={q} X={x:?} error={err} residual={}",
                    w.diagnostics.record.residual
                );
                assert!(err <= ASSOCIATION_RESIDUAL.value);
            }
        }
    }
}

#[test]
fn implicit_sites_in_full_eos() {
    type D = Taylor<f64, 4>;
    for (m, nu, self_bond) in [100, 1000, 10000]
        .into_iter()
        .flat_map(|m| [(m, 1, false), (m, m, false)])
        .chain([(100, 10000, false), (100, 10000, true)])
    {
        let m = f64::from(m);
        let v = volume(&polymer(m, false, nu, self_bond), 400., &[1.], 0.40);
        let p = polymer(m, false, nu, self_bond);
        let s = State::new(D::seed(400., 1.), D::seed(v, 0.01 * v), vec![D::ONE]);
        let mut w = Workspace::default();
        let a = energy(&s, &p, &mut w).unwrap();
        // Pure hard-sphere contact at eta = 0.40, sigma-cubed convention.
        let contact = (1. - 0.40 / 2.) / (1_f64 - 0.40).powi(3);
        let delta = contact * (2000_f64 / 400.).exp_m1() * 3.8_f64.powi(3) * 0.02;
        let q = UNIT / v * f64::from(nu) * delta;
        let x: Vec<_> = a.site_fraction.iter().map(|v| v.center()).collect();
        assert_eq!(x.len(), p.site_count());
        let err = site_error(q, &x);
        let diag = &w.association.diagnostics;
        println!(
            "A14 full m={m} nu={nu} self={self_bond} q={q} X={x:?} error={err} order={} action={:?}",
            diag.available_order, diag.worst
        );
        assert!(q > 0. && err <= ASSOCIATION_RESIDUAL.value);
        assert!(
            diag.available_order == 3
                && diag.worst.scale > 0.
                && diag.worst.normalized <= ASSOCIATION_ACTION_RESIDUAL.value
        );
    }
}

#[test]
fn third_order_associating_binary() {
    type D = Taylor<f64, 4>;
    for m in [100., 1000., 10000.] {
        let xp = 1. / (1. + m);
        let v = volume(&polymer(m, true, 1, false), 400., &[1. - xp, xp], 0.40);
        let p = polymer(m, true, 1, false);
        let action = |h: f64, order| {
            let seed = |x, d| D::seed(x + h * d, d);
            let s = State::new(
                seed(400., 1.),
                seed(v, 0.01 * v),
                vec![seed(1. - xp, -0.1 * xp), seed(xp, 0.1 * xp)],
            );
            // Fresh workspace at both displacements forces a new site solve.
            let a = energy(&s, &p, &mut Workspace::default()).unwrap();
            assert!(a.association.center() < 0.);
            a.residual.derivative(order)
        };
        let h = 1e-5;
        let (plus, minus) = (action(h, 2), action(-h, 2));
        let check = difference_check(
            format!("A5 m={m}"),
            action(0., 3),
            plus,
            minus,
            f64::EPSILON * plus.abs(),
            f64::EPSILON * minus.abs(),
            h,
            1e-6,
            10.,
        )
        .unwrap();
        println!("{check:?}");
        assert_eq!(check.status, "passed");
    }
}
