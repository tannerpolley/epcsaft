//! #468 A13. Pressure and slope in Pa and Pa m³/mol, density in mol/m³.
use epcsaft_core::{
    convergence::Stop, numerical_policy::DENSITY_ROOT_RESIDUAL as TOL,
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eos::{State, energy, helmholtz::VolumePath};
use epcsaft_props::{
    HelmholtzModel,
    actions::{PressureActionDirection, PropertyObservable::LogFugacityCoefficient},
    density::{DensityBranch::Liquid, *},
    reference::MixingStatus,
};
use std::sync::Arc;
mod common;

fn pure(m: f64, sigma: f64, eps: f64) -> HelmholtzModel {
    common::model(&[0], |p| {
        p.segment_count[0] = m;
        p.sigma_constant[0] = sigma;
        p.dispersion_energy_over_k[0] = eps;
    })
}

fn two_b(m: f64, sigma: f64, eps: f64, sites: i32, energy: f64, volume: f64) -> HelmholtzModel {
    common::model(&[0], |p| {
        p.segment_count[0] = m;
        p.sigma_constant[0] = sigma;
        p.dispersion_energy_over_k[0] = eps;
        let f = Arc::make_mut(&mut p.fixed);
        f.site_component = vec![0, 0];
        f.site_multiplicity = vec![sites, sites];
        f.association_active = vec![0, 1, 1, 0];
        p.association_energy_over_k = vec![0., energy, energy, 0.];
        p.association_volume = vec![0., volume, volume, 0.];
    })
}

fn liquid_request() -> DensityRequest {
    DensityRequest {
        branch: Liquid,
        ..Default::default()
    }
}

// In all four unresolved cases the published density is the lower endpoint.
fn failed_lower_witness(lo: &PressurePoint, hi: &PressurePoint, rt: f64, target: f64) {
    assert_eq!(lo.density.next_up(), hi.density);
    assert!(lo.pressure <= target && hi.pressure >= target);
    let width = hi.density - lo.density;
    let curve = lo.curvature.abs().max(hi.curvature.abs());
    let defect = ((hi.pressure - lo.pressure) - width * (lo.slope + hi.slope) * 0.5).abs()
        + width * width * curve;
    let limit = pressure_limit(lo.density, rt, target, TOL.value);
    let lower = lo.pressure - target + lo.uncertainty + defect;
    println!(
        "lower/limit={} defect={defect} upper_r={}",
        lower / limit,
        hi.pressure - target
    );
    assert!(lower >= -limit);
}

fn inversion(md: &HelmholtzModel, t: f64, target: f64, replay: Option<f64>) -> Stop {
    let mut ws = DensityWorkspace::default();
    let p = md.parameters();
    let m = p.segment_count[0];
    let opts = md.solver_options();
    let root = density_root(p, opts, t, target, &[1.], liquid_request(), &mut ws).unwrap();
    let scan =
        density_diagnostics(p, opts, t, target, &[1.], &Default::default(), &mut ws).unwrap();
    let rho = root.molar_density;
    let c = &root.pressure_closure;
    let wide = |rho| wider_pressure(p, t, rho, &[1.], &mut Default::default()).unwrap();
    let direct = wide(rho);
    assert!(root.pressure_replayed, "m={m} T={t} P={target}");
    let ord = isothermal_pressure_series(p, t, rho, &[1.], &mut ws).unwrap();
    assert!((direct.pressure - ord.pressure).abs() <= ord.uncertainty + direct.uncertainty);
    let rt = R * t;
    let stop = classify_pressure(&direct, c, TOL, rt, false);
    let limit = pressure_limit(rho, rt, target, TOL.value);
    let half = (rho.next_up() - rho) * direct.slope / 2.;
    let total = c.signed_residual_pa.abs() + direct.uncertainty;
    println!(
        "A13 root m={m} T={t} P={target} replay={replay:?} rho={rho} stop={stop:?} r={} |r|/P={} half_ulp*dPdrho={half} u_P={} pressure_limit={limit} ordinary={} ordinary_u={} witness={:?} scan={} roots={:?}",
        c.signed_residual_pa,
        c.relative_residual,
        direct.uncertainty,
        ord.pressure,
        ord.uncertainty,
        c.witness,
        scan.stop,
        scan.pressure_roots
    );
    assert_eq!(root.convergence.stop, stop);
    assert_eq!(direct.pressure, c.achieved_pressure_pa);
    assert_eq!(scan.coverage, DensityDiagnosticCoverage::Complete);
    let liquid = scan
        .pressure_roots
        .iter()
        .rev()
        .find(|q| q.mechanical_sign > 0)
        .unwrap();
    assert!((rho / liquid.molar_density - 1.).abs() <= TOL.value && direct.slope > 0.);
    if let Some(r) = replay {
        assert!((rho / r - 1.).abs() <= TOL.value)
    }
    assert_eq!(c.requested_tolerance_met, total <= limit);
    match stop {
        Stop::Converged => {
            assert!(total <= limit);
            assert!((direct.pressure - target).abs() + direct.uncertainty <= limit);
        }
        Stop::ConvergedToFloor => {
            let w = c.witness.as_ref().unwrap();
            assert_eq!(w.lower_density.next_up(), w.upper_density);
            assert!(rho == w.lower_density || rho == w.upper_density);
            assert!(
                pressure_witness(
                    &wide(w.lower_density),
                    &wide(w.upper_density),
                    rt,
                    target,
                    TOL.value,
                    None
                )
                .is_some()
            );
            assert!(total > limit);
        }
        Stop::Stalled => {
            // At fixed packing, rho and the rho RT tolerance shrink as 1/m.
            println!(
                "UNRESOLVED density follow-up to #471 m={m} T={t} P={target} total/limit={} half_step/limit={} u_P/limit={} cause={}",
                total / limit,
                half / limit,
                direct.uncertainty / limit,
                root.convergence.cause
            );
            assert!(total > limit && c.witness.is_none() && half > limit);
            failed_lower_witness(&direct, &wide(rho.next_up()), rt, target);
            if m == 10000. {
                assert!((direct.pressure.abs().next_up() - direct.pressure.abs()) * 0.5 > limit);
            }
        }
        other => panic!("{other:?}"),
    }
    if m == 10000. {
        let reference = md.close_reference(t, target, &[1.], Liquid).unwrap();
        println!(
            "A13 reference m={m} T={t} P={target} {:?} {}",
            reference.status, reference.cause
        );
        assert_eq!(reference.status, MixingStatus::DensityUnavailable);
        assert_eq!(
            reference.cause,
            "pressure closure or regular density response unavailable"
        );
    }
    stop
}

#[test]
fn liquid_density_ladder() {
    let mut counts = [0; 3];
    for m in [64., 100., 1000., 10000.] {
        let md = pure(m, 3.8, 200.);
        let p = md.parameters();
        for t in [300., 450.] {
            let mut ws = DensityWorkspace::default();
            let coef = density_bounds(p, t, 1e5, &[1.], &mut ws)
                .unwrap()
                .packing_coefficient;
            let mut targets = vec![(1e5, None), (1e7, None), (1e8, None)];
            for eta in [0.05, 0.30, 0.50] {
                let rho = eta / coef;
                let q = wider_pressure(p, t, rho, &[1.], &mut ws).unwrap();
                println!(
                    "A13 direct m={m} T={t} eta={eta} rho={rho} P={} positive={} dPdrho={} stable={}",
                    q.pressure,
                    q.pressure > 0.,
                    q.slope,
                    q.slope > 0.
                );
                assert_eq!(q.pressure > 0., eta == 0.5);
                assert_eq!(q.slope > 0., eta == 0.5 || (eta == 0.3 && t == 450.));
                if eta == 0.50 {
                    targets.push((q.pressure, Some(rho)))
                }
            }
            for (target, source) in targets {
                let stop = inversion(&md, t, target, source);
                let expected =
                    if (m, t, target) == (1000., 300., 1e8) || (m == 10000. && source.is_some()) {
                        Stop::Stalled
                    } else if m == 10000. {
                        Stop::ConvergedToFloor
                    } else {
                        Stop::Converged
                    };
                assert_eq!(stop, expected, "m={m} T={t} P={target}");
                match stop {
                    Stop::Converged => counts[0] += 1,
                    Stop::ConvergedToFloor => counts[1] += 1,
                    Stop::Stalled => counts[2] += 1,
                    _ => unreachable!(),
                }
            }
        }
    }
    assert_eq!(counts, [23, 6, 3]);
}

#[test]
fn high_site_count_cannot_certify_closure_or_floor() {
    let md = two_b(10000., 3.8, 200., 5000, 2000., 0.02);
    let (t, target) = (300., 1e5);
    let root = md.density_root(t, target, &[1.], liquid_request()).unwrap();
    let rho = root.molar_density;
    let wide =
        |rho| wider_pressure(md.parameters(), t, rho, &[1.], &mut Default::default()).unwrap();
    let direct = wide(rho);
    let limit = pressure_limit(rho, R * t, target, TOL.value);
    let residual = direct.pressure - target;
    println!(
        "B1 rho={rho} r={residual} u={} limit={limit} stop={:?}",
        direct.uncertainty, root.convergence.stop
    );
    assert!(!root.pressure_closure.requested_tolerance_met);
    assert!(residual.abs() + direct.uncertainty > limit);
    failed_lower_witness(&direct, &wide(rho.next_up()), R * t, target);
    assert_eq!(root.convergence.stop, Stop::Stalled);
}

#[test]
fn state_publication_preserves_wider_pressure() {
    let md = pure(1000., 3.8, 200.);
    let (t, target) = (450., 1e5);
    let root = md.density_root(t, target, &[1.], liquid_request()).unwrap();
    let state = md
        .state_at_pressure(
            t,
            target,
            &[1.],
            Liquid,
            None,
            false,
            false,
            Default::default(),
        )
        .unwrap();
    assert_eq!(state.molar_density, root.molar_density);
    assert_eq!(state.pressure, root.pressure_closure.achieved_pressure_pa);
    assert!(
        state
            .density_pressure_closure
            .as_ref()
            .unwrap()
            .requested_tolerance_met
    );

    let old_rho = root.molar_density.next_up().next_up();
    let mut ws = DensityWorkspace::default();
    let ord = isothermal_pressure_series(md.parameters(), t, old_rho, &[1.], &mut ws).unwrap();
    let wide = wider_pressure(md.parameters(), t, old_rho, &[1.], &mut ws).unwrap();
    assert_ne!(ord.pressure, wide.pressure);
    let old = md
        .state(t, old_rho, &[1.], false, Default::default())
        .unwrap();
    println!(
        "state rho={} P={} old_rho={old_rho} ordinary={} wide={} state={}",
        state.molar_density, state.pressure, ord.pressure, wide.pressure, old.pressure
    );
    assert_eq!(old.pressure.to_bits(), wide.pressure.to_bits());
}

#[test]
fn low_m_controls_need_no_wider_evaluations() {
    let water = two_b(1.2047, 2.7927, 353.95, 1, 2425.7, 0.04509);
    let decane = pure(4.6627, 3.8384, 243.87);
    let toluene = pure(2.8149, 3.7169, 285.69);
    for (md, branch, pressures) in [
        (&water, Liquid, &[1e3, 1e5, 1e7, 1e8][..]),
        (&decane, Liquid, &[1e5, 1e7]),
        (&toluene, Liquid, &[1e5, 1e7]),
        (&water, DensityBranch::Vapor, &[1.]),
    ] {
        for &target in pressures {
            let mut ws = DensityWorkspace::default();
            let root = density_root(
                md.parameters(),
                md.solver_options(),
                300.,
                target,
                &[1.],
                DensityRequest {
                    branch,
                    ..Default::default()
                },
                &mut ws,
            )
            .unwrap();
            assert_eq!(
                ws.wider_evaluations,
                0,
                "m={} P={target} {branch:?}",
                md.parameters().segment_count[0]
            );
            assert!(root.pressure_closure.requested_tolerance_met);
        }
    }
}

#[test]
fn secondary_polystyrene_like_isotherm() {
    // Secondary scaling anchor only. 0.0190 mol/g * 37000 g/mol.
    let md = pure(703., 4.107, 267.);
    let p = md.parameters();
    for t in [300., 450.] {
        let coef = density_bounds(p, t, 1e5, &[1.], &mut Default::default())
            .unwrap()
            .packing_coefficient;
        let mut path = VolumePath::new(t, vec![1.], p.clone());
        for eta in [0.05, 0.30, 0.50] {
            let v = coef / eta;
            let prepared = path.residual(v).unwrap();
            let direct = energy(&State::new(t, v, vec![1.]), p, &mut Default::default())
                .unwrap()
                .residual;
            println!("PS m=703 T={t} eta={eta} prepared={prepared} direct={direct}");
            assert!((prepared / direct - 1.).abs() <= TOL.value);
        }
    }
}

#[test]
fn associating_binary_identities() {
    let (t, p) = (400., 1e7);
    for m in [100., 1000., 10000.] {
        let md = common::model(&[0, 0], |p| {
            p.segment_count = vec![3.0576, m];
            p.sigma_constant = vec![3.7983, 3.8];
            p.dispersion_energy_over_k = vec![236.77, 200.];
            p.k_ij = vec![0., 0.05, 0.05, 0.];
            let f = Arc::make_mut(&mut p.fixed);
            f.molar_mass_kg_per_mol = vec![0.086177, 0.028 * m];
            f.site_component = vec![1, 1];
            f.site_multiplicity = vec![1, 1];
            f.association_active = vec![0, 1, 1, 0];
            p.association_energy_over_k = vec![0., 2000., 2000., 0.];
            p.association_volume = vec![0., 0.02, 0.02, 0.];
        });
        let xp = 1. / (1. + m);
        let x = [1. - xp, xp];
        let u = PressureActionDirection {
            composition: vec![-1., 1.],
            ..Default::default()
        };
        let action = md
            .pressure_actions(t, p, &x, Liquid, &[LogFugacityCoefficient], &[u])
            .unwrap();
        let [a, b] = [0, 1].map(|i| x[i] * action.results[i].action.unwrap());
        let gd = (a + b).abs() / (a.abs() + b.abs());
        // Rebuild at fixed density so ln Z and Z-1 share the EOS pressure.
        let rho = action.molar_density.unwrap();
        let s = md.state(t, rho, &x, false, Default::default()).unwrap();
        let z = s.compressibility_factor;
        let ar = s.residual_helmholtz;
        let phi = s.log_fugacity_coefficient.unwrap();
        let [u, v] = [0, 1].map(|i| x[i] * phi[i].unwrap());
        let e = (ar + (z - 1.) - z.ln() - u - v).abs()
            / (ar.abs() + (z - 1.).abs() + z.ln().abs() + u.abs() + v.abs());
        println!("binary m={m} rho={rho} Z={z} r_GD={gd} r_E={e}");
        assert!(gd <= 1e-11 && e <= 1e-12);
    }
}
