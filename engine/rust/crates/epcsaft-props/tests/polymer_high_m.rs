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

fn inversion(md: &HelmholtzModel, t: f64, target: f64, replay: Option<f64>) -> Stop {
    let mut ws = DensityWorkspace::default();
    let p = md.parameters();
    let m = p.segment_count[0];
    let opts = md.solver_options();
    let root = density_root(
        p,
        opts,
        t,
        target,
        &[1.],
        DensityRequest {
            branch: Liquid,
            ..Default::default()
        },
        &mut ws,
    )
    .unwrap();
    let scan =
        density_diagnostics(p, opts, t, target, &[1.], &Default::default(), &mut ws).unwrap();
    let rho = root.molar_density;
    let c = &root.pressure_closure;
    let wide = |rho| wider_pressure(p, t, rho, &[1.], &mut Default::default()).unwrap();
    let direct = wide(rho);
    let point = if root.pressure_replayed {
        direct.clone()
    } else {
        isothermal_pressure_series(p, t, rho, &[1.], &mut ws).unwrap()
    };
    let rt = R * t;
    let stop = classify_pressure(&point, c, TOL, rt, false);
    let limit = pressure_limit(rho, rt, target, TOL.value);
    let half = (rho.next_up() - rho) * point.slope / 2.;
    let total = c.signed_residual_pa.abs() + point.uncertainty;
    println!(
        "A13 root m={m} T={t} P={target} replay={replay:?} rho={rho} stop={stop:?} r={} |r|/P={} half_ulp*dPdrho={half} u_P={} pressure_limit={limit} direct_r={} witness={:?} scan={} roots={:?}",
        c.signed_residual_pa,
        c.relative_residual,
        point.uncertainty,
        direct.pressure - target,
        c.witness,
        scan.stop,
        scan.pressure_roots
    );
    assert_eq!(root.convergence.stop, stop);
    assert_eq!(point.pressure, c.achieved_pressure_pa);
    assert_eq!(scan.coverage, DensityDiagnosticCoverage::Complete);
    let liquid = scan
        .pressure_roots
        .iter()
        .rev()
        .find(|q| q.mechanical_sign > 0)
        .unwrap();
    assert!((rho / liquid.molar_density - 1.).abs() <= TOL.value && point.slope > 0.);
    if let Some(r) = replay {
        assert!((rho / r - 1.).abs() <= TOL.value)
    }
    assert_eq!(c.requested_tolerance_met, total <= limit);
    match stop {
        Stop::Converged => {
            assert!(total <= limit);
            let replay_total = (direct.pressure - target).abs() + direct.uncertainty;
            if replay_total > limit {
                // Retain a separate miss when the ordinary series accepts a
                // coordinate whose wider, direct pressure exceeds the limit.
                let neighbor = wide(if direct.pressure > target {
                    rho.next_down()
                } else {
                    rho.next_up()
                });
                let adjacent = pressure_closure(&neighbor, rt, target, TOL.value);
                println!(
                    "UNRESOLVED direct replay #471 m={m} T={t} P={target} replay_total/limit={} u_P={} ordinary_to_wide={} adjacent={adjacent:?}",
                    replay_total / limit,
                    direct.uncertainty,
                    direct.pressure - point.pressure
                );
                assert_eq!((m, t, target), (1000., 450., 1e5));
                assert!(!root.pressure_replayed && adjacent.requested_tolerance_met);
            }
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
                point.uncertainty / limit,
                root.convergence.cause
            );
            assert!(total > limit && c.witness.is_none() && half > limit);
        }
        other => panic!("{other:?}"),
    }
    if m == 10000. && !c.requested_tolerance_met {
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
    let mut unresolved = vec![];
    let mut unexpected = vec![];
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
                if stop == Stop::Stalled {
                    unresolved.push((m, t, source.is_some(), target));
                    if !(m == 10000. && source.is_some() || (m, t, target) == (1000., 300., 1e8)) {
                        unexpected.push((m, t, target, stop));
                    }
                } else if stop == Stop::ConvergedToFloor && m != 10000. {
                    unexpected.push((m, t, target, stop));
                }
            }
        }
    }
    println!("A13 unresolved={unresolved:?}");
    assert!(unexpected.is_empty(), "{unexpected:?}");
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
