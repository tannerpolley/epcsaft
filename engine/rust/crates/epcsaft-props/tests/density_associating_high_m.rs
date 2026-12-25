//! #739. Liquid crossings of associating fluids, T in K and pressure in Pa.
use epcsaft_core::{
    Parameters,
    convergence::Stop,
    numerical_policy::{DENSITY_ROOT_RESIDUAL as TOL, SolverOption, SolverOptions},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
    trace::Trace,
};
use epcsaft_props::{
    HelmholtzModel,
    density::{DensityBranch::Liquid, *},
    reference::MixingStatus,
    workspace::{pop_trace, push_trace},
};
use std::sync::{Arc, Mutex};
mod common;

fn sites(p: &mut Parameters, k: i32, energy: f64, volume: f64) {
    let f = Arc::make_mut(&mut p.fixed);
    f.site_component = vec![0, 0];
    f.site_multiplicity = vec![k, k];
    f.association_active = vec![0, 1, 1, 0];
    p.association_energy_over_k = vec![0., energy, energy, 0.];
    p.association_volume = vec![0., volume, volume, 0.];
}

fn polymer(m: f64, k: i32) -> HelmholtzModel {
    common::model(&[0], |p| {
        p.segment_count[0] = m;
        p.sigma_constant[0] = 3.8;
        p.dispersion_energy_over_k[0] = 200.;
        sites(p, k, 2000., 0.02);
    })
}

// Held 2B water with dispersion energy varied for the stress cases.
fn water(energy: f64) -> HelmholtzModel {
    common::model(&[0], |p| {
        p.segment_count[0] = 1.204659;
        p.sigma_constant[0] = 2.7927;
        p.dispersion_energy_over_k[0] = energy;
        p.sigma_term_amplitude = vec![10.11, -1.417];
        let f = Arc::make_mut(&mut p.fixed);
        f.molar_mass_kg_per_mol[0] = 0.01801528;
        f.sigma_term_component = vec![0, 0];
        f.sigma_term_exponent = vec![-0.01775, -0.01146];
        sites(p, 1, 2425.6714, 0.0450989);
    })
}

fn liquid(
    md: &HelmholtzModel,
    opts: &SolverOptions,
    t: f64,
    target: f64,
    ws: &mut DensityWorkspace,
) -> Result<DensityRoot, DensityError> {
    density_root(
        md.parameters(),
        opts,
        t,
        target,
        &[1.],
        DensityRequest {
            branch: Liquid,
            ..Default::default()
        },
        ws,
    )
}

#[test]
fn adjacent_ordinary_crossings_require_wider_closure() {
    for (m, k, t, pressure) in [
        (300., 1, 300., None),
        (1000., 1, 300., Some(1e7)),
        (1000., 1, 450., Some(1e8)),
        (300., 150, 300., Some(1e8)),
        (300., 150, 300., None),
        (1000., 500, 300., Some(1e5)),
        (1000., 500, 450., Some(1e7)),
        (1000., 500, 450., Some(1e8)),
    ] {
        let md = polymer(m, k);
        let p = md.parameters();
        let opts = md.solver_options();
        let mut ws = DensityWorkspace::default();
        let target = pressure.unwrap_or_else(|| {
            let coef = density_bounds(p, t, 1e5, &[1.], &mut ws)
                .unwrap()
                .packing_coefficient;
            wider_pressure(p, t, 0.5 / coef, &[1.], &mut ws)
                .unwrap()
                .pressure
        });
        let root = liquid(&md, opts, t, target, &mut ws).unwrap();
        assert_eq!(root.convergence.stop, Stop::Converged);
        assert!(root.pressure_closure.requested_tolerance_met && root.pressure_replayed);
        let scan = density_diagnostics(
            p,
            opts,
            t,
            target,
            &[1.],
            &DensityDiagnosticRequest {
                max_seconds: None,
                ..Default::default()
            },
            &mut ws,
        )
        .unwrap();
        assert_eq!(scan.coverage, DensityDiagnosticCoverage::Complete);
        let reference = scan
            .pressure_roots
            .iter()
            .rev()
            .find(|q| q.mechanical_sign > 0)
            .unwrap();
        let rho = root.molar_density;
        assert!((rho / reference.molar_density - 1.).abs() <= TOL.value);
        let wide = wider_pressure(p, t, rho, &[1.], &mut Default::default()).unwrap();
        let total = (wide.pressure - target).abs() + wide.uncertainty;
        let limit = pressure_limit(rho, R * t, target, TOL.value);
        println!("A m={m} k={k} T={t} P={target} (|r|+u)/L={}", total / limit);
        assert!(wide.slope > 0. && total <= limit);
    }
}

#[test]
fn connected_wider_witness_replaces_ordinary_signs() {
    let floor = |md: &HelmholtzModel, t, target| {
        let root = liquid(md, md.solver_options(), t, target, &mut Default::default()).unwrap();
        assert_eq!(root.convergence.stop, Stop::ConvergedToFloor);
        assert!(!root.pressure_closure.requested_tolerance_met);
        let w = root.pressure_closure.witness.unwrap();
        assert!(root.molar_density == w.lower_density || root.molar_density == w.upper_density);
        let p = md.parameters();
        let wide = |rho| wider_pressure(p, t, rho, &[1.], &mut Default::default()).unwrap();
        let rebuilt = pressure_witness(
            &wide(w.lower_density),
            &wide(w.upper_density),
            R * t,
            target,
            TOL.value,
            None,
        )
        .unwrap();
        let limit = pressure_limit(root.molar_density, R * t, target, TOL.value);
        println!(
            "B m={} k={} T={t} P={target} witness/L=[{}, {}]",
            p.segment_count[0],
            p.fixed.site_multiplicity[0],
            rebuilt.lower_residual_pa / limit,
            rebuilt.upper_residual_pa / limit
        );
    };
    for (k, t, target) in [
        (1, 300., 1e5),
        (1, 300., 1e7),
        (1, 300., 1e8),
        (1, 450., 1e5),
        (1, 450., 1e8),
        (5000, 300., 1e7),
        (5000, 300., 1e8),
        (5000, 450., 1e5),
    ] {
        let md = polymer(10000., k);
        floor(&md, t, target);
        let reference = md.close_reference(t, target, &[1.], Liquid).unwrap();
        println!("reference={:?}", reference.status);
        assert_eq!(reference.status, MixingStatus::DensityUnavailable);
    }
    floor(&water(100000.), 298.15, 1e5);
}

#[test]
fn unproved_wider_refinement_retains_failure() {
    let md = water(10000.);
    let t = 60.;
    for (target, tol) in [(1e5, TOL.value), (1e7, TOL.value), (1e5, 1.5e-12)] {
        let mut opts = SolverOptions::default();
        if tol != TOL.value {
            opts.set(SolverOption::Density, tol).unwrap();
        }
        let mut ws = DensityWorkspace::default();
        let trace = Arc::new(Mutex::new(Trace::default()));
        push_trace(Arc::downgrade(&trace));
        let result = liquid(&md, &opts, t, target, &mut ws);
        pop_trace(&trace);
        let Err(DensityError::Structure(err)) = result else {
            panic!("{result:?}")
        };
        let first = err.first_numerical_failure.unwrap();
        println!(
            "unproved P={target} tol={tol} first={:?} {} wider={}",
            first.stop, first.cause, ws.wider_evaluations
        );
        assert!(ws.wider_evaluations > 0);
        if tol == TOL.value {
            continue;
        }
        // Only the ambiguous adjacent bracket should trigger this replay.
        let trace = trace.lock().unwrap();
        let bracket = &trace
            .events
            .iter()
            .find(|e| e.name == "density_selected_bracket")
            .unwrap()
            .values;
        assert_eq!(bracket[2].next_up(), bracket[3]);
        let [lo, hi] = [bracket[2], bracket[3]].map(|rho| {
            let p =
                isothermal_pressure_series(md.parameters(), t, rho, &[1.], &mut Default::default())
                    .unwrap();
            let rt = R * t;
            let total = (p.pressure - target).abs() + p.uncertainty;
            let limit = pressure_limit(rho, rt, target, tol);
            let publication = (2. * p.uncertainty + (rho.next_up() - rho) * p.slope.abs() / 2.)
                / pressure_limit(rho, rt, p.pressure.abs(), tol);
            println!(
                "ordinary rho={rho} publication={publication} (|r|+u)/L={}",
                total / limit
            );
            p
        });
        // selected() tests only the endpoint nearest the target, here the upper one.
        // Keep publication ratio logged rather than asserting !pressure_publication_replay
        // so this test stays compatible with #737's conditioning replay guard.
        assert!((hi.pressure - target).abs() < (lo.pressure - target).abs());
        assert!(
            (hi.pressure - target).abs() + hi.uncertainty
                < pressure_limit(hi.density, R * t, target, tol)
        );
    }
}

#[test]
fn wrong_sign_refuses_before_wider_refinement() {
    let md = water(90000.);
    let mut ws = DensityWorkspace::default();
    let result = liquid(&md, md.solver_options(), 298.15, 1e5, &mut ws);
    assert!(matches!(result, Err(DensityError::Structure(_))));
    println!("wrong sign wider={}", ws.wider_evaluations);
    assert_eq!(ws.wider_evaluations, 0);
}

#[test]
fn low_m_association_keeps_ordinary_closure() {
    let ordinary = |md: &HelmholtzModel, t, target| {
        let mut ws = DensityWorkspace::default();
        let root = liquid(md, md.solver_options(), t, target, &mut ws).unwrap();
        println!(
            "ordinary T={t} P={target} {:?} wider={}",
            root.convergence.stop, ws.wider_evaluations
        );
        assert_eq!(root.convergence.stop, Stop::Converged);
        assert_eq!(ws.wider_evaluations, 0);
    };
    let physical_water = water(353.9449);
    for target in [1e3, 1e5, 1e7, 1e8] {
        ordinary(&physical_water, 298.15, target);
    }
    // Pure neutral component from the MEA bubble fixture.
    let mea = common::model(&[0], |p| {
        p.segment_count[0] = 3.0353;
        p.sigma_constant[0] = 3.0435;
        p.dispersion_energy_over_k[0] = 277.174;
        Arc::make_mut(&mut p.fixed).molar_mass_kg_per_mol[0] = 0.06108;
        sites(p, 1, 2586.3, 0.036287);
    });
    ordinary(&mea, 318.15, 1e5);
}
