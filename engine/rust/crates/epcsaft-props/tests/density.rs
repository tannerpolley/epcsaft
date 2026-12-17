//! SI pressure closure, branch selection, and finite-search witnesses.
use DensityBranch::*;
use epcsaft_core::{
    Parameters,
    convergence::Stop,
    numerical_policy::{self as policy, SolverOptions},
    parameters::*,
    physical_constants::*,
};
use epcsaft_props::density::*;
use std::sync::Arc;

fn fluid(m: &[f64], sigma: &[f64], e: &[f64]) -> Parameters {
    let n = m.len();
    Parameters {
        fixed: Arc::new(FixedParameters {
            charge_number: vec![0; n],
            molar_mass_kg_per_mol: vec![0.04; n],
            ..Default::default()
        }),
        segment_count: m.to_vec(),
        sigma_constant: sigma.to_vec(),
        dispersion_energy_over_k: e.to_vec(),
        k_ij: vec![0.; n * n],
        l_ij: vec![0.; n * n],
        packing_diameter_angstrom: vec![0.; n],
        ..Default::default()
    }
}
fn methane() -> Parameters {
    fluid(&[1.], &[3.7039], &[150.03])
}
fn request(branch: DensityBranch) -> DensityRequest {
    DensityRequest {
        branch,
        ..Default::default()
    }
}
fn root(
    p: &Parameters,
    t: f64,
    target: f64,
    x: &[f64],
    req: DensityRequest,
) -> Result<DensityRoot, DensityError> {
    density_root(
        p,
        &SolverOptions::default(),
        t,
        target,
        x,
        req,
        &mut DensityWorkspace::default(),
    )
}
fn closes(p: &Parameters, t: f64, target: f64, x: &[f64], q: &DensityRoot) {
    assert_eq!(q.convergence.stop, Stop::Converged, "{:?}", q.convergence);
    assert!(q.pressure_closure.requested_tolerance_met && q.pressure_density_derivative > 0.);
    let calc = wider_pressure(p, t, q.molar_density, x, &mut Default::default()).unwrap();
    let limit = pressure_limit(
        q.molar_density,
        GAS_CONSTANT_J_PER_MOL_K * t,
        target,
        policy::DENSITY_ROOT_RESIDUAL.value,
    );
    assert!(
        (calc.pressure - target).abs() <= limit,
        "{} vs {target}, limit {limit}",
        calc.pressure
    );
}
#[test]
fn ideal_vapor_and_invalid_requests() {
    let mut p = methane();
    Arc::make_mut(&mut p.fixed).ideal_gas = true;
    let q = root(&p, 300., 1e5, &[1.], request("Any".parse().unwrap())).unwrap();
    assert_eq!(q.branch, Vapor);
    assert_eq!(q.stable_root_count, Some(1));
    assert_eq!(q.molar_density, 1e5 / (GAS_CONSTANT_J_PER_MOL_K * 300.));
    assert_eq!(q.convergence.evaluations, 0);
    assert!(matches!(
        root(&p, 300., 1e5, &[1.], request(Liquid)),
        Err(DensityError::DensityUnavailable(_))
    ));
    assert!(root(&p, f64::MAX, 1e5, &[1.], request(Vapor)).is_err());
}
#[test]
fn pure_branches_sibling_anchor_and_trial() {
    let p = methane();
    let t = 150.;
    let target = 1e5;
    let [l, v] = superancillary_starts(&p, t).unwrap();
    assert!(l > v && v > 0.);
    let q = root(
        &p,
        t,
        target,
        &[1.],
        DensityRequest {
            sibling: true,
            ..request(Vapor)
        },
    )
    .unwrap();
    let other = q.sibling.as_deref().unwrap();
    assert_eq!(
        (q.branch, other.branch, q.stable_root_count),
        (Vapor, Liquid, Some(2))
    );
    assert!(
        q.molar_density < v && v < other.molar_density && other.molar_density < l,
        "vapor={}, liquid={}, saturation={v}, {l}",
        q.molar_density,
        other.molar_density
    );
    closes(&p, t, target, &[1.], &q);
    closes(&p, t, target, &[1.], other);
    assert!(
        matches!(root(&p,t,target,&[1.],request(Unspecified)),Err(DensityError::Structure(e)) if e.message.contains("ambiguous")&&!e.unresolved_pressure_extremum)
    );
    let anchored = DensityRequest {
        start: DensityStart::Anchor(q.molar_density),
        ..request(Vapor)
    };
    let local = root(&p, t, target, &[1.], anchored).unwrap();
    assert_eq!(local.molar_density, q.molar_density);
    assert_eq!(local.stable_root_count, None);
    for invalid in [
        DensityRequest {
            sibling: true,
            ..anchored
        },
        DensityRequest {
            branch: Unspecified,
            ..anchored
        },
        DensityRequest {
            start: DensityStart::Anchor(-1.),
            ..anchored
        },
    ] {
        assert!(matches!(
            root(&p, t, target, &[1.], invalid),
            Err(DensityError::DensityUnavailable(_))
        ));
    }
    let trial = root(
        &p,
        t,
        target,
        &[1.],
        DensityRequest {
            start: DensityStart::Trial(q.molar_density),
            ..request(Liquid)
        },
    )
    .unwrap();
    assert_eq!(trial.branch, Liquid);
    closes(&p, t, target, &[1.], &trial);
}
#[test]
fn single_root_does_not_certify_a_phase() {
    let p = methane();
    assert!(superancillary_starts(&p, 300.).is_none());
    let q = root(&p, 300., 1e6, &[1.], request(Liquid)).unwrap();
    assert_eq!(
        (
            q.branch,
            q.requested_branch,
            q.stable_root_count,
            q.density_side()
        ),
        (Unspecified, Liquid, Some(1), DensitySide::NoLoopEvidence)
    );
    closes(&p, 300., 1e6, &[1.], &q);
}
#[test]
fn cold_decane_enumeration() {
    // Native properties_p2_checks.cpp dense diagnostic references.
    let p = fluid(&[4.6627], &[3.8384], &[243.87]);
    let q = root(
        &p,
        135.,
        1000.,
        &[1.],
        DensityRequest {
            sibling: true,
            ..request(Liquid)
        },
    )
    .unwrap();
    assert_eq!(q.stable_root_count, Some(2));
    for (r, expected) in [
        (&q, 6174.3912350690825),
        (q.sibling.as_deref().unwrap(), 0.9036845021232383),
    ] {
        assert!(
            (r.molar_density / expected - 1.).abs() <= policy::DENSITY_ROOT_RESIDUAL.value,
            "{r:?}"
        );
        closes(&p, 135., 1000., &[1.], r)
    }
}
#[test]
fn adjacent_public_density_floor() {
    let p = fluid(&[1.9597], &[3.5356], &[207.19]);
    let t = 87.48019017432647;
    let target = 0.0007837213701088095;
    let q = root(&p, t, target, &[1.], request(Liquid)).unwrap();
    assert!(q.pressure_replayed && !q.pressure_closure.requested_tolerance_met);
    assert_eq!(
        q.convergence.stop,
        Stop::ConvergedToFloor,
        "{:?}",
        q.pressure_closure
    );
    let witness = q.pressure_closure.witness.unwrap();
    assert_eq!(witness.lower_density.next_up(), witness.upper_density);
    assert!(
        witness.lower_residual_pa < -witness.pressure_uncertainty_pa
            && witness.upper_residual_pa > witness.pressure_uncertainty_pa
    );
    let mut ws = DensityWorkspace::default();
    let lo = wider_pressure(&p, t, witness.lower_density, &[1.], &mut ws).unwrap();
    let hi = wider_pressure(&p, t, witness.upper_density, &[1.], &mut ws).unwrap();
    assert_eq!(lo.pressure - target, witness.lower_residual_pa);
    assert_eq!(hi.pressure - target, witness.upper_residual_pa);
    assert_eq!(
        q.pressure_residual.abs(),
        witness
            .lower_residual_pa
            .abs()
            .min(witness.upper_residual_pa.abs())
    );
    let shifted = PressurePoint {
        density: hi.density.next_up(),
        ..hi
    };
    assert!(
        pressure_witness(
            &lo,
            &shifted,
            GAS_CONSTANT_J_PER_MOL_K * t,
            target,
            policy::DENSITY_ROOT_RESIDUAL.value,
            None
        )
        .is_none()
    );
}
#[test]
fn diagnostic_brackets_spinodals_and_partial_budget() {
    let p = methane();
    let mut ws = DensityWorkspace::default();
    let r = density_diagnostics(
        &p,
        &Default::default(),
        150.,
        1e5,
        &[1.],
        &Default::default(),
        &mut ws,
    )
    .unwrap();
    assert_eq!(
        r.coverage,
        DensityDiagnosticCoverage::Complete,
        "{}",
        r.stop
    );
    assert_eq!(r.declared_crossings, 3);
    assert_eq!(r.pressure_roots.len(), 3);
    assert_eq!(r.spinodals.len(), 2);
    assert_eq!(r.loop_pairs[0].kind, DensityLoopKind::Primary);
    assert_eq!(
        r.pressure_roots[1].screening,
        DensityBranchScreening::MechanicallyUnstable
    );
    let req = DensityDiagnosticRequest {
        nodes: vec![1., 2., 3.],
        max_evaluations: 2,
        ..Default::default()
    };
    let partial =
        density_diagnostics(&p, &Default::default(), 150., 1e5, &[1.], &req, &mut ws).unwrap();
    assert_eq!(partial.samples.len(), 2);
    assert_eq!(partial.coverage, DensityDiagnosticCoverage::Incomplete);
    assert_eq!(partial.evaluations, 2);
    assert!(partial.stop.contains("budget exhausted"));
}
#[test]
fn interior_quadrupole_poles_are_not_pressure_crossings() {
    let t = 330.;
    let mut p = fluid(&[1.; 2], &[3.5; 2], &[t; 2]);
    let f = Arc::make_mut(&mut p.fixed);
    f.quadrupole_count = vec![1.; 2];
    f.k_ij_qq_declared = vec![0, 1, 1, 0];
    p.quadrupole_moment_dipole_unit_angstrom =
        vec![
            (4. * t * PARTICLE_THERMAL_ENERGY_J_PER_K * 3.5_f64.powi(5)
                / DIPOLE_UNIT_SQUARED_J_ANGSTROM3)
                .sqrt();
            2
        ];
    p.k_ij_qq = vec![0., 1.92, 1.92, 0.];
    let x = [0.5; 2];
    let mut ws = DensityWorkspace::default();
    let c = density_bounds(&p, t, 1e5, &x, &mut ws)
        .unwrap()
        .packing_coefficient;
    let (lo, hi) = (0.002 / c, 0.19 / c);
    assert!(
        verify_wider_polar_interval(&p, t, &x, lo, hi)
            .unwrap_err()
            .to_string()
            .contains("QQ Pade pole")
    );
    let req = DensityDiagnosticRequest {
        nodes: vec![lo, hi],
        ..Default::default()
    };
    let r = density_diagnostics(&p, &Default::default(), t, 1e5, &x, &req, &mut ws).unwrap();
    assert!(
        r.stop.contains("QQ Pade pole") && r.pressure_roots.is_empty(),
        "{}",
        r.stop
    );
}

fn salt() -> Parameters {
    let mut p = fluid(&[1.2, 1., 1.], &[2.8, 2.85, 2.75], &[340., 230., 170.]);
    p.packing_diameter_angstrom = vec![0., 2.5, 2.4];
    p.screening_diameter_angstrom = p.packing_diameter_angstrom.clone();
    p.ion_suppression_coefficient = vec![0.; 3];
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number = vec![0, 1, -1];
    f.molar_mass_kg_per_mol = vec![0.018, 0.023, 0.035];
    f.relative_permittivity = vec![78., 0., 0.];
    f.electrolyte_form = ElectrolyteForm::Screening.into();
    f.permittivity_form = PermittivityForm::IonSuppression.into();
    f.ionic_dispersion = IonicDispersion::ExcludeSameSign.into();
    p
}
fn pair(p: &mut Parameters, contact: f64) {
    p.association_energy_over_k = vec![0.; 4];
    p.association_volume = vec![0.; 4];
    p.contact_distance_angstrom = vec![0., contact, contact, 0.];
    let f = Arc::make_mut(&mut p.fixed);
    f.site_component = vec![1, 2];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, ASSOCIATION_ION_PAIR_EDGE, ASSOCIATION_ION_PAIR_EDGE, 0];
}
#[test]
fn binary_electrolyte_and_associating_liquid() {
    let binary = fluid(&[1., 2.457], &[3.7039, 3.6184], &[150.03, 267.11]);
    let mut associating = fluid(&[1.2047], &[2.8], &[353.95]);
    associating.association_energy_over_k = vec![0., 2425.7, 2425.7, 0.];
    associating.association_volume = vec![0., 0.04509, 0.04509, 0.];
    let f = Arc::make_mut(&mut associating.fixed);
    f.site_component = vec![0, 0];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, 1, 1, 0];
    let electrolyte = salt();
    for (p, t, x) in [
        (&binary, 400., &[0.7, 0.3][..]),
        (&electrolyte, 310., &[0.98, 0.01, 0.01]),
        (&associating, 298.15, &[1.]),
    ] {
        assert!(superancillary_starts(p, t).is_none());
        let r = root(
            p,
            t,
            1e5,
            x,
            DensityRequest {
                replay_pressure: true,
                ..request(Liquid)
            },
        )
        .unwrap();
        assert!(r.pressure_replayed, "{:?}", r.first_numerical_failure);
        closes(p, t, 1e5, x, &r);
        if p.site_count() > 0 {
            let wide = wider_pressure(p, t, r.molar_density, x, &mut Default::default()).unwrap();
            assert!(wide.site_uncertainty > 0. && wide.site_uncertainty.is_finite());
            let refinement = wide.association_refinement.unwrap();
            assert!(refinement.residual <= refinement.floor.unwrap());
        }
    }
}
#[test]
fn dipolar_ebeling_gap_is_never_bridged() {
    let t = 298.15;
    let mut p = salt();
    let x = [1., 0., 0.];
    let contact = epcsaft_eos::electrolyte::screening_length(t, 1.)
        / (policy::PAIRING_SERIES_MAX_B.value * 0.5);
    pair(&mut p, contact);
    let f = Arc::make_mut(&mut p.fixed);
    f.permittivity_form = PermittivityForm::DipolarPerturbation.into();
    f.dipole_scaling_dipole_unit2 = vec![0.; 3];
    f.correlation_integral_parameter = vec![0.; 3];
    f.polarizability_scaling_angstrom3 = vec![
        -3. / (4. * PI * NUMBER_DENSITY_PER_ANGSTROM3 * 20000.),
        0.,
        0.,
    ];
    let mut ws = DensityWorkspace::default();
    let domain = density_bounds(&p, t, 3000., &x, &mut ws).unwrap();
    assert_eq!(domain.intervals.len(), 2);
    let a = domain.intervals[0];
    let b = domain.intervals[1];
    assert!(a.upper < 1e4 && b.lower > 1e4);
    let check = |rho: f64| {
        [rho, 1. / (1. / rho)].iter().all(|&r| {
            let y = -r / 20000.;
            let epsilon = 1. + 3. * y * (1. + y + y * y / 16.);
            epsilon >= 0.5
        })
    };
    assert!(
        check(a.upper * (1. - policy::DENSITY_ROOT_RESIDUAL.value))
            && check(b.lower * (1. + policy::DENSITY_ROOT_RESIDUAL.value))
            && !check(1e4)
    );
    let error = root(
        &p,
        t,
        3000.,
        &x,
        DensityRequest {
            start: DensityStart::Anchor(1e4),
            ..request(Liquid)
        },
    )
    .unwrap_err();
    assert!(
        error
            .to_string()
            .contains("outside the admitted density domain")
    );
    let report = density_diagnostics(
        &p,
        &Default::default(),
        t,
        3000.,
        &x,
        &DensityDiagnosticRequest {
            nodes: vec![1., 2e4],
            ..Default::default()
        },
        &mut ws,
    )
    .unwrap();
    assert_eq!(report.coverage, DensityDiagnosticCoverage::Incomplete);
    assert!(report.declared_brackets.is_empty() && !report.samples[1].linked);
}
fn local() -> Parameters {
    let mut p = salt();
    p.sigma_constant[0] = 2.5;
    let f = Arc::make_mut(&mut p.fixed);
    f.permittivity_form = PermittivityForm::LocalFieldDensity.into();
    f.local_field_order = vec![0, 1, 2];
    f.local_field_orientation_law = vec![
        OrientationLaw::WaterReference,
        OrientationLaw::None,
        OrientationLaw::None,
    ];
    f.local_field_dipole = vec![6.138e-30, 0., 0.];
    f.local_field_polarizability = vec![1.636e-40, 0., 0.];
    f.local_field_reducing_volume = vec![0.; 3];
    f.local_field_b = vec![0.; 3];
    f.local_field_d = vec![0.; 3];
    f.local_field_e = vec![0.; 3];
    f.local_field_reference_temperature = vec![0.; 3];
    p
}
#[test]
fn orientation_and_optical_caps() {
    use epcsaft_eos::dielectric::{self, DielectricUseMode};
    let mut p = local();
    let x = [1., 0., 0.];
    let mut ws = DensityWorkspace::default();
    for t in [298.15, 320.] {
        let d = density_bounds(&p, t, 1e5, &x, &mut ws).unwrap();
        let valid = |r| {
            dielectric::response(
                t,
                r,
                &x,
                &p,
                DielectricUseMode::State,
                &mut Default::default(),
            )
            .is_ok()
        };
        assert!(
            d.unresolved.is_none()
                && d.geometric_cap < policy::CLOSE_PACKING_FRACTION.value / d.packing_coefficient,
            "{d:?}"
        );
        assert!(
            valid(d.geometric_cap.next_down())
                && !valid(d.geometric_cap * (1. + policy::DENSITY_ROOT_RESIDUAL.value)),
            "{d:?}"
        );
    }
    Arc::make_mut(&mut p.fixed).local_field_polarizability[0] =
        3. * VACUUM_PERMITTIVITY_F_PER_M / (PARTICLES_PER_MOL * 10000.);
    let d = density_bounds(&p, 298.15, 1e5, &x, &mut ws).unwrap();
    assert!((d.geometric_cap / 10000. - 1.).abs() <= policy::DENSITY_ROOT_RESIDUAL.value);
}
#[test]
fn local_field_peak_between_two_inadmissible_ends() {
    let mut p = local();
    let x = [0.99999998, 1e-8, 1e-8];
    let t = 298.15;
    let peak = 1000.;
    let f = Arc::make_mut(&mut p.fixed);
    f.local_field_orientation_law[0] = OrientationLaw::LogReducedDensity;
    f.local_field_dipole[0] = 3e-29;
    f.local_field_polarizability[0] = 0.;
    f.local_field_reducing_volume[0] = 1. / (peak * x[0]);
    f.local_field_b[0] = -1.;
    let a = PARTICLES_PER_MOL * x[0] * peak * 9e-58
        / (VACUUM_PERMITTIVITY_F_PER_M * PARTICLE_THERMAL_ENERGY_J_PER_K * t)
        * (-1_f64).exp();
    let eps = (1. + a + ((1. + a).powi(2) + 8.).sqrt()) / 4.;
    let contact = epcsaft_eos::electrolyte::screening_length(t, 1.)
        / (0.8 * policy::PAIRING_SERIES_MAX_B.value * eps);
    pair(&mut p, contact);
    let d = density_bounds(&p, t, 1e5, &x, &mut Default::default()).unwrap();
    assert!(d.unresolved.is_none() && d.intervals.len() == 1, "{d:?}");
    let band = d.intervals[0];
    assert!(
        band.contains(peak) && band.lower > 1. && band.upper < 2e4,
        "{band:?}"
    );
    assert!(
        (d.minimum_b / (0.8 * policy::PAIRING_SERIES_MAX_B.value) - 1.).abs()
            <= policy::DENSITY_ROOT_RESIDUAL.value
    );
    // Narrow the offered interval to a handful of representable coordinates.
    // An underflowing orientation law leaves no certified stationary cell.
    Arc::make_mut(&mut p.fixed).local_field_b[0] = -1e6;
    let lower = d.offered.upper.next_down().next_down().next_down();
    let high_target = lower / policy::DENSITY_LOWER_FRACTION.value * (GAS_CONSTANT_J_PER_MOL_K * t);
    let gap = density_bounds(&p, t, high_target, &x, &mut Default::default()).unwrap();
    assert!(
        gap.unresolved.is_some() && gap.intervals.is_empty(),
        "{gap:?}"
    );
}

#[test]
fn secondary_pair_screening_and_marginal_extremum() {
    let p = fluid(&[64.], &[3.8], &[200.]);
    let mut ws = DensityWorkspace::default();
    let t = 150.;
    let target = 160e6;
    let d = density_bounds(&p, t, target, &[1.], &mut ws).unwrap();
    let grid = std::iter::once(policy::DENSITY_DIAGNOSTIC_LOWER.value)
        .chain((1..=1479).map(|i| i as f64 * 0.0005 / d.packing_coefficient))
        .collect();
    let report = density_diagnostics(
        &p,
        &Default::default(),
        t,
        target,
        &[1.],
        &DensityDiagnosticRequest {
            nodes: grid,
            ..Default::default()
        },
        &mut ws,
    )
    .unwrap();
    assert_eq!(
        report.sentinel,
        DensitySpinodalSentinel::SecondaryPairResolved,
        "{}",
        report.stop
    );
    assert_eq!(report.pressure_roots.len(), 3);
    assert_eq!(
        report.pressure_roots[2].screening,
        DensityBranchScreening::ScreenedSecondary
    );
    let q = root(&p, t, target, &[1.], request(Liquid)).unwrap();
    assert_eq!(q.stable_root_count, Some(1));
    assert!(
        (q.molar_density / report.pressure_roots[0].molar_density - 1.).abs()
            <= policy::DENSITY_ROOT_RESIDUAL.value
    );
    closes(&p, t, target, &[1.], &q);
    let screened = DensityRequest {
        start: DensityStart::Anchor(report.pressure_roots[2].molar_density),
        ..request(Liquid)
    };
    assert!(
        matches!(root(&p,t,target,&[1.],screened),Err(DensityError::Structure(e)) if e.message.contains("screened secondary"))
    );
    let decane = fluid(&[4.6627], &[3.8384], &[243.87]);
    let error = root(&decane, 157., 496087561.1180396, &[1.], request(Liquid)).unwrap_err();
    assert!(
        matches!(error,DensityError::Structure(ref e) if e.unresolved_pressure_extremum&&e.message.contains("no admitted stable density root")),
        "{error:?}"
    );
}

#[test]
fn marginal_vapor_fold_leaves_only_regular_liquid() {
    let p = fluid(&[1.6069], &[3.5206], &[191.42]);
    let mut ws = DensityWorkspace::default();
    let t = 308.;
    let d = density_diagnostics(
        &p,
        &Default::default(),
        t,
        5e6,
        &[1.],
        &DensityDiagnosticRequest {
            nodes: vec![5000., 6400.],
            ..Default::default()
        },
        &mut ws,
    )
    .unwrap();
    let fold = &d.spinodals[0];
    let root = root(&p, t, fold.pressure, &[1.], request(Vapor)).unwrap();
    assert_eq!(root.stable_root_count, Some(1));
    assert_eq!(root.density_side(), DensitySide::Liquid);
    assert!(root.molar_density > fold.upper);
    closes(&p, t, fold.pressure, &[1.], &root);
}

#[test]
fn labelled_wider_derivatives_match_ordinary_volume_series() {
    use epcsaft_core::{Scalar, Taylor, WiderFloat as W};
    let p = methane();
    let t = 270.;
    let rho = 1800.;
    let mut ws = DensityWorkspace::default();
    let [third, fourth] = labelled_volume_derivatives(&p, t, rho, &[1.], &mut ws).unwrap();
    type S = Taylor<W, 5>;
    let lifted = Parameters {
        fixed: p.fixed.clone(),
        segment_count: vec![S::ONE],
        sigma_constant: vec![S::from_f64(p.sigma_constant[0])],
        dispersion_energy_over_k: vec![S::from_f64(p.dispersion_energy_over_k[0])],
        k_ij: vec![S::ZERO],
        l_ij: vec![S::ZERO],
        ..Default::default()
    };
    let state = epcsaft_eos::State::new(
        S::from_f64(t),
        S::seed(W::ONE / W::from_f64(rho), W::ONE),
        vec![S::ONE],
    );
    let e = epcsaft_eos::energy(&state, &lifted, &mut Default::default())
        .unwrap()
        .residual;
    for (k, actual) in [(3, third), (4, fourth)] {
        assert!(
            (actual / e.derivative(k) - W::ONE).abs()
                <= W::from_f64(policy::DENSITY_ROOT_RESIDUAL.value)
        )
    }
    let ordinary = isothermal_pressure_series(&p, t, rho, &[1.], &mut ws).unwrap();
    let expected = -GAS_CONSTANT_J_PER_MOL_K
        * t
        * (third.checked_f64().unwrap() / rho.powi(4)
            + 2. * e.derivative(2).checked_f64().unwrap() / rho.powi(3));
    assert!((ordinary.curvature / expected - 1.).abs() <= policy::DENSITY_ROOT_RESIDUAL.value);
}
#[test]
fn cold_association_uncertainty_distinguishes_stall_from_coordinate_floor() {
    let mut p = fluid(&[1.2047], &[2.7927], &[353.95]);
    p.association_energy_over_k = vec![0., 2425.7, 2425.7, 0.];
    p.association_volume = vec![0., 0.04509, 0.04509, 0.];
    let f = Arc::make_mut(&mut p.fixed);
    f.site_component = vec![0, 0];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, 1, 1, 0];
    let t = 273.15;
    let q = root(&p, t, 1e-6, &[1.], request(Liquid)).unwrap();
    assert_eq!(q.convergence.stop, Stop::ConvergedToFloor, "{q:?}");
    let point = wider_pressure(&p, t, q.molar_density, &[1.], &mut Default::default()).unwrap();
    let target = point.pressure + point.uncertainty / 2.;
    let stalled = root(&p, t, target, &[1.], request(Liquid)).unwrap();
    assert_eq!(
        stalled.convergence.stop,
        Stop::Stalled,
        "{:?}",
        stalled.pressure_closure
    );
    assert!(
        stalled.pressure_closure.witness.is_none()
            && !stalled.pressure_closure.requested_tolerance_met
            && stalled.first_numerical_failure.is_some()
    );
}
#[test]
fn narrow_near_critical_loop_retains_distinct_roots() {
    let p = fluid(&[1.6069], &[3.5206], &[191.42]);
    for (t, target) in [
        (308.9554032139963, 5163053.740696311),
        (308.95547769995335, 5_163_061.139_078_575),
    ] {
        let q = root(
            &p,
            t,
            target,
            &[1.],
            DensityRequest {
                sibling: true,
                ..request(Vapor)
            },
        )
        .unwrap();
        let other = q.sibling.as_ref().unwrap();
        assert_eq!(q.stable_root_count, Some(2), "{q:?}");
        assert!(q.molar_density < other.molar_density);
        closes(&p, t, target, &[1.], &q);
        closes(&p, t, target, &[1.], other);
    }
}
#[test]
fn finite_domain_tracks_requested_order_and_unavailable_edge() {
    let p = methane();
    let mut ws = DensityWorkspace::default();
    for evaluation_order in [
        DensityEvaluationOrder::Gradient,
        DensityEvaluationOrder::PressureSlope,
        DensityEvaluationOrder::Hessian,
    ] {
        let req = DensityDiagnosticRequest {
            nodes: vec![1., 2.],
            finite_anchor: Some(1e4),
            finite_upper: 1e5,
            evaluation_order,
            ..Default::default()
        };
        let r =
            density_diagnostics(&p, &Default::default(), 300., 1e5, &[1.], &req, &mut ws).unwrap();
        let bracket = r.finite_domain.unwrap();
        assert_eq!(r.evaluation_order, evaluation_order);
        assert_eq!(bracket.stop, "finite_to_unavailable");
        assert_eq!(bracket.lower.next_up(), bracket.upper);
        assert!(bracket.upper <= r.geometric_cap);
    }
}

#[test]
fn unstable_anchor_records_the_side_that_blocks_continuation() {
    let p = fluid(&[1.6069], &[3.5206], &[191.42]);
    let anchored = |t, pressure, start, branch| {
        root(
            &p,
            t,
            pressure,
            &[1.],
            DensityRequest {
                start: DensityStart::Anchor(start),
                ..request(branch)
            },
        )
    };
    let vapor = anchored(308.955, 5163013.447766992, 6380.98376317394, Vapor).unwrap();
    assert!((vapor.molar_density - 6357.726).abs() < 0.0005);
    let refused = anchored(308.955, 5163013.5706333, 6402.896643607954, Liquid).unwrap_err();
    let DensityError::DensityUnavailable(epcsaft_core::Failure::Convergence(c)) = refused else {
        panic!("{refused:?}")
    };
    assert_eq!(c.stop, Stop::Infeasible);
    assert!(c.cause.contains("unstable witness 6402.896643607954"));
    let liquid = anchored(308.95545, 5163058.407251953, 6393.952919, Liquid).unwrap();
    assert!((liquid.molar_density - 6402.809).abs() < 0.0005);
    closes(&p, 308.95545, 5163058.407251953, &[1.], &liquid);
}
