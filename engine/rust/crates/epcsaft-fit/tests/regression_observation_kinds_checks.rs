#![forbid(unsafe_code)]
mod support_b;
use epcsaft_core::{
    Parameters,
    parameters::{PermittivityForm, PolarFamily},
    physical_constants::{GAS_CONSTANT_J_PER_MOL_K as R, MOLAR_CHARGE_C_PER_MOL as FARADAY},
};
use epcsaft_fit::{
    api::FitCovarianceStatus as C,
    fit::observations_at,
    observations::{ObservationStatus::*, ResidualForm::Difference, *},
};
use epcsaft_props::{
    HelmholtzModel, ParameterFamily as PF, PropertyObservable as O, VirialParameterStatus,
    density::DensityBranch::{Liquid, Unspecified, Vapor},
};
use std::sync::Arc;
use support_b::*;
fn propane() -> Request {
    let mut r = request();
    r.coordinates.coordinates = vec![
        coordinate(F::DispersionEnergyOverK, &[0], 208.11, 10., 188.11, 228.11),
        coordinate(F::SigmaConstant, &[0], 3.6184, 0.1, 3.4184, 3.8184),
    ];
    r
}
fn workers(a: &Output, b: &Output) {
    macro_rules! same {($a:ident,$b:ident,$($x:ident),*)=>{$(assert_eq!($a.$x,$b.$x,stringify!($x));)*}}
    macro_rules! bits {($a:ident,$b:ident,$($x:ident),*)=>{$(assert!($a.$x.iter().map(|v|v.to_bits()).eq($b.$x.iter().map(|v|v.to_bits())),stringify!($x));)*}}
    bits!(
        a,
        b,
        physical_jacobian,
        optimizer_jacobian,
        optimizer,
        physical,
        predictions,
        residuals,
        weighted_residuals,
        robust_weights,
        objective_gradient,
        iteration_costs
    );
    same!(
        a,
        b,
        iterations,
        residual_evaluations,
        jacobian_evaluations,
        trial_failures,
        status,
        termination_kind,
        termination,
        statuses,
        usable,
        acceptance,
        message,
        target_kind
    );
    assert_eq!(a.rank_records.len(), b.rank_records.len());
    for (x, y) in a.rank_records.iter().zip(&b.rank_records) {
        same!(x, y, basis, dimension, rank);
        assert_eq!(x.threshold.to_bits(), y.threshold.to_bits());
    }
    assert_eq!(
        format!("{:?}", a.solver_options),
        format!("{:?}", b.solver_options)
    );
    let costs = |o: &Output| {
        [
            o.initial_cost,
            o.final_cost,
            o.data_cost,
            o.prior_cost,
            o.stability_cost,
        ]
        .map(f64::to_bits)
    };
    assert_eq!(costs(a), costs(b));
    let (a, b) = (&a.covariance, &b.covariance);
    same!(
        a,
        b,
        outcome,
        assumption,
        rank,
        data_rank,
        objective_rows,
        active_bounds
    );
    assert_eq!(
        a.projected_gradient_norm.to_bits(),
        b.projected_gradient_norm.to_bits()
    );
    bits!(
        a,
        b,
        singular_values,
        right_vectors,
        left_vectors,
        information_singular_values,
        optimizer,
        physical,
        sandwich_optimizer,
        sandwich_physical
    );
    assert_eq!(
        a.variance_factor.map(f64::to_bits),
        b.variance_factor.map(f64::to_bits)
    );
}
fn recover(p: &Parameters, r: &Request, x: &[f64]) -> Output {
    let mut r = r.clone();
    r.observations =
        observations_at(p, &r, &vec![0.; x.len()], &vec![0.; r.observations.len()]).unwrap();
    let a = settled(fit_from_start(p, &r, x).unwrap());
    assert!(a.settled());
    r.controls.workers = 2;
    let b = fit_from_start(p, &r, x).unwrap();
    workers(&a, &b);
    assert_eq!(a.rank_records[0].rank, x.len());
    for (c, &u) in r.coordinates.coordinates.iter().zip(&a.optimizer) {
        agree(c.origin + c.scale * u, c.origin, 0., 1e-6);
    }
    assert_eq!(a.chart.map, b.chart.map);
    assert_eq!(a.chart.physical, b.chart.physical);
    assert_eq!(
        a.chart.parameters.permittivity_term_coefficient,
        b.chart.parameters.permittivity_term_coefficient
    );
    assert_eq!(a.parameters.values, b.parameters.values);
    a
}
fn read(m: &HelmholtzModel, r: &Observation) -> f64 {
    value(predict(m, r))
}
fn response(kind: K, t: f64, p: f64, x: &[f64]) -> Observation {
    Observation {
        kind,
        form: Difference,
        ..density(t, p, x, Liquid)
    }
}
/// native.regression.reference-observations
#[test]
fn check_reference_observations() {
    for (p, t, pressure) in [
        (neutral(2), 140., 2e6),
        (associating_binary(), 313.15, 2e6),
        (nine_species(), 298.15, 1e5),
    ] {
        let mut r = request();
        for i in 0..2 {
            let e = p.dispersion_energy_over_k[i];
            r.coordinates.coordinates.push(coordinate(
                F::DispersionEnergyOverK,
                &[i],
                e,
                10.,
                e - 20.,
                e + 20.,
            ));
        }
        let m = active(
            &p,
            &[
                (PF::DispersionEnergyOverK, vec![0]),
                (PF::DispersionEnergyOverK, vec![1]),
            ],
            None,
        );
        let state = |x: &[f64]| {
            m.state_at_pressure(
                t,
                pressure,
                x,
                Liquid,
                None,
                true,
                false,
                Default::default(),
            )
            .unwrap()
        };
        let brine = p.component_count() == 9;
        if !brine {
            let mix = state(&[0.5, 0.5]);
            let a = state(&[1., 0.]);
            let b = state(&[0., 1.]);
            for kind in [K::ExcessEnthalpy, K::ExcessVolume] {
                let heat = kind == K::ExcessEnthalpy;
                let mut row = response(kind, t, pressure, &[0.5, 0.5]);
                row.pure_branches = vec![Liquid, Liquid];
                row.scale = if heat { 100. } else { 1e-6 };
                let y = |s: &epcsaft_props::State| {
                    if heat {
                        s.caloric(O::ResidualEnthalpy).unwrap()
                    } else {
                        s.molar_volume()
                    }
                };
                agree(read(&m, &row), y(&mix) - 0.5 * (y(&a) + y(&b)), 0., 1e-10);
                r.observations.push(row.clone());
                row.composition = vec![1., 0.];
                row.pure_branches[1] = Unspecified;
                assert_eq!(read(&m, &row), 0.);
                assert_eq!(differentiate(&m, &row, &[]).value, [0., 0.]);
            }
        }
        let x = if brine {
            vec![0.96, 0., 0., 0.02, 0.02, 0., 0., 0., 0.]
        } else {
            vec![1., 0.]
        };
        let mut row = response(K::HenryConstant, t, pressure, &x);
        row.species = vec![1];
        row.scale = pressure;
        r.observations.push(row.clone());
        let phi = |x: &[f64]| state(x).log_fugacity_coefficient.unwrap()[1].unwrap();
        agree(read(&m, &row), pressure * phi(&x).exp(), 0., 1e-10);
        row.kind = K::InfiniteDilutionActivityCoefficient;
        row.scale = 1.;
        r.observations.push(row.clone());
        let limit = read(&m, &row);
        let mut pure = vec![0.; x.len()];
        pure[1] = 1.;
        let den = phi(&pure);
        let [a, b, c] = [1e-3, 5e-4, 2.5e-4].map(|d| {
            let mut v = x.iter().map(|y| y * (1. - d)).collect::<Vec<_>>();
            v[1] = d;
            phi(&v) - den - limit
        });
        assert!(
            2. * (2. * c - b).abs() < (2. * b - a).abs()
                && (2. * b - a).abs() < b.abs()
                && c.abs() < b.abs()
        );
        verify(&p, &r);
        if t == 140. {
            let mut q = r.clone();
            q.coordinates.coordinates.truncate(1);
            q.coordinates.coordinates[0].targets.push(CoordinateTarget {
                family: F::DispersionEnergyOverK,
                indices: vec![1],
                coefficient: p.dispersion_energy_over_k[1] / p.dispersion_energy_over_k[0],
            });
            verify(&p, &q);
            q.coordinates.coordinates[0].targets.truncate(1);
            for row in &r.observations {
                q.observations = vec![row.clone(); 2];
                q.observations[1].temperature += 2.;
                assert!(!same_state(row, &q.observations[1]));
                recover(&p, &q, &[0.25]);
            }
        }
        if brine {
            row.kind = K::ExcessEnthalpy;
            row.pure_branches = vec![Liquid; x.len()];
            assert_ne!(predict(&m, &row).status, Available);
            row.kind = K::HenryConstant;
            row.composition = pure;
            row.species = vec![3];
            assert_ne!(predict(&m, &row).status, Available);
        }
    }
    let mut p = neutral(3);
    p.dispersion_energy_over_k[1] = 0.;
    let m = active(
        &p,
        &[
            (PF::DispersionEnergyOverK, vec![1]),
            (PF::SigmaConstant, vec![2]),
        ],
        None,
    );
    let mut r = response(K::HenryConstant, 140., 1e6, &[0., 0., 1.]);
    r.species = vec![1];
    let g = differentiate(&m, &r, &[]);
    assert_eq!(g.central_value.unwrap(), read(&m, &r));
    assert_eq!(g.status, ActionUnavailable);
    assert!(g.value[0].is_nan() && g.value[1].is_finite());
    let n = active(&neutral(3), &[(PF::DispersionEnergyOverK, vec![2])], None);
    r.species = vec![0];
    r.pressure = 1e5;
    let mut bad = r.clone();
    bad.kind = K::InfiniteDilutionActivityCoefficient;
    let no = predict(&n, &bad);
    assert_eq!(no.status, ReferenceUnavailable);
    let g = differentiate_with(&n, &r, &no, &Default::default());
    let a = differentiate_group_with(
        &n,
        &[&bad, &r],
        &no,
        None,
        &[],
        None,
        None,
        &Default::default(),
    );
    assert_eq!(a[0].status, no.status);
    assert_eq!(a[1].status, Available);
    assert_eq!(g.status, Available);
    assert_eq!(g.central_value, predict(&n, &r).value);
    assert_eq!(g.value, a[1].value);
    for (m, row) in [
        (&m, r.clone()),
        (
            &n,
            Observation {
                species: vec![1],
                ..r.clone()
            },
        ),
        (
            &n,
            Observation {
                pressure: 2e5,
                ..r.clone()
            },
        ),
    ] {
        assert_eq!(
            differentiate_with(m, &row, &no, &Default::default()).status,
            CentralSolveUnavailable
        );
    }
    r.kind = K::ExcessVolume;
    r.composition = vec![0.5, 0., 0.5];
    r.pure_branches = vec![Liquid, Unspecified, Liquid];
    assert_eq!(predict(&n, &r).status, ReferenceUnavailable);
}
/// native.regression.insertion-batch
#[test]
fn check_insertion_batch() {
    let p = neutral(3);
    let mut r = request();
    r.coordinates.coordinates.push(coordinate(
        F::DispersionEnergyOverK,
        &[2],
        208.11,
        10.,
        188.11,
        228.11,
    ));
    let mut h = response(K::HenryConstant, 140., 1e5, &[0., 0., 1.]);
    h.scale = 1e5;
    h.species = vec![0];
    let mut gamma = Observation {
        kind: K::InfiniteDilutionActivityCoefficient,
        species: vec![1],
        scale: 1.,
        ..h.clone()
    };
    let other = Observation {
        species: vec![1],
        ..h.clone()
    };
    r.observations = vec![gamma.clone(), h.clone(), other.clone(), h.clone()];
    let m = active(&p, &[(PF::DispersionEnergyOverK, vec![2])], None);
    let probes = m
        .henry_constants(140., 1e5, &h.composition, &[0, 1])
        .unwrap();
    assert!(predict(&m, &gamma).value.is_some());
    let at = columns(&p, &r, &[0.]);
    for (i, row) in r.observations.iter().enumerate() {
        let probe = &probes[row.species[0]];
        let d = &probe.parameter_columns[0];
        let (y, g) = if row.kind == K::HenryConstant {
            (probe.henry_constant_px, d.henry_constant_px)
        } else {
            (probe.log_gamma_infinity, d.log_gamma_infinity)
        };
        assert_eq!(at.predictions[i], y.unwrap());
        assert_eq!(at.gradient[(i, 0)], g.unwrap());
    }
    let refused = Observation {
        species: vec![0],
        ..gamma.clone()
    };
    gamma.observed = at.predictions[0];
    h.observed = at.predictions[1];
    r.observations = vec![gamma, h.clone(), refused.clone(), other, h.clone()];
    r.weights = vec![1., 1., 0., 0., 0.];
    let o = fit(&p, &r, &[]).unwrap();
    assert!(o.usable && o.statuses[2] == ReferenceUnavailable);
    assert_eq!(o.predictions[3], at.predictions[2]);
    assert_eq!(o.predictions[4], at.predictions[1]);
    r.weights[2] = 1.;
    let o = fit(&p, &r, &[]).unwrap();
    assert!(
        !o.usable && o.failures[0].observation == 2 && o.failures[0].status == ReferenceUnavailable
    );
    r.observations = vec![h.clone()];
    r.weights.clear();
    for cols in [false, true] {
        if cols {
            r.uncertainty = Some(epcsaft_fit::fit_measurement::MeasurementUncertainty {
                output_sigma: vec![1.],
                ..Default::default()
            });
        }
        let run = |v: &[Observation]| settled(fit(&p, &r, v).unwrap()).prediction_uncertainty;
        let a = run(std::slice::from_ref(&h));
        assert_eq!(a[0].value, Some(h.observed));
        if cols {
            assert!(a[0].variance.unwrap() > 0.);
        }
        let mut pair = [refused.clone(), h.clone()];
        for bad in 0..2 {
            let o = run(&pair);
            let v = &o[bad];
            assert!(
                v.observation_status == ReferenceUnavailable
                    && v.value.is_none()
                    && v.variance.is_none()
            );
            let g = &o[1 - bad];
            assert_eq!(g.observation_status, Available);
            assert_eq!((g.value, g.variance), (a[0].value, a[0].variance));
            pair.swap(0, 1);
        }
    }
}
fn polar(p: &mut Parameters, quad: bool, moment: f64) {
    let n = p.component_count();
    let f = Arc::make_mut(&mut p.fixed);
    let (mom, count) = if quad {
        f.polar_family = PolarFamily::QuadrupoleQuadrupole.into();
        (
            &mut p.quadrupole_moment_dipole_unit_angstrom,
            &mut f.quadrupole_count,
        )
    } else {
        f.polar_family = PolarFamily::DipoleDipole.into();
        (&mut p.dipole_moment_dipole_unit, &mut f.dipole_count)
    };
    *mom = vec![0.; n];
    *count = vec![0.; n];
    mom[0] = moment;
    count[0] = 1.;
}
/// native.regression.virial-observations
#[test]
fn check_virial_observations() {
    let mut p = pure(true);
    let mut r = propane();
    r.coordinates
        .coordinates
        .push(coordinate(F::SegmentCount, &[0], 2.002, 0.1, 1., 4.));
    for (kind, scale) in [(K::SecondVirial, 1e-4), (K::ThirdVirial, 1e-8)] {
        r.observations.push(Observation {
            kind,
            scale,
            temperature: 300.,
            composition: vec![1.],
            ..Default::default()
        });
    }
    let at = verify(&p, &r);
    let v = model(&p)
        .virial_coefficients(300., &[1.], false, false)
        .unwrap();
    assert_eq!(at.predictions, [v.second, v.third]);
    for i in 0..2 {
        agree(
            at.gradient[(i, 1)],
            [3., 6.][i] * at.predictions[i] / p.sigma_constant[0],
            0.,
            1e-10,
        );
    }
    p.segment_count[0] = 2.;
    polar(&mut p, false, 2.);
    let m = active(
        &p,
        &[
            (PF::DispersionEnergyOverK, vec![0]),
            (PF::SigmaConstant, vec![0]),
            (PF::SegmentCount, vec![0]),
        ],
        None,
    );
    let v = m.virial_coefficients(300., &[1.], false, true).unwrap();
    for row in &r.observations {
        let g = differentiate(&m, row, &[]);
        assert_eq!(g.central_value.unwrap(), read(&m, row));
        assert_eq!(g.status, ActionUnavailable);
        assert_eq!(g.virial_columns.len(), 3);
        assert_eq!(
            g.virial_columns[2].status,
            VirialParameterStatus::DipolarChainCap
        );
        assert!(g.value[2].is_nan());
        for k in 0..2 {
            let c = &v.parameter_columns[k];
            assert_eq!(
                g.value[k],
                if row.kind == K::SecondVirial {
                    c.second
                } else {
                    c.third
                }
                .unwrap()
            );
        }
    }
    let mut p = neutral(2);
    polar(&mut p, false, 2.);
    let m = model(&p);
    let mut row = r.observations.remove(0);
    row.composition = vec![0., 1.];
    read(&m, &row);
    row.composition[0] = 1e-200;
    let no = predict(&m, &row);
    assert!(
        no.value.is_none() && no.status == CentralSolveUnavailable,
        "{no:?}"
    );
}
/// native.regression.critical-observations
#[test]
fn check_critical_observations() {
    // The declared-only API lacks a critical constraint. A free T,P flash
    // without that constraint must be refused rather than used as a critical point.
    use epcsaft_eq::declared::{DeclaredProblem, Intensive};
    let p = pure(true);
    let m = model(&p);
    let cell = liquid(&m, vec![1.], 300., 1e5);
    let mut a = cell.inputs().clone();
    a.specification.temperature = Intensive::Free(Some(375.));
    a.specification.pressure = Intensive::Free(Some(1e6));
    a.policy.tolerances.row = 1e-11;
    assert!(DeclaredProblem::new(cell.topology().clone(), a).is_err());
}
/// native.regression.caloric-observation-kinds
#[test]
fn check_caloric_observation_kinds() {
    let p = pure(true);
    let m = model(&p);
    let mut r = propane();
    let a = saturation(&m, 290., 8e5);
    let row = solved(K::EnthalpyOfVaporization, &a, 1, &[]);
    r.observations.push(row.clone());
    let at = verify(&p, &r);
    let q = at.centers[0].solved.as_ref().unwrap();
    assert!(q.success());
    let s = q.state().unwrap();
    let h = |i: usize| {
        m.state(
            290.,
            s.phases[i].volume.recip(),
            &[1.],
            true,
            Default::default(),
        )
        .unwrap()
        .caloric(O::ResidualEnthalpy)
        .unwrap()
    };
    agree(at.predictions[0], h(1) - h(0), 1e-12, 1e-10);
    let g = differentiate(
        &m,
        &solved(K::EquilibriumPressure, &a, 0, &[]),
        &[ObservationInputDirection {
            temperature: 1.,
            feed: vec![0.],
            ..Default::default()
        }],
    );
    agree(
        g.value[0],
        at.predictions[0] / (290. * (s.phases[1].volume - s.phases[0].volume)),
        0.,
        1e-7,
    );
    r.coordinates.coordinates.truncate(1);
    recover(&p, &r, &[0.2]);
    let cv = Observation {
        kind: K::IsochoricHeatCapacity,
        ..density(290., 1e6, &[1.], Liquid)
    };
    assert_eq!(predict(&m, &cv).status, ThermochemistryUnavailable);
    let mut r = propane();
    r.thermochemistry = Some(records(1));
    r.observations.push(cv);
    let m = active(&p, &[], r.thermochemistry.clone());
    let v = m
        .state_at_pressure(
            290.,
            1e6,
            &[1.],
            Liquid,
            None,
            true,
            false,
            Default::default(),
        )
        .unwrap();
    let at = verify(&p, &r);
    agree(
        at.predictions[0],
        v.caloric(O::TotalIsochoricHeatCapacity).unwrap(),
        1e-12,
        1e-10,
    );
    r.coordinates.coordinates.truncate(1);
    recover(&p, &r, &[0.2]);
}
/// native.regression.response-observations
#[test]
fn check_response_observations() {
    let p = pure(true);
    let mut r = propane();
    let mut thermal = records(1);
    thermal.component_intervals[0][0].lower = 290.;
    r.thermochemistry = Some(thermal.clone());
    for kind in [
        K::JouleThomson,
        K::ThermalExpansivity,
        K::IsothermalCompressibility,
        K::SpeedOfSound,
        K::IsobaricHeatCapacity,
        K::Density,
        K::ThermalExpansivity,
    ] {
        r.observations.push(response(kind, 290., 1e6, &[1.]));
    }
    let at = verify(&p, &r);
    let y = &at.predictions;
    agree(y[0], (290. * y[1] - 1.) / (y[5] * y[4]), 0., 1e-10);
    assert_eq!(y[1], y[6]);
    for k in 0..2 {
        assert_eq!(at.gradient[(1, k)], at.gradient[(6, k)]);
    }
    let jt = &r.observations[0];
    let mut row = r.observations[6].clone();
    assert!(same_state(jt, &row));
    row.branch = Vapor;
    assert!(!same_state(jt, &row));
    let m = active(&p, &[], Some(thermal));
    let inputs = [ObservationInputDirection {
        temperature: 1.,
        feed: vec![0.],
        ..Default::default()
    }];
    let g = differentiate_group(&m, &r.observations[..2], &inputs);
    assert_eq!(g[0].status, ActionUnavailable);
    assert_eq!(g[1].status, Available);
    assert!(g[1].value[0].is_finite());
    let mut salt = aqueous();
    Arc::make_mut(&mut salt.fixed).molar_mass_kg_per_mol[1] = 0.;
    let m = active(
        &salt,
        &[(PF::DispersionEnergyOverK, vec![1])],
        Some(records(3)),
    );
    let dry = active(&p, &[(PF::DispersionEnergyOverK, vec![0])], None);
    for (m, bad, good, cause, base) in [
        (
            &m,
            K::SpeedOfSound,
            K::JouleThomson,
            MissingMolarMass,
            response(K::Density, 298.15, 1e5, &[0.96, 0.02, 0.02]),
        ),
        (
            &dry,
            K::JouleThomson,
            K::IsothermalCompressibility,
            ThermochemistryUnavailable,
            jt.clone(),
        ),
        (
            &dry,
            K::SpeedOfSound,
            K::ThermalExpansivity,
            ThermochemistryUnavailable,
            jt.clone(),
        ),
    ] {
        let mut rows = [
            Observation {
                kind: bad,
                ..base.clone()
            },
            Observation {
                kind: good,
                ..base.clone()
            },
        ];
        let d = [ObservationInputDirection {
            temperature: 1.,
            feed: vec![0.; base.composition.len()],
            ..Default::default()
        }];
        let no = predict(m, &rows[0]);
        let yes = predict(m, &rows[1]);
        assert_eq!(no.status, cause);
        assert!(no.value.is_none() && yes.status == Available);
        let expected = differentiate(m, &rows[1], &d);
        assert_eq!(expected.status, Available);
        assert_eq!(expected.value.len(), 2);
        for i in 0..2 {
            let g = differentiate_group(m, &rows, &d);
            assert_eq!(g[i].status, cause);
            assert_eq!(g[i].message, no.message);
            assert!(g[i].value.is_empty());
            assert_eq!(g[1 - i].status, Available);
            assert_eq!(g[1 - i].value, expected.value);
            rows.swap(0, 1);
        }
    }
    let p = pure(false);
    let mut r = request();
    r.coordinates.coordinates.push(coordinate(
        F::SigmaConstant,
        &[0],
        3.5206,
        0.1,
        f64::NEG_INFINITY,
        f64::INFINITY,
    ));
    row.observed = read(&model(&p), &row);
    r.observations = vec![row.clone()];
    let mut pair = [
        Observation {
            kind: K::JouleThomson,
            ..row.clone()
        },
        row.clone(),
    ];
    for i in 0..2 {
        let mut a = r.clone();
        a.observations.extend_from_slice(&pair);
        a.weights = vec![1., 0., 0.];
        let o = settled(fit(&p, &a, &[]).unwrap());
        assert_eq!(o.statuses[i + 1], ThermochemistryUnavailable);
        assert_eq!(o.statuses[2 - i], Available);
        assert_eq!(o.predictions[2 - i], row.observed);
        for measured in [false, true] {
            let mut b = r.clone();
            if measured {
                b.uncertainty = Some(epcsaft_fit::fit_measurement::MeasurementUncertainty {
                    output_sigma: vec![1.],
                    ..Default::default()
                });
            }
            let pred = settled(fit(&p, &b, &pair).unwrap()).prediction_uncertainty;
            assert_eq!(pred[i].observation_status, ThermochemistryUnavailable);
            assert!(pred[i].value.is_none() && pred[i].variance.is_none());
            assert_eq!(pred[1 - i].observation_status, Available);
            assert_eq!(pred[1 - i].value, Some(row.observed));
            if measured {
                agree(pred[1 - i].variance.unwrap(), 1., 0., 1e-10);
            }
        }
        a.observations = pair.to_vec();
        a.weights.clear();
        let no = fit(&p, &a, &[]).unwrap();
        assert!(
            !no.usable
                && no.failures[0].observation == i
                && no.failures[0].status == ThermochemistryUnavailable
        );
        pair.swap(0, 1);
    }
}
fn salt_rows(t: f64) -> (Observation, Observation) {
    let mut epsilon = response(K::BulkRelativePermittivity, t, 2e6, &[0.98, 0.01, 0.01]);
    epsilon.ion_indices = [1, 2];
    epsilon.stoichiometry = [1, 1];
    let mut reference = epsilon.clone();
    reference.kind = K::SolvationGibbsEnergy;
    reference.species = vec![1];
    reference.composition = vec![1., 0., 0.];
    (epsilon, reference)
}
/// native.regression.permittivity-coordinates
#[test]
fn check_permittivity_coordinates() {
    let mut p = aqueous();
    let f = Arc::make_mut(&mut p.fixed);
    f.permittivity_form = PermittivityForm::SolventMoleWeighting.into();
    f.permittivity_solvent = vec![1, 0, 0];
    f.permittivity_solvent_normalized = true;
    f.relative_permittivity[0] = 60.;
    f.permittivity_reference_temperature_k = vec![300., 298.15, 298.15];
    f.permittivity_term_component = vec![0, 0];
    f.permittivity_term_power = vec![2, -1];
    p.permittivity_term_coefficient = vec![0.002, 4800.];
    let mut r = request();
    r.coordinates.coordinates = vec![
        coordinate(
            F::PermittivityTermCoefficient,
            &[0],
            0.002,
            0.002,
            -0.01,
            0.01,
        ),
        coordinate(
            F::PermittivityTermCoefficient,
            &[1],
            4800.,
            1600.,
            1000.,
            8000.,
        ),
    ];
    let x = [0.98, 0.01, 0.01];
    let (eps, reference) = salt_rows(320.);
    let cell = liquid(&model(&p), x.to_vec(), 320., 2e6);
    r.thermochemistry = Some(records(3));
    r.observations = vec![
        eps.clone(),
        density(320., 2e6, &x, Liquid),
        response(K::IsobaricHeatCapacity, 320., 2e6, &x),
        reference,
        solved(K::PhaseDensity, &cell, 0, &[]),
        solved(K::PhaseBulkRelativePermittivity, &cell, 0, &[]),
    ];
    let at = verify(&p, &r);
    agree(at.gradient[(0, 0)], 400., 0., 1e-10);
    agree(at.gradient[(0, 1)], 1. / 320., 0., 1e-10);
    r.observations[2..].rotate_left(1);
    for temperature in [300., 340.] {
        r.observations.push(Observation {
            temperature,
            ..eps.clone()
        });
    }
    r.singular_vectors = true;
    let o = recover(&p, &r, &[-0.4, 0.5]);
    let c = &o.covariance;
    assert_eq!(c.outcome, C::Available);
    assert!(
        c.optimizer.len() == 4
            && c.physical.len() == 4
            && c.variance_factor.is_some()
            && o.acceptance == "pass"
    );
    assert_eq!(o.statuses, vec![Available; r.observations.len()]);
    assert_eq!(o.rank_records.len(), 1);
    assert!(
        !o.rank_records[0].observation.available
            && o.rank_records[0].first_conditioning_warning.is_none()
    );
    assert!(
        o.chart.active.len() == 2 && o.chart.holds.is_empty() && o.chart.reaction_laws.is_empty()
    );
    for (i, a) in o.chart.active.iter().enumerate() {
        assert_eq!(a.family, PF::PermittivityTermCoefficient);
        assert_eq!(a.indices, [i]);
    }
    assert!(
        o.failures.is_empty()
            && o.first_numerical_failure.is_none()
            && !o.refit_negative_curvature
            && o.prediction_uncertainty.is_empty()
            && o.minimax.is_none()
            && o.reconciliation.is_none()
            && o.checks.is_empty()
            && o.stability_transitions.is_empty()
    );
    assert!(
        c.information_margin.is_none()
            && c.prior_variance_ratio.is_empty()
            && c.prior_contrast_variance_ratio.is_empty()
    );
    assert_eq!(c.data_rank, 2);
    let rho = at.predictions[1];
    let state = |m: &HelmholtzModel| m.state(320., rho, &x, true, Default::default()).unwrap();
    let s = state(&model(&p));
    let m = HelmholtzModel::new(p.clone(), o.chart.active.clone()).unwrap();
    let a = state(&m);
    assert_eq!(
        a.bulk_relative_permittivity.to_bits(),
        s.bulk_relative_permittivity.to_bits()
    );
    assert_eq!(a.pressure.to_bits(), s.pressure.to_bits());
    for k in 0..2 {
        use epcsaft_props::actions::{
            DensityActionDirection, ParameterActionDirection, PropertyObservable,
        };
        let scale = r.coordinates.coordinates[k].scale;
        let d = DensityActionDirection {
            composition: vec![0.; 3],
            parameter: vec![ParameterActionDirection {
                coordinate: o.chart.active[k].clone(),
                value: scale,
            }],
            ..Default::default()
        };
        let g = m
            .density_actions(320., rho, &x, &[PropertyObservable::Pressure], &[d])
            .unwrap()
            .results[0]
            .action
            .unwrap();
        let h = 0.005;
        let [a, b, c, d] = [-h, -h / 2., h / 2., h].map(|v| {
            let mut q = p.clone();
            q.permittivity_term_coefficient[k] += v * scale;
            state(&model(&q)).pressure
        });
        agree(
            g,
            (8. * (c - b) - d + a) / (6. * h),
            48. * f64::EPSILON * s.pressure.abs() / h + 1e-7 * g.abs(),
            0.,
        );
    }
    let f = Arc::make_mut(&mut p.fixed);
    f.permittivity_term_component[1] = 1;
    f.relative_permittivity = vec![60., 10., 10.];
    assert!(HelmholtzModel::new(p.clone(), o.chart.active.clone()).is_err());
    for form in [
        PermittivityForm::ComponentMixing,
        PermittivityForm::FullSpeciesMoleWeighting,
    ] {
        Arc::make_mut(&mut p.fixed).permittivity_form = form.into();
        let a = state(&HelmholtzModel::new(p.clone(), o.chart.active.clone()).unwrap());
        agree(
            a.permittivity_parameter_derivative[1].unwrap(),
            x[1] / 320.,
            0.,
            1e-10,
        );
    }
}
/// native.regression.polar-coordinates
#[test]
fn check_polar_coordinates() {
    for quad in [false, true] {
        let family = if quad {
            F::QuadrupoleMoment
        } else {
            F::DipoleMoment
        };
        let moment = if quad { 4. } else { 1.5 };
        for (system, mut p) in [pure(true), methanol(), aqueous()].into_iter().enumerate() {
            let ions = system == 2;
            let f = Arc::make_mut(&mut p.fixed);
            if ions {
                f.permittivity_form = PermittivityForm::DensityTemperature.into();
                p.dielectric_volume_m3_per_mol = vec![3.777e-4, 0., 0.];
                p.dielectric_temperature_k = vec![1403., 0., 0.];
            } else {
                f.sigma_term_component = vec![0, 0];
                p.sigma_term_amplitude = vec![0.15, -0.1];
                f.sigma_term_exponent = vec![-0.003, -0.005];
            }
            polar(&mut p, quad, moment);
            let mut r = propane();
            r.thermochemistry = Some(records(p.component_count()));
            r.coordinates.coordinates[0] = coordinate(family, &[0], moment, 0.5, 0.5, 6.);
            r.coordinates.coordinates[1].origin = p.sigma_constant[0];
            r.coordinates.coordinates[1].lower = 2.;
            r.coordinates.coordinates.push(coordinate(
                F::SigmaTermAmplitude,
                &[1],
                p.sigma_term_amplitude[1],
                0.2,
                -2.,
                1.,
            ));
            let x = if ions {
                vec![0.98, 0.01, 0.01]
            } else {
                vec![1.]
            };
            let rho = density(300., 2e6, &x, Liquid);
            r.observations = vec![
                rho.clone(),
                response(K::IsobaricHeatCapacity, 300., 2e6, &x),
            ];
            if ions {
                let (a, b) = salt_rows(300.);
                r.observations.extend([a, b]);
            }
            let at = verify(&p, &r);
            agree(
                at.gradient[(0, 2)],
                (p.fixed.sigma_term_exponent[1] * 300.).exp() * at.gradient[(0, 1)],
                0.,
                1e-10,
            );
            if !ions {
                let mut vir = r.clone();
                vir.observations = [K::SecondVirial, K::ThirdVirial]
                    .map(|kind| Observation {
                        kind,
                        temperature: 300.,
                        composition: vec![1.],
                        ..Default::default()
                    })
                    .to_vec();
                verify(&p, &vir);
            }
            if system == 0 {
                r.observations.push(Observation {
                    temperature: 320.,
                    ..rho
                });
                for i in [0, 2] {
                    if quad && i == 2 {
                        continue;
                    }
                    let mut a = r.clone();
                    a.coordinates.coordinates = vec![r.coordinates.coordinates[i].clone()];
                    recover(&p, &a, &[0.2]);
                }
            }
        }
    }
}
/// native.regression.cell-potential
#[test]
fn check_cell_potential() {
    let mut p = aqueous();
    Arc::make_mut(&mut p.fixed).molar_mass_kg_per_mol[1] = 0.00100794;
    let m = model(&p);
    let name = "HCl cell";
    let mut r = request();
    r.controls = intercept(&[], &[], &[], 0., 1e-12).controls;
    r.calibration_laws.insert(
        name.into(),
        ReactionLogPolynomial {
            a: 6.,
            b: 120.,
            c: 1.2,
            standard_state_id: "Harned".into(),
            ..law()
        },
    );
    for (k, origin, scale) in [
        (RC::A, 6., 1.),
        (RC::B, 120., 300.),
        (RC::C, 1.2, 1.),
        (RC::D, 0., 0.003),
    ] {
        r.coordinates.coordinates.push(Coordinate {
            origin,
            scale,
            ..rc(name, k)
        });
    }
    let salt = 0.1 * p.fixed.molar_mass_kg_per_mol[0];
    for t in [280., 320., 370.] {
        let a = liquid(&m, vec![1., salt, salt], t, 1e5);
        let mut row = Observation {
            kind: K::CellPotential,
            reaction: name.into(),
            electron_count: 1.,
            problem: Some(a.clone()),
            ..Default::default()
        };
        for i in [1, 2] {
            row.log_terms.push((
                1.,
                Observation {
                    form: Difference,
                    solvent: Some(0),
                    ..solved(K::PhaseSoluteActivity, &a, 0, &[i])
                },
            ));
        }
        let v = predict_with(
            &m,
            &row,
            PredictOptions {
                calibration_laws: Some(&r.calibration_laws),
                ..Default::default()
            },
            None,
            None,
        );
        assert_eq!(v.unit, "V");
        let ref_s = predict(&m, &solved(K::PhaseDensity, &a, 0, &[]));
        let u = &ref_s.solved.as_ref().unwrap().state().unwrap().phases[0];
        let w = &v.solved.as_ref().unwrap().state().unwrap().phases[0];
        assert_eq!(u.composition, w.composition);
        assert_eq!((u.volume, u.amount), (w.volume, w.amount));
        let gamma = read(
            &m,
            &Observation {
                ion_indices: [1, 2],
                stoichiometry: [1, 1],
                molality: 0.1,
                ..response(K::MeanIonicActivityCoefficient, t, 1e5, &[1., 0., 0.])
            },
        );
        agree(
            value(v),
            R * t / FARADAY * (6. + 120. / t + 1.2 * (t / 300.).ln() - 2. * (0.1 * gamma).ln()),
            0.,
            1e-10,
        );
        r.observations.push(row);
    }
    let mut q = r.clone();
    q.coordinates.coordinates.push(coordinate(
        F::DispersionEnergyOverK,
        &[0],
        353.95,
        10.,
        f64::NEG_INFINITY,
        f64::INFINITY,
    ));
    let mut extra = q.observations[0].clone();
    extra.electron_count = 2.;
    extra.log_terms.push((
        -0.5,
        solved(
            K::PhaseSolventActivity,
            extra.problem.as_ref().unwrap(),
            0,
            &[0],
        ),
    ));
    q.observations.push(extra);
    verify(&p, &q);
    r.observations = observations_at(&p, &r, &[0.; 4], &[0.; 3]).unwrap();
    let o = fit_from_start(&p, &r, &[0.2, -0.2, 0.2, 0.1]).unwrap();
    assert!(o.usable && o.covariance.outcome == C::RankDeficient && o.covariance.rank == 3);
    r.coordinates.coordinates.truncate(3);
    let a = recover(&p, &r, &[0.2, -0.2, 0.2]);
    assert_eq!(a.covariance.rank, 3);
    for i in 0..3 {
        let mut invalid = r.observations[0].clone();
        match i {
            0 => {
                invalid.log_terms.pop();
            }
            1 => invalid.electron_count = 0.,
            _ => {
                invalid.problem = Some(liquid(&m, vec![1., 0., 0.], 280., 1e5));
                for (_, v) in &mut invalid.log_terms {
                    v.problem.clone_from(&invalid.problem);
                }
            }
        }
        let v = predict_with(
            &m,
            &invalid,
            PredictOptions {
                calibration_laws: Some(&r.calibration_laws),
                ..Default::default()
            },
            None,
            None,
        );
        assert_ne!(v.status, Available);
    }
    let mut collision = r.clone();
    let mut a = inputs(&m, vec![1., 0., 0.]);
    let mut reaction = reactions().remove(0);
    reaction.name = name.into();
    reaction.stoichiometry = vec![-1., 1., 1.];
    a.reactions.push(reaction);
    let problem = epcsaft_eq::declared::DeclaredProblem::new(
        r.observations[0]
            .problem
            .as_ref()
            .unwrap()
            .topology()
            .clone(),
        a,
    )
    .unwrap();
    collision
        .observations
        .push(solved(K::PhaseDensity, &problem, 0, &[]));
    assert!(
        fit(&p, &collision, &[])
            .unwrap()
            .message
            .contains("collides with an equilibrium reaction")
    );
    r.coordinates.coordinates[0] = rc(name, RC::EnthalpyShift);
    r.coordinates.coordinates[0]
        .reaction
        .as_mut()
        .unwrap()
        .pivot_temperature = 300.;
    assert_eq!(fit(&p, &r, &[]).unwrap().status, "invalid_setup");
}
