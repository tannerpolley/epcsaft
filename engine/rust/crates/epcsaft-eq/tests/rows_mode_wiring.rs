//! Equimolar methane/ethane with the Gross parameters from the density tests.
#![forbid(unsafe_code)]
use epcsaft_eq::{
    compile::*, declared::*, layout::Condition, nlp::*, nlp_view::EquilibriumNlpView, rows::*,
};
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

fn binary(critical: bool) -> (CompiledSystem, Vec<f64>) {
    let mut d = ParameterDocument {
        component_ids: vec!["methane".into(), "ethane".into()],
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..2 {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };

        add("charge_number", 0., "elementary-charge");
        add("segment_count", [1., 1.6069][i], "dimensionless");
        add("sigma_constant", [3.7039, 3.5206][i], "angstrom");
        add("dispersion_energy_over_k", [150.03, 191.42][i], "kelvin");
        add("molar_mass", [16.04, 30.07][i], "gram / mole");
    }
    d.entries.push(ParameterEntry {
        field: "k_ij".into(),
        index: vec![1, 0],
        identity: "k10".into(),
        magnitude: 0.,
        unit: "dimensionless".into(),
    });
    let m = HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap();
    let t = if critical { 265. } else { 240. };
    let p = if critical { 7e6 } else { 4e6 };
    let mode_guess = vec![0.45, 0.89];
    let density_guess = if critical { 9000. } else { 4500. };
    let eta = m.packing_fraction_coefficient(t, &[0.5, 0.5]).unwrap() * density_guess;
    let mut y = vec![
        0.5_f64.ln(),
        0.5_f64.ln(),
        1.,
        eta.ln(),
        mode_guess[0],
        mode_guess[1],
    ];
    let condition = if critical {
        y.push(t);
        Condition::Critical {
            density_guess,
            mode_guess,
        }
    } else {
        Condition::Spinodal {
            density_guess,
            mode_guess,
            density_nodes: vec![100., 20000.],
        }
    };
    y.extend([p, 7., 6.]);
    let topology = DeclaredTopology::new(
        PhaseSpec {
            name: "fluid".into(),
            kind: PhaseKind::Liquid,
            amount: AmountKind::Free,
            support: vec![0, 1],
            composition_guess: vec![],
            packing_guess: None,
        },
        vec![],
    )
    .unwrap();
    let f = &m.parameters().fixed;
    let a = DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: f
            .charge_number
            .iter()
            .enumerate()
            .map(|(i, &charge)| Species {
                id: d.component_ids[i].clone(),
                charge,
                molar_mass_kg_per_mol: f.molar_mass_kg_per_mol.get(i).copied().filter(|v| *v > 0.),
            })
            .collect(),
        specification: Specification {
            temperature: if critical {
                Intensive::Free(Some(t))
            } else {
                Intensive::Fixed(t)
            },
            pressure: Intensive::Free(Some(p)),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values: vec![0.5, 0.5],
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        source_reference: None,
        solids: vec![],
        loading: None,
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: 1e-10,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
        limits: Default::default(),
    };
    let c = compile_special(&CompiledModel::Helmholtz(m), &topology, &a, &condition).unwrap();
    (c, y)
}

fn solve(critical: bool) {
    use epcsaft_eq::{
        critical::HelmholtzModeRecord,
        math::{JacobiControls, Matrix},
        spinodal::HelmholtzSpectrum,
    };
    use std::{cell::RefCell, rc::Rc};
    let (c, y) = binary(critical);
    let v = EquilibriumNlpView::new(&c, &y, false).unwrap();
    let start = v.start(&y, None).unwrap();
    let options = v.options();
    let view = Rc::new(RefCell::new(v));
    let out = PounceBackend.solve(view.clone(), &start, &options).unwrap();

    let end = out.evidence.endpoint.as_ref().unwrap();
    let point = view.borrow().physical_point(&end.x).unwrap();
    let at = prepare_point(&c, &point, Default::default()).unwrap();
    let values = evaluate_at(&c, &at).unwrap().values;
    let norm = values.iter().map(|v| v.abs()).fold(0., f64::max);
    eprintln!(
        "critical={critical} {:?} iterations={} T={} P={} density={} norm={norm:e}",
        out.status,
        out.evidence.iterations.len(),
        at.temperature,
        at.pressure,
        1. / at.phases[0].volume
    );
    assert!(matches!(
        out.status,
        Status::SolveSucceeded | Status::SolvedToAcceptableLevel
    ));
    assert!(norm <= 1e-10);
    let controls = JacobiControls {
        tolerance: f64::EPSILON,
        max_sweeps: 64,
    };
    let phase = &at.phases[0];
    let spectrum = HelmholtzSpectrum::from_hessian(
        &phase.derivative,
        &phase.composition,
        &[0.5, 0.5],
        None,
        controls,
    )
    .unwrap();
    let jac = jacobian_at(&c, &at, true).unwrap();
    let n = point.len();
    let augmented = Matrix::from_fn(n, n, |i, j| jac[i * n + j]);
    let record =
        HelmholtzModeRecord::evaluate(&spectrum, &point[4..6], &augmented, controls).unwrap();
    assert!(record.resolved(), "{record:?}");
}
#[test]
fn critical_solve() {
    solve(true)
}
#[test]
fn spinodal_solve() {
    solve(false)
}

fn check(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-8, "{a} vs {b}");
}

#[test]
fn compiled_jacobian_and_lagrangian_curvature() {
    for critical in [false, true] {
        let (c, y) = binary(critical);
        let n = y.len();
        let at = prepare_point(&c, &y, Default::default()).unwrap();
        let jac = jacobian_at(&c, &at, false).unwrap();
        let lambda: Vec<_> = (0..n).map(|i| (i as f64 + 1.) / n as f64).collect();
        let hess = hessian_at(&c, &at, &lambda).unwrap();
        let mut view = EquilibriumNlpView::new(&c, &y, false).unwrap();
        let pattern = view.layout().hess;
        let mut lower = vec![0.; pattern.len()];
        // Both systems are feasibility problems with identically zero objective.
        assert!(matches!(
            view.h(&y, -2.3, &lambda, &mut lower).unwrap(),
            TrialOutcome::Accept(())
        ));
        for (&(i, j), v) in pattern.iter().zip(lower) {
            assert_eq!(v, hess[i * n + j]);
        }
        for j in 0..n {
            let sample = |delta: f64| {
                let mut z = y.clone();
                z[j] += delta;
                let point = prepare_point(&c, &z, Default::default()).unwrap();
                let mut values = evaluate_at(&c, &point).unwrap().values;
                let jac = jacobian_at(&c, &point, true).unwrap();
                values.extend((0..n).map(|i| {
                    lambda
                        .iter()
                        .enumerate()
                        .map(|(r, w)| w * jac[r * n + i])
                        .sum::<f64>()
                }));
                values
            };
            let h = f64::EPSILON.powf(0.2) * y[j].abs().max(1.);
            let [a, b, d, e] = [-2., -1., 1., 2.].map(|v| sample(h * v));
            let central = |i: usize| (8. * (d[i] - b[i]) - (e[i] - a[i])) / (12. * h);
            for i in 0..n {
                check(jac[i * n + j], central(i));
                check(hess[i * n + j], central(n + i));
            }
        }
    }
}

#[test]
fn mode_series_keeps_quadratic_path_before_refusal() {
    for critical in [false, true] {
        let (c, y) = binary(critical);
        let at = prepare_point(&c, &y, Default::default()).unwrap();
        let a: Vec<_> = y
            .iter()
            .enumerate()
            .map(|(i, v)| v * if i % 2 == 0 { 0.12 } else { -0.17 })
            .collect();
        let b: Vec<_> = y.iter().map(|v| 0.03 * v).collect();
        let state = [y.clone(), a.clone(), b.clone(), vec![0.; y.len()]];
        let series = evaluate_row_series(&c, &at, &state, &vec![0.; control_width(&c)]).unwrap();
        let (order, reason) = series.unavailable.unwrap();
        assert_eq!(order, 3);
        assert!(format!("{reason:?}").contains("EnergyOrderUnavailable"));
        assert_eq!(series.rows.len(), 3);
        let center = evaluate_at(&c, &at).unwrap().values;
        assert_eq!(series.rows[0], center);
        let sample = |h: f64| {
            let z: Vec<_> = (0..y.len()).map(|i| y[i] + h * (a[i] + h * b[i])).collect();
            evaluate(&c, &z).unwrap().values
        };
        // Fourth-order central differences, dividing the second derivative by 2!.
        let h = f64::EPSILON.powf(1. / 6.) * 2.;
        let [l, m, p, r] = [-2., -1., 1., 2.].map(|v| sample(h * v));
        for i in 0..y.len() {
            check(
                series.rows[1][i],
                (8. * (p[i] - m[i]) - (r[i] - l[i])) / (12. * h),
            );
            check(
                series.rows[2][i],
                (16. * (p[i] + m[i] - 2. * center[i]) - (r[i] + l[i] - 2. * center[i]))
                    / (24. * h * h),
            );
        }
    }
}
