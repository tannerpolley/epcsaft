//! #621 smooth comparison gate (1e-12), exact discrete branches and SI bases.
use AmountKind::{Free, Pinned};
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_eq::{
    compile::*, declared::*, layout::RowKind, nlp::*, nlp_view::EquilibriumNlpView, rows::*,
};
use epcsaft_props::{
    HelmholtzModel, ThermochemistryRecord,
    ideal::{Anchor, Correlation, Form, Interval},
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 * b.abs().max(1.), "{a} != {b}")
}
fn phase(kind: PhaseKind, amount: AmountKind, support: &[usize]) -> PhaseSpec {
    PhaseSpec {
        name: format!("{kind:?}"),
        kind,
        amount,
        support: support.to_vec(),
        composition_guess: vec![],
        packing_guess: None,
    }
}
fn one(n: usize) -> DeclaredTopology {
    DeclaredTopology::new(phase(Liquid, Free, &(0..n).collect::<Vec<_>>()), vec![]).unwrap()
}
fn vle(n: usize, amount: AmountKind) -> DeclaredTopology {
    let s = (0..n).collect::<Vec<_>>();
    DeclaredTopology::new(phase(Liquid, Free, &s), vec![phase(Vapor, amount, &s)]).unwrap()
}
fn inputs(m: &HelmholtzModel, values: Vec<f64>) -> DeclaredInputs {
    let f = &m.parameters().fixed;
    DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: f
            .charge_number
            .iter()
            .enumerate()
            .map(|(i, &charge)| Species {
                id: format!("s{i}"),
                charge,
                molar_mass_kg_per_mol: f.molar_mass_kg_per_mol.get(i).copied().filter(|v| *v > 0.),
            })
            .collect(),
        specification: Specification {
            temperature: Intensive::Fixed(280.),
            pressure: Intensive::Fixed(5e6),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values,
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
    }
}
// Same small electrolyte as the property owner's reference tests. The neutral
// cases use methane and ethane from epcsaft-props/tests/density.rs.
fn model(z: &[i32]) -> HelmholtzModel {
    let ions = z.iter().any(|&v| v != 0);
    let charged_vapor = z == [0, 1, -1];
    let mut d = ParameterDocument {
        component_ids: (0..z.len()).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: if ions {
            "fully-dissociated-debye-huckel"
        } else {
            "none"
        }
        .into(),
        ionic_dispersion_choice: if ions { "all-ion-pairs" } else { "" }.into(),
        permittivity_choice: if charged_vapor {
            "solvent-density-temperature"
        } else if ions {
            "ion-specific-suppression"
        } else {
            "none"
        }
        .into(),
        ..Default::default()
    };
    for (i, &q) in z.iter().enumerate() {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };
        add("charge_number", q.into(), "elementary-charge");
        add(
            "segment_count",
            if ions { 1.5 } else { [1., 1.6069][i] },
            "dimensionless",
        );
        add(
            "sigma_constant",
            if ions { 3.1 } else { [3.7039, 3.5206][i] },
            "angstrom",
        );
        add(
            "dispersion_energy_over_k",
            if ions {
                if i == 3 { 320. } else { 340. }
            } else {
                [150.03, 191.42][i]
            },
            "kelvin",
        );
        if q == 0 {
            add("molar_mass", 18., "gram / mole");
            if charged_vapor {
                add("dielectric_volume", 0.036, "liter / mole");
                add("dielectric_temperature", 500., "kelvin");
            } else if ions {
                add("relative_permittivity", 78., "dimensionless");
            }
        } else {
            add("packing_diameter", 2.6, "angstrom");
            add("debye_huckel_diameter", 2.7, "angstrom");
            if !charged_vapor {
                add("ion_suppression_coefficient", 1.7, "dimensionless");
            }
        }
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                index: vec![i, j],
                identity: format!("k{i},{j}"),
                magnitude: 0.,
                unit: "dimensionless".into(),
            });
        }
    }
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
fn reaction(nu: &[f64], k: f64) -> ReactionSpec {
    ReactionSpec {
        name: "rx".into(),
        stoichiometry: nu.to_vec(),
        law: ReactionLaw::EquilibriumConstant(k),
        reference: None,
    }
}
fn compile(m: &HelmholtzModel, topology: DeclaredTopology, a: DeclaredInputs) -> CompiledSystem {
    compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::new(topology, a).unwrap(),
    )
    .unwrap()
}
fn reference() -> NeutralReference {
    NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0., 1., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    }
}
fn source() -> ReactionReference {
    ReactionReference {
        reference_pressure_pa: Some(5e6),
        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
    }
}
fn accept<T>(v: Trial<T>) -> T {
    match v.unwrap() {
        TrialOutcome::Accept(v) => v,
        TrialOutcome::RejectBacktrack(e) => panic!("{e}"),
    }
}
fn check(a: f64, b: f64, j: usize, i: usize) {
    assert!(
        (a - b).abs() <= 1e-8 * b.abs().max(1.),
        "row {i} col {j}: analytic {a} vs central {b}"
    );
}
fn sample(v: &mut EquilibriumNlpView, x: &[f64], factor: f64, w: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut out = vec![0.; 1 + w.len() + n];
    out[0] = accept(v.f(x));
    accept(v.g(x, &mut out[1..=w.len()]));
    let mut jac = vec![0.; w.len() * n];
    accept(v.jac_g(x, &mut jac));
    let grad = &mut out[1 + w.len()..];
    accept(v.grad_f(x, grad));
    for j in 0..n {
        grad[j] = factor * grad[j]
            + w.iter()
                .enumerate()
                .map(|(i, &l)| l * jac[i * n + j])
                .sum::<f64>();
    }
    out
}
fn check_derivatives(c: &CompiledSystem, y: &[f64]) {
    let mut v = EquilibriumNlpView::new(c, y, false).unwrap();
    let x = v.start(y, None).unwrap().x;
    let l = v.layout();
    let n = x.len();
    let m = l.g_bounds.len();
    assert_eq!(l.curvature, Curvature::Exact);
    assert_eq!(
        l.jac,
        (0..m)
            .flat_map(|i| (0..n).map(move |j| (i, j)))
            .collect::<Vec<_>>()
    );
    assert_eq!(
        l.hess,
        (0..n)
            .flat_map(|i| (0..=i).map(move |j| (i, j)))
            .collect::<Vec<_>>()
    );
    let mut grad = vec![0.; n];
    let mut jac = vec![0.; n * m];
    accept(v.grad_f(&x, &mut grad));
    accept(v.jac_g(&x, &mut jac));
    let mut h = vec![0.; n * (n + 1) / 2];
    let w = (0..m).map(|i| 0.3 - 0.07 * i as f64).collect::<Vec<_>>();
    let factor = 1.73;
    accept(v.h(&x, 0., &vec![0.; m], &mut h));
    assert!(h.iter().all(|&a| a == 0.));
    accept(v.h(&x, 0., &w, &mut h));
    assert!(h.iter().any(|&a| a.abs() > 1e-5));
    let constraints = h.clone();
    accept(v.h(&x, factor, &w, &mut h));
    assert_eq!(v.work.prepared_points, 1);
    if l.x_bounds.len() == c.layout().unknown_count() {
        assert_eq!(constraints, h)
    } else {
        assert_ne!(constraints, h)
    }
    for j in 0..n {
        // Symmetric differences at two radii cancel the quadratic error.
        let d = 0.0003 * x[j].abs().max(1.);
        let mut derivative = |h: f64| {
            let mut z = x.clone();
            z[j] += h;
            let plus = sample(&mut v, &z, factor, &w);
            z[j] = x[j] - h;
            let minus = sample(&mut v, &z, factor, &w);
            plus.iter()
                .zip(minus)
                .map(|(a, b)| (a - b) / (2. * h))
                .collect::<Vec<_>>()
        };
        let coarse = derivative(d);
        let fine = derivative(d / 2.);
        let fd = |i: usize| (4. * fine[i] - coarse[i]) / 3.;
        check(grad[j], fd(0), j, 0);
        for i in 0..m {
            check(jac[i * n + j], fd(1 + i), j, i);
        }
        for i in 0..n {
            let a = i.max(j);
            check(h[a * (a + 1) / 2 + i.min(j)], fd(m + 1 + i), j, i);
        }
    }
}

fn binary(scale: f64) -> (CompiledSystem, Vec<f64>) {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![2. * scale, 2. * scale]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(1e6);
    let c = compile(&m, vle(2, Free), a);
    let mut y = vec![
        0.18f64.ln(),
        0.82f64.ln(),
        2. * scale,
        0.39f64.ln(),
        0.82f64.ln(),
        0.18f64.ln(),
        2. * scale,
        0.012f64.ln(),
    ];
    y.resize(c.layout().unknown_count(), 0.);
    (c, y)
}
#[test]
fn neutral_vle_exact_chart_and_feed_units() {
    let (c, y) = binary(1.);
    check_derivatives(&c, &y);
    let (other, z) = binary(3.);
    let mut v = EquilibriumNlpView::new(&c, &y, false).unwrap();
    let mut u = EquilibriumNlpView::new(&other, &z, false).unwrap();
    assert_eq!(v.chart()[2], 2.);
    let x = v.start(&y, None).unwrap().x;
    assert_eq!(x, u.start(&z, None).unwrap().x);
    let f = accept(v.f(&x)) * v.options().objective_factor;
    close(f, accept(u.f(&x)) * u.options().objective_factor);
    let w = Dual {
        lambda: vec![0.4; 4],
        z_l: vec![0.2; 8],
        z_u: vec![0.6; 8],
    };
    let persisted = v.persisted_dual(&w).unwrap();
    close(persisted.lambda[0], 0.1);
    close(persisted.z_l[0], 0.05);
    close(persisted.z_l[2], 0.1);
    assert_eq!(v.start(&y, Some(&persisted)).unwrap().warm.unwrap(), w);
    v.reset_chart(&y, true).unwrap();
    assert!(v.last_prepared().is_none());
    assert!(v.chart().iter().all(|&a| a == 1.));
    let mut h = vec![0.; 36];
    assert!(v.h(&x, 1., &[], &mut h).is_err());
    assert!(matches!(
        v.f(&[1e3; 8]).unwrap(),
        TrialOutcome::RejectBacktrack(_)
    ));
    assert_eq!(v.work.rejected.len(), 1);
}
#[test]
fn pounce_binary_vle() {
    use std::{cell::RefCell, rc::Rc};
    let (c, y) = binary(1.);
    let v = EquilibriumNlpView::new(&c, &y, false).unwrap();
    let start = v.start(&y, None).unwrap();
    let options = v.options();
    let view = Rc::new(RefCell::new(v));
    let out = PounceBackend.solve(view.clone(), &start, &options).unwrap();
    let end = out.evidence.endpoint.as_ref().unwrap();
    eprintln!(
        "VLE {:?} iterations {} x {:?} g {:?} last {:?}",
        out.status,
        out.evidence.iterations.len(),
        end.x,
        end.g,
        out.evidence.iterations.last()
    );
    assert!(matches!(
        out.status,
        Status::SolveSucceeded | Status::SolvedToAcceptableLevel
    ));
    assert!(end.g.iter().all(|a| a.abs() < 1e-9));
    let y = view.borrow().physical_point(&end.x).unwrap();
    assert!(y[0].exp() < 0.5 && y[4].exp() > 0.5 && y[3] > y[7] && y[2] > 0. && y[6] > 0.);
    let r = evaluate(&c, &y).unwrap();
    for (i, j) in [(0, 3), (1, 4)] {
        assert!((r.values[i] - r.values[j]).abs() < 1e-8);
    }
    for i in [2, 5] {
        assert!(r.values[i].abs() < 1e-8);
    }
}
#[test]
fn reactive_ions_and_s6() {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
    a.reactions.push(reaction(&[0., 1., 1., -1.], 2.));
    let c = compile(&m, one(4), a.clone());
    let mut y = c.generic_point().unwrap();
    y[4] = 3.2;
    check_derivatives(&c, &y);
    a.reactions.clear();
    a.source_reference = Some(reference());
    let mut r = reaction(&[0., 1., 1., 0.], 2.);
    r.reference = Some(source());
    a.solids.push(SolidSpec {
        dissolution: r,
        amount: Free,
        molar_volume_m3_per_mol: 2.7e-5,
        pressure_min_pa: Some(1e5),
        pressure_max_pa: Some(6e6),
    });
    let c = compile(&m, one(4), a);
    let mut y = c.generic_point().unwrap();
    y[4] = 3.1;
    y[6] = 0.05;
    check_derivatives(&c, &y);
    y[8] = 1.;
    y[9] = 2.;
    let at = prepare_point(
        &c,
        &y,
        PrepareOptions {
            solid_present: Some(vec![true]),
            ..Default::default()
        },
    )
    .unwrap();
    close(
        solid_affinity(&c, &at, 0).unwrap(),
        3. - c.solids()[0].log_k,
    );
    close(
        *evaluate_at(&c, &at).unwrap().values.last().unwrap(),
        c.solids()[0].log_k - 3.,
    );
}
#[test]
fn caloric_ph_ps_uv() {
    let interval = Interval {
        lower: 200.,
        upper: 500.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![35., 0.1],
                Anchor {
                    t: 300.,
                    h: 1000.,
                    s: 40.,
                },
            ),
        },
    };
    let record = ThermochemistryRecord {
        standard_pressure: 1e5,
        component_intervals: vec![vec![interval]; 2],
        formation_references: vec![],
    };
    let m = HelmholtzModel::with_options(
        model(&[0, 0]).parameters().clone(),
        vec![],
        Some(record),
        Default::default(),
    )
    .unwrap();
    for kind in [
        TargetKind::Enthalpy,
        TargetKind::Entropy,
        TargetKind::InternalEnergy,
    ] {
        let mut a = inputs(&m, vec![1., 3.]);
        a.specification.temperature = Intensive::Free(Some(280.));
        if kind == TargetKind::InternalEnergy {
            a.specification.pressure = Intensive::Free(Some(2e6));
            a.specification
                .targets
                .push((TargetKind::Volume, TargetValue::Molar(0.003)));
        }
        a.specification
            .targets
            .push((kind, TargetValue::Molar(-250.)));
        let c = compile(&m, one(2), a);
        let mut y = c.generic_point().unwrap();
        y[2] = 4.;
        check_derivatives(&c, &y);
        let at = prepare_point(&c, &y, Default::default()).unwrap();
        let mut d = vec![0.; extended_control_width(&c)];
        let target = target_control(&c, kind);
        d[target] = 1.;
        let series = evaluate_row_series(&c, &at, &[y.clone(), vec![0.; y.len()]], &d).unwrap();
        close(
            *series.rows[1].last().unwrap(),
            -1. / (R * if kind == TargetKind::Entropy {
                1.
            } else {
                at.temperature
            }),
        );
        if kind == TargetKind::Enthalpy {
            let mut thermal = vec![0.; y.len() + control_width(&c)];
            thermal[2] = 1.;
            let adjoint =
                enthalpy_adjoint(&c, &at, &thermal, |_| Ok(vec![0.; c.layout().rows().len()]))
                    .unwrap();
            // Enthalpy is homogeneous and linear in the phase amount.
            close(adjoint[4], 0.);
            let rows = evaluate_at(&c, &at).unwrap();
            close(
                adjoint[5],
                rows.values.last().unwrap() * R * at.temperature - 250.,
            );
            for i in [0, 1, 3, 4] {
                close(adjoint[2 * i] * y[2], adjoint[2 * i + 1]);
            }
        }
        if kind == TargetKind::InternalEnergy {
            // Create a stationary UV Lagrangian by choosing P from the EOS.
            y[3] = 0.015f64.ln();
            let at = prepare_point(&c, &y, Default::default()).unwrap();
            let f = &at.phases[0];
            y[5] = R * at.temperature * (1. / f.volume - f.derivative.gradient[1]);
            let at = prepare_point(&c, &y, Default::default()).unwrap();
            let h = entropy_hessian_at(&c, &at).unwrap();
            let n = y.len();
            close(h[2 * n + 2], 0.);
            assert!(h[3 * n + 3] > 0. && h[4 * n + 4] > 0.);
            assert!(h[5 * n..6 * n].iter().all(|&a| a == 0.));
        }
    }
}
#[test]
fn ideal_rows_and_series() {
    let m = model(&[0, 0]);
    for model in [
        CompiledModel::IdealMoleFraction,
        CompiledModel::IdealMolarity {
            solution_volume_m3: 0.002,
            solvent_index: Some(0),
        },
    ] {
        let mut a = inputs(&m, vec![1., 3.]);
        a.model = model.kind();
        a.reactions.push(reaction(&[-1., 1.], 2.));
        let c = compile_declared(&model, &DeclaredProblem::new(one(2), a).unwrap()).unwrap();
        let y = [0.25f64.ln(), 0.75f64.ln()];
        let r = evaluate(&c, &y).unwrap();
        close(
            r.values[0],
            if matches!(model, CompiledModel::IdealMoleFraction) {
                1.5f64.ln()
            } else {
                0.75f64.ln()
            },
        );
        close(r.values[1], 0.);
        check_derivatives(&c, &y);
    }
    let (c, y) = binary(1.);
    let at = prepare_point(&c, &y, Default::default()).unwrap();
    let zero = vec![0.; y.len()];
    let mut direction = zero.clone();
    direction[0] = 1.;
    let state = [y, direction, zero.clone(), zero];
    let series = evaluate_row_series(&c, &at, &state, &[0.; 4]).unwrap();
    assert!(series.unavailable.is_none());
    let i = c
        .layout()
        .rows()
        .iter()
        .position(|r| r.kind == RowKind::Normalization)
        .unwrap();
    close(series.rows[3][i], 0.18 / 6.);
    let jac = jacobian_at(&c, &at, false).unwrap();
    for (a, row) in jac.chunks(state[0].len()).zip(&series.rows[1]) {
        close(a[0], *row);
    }
}
#[test]
fn ideal_gas_exact_rows_and_trace_classification() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 1e-9]);
    a.model = ModelKind::IdealGas;
    let top = DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap();
    let c = compile_declared(
        &CompiledModel::IdealGas,
        &DeclaredProblem::new(top, a).unwrap(),
    )
    .unwrap();
    let rho = 5e6 / (R * 280.);
    let mut y = c.generic_point().unwrap();
    y[0] = 0.;
    y[1] = 1e-9f64.ln();
    y[2] = 1.;
    let at = prepare_point(&c, &y, Default::default()).unwrap();
    let eval = evaluate_at(&c, &at).unwrap();
    close(eval.values[0], rho.ln());
    close(eval.values[2], 1e-9);
    let ones = vec![1.; eval.values.len()];
    let scaled = classified_residuals(&c, &at, &ones);
    close(scaled[1], 1e-9 / c.feed_total());
    close(scaled[2], 1. / c.feed_total());
    close(scaled[4], c.feed_total() / 1e-9);
    let clamped = prepare_point(
        &c,
        &y,
        PrepareOptions {
            clamped_rows: vec![1],
            ..Default::default()
        },
    )
    .unwrap();
    close(classified_residuals(&c, &clamped, &ones)[1], 1.);
    let jac = jacobian_at(&c, &clamped, false).unwrap();
    assert_eq!(&jac[y.len()..2 * y.len()], &[0., 1., 0., 0., 0., 0.]);
    let state = [
        y.clone(),
        vec![0., 0., 0., 1., 0., 0.],
        vec![0.; 6],
        vec![0.; 6],
    ];
    let series = evaluate_row_series(&c, &at, &state, &[0.; 4]).unwrap();
    for (j, v) in [1., -1., 0.5, -1. / 6.].into_iter().enumerate() {
        close(series.phase[j][0][1], v / rho);
        if j > 0 {
            close(series.rows[j][2], -v);
        }
    }
}
#[test]
fn prescribed_ionic_pressure_chart_and_loading() {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![]);
    a.specification.pressure = Intensive::Free(Some(5e6));
    a.prescribed_liquid_composition = Some(vec![0.8, 0.1, 0.1, 0.]);
    let first = phase(Liquid, Free, &[0, 1, 2]);
    let mut second = first.clone();
    second.name = "conjugate".into();
    second.composition_guess = vec![0.9, 0.05, 0.05, 0.];
    let c = compile(&m, DeclaredTopology::new(first, vec![second]).unwrap(), a);
    let y = c.generic_point().unwrap();
    let view = EquilibriumNlpView::new(&c, &y, false).unwrap();
    assert_eq!(view.chart()[c.layout().prescribed_pressure().unwrap()], 5e6);
    check_derivatives(&c, &y);
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 3.]);
    a.specification.pressure = Intensive::Free(Some(5e6));
    a.loading = Some(AffineLoading {
        initial: vec![1., 1.],
        direction: vec![0., 1.],
        lower: 0.5,
        upper: 3.,
        seed: 2.,
        pressure_pa: 5e6,
    });
    let c = compile(&m, vle(2, Pinned(0.)), a);
    check_derivatives(&c, &c.generic_point().unwrap());
}
#[test]
fn parameter_and_source_forcing() {
    use epcsaft_props::{ActiveParameter, ParameterFamily};
    let m = HelmholtzModel::new(
        model(&[0, 0]).parameters().clone(),
        vec![ActiveParameter {
            family: ParameterFamily::SigmaConstant,
            indices: vec![0],
        }],
    )
    .unwrap();
    let mut a = inputs(&m, vec![1., 3.]);
    a.reactions.push(reaction(&[-1., 1.], 2.));
    let c = compile(&m, one(2), a.clone());
    let y = c.generic_point().unwrap();
    let at = prepare_point(&c, &y, Default::default()).unwrap();
    let states = vec![y.clone(), vec![0.; y.len()]];
    let mut control = vec![0.; extended_control_width(&c)];
    control[4] = 1.;
    let series = evaluate_row_series(&c, &at, &states, &control).unwrap();
    assert!(series.unavailable.is_none());
    let sample = |delta| {
        let model = m.with_active_values(&[3.7039 + delta]).unwrap();
        let c = compile(&model, one(2), a.clone());
        evaluate(&c, &y).unwrap().values
    };
    let h = 1e-5;
    for (i, (a, b)) in sample(h).into_iter().zip(sample(-h)).enumerate() {
        check(series.rows[1][i], (a - b) / (2. * h), 4, i);
    }
    let lever = lever_jacobian(&c, &y).unwrap();
    for (v, &expected) in lever.chunks(control_width(&c)).zip(&series.rows[1]) {
        close(v[4], expected);
    }
    control[4] = 0.;
    control[5] = 1.;
    let series = evaluate_row_series(&c, &at, &states, &control).unwrap();
    close(series.rows[1][0], 0.5);
    close(series.rows[1][1], -0.5);
    control[6] = 1.;
    let series = evaluate_row_series(&c, &at, &states, &control).unwrap();
    assert!(matches!(series.unavailable, Some((1, _))));
    assert_eq!(series.rows.len(), 1);
    let errors = row_uncertainty_at(&c, &at).unwrap();
    assert!(errors.inner.iter().all(|e| *e >= 0. && e.is_finite()));
}
#[test]
fn vapor_charge_uses_log_sums_only_for_numerical_rows() {
    let m = model(&[0, 1, -1]);
    let mut a = inputs(&m, vec![2., 0.1, 0.1]);
    a.specification.pressure = Intensive::Free(Some(1e5));
    let c = compile(&m, vle(3, Pinned(0.)), a);
    let (r, p) = c.log_charge_rows()[0];
    let block = &c.layout().phases()[p];
    let j = block.composition.start;
    let mut y = c.generic_point().unwrap();
    y[j] = 0.;
    y[j + 1] = 1e-9f64.ln();
    y[j + 2] = 2e-9f64.ln();
    let at = prepare_point(&c, &y, Default::default()).unwrap();
    let raw = evaluate_at(&c, &at).unwrap().values;
    close(raw[r], -1e-9);
    close(classified_residuals(&c, &at, &raw)[r], -2f64.ln());
    let jac = jacobian_at(&c, &at, false).unwrap();
    let scaled = numerical_rows(&c, &at, &jac, y.len());
    close(scaled[r * y.len() + j + 1], 1.);
    close(scaled[r * y.len() + j + 2], -1.);
    close(jac[r * y.len() + j + 1], 1e-9);
}

#[test]
fn reacting_caloric_anchor_recovers_missing_species() {
    let interval = |entropy| Interval {
        lower: 200.,
        upper: 500.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![35.],
                Anchor {
                    t: 300.,
                    h: 1000.,
                    s: entropy,
                },
            ),
        },
    };
    let base = model(&[0, 0]);
    let make = |second: Vec<Interval>| {
        let record = ThermochemistryRecord {
            standard_pressure: 1e5,
            component_intervals: vec![vec![interval(40.)], second],
            formation_references: vec![],
        };
        let m = HelmholtzModel::with_options(
            base.parameters().clone(),
            vec![],
            Some(record),
            Default::default(),
        )
        .unwrap();
        let mut a = inputs(&m, vec![1., 3.]);
        a.reactions.push(reaction(&[-1., 1.], 2.));
        a.specification.temperature = Intensive::Free(Some(280.));
        a.specification
            .targets
            .push((TargetKind::Entropy, TargetValue::Extensive(120.)));
        compile(&m, one(2), a)
    };
    let derived = make(vec![]);
    let complete = make(vec![interval(40. + R * 2f64.ln())]);
    let y = derived.generic_point().unwrap();
    let evaluate_all = |c: &CompiledSystem| {
        let at = prepare_point(c, &y, Default::default()).unwrap();
        let mut v = evaluate_at(c, &at).unwrap().values;
        v.extend(jacobian_at(c, &at, false).unwrap());
        v.extend(constraint_hessian_at(c, &at, &vec![1.; c.layout().rows().len()]).unwrap());
        v
    };
    for (a, b) in evaluate_all(&derived)
        .into_iter()
        .zip(evaluate_all(&complete))
    {
        close(a, b);
    }
}
