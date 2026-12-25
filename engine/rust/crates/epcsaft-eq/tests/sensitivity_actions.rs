//! Exact composition witnesses and re-solved PC-SAFT comparisons for #621.
use AmountKind::Free;
use PhaseKind::Liquid;
use SolvedStateActionDirection as D;
use SolvedStateActionStatus as S;
use SolvedStateObservable as O;
use SolvedStateObservableKind as K;
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    math::*,
    nlp::{NlpBackend, PounceBackend, Status},
    nlp_view::EquilibriumNlpView,
    problem::*,
    rows::*,
    sensitivity::*,
};
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily, ThermochemistryRecord,
    ideal::{Anchor, Correlation, Form, Interval},
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
use std::{cell::RefCell, rc::Rc};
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
fn compile(m: &HelmholtzModel, topology: DeclaredTopology, a: DeclaredInputs) -> CompiledSystem {
    compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::new(topology, a).unwrap(),
    )
    .unwrap()
}
const LU: LuControls = LuControls {
    pivot_tolerance: 1e-14,
    residual_tolerance: 1e-11,
};
fn polish(c: &CompiledSystem, mut y: Vec<f64>) -> Vec<f64> {
    let n = c.layout().unknown_count();
    y.resize(n, 0.);
    for _ in 0..4 {
        let at = prepare_point(c, &y, Default::default()).unwrap();
        let f = evaluate_at(c, &at).unwrap().values;
        if f.iter().all(|v| v.abs() < 2e-14) {
            break;
        }
        let j = Matrix::new(n, n, jacobian_at(c, &at, false).unwrap()).unwrap();
        let delta = FullPivLU::factor(&j, LU).unwrap().solve(&f).unwrap();
        for (a, b) in y.iter_mut().zip(delta) {
            *a -= b;
        }
    }
    let r = classified_residual_norm(c, &y).unwrap();
    assert!(r < 1e-12, "{r} {y:?}");
    y
}
fn solve(c: &CompiledSystem) -> Vec<f64> {
    let mut seed = c.generic_point().unwrap();
    for (j, &i) in c.layout().phases()[0]
        .composition
        .clone()
        .zip(&c.phases()[0].support)
    {
        seed[j] = c.feed_composition()[i].ln();
    }
    if let Some(j) = c.layout().phases()[0].amount {
        seed[j] = c.feed_total();
    }
    seed[c.layout().phases()[0].volume.unwrap()] = 0.03_f64.ln();
    solve_from(c, &seed)
}
fn solve_from(c: &CompiledSystem, seed: &[f64]) -> Vec<f64> {
    let v = EquilibriumNlpView::new(c, seed, false).unwrap();
    let start = v.start(seed, None).unwrap();
    let opt = v.options();
    let view = Rc::new(RefCell::new(v));
    let out = PounceBackend.solve(view.clone(), &start, &opt).unwrap();
    // The dense electrolyte can close every constraint exactly while the
    // barrier still reports a tiny direction. Check the actual primal and
    // dual defects before recovering the defining chemical multipliers.
    let qualified_tiny = out.status == Status::SearchDirectionBecomesTooSmall
        && out
            .evidence
            .iterations
            .last()
            .is_some_and(|r| r.inf_pr <= opt.tol && r.inf_du <= opt.tol && r.d_norm <= opt.tol);
    assert!(
        matches!(
            out.status,
            Status::SolveSucceeded | Status::SolvedToAcceptableLevel
        ) || qualified_tiny,
        "{:?}",
        out.status
    );
    let y = view
        .borrow()
        .physical_point(&out.evidence.endpoint.unwrap().x)
        .unwrap();
    polish(c, y)
}
fn fluid(active: bool) -> HelmholtzModel {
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
    let theta = if active {
        vec![ActiveParameter {
            family: ParameterFamily::SigmaConstant,
            indices: vec![0],
        }]
    } else {
        vec![]
    };
    HelmholtzModel::with_options(
        model(&[0, 0]).parameters().clone(),
        theta,
        Some(record),
        Default::default(),
    )
    .unwrap()
}
fn point(m: &HelmholtzModel, t: f64, p: f64, feed: Vec<f64>) -> (CompiledSystem, Vec<f64>) {
    let mut a = inputs(m, feed);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(p);
    let c = compile(m, one(2), a);
    let y = solve(&c);
    (c, y)
}
fn feed() -> D {
    D {
        feed_amounts_mol: vec![1., 0.],
        ..Default::default()
    }
}
fn temp() -> D {
    D {
        temperature_k: 1.,
        ..Default::default()
    }
}
fn batch(s: &QualifiedState<'_>, k: K, d: &[D]) -> SolvedStateActionBatch {
    let b = solved_state_actions(s, &[O::new(k)], d).unwrap();
    assert_eq!(b.results[0].status, S::Available, "{k:?} {d:?} {b:?}");
    b
}
fn action(s: &QualifiedState<'_>, k: K, d: &[D]) -> f64 {
    batch(s, k, d).results[0].action.unwrap()
}
fn close(x: f64, y: f64, tol: f64) {
    let e = (x - y).abs() / y.abs().max(1.);
    eprintln!("{x:.14e} vs {y:.14e} error {e:.4e}");
    assert!(e <= tol);
}
#[test]
fn composition_coefficients_and_feed_scaling() {
    let m = fluid(false);
    for scale in [1., 100.] {
        let (c, y) = point(&m, 330., 1.5e6, vec![scale, 3. * scale]);
        let s = QualifiedState::new(&c, &y);
        let d = D {
            feed_amounts_mol: vec![scale, 0.],
            ..Default::default()
        };
        for (i, expected) in [3. / 16., -6. / 64., 18. / 256.].into_iter().enumerate() {
            let dirs = vec![d.clone(); i + 1];
            close(action(&s, K::PhaseMoleFraction, &dirs), expected, 1e-12);
            close(
                action(&s, K::PhaseComponentAmount, &dirs) / scale,
                if i == 0 { 1. } else { 0. },
                1e-12,
            );
        }
        let e = equilibrium_numerical_estimates(&s).unwrap();
        let projected = project_numerical_estimate(&e, &Matrix::identity(y.len())).unwrap();
        assert!(projected.radius.iter().all(|v| v.is_finite() && *v > 0.));
    }
}
#[test]
fn heat_capacity_adjoint_and_stale_records() {
    let m = fluid(false);
    let (c, y) = point(&m, 330., 1.5e6, vec![1., 3.]);
    let s = QualifiedState::new(&c, &y);
    let mut cache = SolvedStateCaloricCenter::default();
    let cp = [O::new(K::EquilibriumIsobaricHeatCapacity)];
    let b = solved_state_first_actions(&s, &cp, &[feed(), temp()], &mut cache).unwrap();

    assert!(b[0].used_adjoint);
    assert_eq!(b[0].maximum_energy_order, 3);
    // Feed and thermal tangents are reused by the adjoint contraction.
    assert_eq!(b[0].linear_solves, 3);
    assert!(!b[1].used_adjoint);
    let v = b[0].results[0].value.unwrap();
    let slope = b[0].results[0].action.unwrap();
    close(v, action(&s, K::SystemEnthalpy, &[temp()]) / 4., 1e-12);
    close(
        slope,
        (action(&s, K::SystemEnthalpy, &[temp(), feed()]) - v) / 4.,
        1e-12,
    );
    let sample = |u: f64| {
        let (c, y) = point(&m, 330., 1.5e6, vec![1. + u, 3.]);
        action(&QualifiedState::new(&c, &y), K::SystemEnthalpy, &[temp()]) / (4. + u)
    };
    close(slope, difference(sample, 0.002), 1e-8);
    let mut changed = y.clone();
    changed[0] = changed[0].next_up();
    let other = c.clone();
    for foreign in [
        QualifiedState::new(&c, &changed),
        QualifiedState::new(&other, &y),
    ] {
        assert!(solved_state_first_actions(&foreign, &cp, &[feed()], &mut cache).is_err());
    }
    let mut stale = s.clone();
    stale.requested_row *= 0.5;
    assert!(solved_state_first_actions(&stale, &cp, &[feed()], &mut cache).is_err());
    let os = [O::new(K::PhaseComponentAmount)];
    let mut prepared = PreparedSensitivity::new(&s, &os, &[feed()]).unwrap();
    close(
        prepared.actions(&s, &os, &[feed()]).unwrap().results[0]
            .action
            .unwrap(),
        1.,
        1e-12,
    );
    assert!(prepared.actions(&stale, &os, &[feed()]).is_err());
    assert!(prepared.actions(&s, &os, &[temp()]).is_err());
    assert!(prepared.actions(&s, &cp, &[feed()]).is_err());
}
fn difference(f: impl Fn(f64) -> f64, h: f64) -> f64 {
    (8. * (f(h) - f(-h)) - (f(2. * h) - f(-2. * h))) / (12. * h)
}
#[test]
fn mixed_thermal_mechanical_and_parameter_actions() {
    let m = fluid(true);
    let (c, y) = point(&m, 330., 1.5e6, vec![1., 3.]);
    let s = QualifiedState::new(&c, &y);
    let pressure = D {
        pressure_pa: 1e6,
        ..Default::default()
    };
    let parameter = D {
        active_parameters: vec![1.],
        ..Default::default()
    };
    let rho = K::PhaseMolarDensity;
    let first = action(&s, rho, &[temp()]);
    close(
        first,
        difference(
            |u| {
                let (c, y) = point(&m, 330. + u, 1.5e6, vec![1., 3.]);
                1. / prepare_point(&c, &y, Default::default()).unwrap().phases[0].volume
            },
            0.05,
        ),
        1e-8,
    );
    let second = action(&s, rho, &[temp(), pressure.clone()]);
    close(
        second,
        difference(
            |u| {
                let (c, y) = point(&m, 330., 1.5e6 + u * 1e6, vec![1., 3.]);
                action(&QualifiedState::new(&c, &y), rho, &[temp()])
            },
            0.001,
        ),
        1e-8,
    );
    let third = action(&s, rho, &[temp(), feed(), parameter.clone()]);
    close(
        third,
        action(&s, rho, &[parameter.clone(), temp(), feed()]),
        1e-12,
    );
    close(
        third,
        difference(
            |u| {
                let other = m.with_active_values(&[3.7039 + u]).unwrap();
                let (c, y) = point(&other, 330., 1.5e6, vec![1., 3.]);
                action(&QualifiedState::new(&c, &y), rho, &[feed(), temp()])
            },
            0.001,
        ),
        1e-8,
    );
}

#[test]
fn classified_residual_topology_and_per_row_refusals() {
    let m = fluid(false);
    let (c, y) = point(&m, 330., 1.5e6, vec![1., 3.]);
    let status = |s: &QualifiedState<'_>| {
        solved_state_actions(s, &[O::new(K::PhaseAmount)], &[feed()])
            .unwrap()
            .results[0]
            .status
    };
    let mut s = QualifiedState::new(&c, &y);
    s.requested_row = 1e-5;
    s.classified_residual_norm = 2e-10;
    assert_eq!(status(&s), S::DefiningEquationsNotSatisfied);
    let mut wrong = y.clone();
    wrong[0] += 0.01;
    assert_eq!(
        status(&QualifiedState::new(&c, &wrong)),
        S::DefiningEquationsNotSatisfied
    );
    let top = DeclaredTopology::new(
        phase(Liquid, Free, &[0, 1]),
        vec![phase(PhaseKind::Vapor, Free, &[0, 1])],
    )
    .unwrap();
    let two = compile(&m, top, c.inputs().clone());
    let mut twin = y[..4].repeat(2);
    twin.extend_from_slice(&y[4..]);
    twin[2] = 2.;
    twin[6] = 2.;
    assert_eq!(
        status(&QualifiedState::new(&two, &twin)),
        S::NonuniqueCoalescedPhases
    );
    twin[2] = 4.;
    twin[6] = 0.;
    assert_eq!(
        status(&QualifiedState::new(&two, &twin)),
        S::PhaseBoundaryNotDifferentiable
    );
    let rows = [
        O::new(K::PhaseAmount),
        O::new(K::EquilibriumIsobaricHeatCapacity),
    ];
    let b = solved_state_actions(&QualifiedState::new(&c, &y), &rows, &[feed(), temp()]).unwrap();
    assert_eq!(b.results[0].status, S::Available);
    assert_eq!(b.results[1].status, S::EnergyOrderUnavailable);
    let plain = model(&[0, 0]);
    let (c, y) = point(&plain, 330., 1.5e6, vec![1., 3.]);
    let b = solved_state_actions(
        &QualifiedState::new(&c, &y),
        &[rows[0], O::new(K::SystemEnthalpy)],
        &[feed()],
    )
    .unwrap();
    assert_eq!(b.results[0].status, S::Available);
    assert_eq!(b.results[1].status, S::MissingThermochemistry);
}
#[test]
fn absent_species_entropy_support() {
    let m = fluid(false);
    let (c, y) = point(&m, 330., 1.5e6, vec![0., 3.]);
    let s = QualifiedState::new(&c, &y);
    let b = solved_state_actions(
        &s,
        &[
            O::new(K::PhaseComponentAmount),
            O::new(K::SystemEntropy),
            O::new(K::SpeciesStandardMinusPlane),
        ],
        &[feed()],
    )
    .unwrap();
    assert_eq!(b.results[1].status, S::SupportChange, "{b:?}");
    assert_eq!(b.results[2].status, S::SupportChange);
    close(b.results[0].action.unwrap(), 1., 1e-12);
}
fn solid_system(count: usize) -> (CompiledSystem, Vec<f64>) {
    let m = fluid(false);
    let mut a = inputs(&m, vec![3., 1.]);
    a.specification.temperature = Intensive::Fixed(155.);
    let base = compile(&m, one(2), a.clone());
    let mut y = solve(&base);
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    for i in 0..count {
        a.solids.push(SolidSpec {
            cage: None,
            dissolution: ReactionSpec {
                name: format!("crystal{i}"),
                stoichiometry: vec![0., 1.],
                law: ReactionLaw::EquilibriumConstant(1.),
                reference: Some(ReactionReference {
                    reference_pressure_pa: Some(5e6),
                    source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                }),
            },
            amount: Free,
            molar_volume_m3_per_mol: 2.7e-5,
            pressure_min_pa: None,
            pressure_max_pa: None,
        });
    }
    let probe = compile(&m, one(2), a.clone());
    for s in probe.solids() {
        y.insert(s.column.unwrap(), 0.);
    }
    let at = prepare_point(&probe, &y, Default::default()).unwrap();
    let k = solid_affinity(&probe, &at, 0).unwrap().exp();
    for solid in &mut a.solids {
        solid.dissolution.law = ReactionLaw::EquilibriumConstant(k);
    }
    let c = compile(&m, one(2), a);
    (c, y)
}
#[test]
fn solid_limits_retain_the_entire_incident_face() {
    use epcsaft_eq::{
        solid_lcp::{LcpControls, LcpStatus},
        solids::*,
    };
    let lp = SimplexControls {
        lu: LU,
        feasibility_tolerance: 1e-12,
        optimality_tolerance: 1e-12,
        ray_tolerance: 1e-12,
        row_scale_cap: 1e12,
        max_iterations: 500,
    };
    for (count, pinned) in [(1, false), (1, true), (2, true)] {
        let (mut c, mut y) = solid_system(count);
        if pinned {
            let mut a = c.inputs().clone();
            for spec in &mut a.solids {
                spec.amount = AmountKind::Pinned(0.);
            }
            for solid in c.solids().iter().rev() {
                y.remove(solid.column.unwrap());
            }
            c = compile(c.model().helmholtz().unwrap(), one(2), a);
        }
        let mut s = QualifiedState::new(&c, &y);
        s.weak_solids = (0..count).collect();
        s.active_solids.fill(false);
        let zero = vec![0.; count];
        let err = vec![1e-13; count];
        let mut active = admit_solids(&c, SolidRequest::PureEquilibrium)
            .unwrap()
            .initialize(&zero, &[], &err, lp)
            .unwrap();
        let at = prepare_point(
            &c,
            &y,
            PrepareOptions {
                solid_present: Some(s.active_solids.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        let eval = evaluate_at(&c, &at).unwrap();
        let j = Matrix::new(y.len(), y.len(), jacobian_at(&c, &at, false).unwrap()).unwrap();
        let policy = SensitivityPolicy {
            lu: LU,
            action_backward_error: 1e-10,
            condition_limit: None,
            polish_correction_limit: 1e-12,
        };
        let decision = active
            .classify(SolidPoint {
                classified_residual_norm: classified_residual_norm(&c, &y).unwrap(),
                amounts_mol: &zero,
                lambda: &y[c.layout().primal_size()..],
                affinity_errors: &err,
                defining: DefiningRows {
                    jacobian: &j,
                    physical_scale: &vec![1.; y.len()],
                    residual: &eval.values,
                    row_floor: &vec![1e-14; y.len()],
                    policy,
                },
                available_mol: None,
                fluid_change: None,
            })
            .unwrap();
        assert_eq!(decision, SolidDecision::Classified);
        let d = D {
            feed_amounts_mol: vec![0., 1.],
            ..Default::default()
        };
        let os = [
            O::new(K::SolidAmount),
            O::new(K::SolidSaturationIndex),
            O::new(K::PhaseAmount),
        ];
        let regular = solved_state_actions(&s, &os, std::slice::from_ref(&d)).unwrap();
        assert_eq!(regular.results[0].status, S::PhaseBoundaryNotDifferentiable);
        let event = solid_boundary_actions(
            &s,
            &active,
            &os,
            &d,
            LcpControls {
                pivot_tolerance: 1e-14,
                action_backward_error: 1e-10,
                amount_tolerance: 0.,
                max_subsets: 16,
            },
        )
        .unwrap();
        let before = event.before.unwrap();
        close(before.actions.results[0].action.unwrap(), 0., 1e-12);
        assert!(before.actions.results[1].action.unwrap() > 0.);
        if count == 1 {
            let after = event.after.unwrap();
            close(after.actions.results[0].action.unwrap(), 1., 1e-12);
            close(after.actions.results[1].action.unwrap(), 0., 1e-12);
            close(after.actions.results[2].action.unwrap(), 0., 1e-12);
        } else {
            assert!(event.after.is_none());
            assert_eq!(event.event.after.incident.status, LcpStatus::Multiple);
            assert_eq!(event.event.after.incident.families.len(), 1);
        }
    }
}
#[test]
fn fluid_limits_keep_shadow_distance_separate_from_material() {
    let m = fluid(false);
    let topology = DeclaredTopology::new(
        phase(Liquid, Free, &[0, 1]),
        vec![phase(PhaseKind::Vapor, Free, &[0, 1])],
    )
    .unwrap();
    let mut a = inputs(&m, vec![2., 2.]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(1e6);
    let c = compile(&m, topology.clone(), a.clone());
    let mut y = solve_from(
        &c,
        &[
            0.18f64.ln(),
            0.82f64.ln(),
            2.,
            0.39f64.ln(),
            0.82f64.ln(),
            0.18f64.ln(),
            2.,
            0.012f64.ln(),
        ],
    );
    // Follow this tie line to zero vapor. The intensives and duals are unchanged.
    y[2] = 4.;
    y[6] = 0.;
    a.feed.values = vec![4. * y[0].exp(), 4. * y[1].exp()];
    let limit = compile(&m, topology, a);
    let s = QualifiedState::new(&limit, &y);
    let rows = [
        O {
            phase: 1,
            ..O::new(K::PhaseAmount)
        },
        O {
            phase: 1,
            ..O::new(K::PhaseMoleFraction)
        },
        O::new(K::PhaseAmount),
    ];
    let out = boundary_actions(&s, 1, &rows, &feed()).unwrap();
    assert_eq!(
        out.status,
        epcsaft_eq::boundary_event::BoundaryStatus::Transverse
    );
    let before = out.before.unwrap();
    let after = out.after.unwrap();
    assert!(before.shadow_distance.unwrap() < 0.);
    assert!(after.shadow_distance.is_none());
    close(before.actions.results[0].action.unwrap(), 0., 1e-12);
    assert_eq!(
        before.actions.results[1].status,
        S::PhaseBoundaryNotDifferentiable
    );
    close(before.actions.results[2].action.unwrap(), 1., 1e-12);
    close(
        after.actions.results[0].action.unwrap(),
        (1. - y[0].exp()) / (y[4].exp() - y[0].exp()),
        1e-12,
    );
}
#[test]
fn trace_mixed_entropy_and_thermal_endpoints() {
    let m = fluid(false);
    let (c, y) = point(&m, 330., 1.5e6, vec![0., 3.]);
    let s = QualifiedState::new(&c, &y);
    let ds = [feed(), temp()];
    let entropy = action(&s, K::SystemEntropy, &ds);
    // At constant P the regular mixed entropy equals H_Tn / T.
    close(entropy, action(&s, K::SystemEnthalpy, &ds) / 330., 1e-12);
    let b = solved_state_actions(&s, &[O::new(K::SystemEntropy)], &[feed(), feed()]).unwrap();
    assert_eq!(b.results[0].status, S::SupportChange);
    let (c, y) = point(&m, 500., 1.5e6, vec![1., 3.]);
    let b = solved_state_actions(
        &QualifiedState::new(&c, &y),
        &[O::new(K::PhaseAmount), O::new(K::SystemEnthalpy)],
        &[temp()],
    )
    .unwrap();
    assert_eq!(b.results[0].status, S::Available);
    assert_eq!(b.results[1].status, S::ThermalBoundary);
}
#[test]
fn inverse_molar_enthalpy_chart() {
    let m = fluid(false);
    let (c, y) = point(&m, 330., 1.5e6, vec![1., 3.]);
    let s = QualifiedState::new(&c, &y);
    let h = batch(&s, K::SystemEnthalpy, &[temp()]).results.remove(0);
    let mut a = c.inputs().clone();
    a.specification.temperature = Intensive::Free(Some(330.));
    a.specification.targets = vec![(
        TargetKind::Enthalpy,
        TargetValue::Molar(h.value.unwrap() / 4.),
    )];
    let inverse = compile(&m, one(2), a);
    let mut point = y.clone();
    point.insert(c.layout().primal_size(), 330.);
    let inv = QualifiedState::new(&inverse, &point);
    let direction = D {
        targets: vec![(TargetKind::Enthalpy, TargetValue::Molar(1.))],
        ..Default::default()
    };
    let cp = h.action.unwrap() / 4.;
    close(
        action(&inv, K::Temperature, std::slice::from_ref(&direction)),
        1. / cp,
        1e-12,
    );
    let read = batch(&inv, K::EquilibriumIsobaricHeatCapacity, &[direction]);
    close(read.results[0].value.unwrap(), cp, 1e-12);
    close(
        read.results[0].action.unwrap(),
        action(&s, K::EquilibriumIsobaricHeatCapacity, &[temp()]) / cp,
        1e-12,
    );
}

fn spinodal(t: f64) -> (CompiledSystem, Vec<f64>) {
    use epcsaft_eq::{
        layout::{Condition, Coordinate},
        spinodal::*,
    };
    let m = fluid(false);
    let x = [0.5, 0.5];
    let nodes = vec![3500., 4600.];
    let search = scan_spinodal_brackets(
        &m,
        t,
        &x,
        SpinodalDeclaration {
            density_guess: 4000.,
            density_nodes: &nodes,
            mode_guess: &[],
        },
        None,
        JacobiControls {
            tolerance: f64::EPSILON,
            max_sweeps: 64,
        },
    )
    .unwrap();
    let rho = search.seed.unwrap();
    let u = search.spectrum.unwrap().mode;
    let h = m
        .evaluate(t, 1. / rho, &x, epcsaft_props::DerivativeOrder::Gradient)
        .unwrap();
    let p = epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K * t * (rho - h.gradient[1]);
    let mut a = inputs(&m, vec![1., 1.]);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Free(Some(p));
    let c = compile_special(
        &CompiledModel::Helmholtz(m.clone()),
        &one(2),
        &a,
        &Condition::Spinodal {
            density_guess: rho,
            density_nodes: nodes,
            mode_guess: u.clone(),
        },
    )
    .unwrap();
    let y = c
        .layout()
        .pack(|co| match co {
            Coordinate::LogMoleFraction { species, .. } => x[species],
            Coordinate::Amount(_) => 2.,
            Coordinate::LogPacking(_) => rho * m.packing_fraction_coefficient(t, &x).unwrap(),
            Coordinate::Mode(i) => u[i],
            Coordinate::Pressure => p,
            Coordinate::MoietyDual(i) => (rho * x[i]).ln() + h.gradient[2 + i],
            _ => unreachable!(),
        })
        .unwrap();
    (c, y)
}
#[test]
fn spinodal_temperature_actions_end_at_second_order() {
    let (c, y) = spinodal(240.);
    let s = QualifiedState::new(&c, &y);
    let first = action(&s, K::Pressure, &[temp()]);
    let second = action(&s, K::Pressure, &[temp(), temp()]);
    close(
        first,
        difference(|u| spinodal(240. + u).0.seed_pressure(), 0.01),
        1e-8,
    );
    close(
        second,
        difference(
            |u| {
                let (c, y) = spinodal(240. + u);
                action(&QualifiedState::new(&c, &y), K::Pressure, &[temp()])
            },
            0.01,
        ),
        1e-8,
    );
    let b = solved_state_actions(&s, &[O::new(K::Pressure)], &[temp(), temp(), temp()]).unwrap();
    assert_eq!(b.results[0].status, S::EnergyOrderUnavailable);
}

#[test]
fn quadratic_polymorph_crossing_refuses_even_the_first_action() {
    let (base, mut y) = solid_system(2);
    let m = base.model().helmholtz().unwrap();
    let mut a = base.inputs().clone();
    // Add one mole of the representative without changing the saturated solution.
    a.feed.values[1] += 1.;
    y[base.solids()[0].column.unwrap()] = 1.;
    let t = base.seed_temperature();
    for (i, spec) in a.solids.iter_mut().enumerate() {
        let ReactionLaw::EquilibriumConstant(k) = spec.dissolution.law else {
            unreachable!()
        };
        let q = (i as f64) / 1024.;
        spec.dissolution.law = ReactionLaw::Correlation(ReactionLogPolynomial {
            coefficients: [k.ln() + t * t * q, 0., 0., -2. * t * q, 0., q],
            reference_temperature: t,
            temperature_min: 120.,
            temperature_max: 200.,
            standard_state_id: "molality".into(),
        });
    }
    let c = compile(m, one(2), a);
    let mut s = QualifiedState::new(&c, &y);
    s.active_solids = vec![true, false];
    s.ties.push(epcsaft_eq::solids::TieGroup {
        solid: 1,
        tied_with: vec![0],
        weights: vec![1.],
    });
    let os = [O::new(K::PhaseAmount)];
    let b = solved_state_actions(&s, &os, &[temp()]).unwrap();
    assert_eq!(
        b.results[0].status,
        S::PhaseBoundaryNotDifferentiable,
        "{b:?}"
    );
    let d = D {
        feed_amounts_mol: vec![0., 1.],
        ..Default::default()
    };
    close(action(&s, K::SolidAmount, &[d]), 1., 1e-12);
    let split = D {
        solid_log_k: vec![0., 1.],
        ..Default::default()
    };
    let broken = solved_state_actions(&s, &os, &[split]).unwrap();
    assert_eq!(broken.results[0].status, S::PhaseBoundaryNotDifferentiable);
    let b = solved_state_actions(&s, &os, &[temp(), feed(), feed()]).unwrap();
    assert_eq!(b.results[0].status, S::EnergyOrderUnavailable);
}
#[test]
fn projected_phase_properties_obey_thermodynamic_identities() {
    let m = fluid(false);
    let (c, y) = point(&m, 330., 1.5e6, vec![1., 3.]);
    let s = QualifiedState::new(&c, &y);
    let os = [
        K::SystemEnthalpy,
        K::SystemInternalEnergy,
        K::SystemVolume,
        K::PhaseEnthalpy,
        K::PhaseVolume,
        K::PhaseGibbsMolarVolume,
        K::PhaseCompressibilityFactor,
        K::PhaseLogActivity,
        K::PhaseResidualChemicalPotentialOverRt,
        K::PhaseLogFugacityCoefficient,
        K::PhasePressure,
        K::PhaseMolarDensity,
        K::PhaseIsobaricExpansivity,
        K::PhaseIsothermalCompressibility,
        K::PhaseSpeedOfSound,
        K::PhaseJouleThomsonCoefficient,
        K::PhaseFraction,
    ]
    .map(O::new);
    let b = solved_state_actions(&s, &os, &[temp()]).unwrap();
    for v in &b.results {
        assert_eq!(v.status, S::Available, "{v:?}");
    }
    let v = |i: usize| b.results[i].value.unwrap();
    let d = |i: usize| b.results[i].action.unwrap();
    close(d(0), d(1) + 1.5e6 * d(2), 1e-12);
    close(d(0), d(3), 1e-12);
    close(d(2), d(4), 1e-12);
    close(d(4), 4. * d(5), 1e-12);
    close(d(7), d(8) + d(11) / v(11), 1e-12);
    close(d(9), d(8) - d(6) / v(6), 1e-12);
    close(d(10) / v(10), 0., 1e-12);
    close(v(12), -d(11) / v(11), 1e-12);
    close(d(16), 0., 1e-12);
}
#[test]
fn charged_feed_insertion_is_refused_before_the_solve() {
    let m = model(&[0, 1, -1]);
    let a = inputs(&m, vec![10., 1., 1.]);
    let c = compile(&m, one(3), a);
    let mut y = c.generic_point().unwrap();
    for (j, &v) in c.feed_composition().iter().enumerate() {
        y[j] = v.ln();
    }
    y[3] = 12.;
    y[4] = 0.35f64.ln();
    let y = solve_from(&c, &y);
    let s = QualifiedState::new(&c, &y);
    let os = [
        O::new(K::PhaseAmount),
        O::new(K::PhaseBulkRelativePermittivity),
    ];
    let ds = [
        D {
            feed_amounts_mol: vec![0., 1., 0.],
            ..Default::default()
        },
        D {
            feed_amounts_mol: vec![0., 1., 1.],
            ..Default::default()
        },
    ];
    let b = solved_state_first_actions(&s, &os, &ds, &mut Default::default()).unwrap();
    assert!(b[0].results.iter().all(|r| r.status == S::IonicInsertion));
    close(b[1].results[0].action.unwrap(), 2., 1e-12);
    assert!(b[1].results[1].action.unwrap().is_finite());
}

#[test]
fn crystal_heat_capacity_and_pressure_work_use_distinct_source_and_dissolution_pressures() {
    let (system, point) = solid_system(1);
    let record = Interval {
        lower: 150.,
        upper: 200.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![50., 0.2],
                Anchor {
                    t: 155.,
                    h: -1000.,
                    s: 60.,
                },
            ),
        },
    };
    let system = system.with_solid_calorics(vec![vec![record]]).unwrap();
    let state = QualifiedState::new(&system, &point);
    let reference = state.solid_calorics[0].unwrap();
    let volume = 2.7e-5;
    close(reference.enthalpy[0], -1000. + volume * (5e6 - 1e5), 1e-12);
    let at = reference
        .at_system_pressure(&system.inputs().solids[0], 2e6)
        .unwrap();
    close(at.enthalpy[0], -1000. + volume * (2e6 - 1e5), 1e-12);
    close(at.enthalpy[1], 50., 1e-12);
    close(at.enthalpy[2], 0.2, 1e-12);
    close(at.entropy[0], 60., 1e-12);
    close(at.entropy[1], 50. / 155., 1e-12);
    close(at.entropy[2], (0.2 - 50. / 155.) / 155., 1e-12);
}

#[test]
fn unit_isomerization_constant_transfers_the_thermal_record_to_missing_species() {
    use epcsaft_props::actions::PropertyObservable as Property;
    let complete = fluid(false);
    let mut record = complete.thermochemistry().unwrap().clone();
    record.component_intervals[1].clear();
    let m = HelmholtzModel::with_options(
        complete.parameters().clone(),
        vec![],
        Some(record),
        Default::default(),
    )
    .unwrap();
    let mut a = inputs(&m, vec![1., 3.]);
    a.reactions.push(ReactionSpec {
        name: "isomerization".into(),
        stoichiometry: vec![-1., 1.],
        law: ReactionLaw::EquilibriumConstant(1.),
        reference: None,
    });
    let reads = [
        Property::IdealIsobaricHeatCapacity,
        Property::TotalEntropy,
        Property::TotalEnthalpy,
    ]
    .map(|property| O {
        property: Some(property),
        ..O::new(K::PhaseProperty)
    });
    let evaluate = |m: &HelmholtzModel| {
        let c = compile(m, one(2), a.clone());
        let point = solve(&c);
        solved_state_actions(&QualifiedState::new(&c, &point), &reads, &[temp()])
            .unwrap()
            .results
    };
    for (derived, recorded) in evaluate(&m).iter().zip(evaluate(&complete)) {
        assert_eq!(derived.status, S::Available);
        close(derived.value.unwrap(), recorded.value.unwrap(), 1e-12);
        close(derived.action.unwrap(), recorded.action.unwrap(), 1e-12);
    }
}

#[test]
fn dense_phase_readback_is_invariant_to_composition_scale() {
    let m = fluid(false);
    let mut inputs = inputs(&m, vec![0.5; 2]);
    inputs.specification.temperature = Intensive::Fixed(220.);
    let c = compile(&m, one(2), inputs);
    let mut result = epcsaft_eq::driver::solve_compiled(&c).unwrap();
    assert!(result.success);
    let mut y = result.state.as_ref().unwrap().point.clone();
    let read = |y: &[f64], kind| {
        batch(&QualifiedState::new(&c, y), kind, &[temp()]).results[0]
            .value
            .unwrap()
    };
    let pressure = read(&y, K::PhasePressure);
    // At fixed log packing both composition and chart volume scale together.
    let delta = 5e-11_f64;
    for i in c.layout().phases()[0].composition.clone() {
        y[i] += delta.ln_1p();
    }
    let shifted = prepare_point(&c, &y, Default::default()).unwrap();
    let f = &shifted.phases[0];
    let rho = f.composition.iter().sum::<f64>() / f.volume;
    assert!((read(&y, K::PhaseMolarDensity) - rho).abs() <= 16. * f64::EPSILON * rho);
    let slope = m
        .state(
            shifted.temperature,
            rho,
            &[0.5; 2],
            false,
            Default::default(),
        )
        .unwrap()
        .pressure_density_derivative;
    let bound = 0.1 * delta * rho * slope;
    assert!((read(&y, K::PhasePressure) - pressure).abs() < bound);
    result.state = Some(shifted);
    let closures = result.phase_pressure_closures().unwrap();
    assert!((closures[0].achieved_pressure_pa - pressure).abs() < bound);
}
