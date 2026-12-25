//! Physical endpoint, work and fault contracts of One Driver.
use AmountKind::{Free, Pinned};
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::*,
    nlp::*,
    problem::*,
};
use epcsaft_props::{
    HelmholtzModel, ThermochemistryRecord,
    ideal::{Anchor, Correlation, Form, Interval},
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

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
    mixture(z, 0.)
}
fn mixture(z: &[i32], kij: f64) -> HelmholtzModel {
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
                magnitude: kij,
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
#[path = "common/mea.rs"]
mod mea;
use mea::model as mea;

use std::{cell::RefCell, rc::Rc};
fn live(c: &CompiledSystem, y: Vec<f64>) -> EquilibriumResult {
    let r = try_solve_compiled(
        c,
        &StartPoint::coordinates(y),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "status {:?} work {:?} norm {:e} T/P {:?} estimate failure {:?}",
        r.optimizer_outcome.as_ref().map(|o| o.status),
        r.work_consumed,
        r.residual_norm,
        r.state.as_ref().map(|s| (s.temperature, s.pressure)),
        r.estimate_failure
    );
    if let Some(
        DeclaredError::RefusedOperation { detail, .. } | DeclaredError::InvalidInput(detail),
    ) = &r.failure
    {
        eprintln!("{detail}")
    }
    assert!(
        r.success && r.requested_tolerance_met && r.mechanical_slope_ok && r.reduced_hessian_ok
    );
    assert!(r.optimizer_outcome.is_some());
    r
}
#[test]
fn binary_vle_and_feed_basis() {
    let (c, y) = binary(1.);
    let r = live(&c, y);
    let resumed = try_solve_compiled(
        &c,
        &r.warm_start(),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(resumed.success);
    assert_eq!(resumed.attempts[0].kind, AttemptKind::Warm);
    let at = r.state.unwrap();
    let (c, y) = binary(10.);
    let scaled = live(&c, y).state.unwrap();
    for (i, f) in at.phases.iter().enumerate() {
        assert!((f.amount * 10. - scaled.phases[i].amount).abs() < 1e-9);
        assert!((f.composition[0] - scaled.phases[i].composition[0]).abs() < 1e-10)
    }
    assert!(at.phases[0].composition[0] < 0.5 && at.phases[1].composition[0] > 0.5);
    assert!(
        (at.phases
            .iter()
            .map(|f| f.amount * f.composition[0])
            .sum::<f64>()
            - 2.)
            .abs()
            < 1e-10
    )
}
#[test]
fn neutral_lle() {
    let m = mixture(&[0, 0], 0.5);
    let mut a = inputs(&m, vec![1., 1.]);
    a.specification.temperature = Intensive::Fixed(135.);
    let mut left = phase(Liquid, Free, &[0, 1]);
    left.composition_guess = vec![0.99, 0.01];
    let mut right = left.clone();
    right.name = "second".into();
    right.composition_guess.reverse();
    let c = compile(&m, DeclaredTopology::new(left, vec![right]).unwrap(), a);
    let r = live(&c, cold_start(&c).unwrap());
    let s = r.state.unwrap();
    assert!(s.phases[0].composition[0] > 0.9 && s.phases[1].composition[0] < 0.1)
}
#[test]
fn solid_precipitation_and_tied_copies() {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
    a.source_reference = Some(reference());
    for i in 0..2 {
        let mut rx = reaction(&[0., 1., 1., 0.], 0.01);
        rx.name = format!("salt {i}");
        rx.reference = Some(source());
        a.solids.push(SolidSpec {
            cage: None,
            dissolution: rx,
            amount: Free,
            molar_volume_m3_per_mol: 2.7e-5,
            pressure_min_pa: Some(1e5),
            pressure_max_pa: Some(6e6),
        });
        let c = compile(&m, one(4), a.clone());
        let r = live(&c, cold_start(&c).unwrap());
        assert!(r.active_solids[0]);
        assert_eq!(r.tie_groups().len(), i);
        let candidate = r.solid_candidate.unwrap();
        assert!(candidate.rows[0].amount_mol > 0. && candidate.rows[0].amount_mol < 0.1);
        assert!(candidate.rows.iter().all(|s| s.violation < 1e-10))
    }
}
#[test]
fn charged_vapor_bubble() {
    let m = model(&[0, 1, -1]);
    let mut a = inputs(&m, vec![2., 0.1, 0.1]);
    a.specification.pressure = Intensive::Free(Some(1e5));
    let mut v = phase(Vapor, Pinned(0.), &[0, 1, 2]);
    v.composition_guess = vec![0.999998, 1e-6, 1e-6];
    let c = compile(
        &m,
        DeclaredTopology::new(phase(Liquid, Free, &[0, 1, 2]), vec![v]).unwrap(),
        a,
    );
    let r = live(&c, cold_start(&c).unwrap());
    let (i, _) = c.log_charge_rows()[0];
    assert!(r.numerical_residuals[i].abs() < 1e-10);
}
// Exercise the #243 and ordered flash conditions with the native MEA
// bubble fixture. The independent packet-3 replay owns endpoint parity.
#[test]
fn reacting_flash_starts_from_the_speciated_parent() {
    let m = mea();
    let mut a = inputs(&m, vec![0.; 9]);
    a.feed.values[1] = 9.7292821;
    a.feed.values[2] = 76.9751925;
    a.reactions = mea::reactions();
    for (reaction, ln_k) in a
        .reactions
        .iter_mut()
        .zip([-605.348, -587.8, -948.2312, -25.1014, -298.6415])
    {
        reaction.law = ReactionLaw::Correlation(ReactionLogPolynomial {
            coefficients: [ln_k, 0., 0., 0., 0., 0.],
            reference_temperature: 318.15,
            temperature_min: 250.,
            temperature_max: 450.,
            standard_state_id: "eos-helmholtz-coordinate-basis".into(),
        });
        reaction.reference = None;
    }
    for (loading, t, p) in [
        (0.25557798094241313, 318.15, 5918.5286),
        (0.05, 318.15, 3625.273065583389),
        (0.5, 313.15, 2664.0259082793073),
    ] {
        a.feed.values[0] = loading * a.feed.values[1];
        a.specification.temperature = Intensive::Fixed(t);
        a.specification.pressure = Intensive::Fixed(p);
        let topology = DeclaredTopology::new(
            phase(Liquid, Free, &(0..9).collect::<Vec<_>>()),
            vec![phase(Vapor, Free, &[0, 1, 2])],
        )
        .unwrap();
        let c = compile(&m, topology, a.clone());
        let r = solve_compiled(&c).unwrap();
        assert!(
            r.success && r.requested_tolerance_met && r.residual_norm <= a.policy.tolerances.row,
            "{loading} {:?} {:?}",
            r.failure,
            r.work_consumed
        );
        assert_eq!(r.optimizer_outcome.unwrap().status, Status::SolveSucceeded);
        assert_eq!(r.work_consumed.attempts, 1);
        assert!(r.state.unwrap().phases.iter().all(|f| f.amount > 0.));
    }
}

#[test]
fn reactive_mea_bubble_and_tp() {
    let m = mea();
    let (mut a, l, v) = mea::bubble(&m);
    let topology = DeclaredTopology::new(l.clone(), vec![v]).unwrap();
    let c = compile(&m, topology, a.clone());
    let r = live(&c, cold_start(&c).unwrap());
    let bubble = r.state.unwrap();
    let mut fault = FailFirst {
        calls: 0,
        defect: true,
    };
    let mut limits = DriverLimits::default();
    let out = try_solve_compiled(&c, &StartPoint::default(), &mut fault, &mut limits);
    assert!(matches!(out, Err(DeclaredError::DriverDefect(_))));
    assert_eq!(fault.calls, 1);
    assert_eq!(limits.consumed.attempts, 1);
    assert!((bubble.pressure - 6483.9064166368).abs() < 1e-5);
    assert!(bubble.pressure > 0. && bubble.phases[1].amount == 0.);
    a.specification.pressure = Intensive::Fixed(bubble.pressure);
    let c = compile(&m, DeclaredTopology::new(l, vec![]).unwrap(), a);
    let r = live(&c, cold_start(&c).unwrap());
    for (x, y) in r.state.unwrap().phases[0]
        .composition
        .iter()
        .zip(&bubble.phases[0].composition)
    {
        assert!((x - y).abs() < 1e-8)
    }
}
#[test]
fn caloric_and_volume_flashes() {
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
    use TargetKind::*;
    use epcsaft_props::PropertyObservable as Obs;
    let state = m
        .state(340., 500., &[0.25, 0.75], true, Default::default())
        .unwrap();
    for pair in [
        vec![Enthalpy],
        vec![Entropy],
        vec![Volume],
        vec![Volume, InternalEnergy],
    ] {
        let mut a = inputs(&m, vec![1., 3.]);
        a.specification.temperature = if pair == [Volume] {
            Intensive::Fixed(340.)
        } else {
            Intensive::Free(Some(339.))
        };
        a.specification.pressure = if pair.contains(&Volume) {
            Intensive::Free(Some(state.pressure * 1.01))
        } else {
            Intensive::Fixed(state.pressure)
        };
        for k in pair {
            let x = match k {
                Volume => 1. / 500.,
                Enthalpy => state.caloric(Obs::TotalEnthalpy).unwrap(),
                Entropy => state.caloric(Obs::TotalEntropy).unwrap(),
                InternalEnergy => state.caloric(Obs::TotalInternalEnergy).unwrap(),
            };
            a.specification.targets.push((k, TargetValue::Molar(x)));
        }
        let c = compile(&m, one(2), a);
        let s = live(&c, cold_start(&c).unwrap()).state.unwrap();
        assert!(
            (s.temperature - 340.).abs() < 1e-7 && (s.pressure / state.pressure - 1.).abs() < 1e-8
        );
    }
}
struct FailFirst {
    calls: usize,
    defect: bool,
}
impl NlpBackend for FailFirst {
    fn solve(
        &mut self,
        p: Rc<RefCell<dyn NlpProblem>>,
        s: &Start,
        opt: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        self.calls += 1;
        if self.calls > 1 {
            assert!(s.warm.is_none());
            return PounceBackend.solve(p, s, opt);
        }
        let evidence = Evidence {
            evals: [2, 0, 0, 0, 1],
            ..Default::default()
        };
        if self.defect {
            return Err(DriverDefect {
                cause: Cause::MissingSlack(2),
                evidence: Box::new(evidence),
            });
        }
        assert!(s.warm.is_some());
        Ok(SolveOutcome {
            status: Status::UserRequestedStop,
            stop: Some(Stop::WarmRestoration),
            evidence,
        })
    }
}
#[test]
fn warm_fallback_shared_work_and_defect() {
    let (c, y) = binary(1.);
    let warm = live(&c, y).warm_start();
    for (defect, attempts) in [(true, 2), (false, 1), (false, 2)] {
        let mut b = FailFirst { calls: 0, defect };
        let mut limits = DriverLimits::default();
        limits.remaining.attempts = attempts;
        let out = try_solve_compiled(&c, &warm, &mut b, &mut limits);
        if defect {
            assert!(matches!(
                out,
                Err(DeclaredError::DriverDefect(DriverDefect {
                    cause: Cause::MissingSlack(2),
                    ..
                }))
            ));
            assert_eq!(b.calls, 1);
            assert_eq!(limits.consumed.evaluations, 2);
            assert_eq!(limits.consumed.hessian_calls, 1);
        } else {
            let r = out.unwrap();
            assert_eq!(r.success, attempts == 2);
            assert_eq!(b.calls, attempts);
            assert_eq!(r.work_consumed, limits.consumed);
            assert_eq!(r.attempts[0].kind, AttemptKind::Warm);
            if r.success {
                assert_eq!(r.attempts[1].kind, AttemptKind::Cold)
            }
        }
    }
}
#[test]
fn declaration_newton() {
    let (c, _) = binary(1.);
    let mut limits = DriverLimits::default();
    let r = solve_policy(
        &c,
        &StartPoint::default(),
        &mut PounceBackend,
        &mut limits,
        None,
        false,
        false,
    )
    .unwrap();
    // One initial evaluation and one per full Newton step. Publication
    // rematerializes the endpoint against the budget only.
    assert_eq!(r.work_consumed.evaluations, r.work_consumed.iterations + 1);
    assert_eq!(
        limits.budget_spent().evaluations,
        r.work_consumed.evaluations + 1
    );
    assert_eq!(
        usize::MAX - limits.remaining.evaluations,
        limits.budget_spent().evaluations
    );
    assert_eq!(r.attempts[0].kind, AttemptKind::Newton);
    assert!(r.attempts.last().unwrap().residual_norm <= c.inputs().policy.tolerances.row);
    eprintln!(
        "declaration {:?} {:?}",
        r.success,
        r.attempts
            .iter()
            .map(|a| (a.kind, a.status, a.residual_norm, a.topology_event))
            .collect::<Vec<_>>()
    );
    assert!(r.success);
}

#[test]
fn live_budget_stops_and_topology_evidence() {
    let (c, mut y) = binary(1.);
    let mut limits = DriverLimits::default();
    limits.remaining.evaluations = 1;
    let result = try_solve_compiled(
        &c,
        &StartPoint::coordinates(y.clone()),
        &mut PounceBackend,
        &mut limits,
    )
    .unwrap();
    assert!(!result.success);
    assert!(matches!(result.failure, Some(DeclaredError::Budget(_))));
    assert_eq!(result.attempts[0].limit, WorkLimit::Evaluations);
    assert_eq!(limits.consumed.evaluations, 1);
    assert!(matches!(
        try_solve_compiled(
            &c,
            &StartPoint::coordinates(y.clone()),
            &mut PounceBackend,
            &mut limits
        ),
        Err(DeclaredError::Budget(_))
    ));
    assert_eq!(limits.consumed.attempts, 1);
    y.copy_within(..4, 4);
    assert_eq!(
        check_topology(&c, &y).unwrap(),
        TopologyEvent::Coalescence(0, 1)
    );
    y[2] = 0.;
    assert_eq!(
        check_topology(&c, &y).unwrap(),
        TopologyEvent::PhaseDisappearance(0)
    );
}
struct StopAtStart {
    calls: usize,
    status: Status,
}
impl NlpBackend for StopAtStart {
    fn solve(
        &mut self,
        p: Rc<RefCell<dyn NlpProblem>>,
        s: &Start,
        _: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        self.calls += 1;
        let l = p.borrow().layout();
        assert_eq!(l.curvature, Curvature::Exact);
        let n = s.x.len();
        let m = l.g_bounds.len();
        Ok(SolveOutcome {
            status: self.status,
            stop: None,
            evidence: Evidence {
                evals: [1, 1, 1, 1, 1],
                endpoint: Some(Endpoint {
                    x: s.x.clone(),
                    g: vec![0.; m],
                    f: 0.,
                    dual: Dual {
                        lambda: vec![0.; m],
                        z_l: vec![0.; n],
                        z_u: vec![0.; n],
                    },
                }),
                ..Default::default()
            },
        })
    }
}
fn reactive_flash() -> CompiledSystem {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
    a.reactions.push(reaction(&[0., 1., 1., -1.], 2.));
    let topology = DeclaredTopology::new(
        phase(Liquid, Free, &[0, 1, 2, 3]),
        vec![phase(Vapor, Free, &[0, 3])],
    )
    .unwrap();
    compile(&m, topology, a)
}

#[test]
fn seeded_divergence_suppresses_vanished_liquid_stability() {
    let c = reactive_flash();
    let mut y = c.generic_point().unwrap();
    y[c.layout().phases()[0].amount.unwrap()] = 0.;
    let seed = StartPoint::coordinates(y);
    let solve = |status| {
        let mut backend = StopAtStart { calls: 0, status };
        // Match solve_inner with a previous state: select an endpoint without cold source searches.
        let result = solve_policy(
            &c,
            &seed,
            &mut backend,
            &mut DriverLimits::default(),
            Some(&mut epcsaft_eq::source::source_recovery),
            false,
            true,
        )
        .unwrap();
        (result, backend.calls)
    };
    let (failed, calls) = solve(Status::DivergingIterates);
    assert_eq!(calls, 1);
    assert_eq!(failed.attempts[0].origin, SolveOrigin::Coordinate);
    assert_eq!(failed.attempts[0].status, Some(Status::DivergingIterates));
    assert_eq!(
        failed.optimizer_outcome.unwrap().status,
        Status::DivergingIterates
    );
    assert_eq!(failed.topology_event, TopologyEvent::PhaseDisappearance(0));
    assert!(!failed.success && !failed.converged && !failed.converged_to_floor);
    assert!(failed.vanished_phase_stability.is_none());

    // The same vanished liquid is eligible after a physical-amount retry.
    let (eligible, _) = solve(Status::ErrorInStepComputation);
    assert!(eligible.vanished_phase_stability.is_some());
}

#[test]
fn initialization_or_fatal_return_cannot_publish_an_admissible_start() {
    struct Fail(Cause);
    impl NlpBackend for Fail {
        fn solve(
            &mut self,
            _: Rc<RefCell<dyn NlpProblem>>,
            _: &Start,
            _: &Options,
        ) -> Result<SolveOutcome, DriverDefect> {
            Err(DriverDefect {
                cause: self.0.clone(),
                evidence: Box::default(),
            })
        }
    }
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(300.);
    a.specification.pressure = Intensive::Fixed(1e5);
    a.policy.tolerances.row = 2.;
    let c = compile(&m, one(2), a);
    let seed = StartPoint::coordinates(cold_start(&c).unwrap());
    let solve = |backend: &mut dyn NlpBackend| {
        try_solve_compiled(&c, &seed, backend, &mut DriverLimits::default())
    };
    let mut limited = StopAtStart {
        calls: 0,
        status: Status::MaximumIterationsExceeded,
    };
    let admitted = solve(&mut limited).unwrap();
    assert_eq!(limited.calls, 1);
    assert!(admitted.success && admitted.state.is_some());

    for cause in [
        Cause::Initialization("invalid option".into()),
        Cause::Fatal(-12),
    ] {
        assert!(matches!(
            solve(&mut Fail(cause.clone())),
            Err(DeclaredError::DriverDefect(defect)) if defect.cause == cause
        ));
    }
}

#[test]
fn reactive_retry_table_and_nested_source_defect() {
    let c = reactive_flash();
    let mut seed = StartPoint::coordinates(c.generic_point().unwrap());
    for (origin, expected) in [
        (SolveOrigin::Declaration, 2),
        (SolveOrigin::Nested, 1),
        (SolveOrigin::Discovery, 1),
        (SolveOrigin::OrderedStart, 1),
        (SolveOrigin::Coordinate, 1),
    ] {
        seed.origin = origin;
        let mut b = StopAtStart {
            calls: 0,
            status: Status::ErrorInStepComputation,
        };
        let result = try_solve_compiled(&c, &seed, &mut b, &mut DriverLimits::default()).unwrap();
        assert!(!result.success);
        assert_eq!(b.calls, expected);
        if expected == 2 {
            assert_eq!(result.attempts[1].kind, AttemptKind::PhysicalAmounts)
        }
    }
    let mut b = StopAtStart {
        calls: 0,
        status: Status::InfeasibleProblemDetected,
    };
    let mut limits = DriverLimits::default();
    limits.remaining.iterations = 7;
    let mut calls = 0;
    let out = solve_compiled_with_recovery(
        &c,
        &seed,
        &mut b,
        &mut limits,
        Some(&mut |_, _, _, ledger| {
            calls += 1;
            assert_eq!(ledger.remaining.iterations, 7);
            assert_eq!(ledger.remaining.evaluations, 2048);
            assert_eq!(ledger.remaining.hessian_calls, 1024);
            ledger.charge(Work {
                iterations: 2,
                ..Default::default()
            });
            Err(DeclaredError::DriverDefect(DriverDefect {
                cause: Cause::MissingIterate(Mode::Restoration),
                evidence: Box::default(),
            }))
        }),
    );
    assert_eq!(b.calls, 1);
    assert_eq!(calls, 1);
    assert_eq!(limits.remaining.iterations, 5);
    assert!(matches!(
        out,
        Err(DeclaredError::DriverDefect(DriverDefect {
            cause: Cause::MissingIterate(Mode::Restoration),
            ..
        }))
    ));
}
/// Puts the declared liquids on their vapor density side in the first call.
/// Every later call records the packing bounds and stops at its start.
struct VaporSideFirst {
    packing: Vec<usize>,
    crossing: usize,
    calls: usize,
    lower: Vec<f64>,
}
impl NlpBackend for VaporSideFirst {
    fn solve(
        &mut self,
        p: Rc<RefCell<dyn NlpProblem>>,
        s: &Start,
        opt: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        self.calls += 1;
        if self.calls > 1 {
            let l = p.borrow().layout();
            self.lower = self.packing.iter().map(|&j| l.x_bounds[j].0).collect();
            return StopAtStart {
                calls: 0,
                status: Status::DivergingIterates,
            }
            .solve(p, s, opt);
        }
        let mut s = s.clone();
        s.x[self.packing[self.crossing]] = 1e-3f64.ln();
        PounceBackend.solve(p, &s, opt)
    }
}
#[test]
fn refused_vapor_side_liquids_retry_once_with_every_charged_liquid_bounded() {
    // The common anion couples the charge balances of two disjoint cations.
    let m = model(&[0, 1, -1, 0, 1]);
    let mut a = inputs(&m, vec![1., 0.1, 0.2, 1., 0.1]);
    a.specification.pressure = Intensive::Fixed(1e5);
    a.reactions.push(reaction(&[0., 1., 1., -1., 0.], 2.));
    let mut second = phase(Liquid, Free, &[2, 3, 4]);
    second.name = "second".into();
    let topology = DeclaredTopology::new(phase(Liquid, Free, &[0, 1, 2]), vec![second]).unwrap();
    let c = compile(&m, topology, a);
    let packing = c
        .layout()
        .phases()
        .iter()
        .map(|b| b.volume.unwrap())
        .collect::<Vec<_>>();
    let coordinates = cold_start(&c).unwrap();
    let solve = |start: StartPoint, crossing| {
        let mut backend = VaporSideFirst {
            packing: packing.clone(),
            crossing,
            calls: 0,
            lower: vec![],
        };
        let mut limits = DriverLimits::default();
        let r = try_solve_compiled(&c, &start, &mut backend, &mut limits).unwrap();
        assert!(!r.success);
        assert_eq!(
            r.failure,
            Some(DeclaredError::InvalidInput(
                "density outside anchored branch".into()
            ))
        );
        assert_eq!(r.work_consumed, limits.consumed);
        assert_eq!(r.attempts.len(), backend.calls);
        (r, backend)
    };
    for crossing in 0..2 {
        // Each of these starts reports the first refusal without a retry.
        let supplied = StartPoint {
            coordinates: coordinates.clone(),
            ..Default::default()
        };
        let trial = StartPoint {
            trial: true,
            ..Default::default()
        };
        let nested = StartPoint {
            origin: SolveOrigin::Nested,
            ..Default::default()
        };
        let refused = [supplied, trial, nested].map(|start| {
            let (r, backend) = solve(start, crossing);
            assert_eq!(backend.calls, 1);
            r
        });
        let (r, backend) = solve(StartPoint::default(), crossing);
        assert_eq!(backend.calls, 2);
        // The failed retry leaves the original outcome and adds its own record.
        let original = &refused[2];
        assert_eq!(
            r.optimizer_outcome.as_ref().unwrap().status,
            Status::SolveSucceeded
        );
        assert_eq!(r.coordinates(), original.coordinates());
        assert_eq!(r.residual_norm, original.residual_norm);
        assert!(r.message_suffix.contains("; recovery: "));
        let [first, retry] = &r.attempts[..] else {
            panic!("expected two attempts")
        };
        assert_eq!(first.work, original.work_consumed);
        assert_eq!(
            (retry.kind, retry.status),
            (AttemptKind::Cold, Some(Status::DivergingIterates))
        );
        assert!(retry.failure.is_some() && retry.failure != r.failure);
        assert!(retry.work.evaluations > 0);
        assert_eq!(
            r.work_consumed.evaluations,
            first.work.evaluations + retry.work.evaluations
        );
        assert_eq!(r.work_consumed.attempts, 2);
        // Each bound sits inside the density loop at the seed composition, so
        // it separates that liquid from its vapor root.
        for (p, b) in c.layout().phases().iter().enumerate() {
            let mut x = vec![0.; 5];
            for (j, &i) in b.composition.clone().zip(&c.phases()[p].support) {
                x[i] = coordinates[j].exp();
            }
            let coefficient = m.packing_fraction_coefficient(280., &x).unwrap();
            let slope = |ln_eta: f64| {
                let rho = ln_eta.exp() / coefficient;
                m.state(280., rho, &x, false, Default::default())
                    .unwrap()
                    .pressure_density_derivative
            };
            assert!(slope(backend.lower[p]) < 0. && slope(coordinates[packing[p]]) > 0.);
            assert!(backend.lower[p] < coordinates[packing[p]]);
        }
        assert!(r.coordinates()[packing[crossing]] < backend.lower[crossing]);
    }
}
#[test]
fn mechanical_instability_refuses_a_stationary_point() {
    let m = model(&[0]);
    let t = 150.;
    let rho = 4000.;
    let x = [1.];
    let state = m.state(t, rho, &x, false, Default::default()).unwrap();
    assert!(
        state.pressure > 0. && state.pressure_density_derivative < 0.,
        "{} {}",
        state.pressure,
        state.pressure_density_derivative
    );
    let mut a = inputs(&m, vec![1.]);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(state.pressure);
    let c = compile(&m, one(1), a);
    let mut y = c.generic_point().unwrap();
    y[2] = (rho * m.packing_fraction_coefficient(t, &x).unwrap()).ln();
    let mut backend = StopAtStart {
        calls: 0,
        status: Status::SolveSucceeded,
    };
    let result = try_solve_compiled(
        &c,
        &StartPoint::coordinates(y),
        &mut backend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(result.requested_tolerance_met && result.unstable && !result.success);
    assert!(result.reduced_hessian_equilibrated.unwrap() < -result.reduced_hessian_band.unwrap());
}
#[test]
fn warm_continue_restores_unbounded_shared_iteration_limit() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(1e6);
    let c = compile(&m, vle(2, Free), a);
    let mut limits = DriverLimits::default();
    let cold =
        try_solve_compiled(&c, &StartPoint::default(), &mut PounceBackend, &mut limits).unwrap();
    assert!(cold.success);
    let warm = cold.warm_start();
    assert!(warm.warm.is_some());
    assert_eq!(
        limits.remaining.iterations,
        usize::MAX - limits.consumed.iterations
    );
    let next = continue_compiled(&c, &warm, &mut PounceBackend, &mut limits).unwrap();
    assert!(next.success);
    assert_eq!(
        limits.remaining.iterations,
        usize::MAX - limits.consumed.iterations
    );
    assert!(limits.consumed.iterations > 0);
    // Also exercise the fresh unbounded DriverLimits::default() entry path (remaining == usize::MAX).
    let mut fresh = DriverLimits::default();
    assert_eq!(fresh.remaining.iterations, usize::MAX);
    let from_fresh = continue_compiled(&c, &warm, &mut PounceBackend, &mut fresh).unwrap();
    assert!(from_fresh.success);
    assert_eq!(
        fresh.remaining.iterations,
        usize::MAX - fresh.consumed.iterations
    );
    assert!(fresh.consumed.iterations > 0);
}

fn butane_butanol() -> HelmholtzModel {
    let mut params = mixture(&[0, 0], 0.015).parameters().clone();
    params.segment_count = vec![2.3316, 2.7515];
    params.sigma_constant = vec![3.7086, 3.6139];
    params.dispersion_energy_over_k = vec![222.88, 259.59];
    params.association_energy_over_k = vec![0., 2544.6, 2544.6, 0.];
    params.association_volume = vec![0., 0.006692, 0.006692, 0.];
    let fixed = std::sync::Arc::make_mut(&mut params.fixed);
    fixed.molar_mass_kg_per_mol = vec![0.058123, 0.074123];
    fixed.site_component = vec![1, 1];
    fixed.site_multiplicity = vec![1, 1];
    fixed.association_active = vec![0, 1, 1, 0];
    HelmholtzModel::new(params, vec![]).unwrap()
}

#[test]
fn associating_bubble_from_single_liquid_root() {
    // Gross 2002 Fig. 6, butane/1-butanol, default-start row 327. Both density
    // requests at the feed give the same liquid root at the pressure guess.
    let m = butane_butanol();
    let mut a = inputs(&m, vec![0.42, 1. - 0.42]);
    a.specification.temperature = Intensive::Fixed(433.15);
    a.specification.pressure = Intensive::Free(Some(2.44e6));
    a.policy.tolerances.row = 1e-8;
    let c = compile(&m, vle(2, Pinned(0.)), a);
    let r = solve_compiled(&c).unwrap();
    assert!(
        r.success && r.requested_tolerance_met,
        "{:?}",
        r.topology_event
    );
    let state = r.state.unwrap();
    // C++ reference state at the ADR 0020 smooth parity criterion.
    assert!((state.pressure / 2_449_539.446_615_603 - 1.).abs() <= 1e-12);
    assert!((state.phases[1].composition[0] - 0.839_186_765_438_609_2).abs() <= 1e-12);
}

#[test]
fn associating_bubble_from_distinct_roots() {
    // Gross 2002 Fig. 6 row 337. C++ solves the partitioned feed in three Newton steps.
    let m = butane_butanol();
    let mut a = inputs(&m, vec![0.2007, 1. - 0.2007]);
    a.specification.temperature = Intensive::Fixed(333.15);
    a.specification.pressure = Intensive::Free(Some(322_307.692_307_692));
    a.policy.tolerances.row = 1e-8;
    let c = compile(&m, vle(2, Pinned(0.)), a);
    let r = try_solve_compiled(
        &c,
        &StartPoint::default(),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(r.success && r.requested_tolerance_met);
    assert_eq!(r.attempts.len(), 1);
    assert_eq!(r.attempts[0].kind, AttemptKind::Newton);
    assert!(r.work_consumed.iterations <= 3 && r.work_consumed.evaluations <= 4);
    let state = r.state.unwrap();
    assert!((state.pressure / 341_373.071_634_876_4 - 1.).abs() <= 1e-12);
    assert!((state.phases[1].composition[0] - 0.977_592_741_058_657_9).abs() <= 1e-12);
}

#[test]
fn solid_caloric_targets_replay_tp_with_temperature_dependent_transfer() {
    use epcsaft_eq::sensitivity::{
        QualifiedState, SolvedStateObservable, solved_state_observable_value,
    };
    let record = Interval {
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
    let m = HelmholtzModel::with_options(
        model(&[0, 1, -1, 0]).parameters().clone(),
        vec![],
        Some(ThermochemistryRecord {
            standard_pressure: 1e5,
            component_intervals: vec![vec![record.clone()], vec![], vec![], vec![record.clone()]],
            formation_references: vec![],
        }),
        Default::default(),
    )
    .unwrap();
    let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
    a.source_reference = Some(reference());
    let mut rx = reaction(&[0., 1., 1., 0.], 0.01);
    rx.reference = Some(source());
    rx.law = ReactionLaw::Correlation(ReactionLogPolynomial {
        coefficients: [0.01_f64.ln(), 0., 0., 0., 0., 0.],
        reference_temperature: 280.,
        temperature_min: 200.,
        temperature_max: 500.,
        standard_state_id: "molality".into(),
    });
    a.solids.push(SolidSpec {
        cage: None,
        dissolution: rx,
        amount: Free,
        molar_volume_m3_per_mol: 2.7e-5,
        pressure_min_pa: Some(1e5),
        pressure_max_pa: Some(6e6),
    });
    let model = CompiledModel::Helmholtz(m);
    let cell = |input| {
        compile_declared(
            &model,
            &DeclaredProblem::new(one(4), input)
                .unwrap()
                .with_solid_calorics(vec![vec![record.clone()]])
                .unwrap(),
        )
        .unwrap()
    };
    use epcsaft_eq::sensitivity::{SolvedStateActionDirection as Direction, solved_state_actions};
    let derivative = |r: &EquilibriumResult, o, d: &[Direction]| {
        let mut q = QualifiedState::new(&r.compiled, r.coordinates());
        q.active_solids.clone_from(&r.active_solids);
        let batch = solved_state_actions(&q, &[SolvedStateObservable::new(o)], d).unwrap();
        batch.results[0]
            .action
            .unwrap_or_else(|| panic!("{batch:?}"))
    };
    let dt = || Direction {
        temperature_k: 1.,
        ..Default::default()
    };
    let base = cell(a.clone());
    let reference = solve_compiled(&base).unwrap();
    assert!(reference.success && reference.active_solids == [true]);
    let mut q = QualifiedState::new(&base, reference.coordinates());
    q.active_solids.clone_from(&reference.active_solids);
    for (kind, o) in [
        (
            TargetKind::Enthalpy,
            SolvedStateObservableKind::SystemEnthalpy,
        ),
        (
            TargetKind::Entropy,
            SolvedStateObservableKind::SystemEntropy,
        ),
    ] {
        let target = solved_state_observable_value(&q, SolvedStateObservable::new(o)).unwrap();
        let first = derivative(&reference, o, &[dt()]);
        let second = derivative(&reference, o, &[dt(), dt()]);
        let check = |offset, order| {
            let mut tp = a.clone();
            tp.specification.temperature = Intensive::Fixed(280. + offset);
            let r = solve_compiled(&cell(tp)).unwrap();
            assert!(r.success && r.active_solids == [true]);
            if order == 2 {
                derivative(&r, o, &[dt()])
            } else {
                let mut q = QualifiedState::new(&r.compiled, r.coordinates());
                q.active_solids.clone_from(&r.active_solids);
                solved_state_observable_value(&q, SolvedStateObservable::new(o))
                    .unwrap()
                    .value
                    .unwrap()
            }
        };
        // Same fourth-order centered verification stencil as the action suite.
        for (order, expected) in [(1, first), (2, second)] {
            let h = 0.05;
            let measured = (8. * (check(h, order) - check(-h, order))
                - (check(2. * h, order) - check(-2. * h, order)))
                / (12. * h);
            assert!(
                (measured - expected).abs() <= 1e-8 * expected.abs().max(1.),
                "{kind:?} order {order} {measured} {expected}"
            );
        }
        let mut input = a.clone();
        input.specification.targets.push((
            kind,
            TargetValue::Extensive(target.value.unwrap_or_else(|| panic!("{target:?}"))),
        ));
        for guess in [260., 300.] {
            input.specification.temperature = Intensive::Free(Some(guess));
            let missing = DeclaredProblem::new(one(4), input.clone()).unwrap();
            assert!(
                matches!(compile_declared(&model,&missing),Err(DeclaredError::InvalidInput(detail)) if detail.contains("thermal records"))
            );
            let c = cell(input.clone());
            let s = solve_compiled(&c).unwrap();
            assert!(
                s.success,
                "{kind:?} {guess} residual {} failure {:?}",
                s.residual_norm,
                s.failure
                    .as_ref()
                    .map(|e| format!("{e:?}").chars().take(210).collect::<String>())
            );
            let at = s.state.as_ref().unwrap();
            assert!((at.temperature / 280. - 1.).abs() < 1e-10);
            assert!(
                (at.point[c.solids()[0].column.unwrap()]
                    / reference.coordinates()[base.solids()[0].column.unwrap()]
                    - 1.)
                    .abs()
                    < 1e-10
            );
            assert!(epcsaft_eq::rows::solid_affinity(&c, at, 0).unwrap().abs() < 1e-10);
            let dy = || Direction {
                targets: vec![(kind, TargetValue::Extensive(1.))],
                ..Default::default()
            };
            let t = SolvedStateObservableKind::Temperature;
            let inv = derivative(&s, t, &[dy()]);
            let curvature = derivative(&s, t, &[dy(), dy()]);
            assert!((inv * first - 1.).abs() < 1e-10);
            assert!((curvature * first.powi(3) + second).abs() <= 1e-10 * second.abs().max(1.));
        }
    }

    // Put the manufactured solubility threshold between the two TP starts.
    // The pinned probe reports ln(IAP) in precisely the transferred gauge.
    let mut probe = a.clone();
    probe.solids[0].amount = AmountKind::Pinned(0.);
    probe.solids[0].dissolution.law = ReactionLaw::EquilibriumConstant(1.);
    let probe = solve_compiled(&cell(probe)).unwrap();
    assert!(probe.success);
    let center = probe.solid_candidate.unwrap().rows[0].affinity;
    let ReactionLaw::Correlation(law) = &mut a.solids[0].dissolution.law else {
        unreachable!()
    };
    law.coefficients = [center + 1200. / 280., -1200., 0., 0., 0., 0.];
    for (temperature, guess, present) in [(270., 290., true), (290., 270., false)] {
        a.specification.temperature = Intensive::Fixed(temperature);
        let tp = cell(a.clone());
        let reference = solve_compiled(&tp).unwrap();
        assert!(
            reference.success && reference.active_solids == [present],
            "TP {temperature} {:?} {:?}",
            reference.active_solids,
            reference.failure
        );
        let mut q = QualifiedState::new(&tp, reference.coordinates());
        q.active_solids.clone_from(&reference.active_solids);
        for (kind, o) in [
            (
                TargetKind::Enthalpy,
                SolvedStateObservableKind::SystemEnthalpy,
            ),
            (
                TargetKind::Entropy,
                SolvedStateObservableKind::SystemEntropy,
            ),
        ] {
            let mut input = a.clone();
            input.specification.temperature = Intensive::Free(Some(guess));
            let target = solved_state_observable_value(&q, SolvedStateObservable::new(o))
                .unwrap()
                .value
                .unwrap();
            input
                .specification
                .targets
                .push((kind, TargetValue::Extensive(target)));
            let s = solve_compiled(&cell(input.clone())).unwrap();
            assert!(
                s.success && s.active_solids == [present],
                "switch {kind:?} T={temperature} face={:?} residual={} failure={:?} solids={:?}",
                s.active_solids,
                s.residual_norm,
                s.failure,
                s.solid_candidate
            );
            assert!((s.state.as_ref().unwrap().temperature / temperature - 1.).abs() < 1e-10);
            use epcsaft_eq::stability::{StabilityOptions, discover_with_solid_calorics};
            let d = discover_with_solid_calorics(
                &mut PounceBackend,
                model.helmholtz().unwrap(),
                &input,
                tp.solid_calorics(),
                &StabilityOptions {
                    trials: Some(tp.phases().to_vec()),
                    ..Default::default()
                },
                &mut DriverLimits::default(),
            )
            .unwrap();
            assert!(
                d.completed(),
                "solid {kind:?} T={temperature} {} {:?} {:?}",
                d.message,
                d.failures,
                d.rounds
                    .iter()
                    .map(|r| (&r.message, &r.projection_failure))
                    .collect::<Vec<_>>()
            );
            let found = d.candidate.as_ref().unwrap();
            let at = found.state.as_ref().unwrap();
            // The synthetic ionic mixture has a second, salt-rich liquid.
            // An unconstrained search can therefore leave the one-liquid
            // face. Check the correct fixed-target potential, not G(T).
            let compare = |r: &EquilibriumResult, k| {
                let mut state = QualifiedState::new(&r.compiled, r.coordinates());
                state.active_solids.clone_from(&r.active_solids);
                solved_state_observable_value(&state, SolvedStateObservable::new(k))
                    .unwrap()
                    .value
                    .unwrap()
            };
            assert!((compare(found, o) / target - 1.).abs() < 1e-10);
            let entropy = SolvedStateObservableKind::SystemEntropy;
            let enthalpy = SolvedStateObservableKind::SystemEnthalpy;
            let gain = if kind == TargetKind::Enthalpy {
                compare(found, entropy) - compare(&s, entropy)
            } else {
                compare(&s, enthalpy) - compare(found, enthalpy)
            };
            eprintln!(
                "solid {kind:?} reference={temperature} found={} phases={} residual={} gain={gain}",
                at.temperature,
                at.phases.len(),
                found.residual_norm
            );
            assert!(gain > 0. && at.phases.len() == 2);
            let declaration = d.declaration().unwrap();
            let replay = compile_declared(&model, &declaration).unwrap();
            assert!(!replay.solid_calorics()[0].is_empty());
            let mut fixed = input;
            fixed.specification.targets.clear();
            fixed.specification.temperature = Intensive::Fixed(at.temperature);
            let tp_cell = compile_declared(
                &model,
                &DeclaredProblem::new(declaration.topology().clone(), fixed)
                    .unwrap()
                    .with_solid_calorics(replay.solid_calorics().to_vec())
                    .unwrap(),
            )
            .unwrap();
            let mut y = found.coordinates().to_vec();
            y.remove(replay.layout().primal_size() - 1);
            let repeated = try_solve_compiled(
                &tp_cell,
                &StartPoint::coordinates(y),
                &mut PounceBackend,
                &mut DriverLimits::default(),
            )
            .unwrap();
            assert!(repeated.success && repeated.active_solids == found.active_solids);
            assert!((compare(&repeated, o) / target - 1.).abs() < 1e-10);
        }
    }
}

#[test]
fn volume_excludes_system_pressure_reaction_reference_by_name() {
    let m = model(&[0, 1, -1, 0]);
    let mut input = inputs(&m, vec![2., 0.1, 0.1, 1.]);
    input.source_reference = Some(reference());
    let mut rx = reaction(&[0., 1., 1., -1.], 1.);
    rx.reference = Some(ReactionReference {
        reference_pressure_pa: None,
        ..source()
    });
    rx.name = "dissociation".into();
    input.reactions.push(rx);
    input.specification.pressure = Intensive::Free(Some(5e6));
    input
        .specification
        .targets
        .push((TargetKind::Volume, TargetValue::Extensive(0.001)));
    assert!(
        matches!(DeclaredProblem::new(one(4),input),Err(DeclaredError::InvalidInput(s)) if s.contains("dissociation") && s.contains("system-pressure"))
    );
}
