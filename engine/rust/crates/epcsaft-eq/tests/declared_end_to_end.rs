#![forbid(unsafe_code)]
use AmountKind::{Free, Pinned};
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::{
    declared::*, nlp::*, pure_saturation::pure_saturation_pressure, stability::discover_phases,
};
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
use std::{cell::RefCell, rc::Rc};
fn fluid(n: usize) -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: (0..n).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..n {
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
        add("segment_count", [1., 1.6069][i.min(1)], "dimensionless");
        add("sigma_constant", [3.7039, 3.5206][i.min(1)], "angstrom");
        add(
            "dispersion_energy_over_k",
            [150.03, 191.42][i.min(1)],
            "kelvin",
        );
        add("molar_mass", [16.04, 30.07][i.min(1)], "gram / mole");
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
fn binary(m: &HelmholtzModel, pressure: f64) -> DeclaredProblem {
    let mut a = inputs(m, vec![2., 2.]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(pressure);
    DeclaredProblem::new(vle(2, Free), a).unwrap()
}
fn seed(c: &DeclaredSystem) -> DeclaredStart {
    let mut y = vec![
        0.18f64.ln(),
        0.82f64.ln(),
        2.,
        0.39f64.ln(),
        0.82f64.ln(),
        0.18f64.ln(),
        2.,
        0.012f64.ln(),
    ];
    y.resize(c.coordinate_labels().len(), 0.);
    c.coordinate_start(y).unwrap()
}
#[test]
fn neutral_vle_actions() {
    let m = fluid(2);
    let model = CompiledModel::Helmholtz(m.clone());
    let base = compile_problem(&model, &binary(&m, 990000.)).unwrap();
    let c = refresh_problem(&base, &binary(&m, 1e6)).unwrap();
    let w = &mut DriverLimits::default();
    let b = &mut PounceBackend;
    let r = try_solve_compiled(b, &c, Some(&seed(&base)), w).unwrap();
    let s = r.qualified().unwrap();
    let liquid = s.state().phases[0].composition[0];
    assert!(liquid < 0.5 && s.state().phases[1].composition[0] > 0.5);
    let rows = [SolvedStateObservable::new(
        SolvedStateObservableKind::PhaseMoleFraction,
    )];
    let dir = SolvedStateActionDirection {
        pressure_pa: 1000.,
        ..Default::default()
    };
    let cache = &mut SolvedStateCaloricCenter::default();
    let first = solved_state_first_actions(&s, &rows, std::slice::from_ref(&dir), cache).unwrap();
    let second = solved_state_actions(&s, &rows, &[dir.clone(), dir], 2, cache).unwrap();
    let [a, b1, d, e] = [-2., -1., 1., 2.].map(|k| {
        let next = refresh_problem(&base, &binary(&m, 1e6 + 1000. * k)).unwrap();
        let other = try_solve_compiled(b, &next, Some(&r.warm_start()), w).unwrap();
        other.qualified().unwrap().state().phases[0].composition[0]
    });
    let fd1 = (a - 8. * b1 + 8. * d - e) / 12.;
    let fd2 = (-a + 16. * b1 - 30. * liquid + 16. * d - e) / 12.;
    for (batch, fd) in [(first, fd1), (second, fd2)] {
        let exact = batch.results[0].action.unwrap();
        assert!(
            fd.abs() > 1e-10 && (exact - fd).abs() <= 1e-10,
            "exact={exact} fd={fd}"
        );
    }
    let estimate = equilibrium_numerical_estimates(&s).unwrap();
    assert_eq!(estimate.residual.len(), r.coordinates().len());
    assert!(estimate.residual.iter().all(|x| x.abs() <= 1e-10));
}
fn stable(m: &HelmholtzModel) -> DeclaredSystem {
    let mut a = inputs(m, vec![1., 1.]);
    a.specification.temperature = Intensive::Fixed(350.);
    let p = DeclaredProblem::new(
        DeclaredTopology::new(phase(Liquid, Free, &[0, 1]), vec![]).unwrap(),
        a,
    )
    .unwrap();
    compile_problem(&CompiledModel::Helmholtz(m.clone()), &p).unwrap()
}
#[test]
fn observations() {
    let m = fluid(2);
    let c = stable(&m);
    let w = &mut DriverLimits::default();
    let b = &mut PounceBackend;
    let r = try_solve_compiled(b, &c, None, w).unwrap();
    let s = r.qualified().unwrap();
    let full = stability_measure(b, &s, &Default::default(), w).unwrap();
    assert_eq!(full.value, Some(0.));
    assert_eq!(full.report.descent(), StabilityDescent::NoWitness);
    let mut trial = phase(Liquid, Free, &[0, 1]);
    trial.composition_guess = vec![0.3, 0.7];
    let bank = prepare_supplied_trials(&CompiledModel::Helmholtz(m), 350., &[trial]).unwrap();
    let (report, ok) = supplied_trial_measure(&s, &bank, &[]).unwrap();
    assert!(ok && report.trials.len() == 1 && report.trials[0].quantities["tpd_over_rt"] > 0.);
    assert_eq!(s.state().phases.len(), 1);
}
fn bubble() -> DeclaredSystem {
    let m = fluid(2);
    let mut a = inputs(&m, vec![1., 0.37]);
    a.specification.temperature = Intensive::Fixed(180.);
    a.specification.pressure = Intensive::Free(None);
    compile_problem(
        &CompiledModel::Helmholtz(m),
        &DeclaredProblem::new(vle(2, Pinned(0.)), a).unwrap(),
    )
    .unwrap()
}
fn search(pressure_pa: f64) -> SaturationSearch {
    SaturationSearch {
        affine: AffineLoading {
            initial: vec![1., 0.],
            direction: vec![0., 1.],
            lower: 0.25,
            upper: 0.5,
            seed: 0.37,
            pressure_pa,
        },
        grid: vec![0.25, 0.30, 0.35, 0.40, 0.45, 0.5],
        loading_cap: None,
    }
}
#[test]
fn declared_bubble_and_loading() {
    let c = bubble();
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    let r = try_solve_compiled(b, &c, None, w).unwrap();
    let state = r.qualified().unwrap().state();
    assert!((state.temperature - 180.).abs() < 1e-10);
    let report = search_loading(b, &c, &search(state.pressure), w).unwrap();
    let root = &report.candidates[report.accepted.unwrap()];
    assert!(root.admitted && (root.loading - 0.37).abs() < 1e-9);
}
#[test]
fn budget_candidate_is_not_qualified() {
    let m = fluid(2);
    let model = CompiledModel::Helmholtz(m.clone());
    let p = binary(&m, 1e6);
    let c = compile_problem(&model, &p).unwrap();
    let w = &mut DriverLimits::default();
    w.remaining.evaluations = 1;
    let b = &mut PounceBackend;
    let start = seed(&c);
    let other = compile_problem(&model, &p).unwrap();
    assert!(matches!(
        try_solve_compiled(b, &other, Some(&start), w),
        Err(DeclaredError::InvalidInput(_))
    ));
    let r = try_solve_compiled(b, &c, Some(&start), w).unwrap();
    assert!(matches!(r.qualified(), Err(DeclaredError::Budget(_))));
    assert_eq!(r.attempts().len(), 1);
}
struct Fault(usize);
impl NlpBackend for Fault {
    fn solve(
        &mut self,
        _: Rc<RefCell<dyn NlpProblem>>,
        _: &Start,
        _: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        self.0 += 1;
        Err(DriverDefect {
            cause: Cause::MissingSlack(2),
            evidence: Box::default(),
        })
    }
}
fn defect<T>(op: impl FnOnce(&mut Fault, &mut DriverLimits) -> Result<T, DeclaredError>) {
    let mut fault = Fault(0);
    let result = op(&mut fault, &mut DriverLimits::default());
    assert!(matches!(
        result,
        Err(DeclaredError::DriverDefect(DriverDefect {
            cause: Cause::MissingSlack(2),
            ..
        }))
    ));
    assert_eq!(fault.0, 1);
}
#[test]
fn solve_defect() {
    let c = bubble();
    defect(|b, w| try_solve_compiled(b, &c, None, w));
}
#[test]
fn source_defect() {
    let m = fluid(2);
    let mut a = inputs(&m, vec![0.37, 0.63]);
    a.specification.temperature = Intensive::Fixed(180.);
    a.specification.pressure = Intensive::Free(Some(1e6));
    let topology = DeclaredTopology::new(
        phase(Liquid, Free, &[0, 1]),
        vec![phase(Vapor, Pinned(0.), &[0, 1])],
    )
    .unwrap();
    let p = DeclaredProblem::new(topology, a).unwrap();
    let compiled = epcsaft_eq::compile::compile_declared(&CompiledModel::Helmholtz(m), &p).unwrap();
    defect(|b, w| epcsaft_eq::source::recover_from_source(b, &compiled, w));
}
#[test]
fn loading_defect() {
    defect(|b, w| search_loading(b, &bubble(), &search(1e6), w));
}
// Reacting cells require the injected optimizer even when the neutral
// discovery and tangent-plane shortcuts can converge without a backend.
fn reacting_trial() -> (HelmholtzModel, DeclaredInputs) {
    let m = fluid(3);
    let mut a = inputs(&m, vec![2., 1., 1.]);
    a.specification.temperature = Intensive::Fixed(180.);
    a.specification.pressure = Intensive::Fixed(1e6);
    a.reactions.push(ReactionSpec {
        name: "ethane labels".into(),
        stoichiometry: vec![0., -1., 1.],
        law: ReactionLaw::EquilibriumConstant(1.),
        reference: None,
    });
    assert_eq!(
        reaction_rank(&a.species, &a.reactions, &a.policy).unwrap(),
        1
    );
    (m, a)
}
#[test]
fn observation_defect() {
    let (m, a) = reacting_trial();
    let topology = DeclaredTopology::new(phase(Liquid, Free, &[0, 1, 2]), vec![]).unwrap();
    let c = compile_problem(
        &CompiledModel::Helmholtz(m),
        &DeclaredProblem::new(topology, a).unwrap(),
    )
    .unwrap();
    let r = try_solve_compiled(&mut PounceBackend, &c, None, &mut DriverLimits::default()).unwrap();
    let s = r.qualified().unwrap();
    defect(|b, w| stability_measure(b, &s, &Default::default(), w));
}
#[test]
fn saturation_defect() {
    defect(|b, w| pure_saturation_pressure(b, &fluid(1), 150., w));
}
#[test]
fn discovery_defect() {
    let (m, a) = reacting_trial();
    defect(|b, w| discover_phases(b, &m, &a, &Default::default(), w));
}
