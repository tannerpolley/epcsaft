//! Migrated neutral tangent-plane trials (#473). GS01 parameters, k_ij = 0.
//! Critical seeds from the 2026-phase-diagram-loci outgoing ladder and C2 scan 35.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::numerical_policy::PHASE_COINCIDENCE_DISTANCE;
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::{DriverLimits, EquilibriumResult, solve_compiled},
    layout::Coordinate,
    nlp::PounceBackend,
    problem::*,
    stability::*,
    *,
};
use epcsaft_props::HelmholtzModel;
#[allow(dead_code)]
#[path = "common/diagrams.rs"]
mod diagrams;
#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;

fn chains(pair: [(f64, f64, f64); 2]) -> HelmholtzModel {
    let mut p = gibbs::model(&[0, 0]).parameters().clone();
    for (i, (m, sigma, epsilon)) in pair.into_iter().enumerate() {
        p.segment_count[i] = m;
        p.sigma_constant[i] = sigma;
        p.dispersion_energy_over_k[i] = epsilon;
    }
    HelmholtzModel::new(p, vec![]).unwrap()
}

type BinaryFeed = (f64, f64, f64); // K, Pa, first component mole fraction
const DESCENDING: BinaryFeed = (112., 130000., 0.6);
const OUT: BinaryFeed = (116.01002133106525, 230738.12551220195, 0.693406049347626);

fn methane_pentane() -> HelmholtzModel {
    chains([(1., 3.7039, 150.03), (2.6896, 3.7729, 231.2)])
}

fn feed(m: &HelmholtzModel, (temp, pressure, z): BinaryFeed) -> DeclaredInputs {
    let mut a = gibbs::inputs(m, vec![z, 1. - z]);
    a.specification.temperature = Intensive::Fixed(temp);
    a.specification.pressure = Intensive::Fixed(pressure);
    a
}

fn parent(state: BinaryFeed) -> EquilibriumResult {
    let m = methane_pentane();
    let r = solve_compiled(&gibbs::compile(&m, gibbs::one(2), feed(&m, state))).unwrap();
    assert!(r.success, "{:?}", r.failure);
    r
}

fn full(r: &EquilibriumResult, trials: Option<Vec<PhaseSpec>>) -> StabilityReport {
    stability_test(
        &mut PounceBackend,
        &r.compiled,
        r,
        &StabilityOptions {
            trials,
            ..Default::default()
        },
        &mut DriverLimits::default(),
    )
    .unwrap()
}

fn discover(state: BinaryFeed) -> DiscoveryResult {
    let m = methane_pentane();
    let d = discover_phases(
        &mut PounceBackend,
        &m,
        &feed(&m, state),
        &Default::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    let last = d.rounds.last().unwrap();
    eprintln!(
        "discovery {state:?} {:?} {:?} {:?} {:?}",
        d.declaration_roles,
        last.descent(),
        last.undecided(),
        last.unresolved_reasons()
    );
    d
}

fn no_witness(r: &StabilityReport) {
    assert_eq!(
        r.descent(),
        StabilityDescent::NoWitness,
        "{:?} {:?}",
        r.undecided(),
        r.unresolved_reasons()
    );
    assert!(r.undecided().is_empty());
}

fn migrated(t: &StabilityTrial) -> bool {
    t.phase.kind == Vapor && t.quantities.get("density_side") == Some(&1.)
}

fn same_minimum(a: &StabilityTrial, b: &StabilityTrial) {
    let tol = PHASE_COINCIDENCE_DISTANCE.value;
    assert!(
        a.composition
            .iter()
            .zip(&b.composition)
            .all(|(x, y)| (x - y).abs() <= tol)
    );
    assert!(
        (a.quantities["volume_m3_per_mol"] / b.quantities["volume_m3_per_mol"])
            .ln()
            .abs()
            <= tol
    );
}

#[test]
fn migrated_parent_returns_no_witness() {
    let r = full(&parent((116., 200000., 0.8)), None);
    no_witness(&r);
    for i in [3, 5] {
        assert!(migrated(&r.trials[i]));
    }
}

#[test]
fn vapor_and_liquid_witnesses_coincide() {
    let r = full(&parent(DESCENDING), None);
    let (liquid, vapor) = (&r.trials[0], &r.trials[5]);
    assert!(
        vapor.resolved_descent && migrated(vapor),
        "{}",
        vapor.message
    );
    assert!(liquid.resolved_descent && liquid.phase.kind == Liquid);
    same_minimum(liquid, vapor);
}

#[test]
fn vapor_family_alone_resolves_liquid_descent() {
    let r = full(
        &parent(DESCENDING),
        Some(vec![gibbs::phase(Vapor, Free, &[0, 1])]),
    );
    assert_eq!(
        r.descent(),
        StabilityDescent::ResolvedDescent,
        "{:?}",
        r.unresolved_reasons()
    );
    assert!(r.witnesses().any(migrated));
}

#[test]
fn discovery_adds_the_migrated_minimum_once() {
    let cases = [DESCENDING, (116., 240000., 0.7)].map(discover);
    for d in &cases {
        assert!(
            d.completed(),
            "{} {:?}",
            d.message,
            d.rounds.last().unwrap().unresolved_reasons()
        );
        no_witness(&d.rounds[d.final_round.unwrap()]);
        let phases = d.candidate.as_ref().unwrap().compiled.phases();
        assert_eq!(phases.len(), 2);
        assert!(phases.iter().all(|p| p.kind == Liquid));
        assert_eq!(
            d.declaration_roles
                .iter()
                .filter(|&&role| role == "addition")
                .count(),
            1,
            "{:?}",
            d.declaration_roles
        );
        let first = &d.rounds[0];
        let vapor = first.witnesses().find(|t| migrated(t)).unwrap();
        let liquid = first.witnesses().find(|t| t.phase.kind == Liquid).unwrap();
        same_minimum(vapor, liquid);
    }
}

#[test]
fn outgoing_full_global_and_checked_discovery() {
    let r = parent(OUT);
    let f = full(&r, None);
    let g = stability_test_global(
        &mut PounceBackend,
        &r.compiled,
        &r,
        &GlobalStabilityOptions {
            full: Default::default(),
            restarts: 8,
            iterations: 2048,
            evaluations: 4096,
        },
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "Global {:?} {:?} {:?}, {} additional witnesses",
        g.full.descent(),
        g.full.undecided(),
        g.full.unresolved_reasons(),
        g.additional_witnesses.len()
    );
    let d = discover(OUT);
    for report in [&f, &g.full, d.rounds.last().unwrap()] {
        no_witness(report);
        assert!(report.trials.iter().any(migrated));
    }
    assert!(g.additional_witnesses.is_empty());
    assert!(d.completed(), "{}", d.message);
}

fn monitored(
    m: &HelmholtzModel,
    (temperature, pressure, x): BinaryFeed,
    density: f64,
    mode: Vec<f64>,
) -> SegmentResult {
    let seed = CriticalSeed {
        state: DiagramSeed {
            temperature,
            pressure,
            phases: vec![diagrams::phase(Liquid, x, density)],
        },
        mode,
    };
    let mut o = diagrams::diagram_options(true).line;
    o.arc.initial_axis = Coordinate::Temperature;
    o.arc.sign = -1.;
    o.arc.temperature = [100., 1000.];
    o.arc.pressure = [1., 2e8];
    o.arc.options.initial_step = 0.0001;
    o.arc.options.max_steps = 3;
    let mut line = SegmentResult::default();
    critical_line(
        &mut PounceBackend,
        m,
        &seed,
        &o,
        &mut DriverLimits::default(),
        &mut line,
    )
    .unwrap();
    let scan = &line.monitor.scans[0].report;
    eprintln!(
        "scan 0 at {temperature} K, {} states, {:?} {:?} {:?}",
        line.path.states.len(),
        line.path.failure,
        scan.undecided(),
        scan.unresolved_reasons()
    );
    line
}

fn retired_copies(line: &SegmentResult) {
    let r = &line.monitor.scans[0].report;
    assert!(
        r.undecided().is_empty(),
        "{:?}, {} states, {:?} {:?}",
        line.path.failure,
        line.path.states.len(),
        r.undecided(),
        r.unresolved_reasons()
    );
    let copies: Vec<_> = r.trials.iter().filter(|t| migrated(t)).collect();
    assert!(!copies.is_empty());
    for t in copies {
        assert_eq!(t.disposition, TrialDisposition::ReturnedToParent);
        assert!(!t.resolved_descent);
    }
}

#[test]
fn outgoing_critical_copies_retire_and_line_launches() {
    let m = methane_pentane();
    let lines = [
        (
            (116.01102033106525, 129756.3823287313, 0.6934777448138719),
            18343.32458309271,
            vec![0.8488476965803532, -0.5286374826005328],
        ),
        (
            OUT,
            18344.18072627474,
            vec![0.8489159984677699, -0.5285277925951192],
        ),
    ]
    .map(|(state, rho, mode)| monitored(&m, state, rho, mode));
    for line in &lines {
        retired_copies(line);
        assert!(line.path.states.len() > 1, "{:?}", line.path.failure);
    }
}

#[test]
fn c2_retires_copy_but_preserves_negative_vapor_basin() {
    let m = chains([(2.0729, 2.7852, 169.21), (6.6485, 3.9552, 254.7)]);
    let line = monitored(
        &m,
        (305.50379379894287, 6830018.400612788, 0.9960683893797131),
        15462.1009710785,
        vec![0.7732508879758412, 0.6341002004766857],
    );
    retired_copies(&line);
    let r = &line.monitor.scans[0].report;
    assert!(
        r.trials
            .iter()
            .any(|t| migrated(t) && t.seed == "near-pure-0")
    );
    // Half a unit in the last quoted decimal of the scan-35 TPD/RT.
    assert!(
        line.monitor
            .minima
            .iter()
            .any(|(_, m)| m.trial.quantities["density_side"] == -1.
                && m.distance < -m.error
                && (m.distance + 0.0186).abs() <= 0.00005)
    );
    assert_eq!(line.path.states.len(), 1);
    assert_eq!(line.status, Some(EventStatus::CriticalCandidate));
}

#[test]
fn reverse_branch_keeps_resolved_descent() {
    let r = full(
        &parent((116.01112133106525, 119762.53402799633, 0.6934848541678226)),
        None,
    );
    assert_eq!(r.descent(), StabilityDescent::ResolvedDescent);
    assert!(r.witnesses().any(|t| t.quantities["density_side"] == -1.));
}

#[test]
fn fitting_measure_uses_the_reached_root() {
    let r = parent(DESCENDING);
    let measure = |trials| {
        let m = stability_measure(
            &mut PounceBackend,
            &r.compiled,
            &r,
            &ObservationTrials {
                trials,
                ..Default::default()
            },
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert!(m.available && m.event.is_empty(), "{} {}", m.cause, m.event);
        m
    };
    let check_value = |m: &StabilityMeasure, liquid: &StabilityTrial| {
        let q = &liquid.quantities;
        assert!(
            (m.value.unwrap() - q["tpd_over_rt"]).abs()
                <= m.uncertainty.unwrap() + q["plane_value_error_estimate_over_rt"]
        );
    };
    let all = measure(None);
    let vapor = all.report.witnesses().find(|t| migrated(t)).unwrap();
    assert_eq!(vapor.quantities["root_density_side"], 1.);
    // The full bank has a deeper, methane-rich liquid minimum. Isolate the
    // Vapor family to compare its measured value with the migrated peer.
    let liquid = &all.report.trials[0];
    assert!(liquid.phase.kind == Liquid && liquid.resolved_descent);
    same_minimum(vapor, liquid);
    let rich = &all.report.trials[1];
    assert!(rich.phase.kind == Liquid && rich.composition[0] > DESCENDING.2);
    check_value(&all, rich);
    let vapor_only = measure(Some(vec![gibbs::phase(Vapor, Free, &[0, 1])]));
    check_value(&vapor_only, liquid);
}
