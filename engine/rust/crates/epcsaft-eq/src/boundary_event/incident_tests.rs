use super::*;
use crate::{
    CriticalSeed, DiagramSeed, FixedSection, coexistence_cell, critical_cell, critical_endpoint,
    nlp::PounceBackend,
    phase_diagram,
    stability::{StabilityOptions, StabilitySearchMode, stability_test},
    three_phase_point,
};
use crate::{compile::CompiledModel, declared::DeclaredInputs};
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use Record::{Accepted, Auxiliary};
use epcsaft_props::HelmholtzModel;
#[allow(dead_code, clippy::duplicate_mod)]
mod diagrams {
    use crate as epcsaft_eq;
    include!("../../tests/common/diagrams.rs");
}
#[allow(dead_code)]
mod gibbs {
    include!("../../tests/common/gibbs.rs");
}

fn chains(a: (f64, f64, f64), b: (f64, f64, f64)) -> HelmholtzModel {
    let mut p = gibbs::model(&[0, 0]).parameters().clone();
    for (i, (n, d, e)) in [a, b].into_iter().enumerate() {
        p.segment_count[i] = n;
        p.sigma_constant[i] = d;
        p.dispersion_energy_over_k[i] = e;
    }
    p.k_ij[1] = 0.;
    p.k_ij[2] = 0.;
    HelmholtzModel::new(p, vec![]).unwrap()
}

fn a1() -> (HelmholtzModel, EquilibriumResult) {
    let a = diagrams::gross(&[0, 1]);
    let seed = DiagramSeed {
        temperature: 343.15,
        pressure: 68275.67520475942,
        phases: vec![
            diagrams::phase(Liquid, 0.27818315028009666, 32210.69887779678),
            diagrams::phase(Vapor, 0.5585613180181683, 24.70843293995091),
            diagrams::phase(Liquid, 0.11398773627802299, 40831.74524429995),
        ],
    };
    let pin = three_phase_point(
        &mut PounceBackend,
        &a,
        &seed,
        FixedSection::Temperature(343.15),
        1e-5,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(pin.success, "{:?}", pin.failure);

    (a, pin)
}

fn w3() -> (HelmholtzModel, EquilibriumResult) {
    let methane = (1., 3.7039, 150.03);
    let c6 = chains(methane, (3.0576, 3.7983, 236.77));
    let seed = CriticalSeed {
        state: DiagramSeed {
            temperature: 134.68992377547846,
            pressure: 444533.40959058044,
            phases: vec![
                diagrams::phase(Liquid, 0.733153428248343, 17262.872845537953),
                diagrams::phase(Vapor, 0.9999999993846734, 437.80055465610036),
            ],
        },
        mode: vec![],
    };
    let w3 = critical_endpoint(
        &mut PounceBackend,
        &c6,
        &seed,
        [Liquid, Liquid],
        &[],
        1e-5,
        &mut DriverLimits::default(),
    )
    .unwrap()
    .result;
    assert!(w3.success, "{:?}", w3.failure);

    (c6, w3)
}
fn incident_cell(m: &HelmholtzModel, pin: &EquilibriumResult, i: usize) -> CompiledSystem {
    let mut state = DiagramSeed::from_result(pin).unwrap();
    state.phases.remove(i);
    state.phases.sort_by_key(|p| p.kind == Vapor);
    if state.phases.len() == 1 {
        critical_cell(
            m,
            &CriticalSeed {
                state,
                mode: vec![],
            },
            FixedSection::Neither,
            1e-5,
            Some(Lever(0)),
        )
        .unwrap()
    } else {
        coexistence_cell(
            m,
            &state,
            FixedSection::Temperature(state.temperature),
            1e-5,
            Some(Lever(0)),
        )
        .unwrap()
    }
}

fn request() -> SegmentRequest {
    let line = diagrams::diagram_options(true).line;
    let mut arc = line.arc;
    arc.options.max_steps = 1;
    arc.temperature = [100., 1000.];
    arc.pressure = [1., 2e8];
    SegmentRequest {
        arc,
        monitor: line.monitor,
        policy: EventPolicy::Stop,
        max_branches: 1,
        max_subsets: 0,
    }
}

fn launch(
    b: &mut dyn NlpBackend,
    c: &CompiledSystem,
    pin: &EquilibriumResult,
    i: usize,
    o: &SegmentRequest,
    mut out: SegmentResult,
) -> SegmentResult {
    let mut w = DriverLimits::default();
    let start = phase_diagram::start(c, &mut w).unwrap();
    let mut run = Run {
        b,
        w: &mut w,
        o: &o.arc,
        out: Default::default(),
    };
    let stop = follow(&mut run, c, &start, o, &mut out, Some((pin, i)));
    out.path = run.out;
    finish_trace(&mut out, stop, &w).unwrap();
    eprintln!(
        "launch {:?} {:?} {:?} states={} slope={:?} minima={:?}",
        out.path.stop,
        out.status,
        out.path.failure,
        out.path.states.len(),
        out.incident_slope,
        out.monitor
            .minima
            .iter()
            .take(3)
            .map(|(id, m)| (*id, m.distance, m.error))
            .collect::<Vec<_>>()
    );
    out
}
fn ll(offset: f64, removed: usize) -> SegmentResult {
    let (m, pin) = a1();
    let mut c = incident_cell(&m, &pin, 1);
    let j = c.layout().column(Lever(0)).unwrap();
    c.path.as_mut().unwrap().section.origin[j] = offset;
    let mut o = request();
    o.arc = diagrams::diagram_options(true).line.arc;
    o.arc.maximum_step = 0.1;
    o.arc.options.max_steps = 1;
    let out = launch(
        &mut PounceBackend,
        &c,
        &pin,
        removed,
        &o,
        Default::default(),
    );
    if let Some(r) = out.path.states.get(1) {
        assert!(point(r).pressure > point(&pin).pressure);
    }
    out
}
fn positive_step(t: &SegmentResult) {
    assert_eq!(t.path.states.len(), 2, "{:?}", t.path.failure);
    let m = &t
        .monitor
        .minima
        .iter()
        .find(|(id, m)| *id == Accepted(0) && m.trial.phase.kind == Vapor)
        .unwrap()
        .1;
    assert!(
        t.monitor
            .minima
            .iter()
            .any(|(id, n)| *id == Accepted(1) && n.lineage == m.lineage && n.distance > n.error)
    );
}

#[test]
fn a1_in_band() {
    let t = ll(1e-12, 1);
    let scan = &t.monitor.scans[0].report;
    assert_eq!(scan.undecided(), [3, 4, 5, 6]);
    assert!(scan.witnesses().next().is_none());
    let r = &t.path.states[0];
    let full = stability_test(
        &mut PounceBackend,
        &r.compiled,
        r,
        &StabilityOptions {
            mode: StabilitySearchMode::Full,
            ..Default::default()
        },
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(full.undecided(), scan.undecided());
    let trial = &scan.trials[3];
    assert!(trial.quantities["tpd_over_rt"] < 0.);
    positive_step(&t);
    let m = &t.monitor.minima[0].1;
    assert!(m.distance < 0. && m.distance >= -m.error);
}
#[test]
fn offset_sweep() {
    for offset in [0., 1e-13, -1e-13] {
        let t = ll(offset, 1);
        let r = &t.monitor.scans[0].report;
        positive_step(&t);
        eprintln!(
            "offset {offset:e} {:?} witness {} {:?}",
            r.trials[3].quantities.get("tpd_over_rt"),
            r.witnesses().count(),
            t.path
                .states
                .iter()
                .map(|s| (
                    point(s).temperature,
                    point(s).pressure,
                    point(s).phases[0].composition.clone()
                ))
                .collect::<Vec<_>>()
        );
    }
}
#[test]
fn critical_parent() {
    let (m, pin) = w3();
    let c = incident_cell(&m, &pin, 1);
    let t = launch(
        &mut PounceBackend,
        &c,
        &pin,
        1,
        &request(),
        Default::default(),
    );
    positive_step(&t);
}
fn set_distance(t: &mut StabilityTrial, d: f64, err: f64, plane: f64) {
    for (key, value) in [
        ("tpd_over_rt", d),
        ("tpd_error_estimate_over_rt", err),
        ("plane_value_error_estimate_over_rt", plane),
    ] {
        t.quantities.insert(key.into(), value);
    }
    t.evidence = "indeterminate".into();
    t.resolved_descent = false;
    t.split_checks = vec![std::collections::BTreeMap::from([("admitted".into(), 1.)]); 9];
}
#[test]
fn critical_controlled() {
    let (m, pin) = w3();
    let c = incident_cell(&m, &pin, 1);
    let mut out = SegmentResult::default();
    out.monitor.control = Some(Box::new(|id, _, r| {
        if id == Accepted(0) {
            for t in &mut r.trials {
                if t.phase.kind == Vapor && t.disposition == TrialDisposition::Distinct {
                    set_distance(t, -7.372e-13, 2.66e-14, 4.078e-12);
                }
            }
        }
    }));
    let t = launch(&mut PounceBackend, &c, &pin, 1, &request(), out);
    positive_step(&t);
    assert_eq!(t.monitor.minima[0].1.distance, -7.372e-13);
}
#[test]
fn physical_descent_and_unresolved_slope_refuse() {
    for (offset, expect_witness) in [(1e-11, false), (1e-6, true)] {
        let t = ll(offset, 1);
        assert_eq!(t.path.states.len(), 1);
        assert_eq!(
            t.path.failure,
            Some(refused("initial stationary distance not positive"))
        );
        if expect_witness {
            assert!(t.monitor.scans[0].report.witnesses().next().is_some());
        }
    }
    let t = ll(0., 2);
    assert_eq!(
        t.path.failure,
        Some(DeclaredError::InvalidInput(
            "unresolved removed-phase slope".into()
        ))
    );
    assert!(t.monitor.scans.is_empty() && t.monitor.removed.is_none());
}

#[test]
fn only_the_removed_phase_at_launch_can_be_undecided() {
    let (_, pin) = a1();
    let t = ll(1e-12, 1);
    let parent = &t.path.states[0];
    let trial = &t.monitor.scans[0].report.trials[3];
    let o = request();
    let update = |id, incident: bool, trials: Vec<StabilityTrial>| {
        let mut monitor = MonitorEvidence::default();
        monitor.removed = incident.then(|| Removed::new(&pin, 1));
        monitor.control = Some(Box::new(move |_, _, r| r.trials = trials.clone()));
        let mut run = Run {
            b: &mut PounceBackend,
            w: &mut DriverLimits::default(),
            o: &o.arc,
            out: Default::default(),
        };
        monitor
            .update(&mut run, o.monitor.as_ref().unwrap(), id, parent, &[], true)
            .map(|_| ())
    };
    let refusal = Err(DeclaredError::InvalidInput(
        "unresolved descent witness".into(),
    ));
    assert_eq!(update(Accepted(0), true, vec![trial.clone()]), Ok(()));
    for (id, incident) in [
        (Accepted(0), false),
        (Accepted(1), true),
        (Auxiliary(0), true),
    ] {
        assert_eq!(update(id, incident, vec![trial.clone()]), refusal);
    }
    let mut at_edge = trial.clone();
    let error = trial.quantities["tpd_error_estimate_over_rt"]
        + trial.quantities["plane_value_error_estimate_over_rt"];
    at_edge.quantities.insert("tpd_over_rt".into(), -error);
    assert_eq!(update(Accepted(0), true, vec![at_edge]), Ok(()));
    let changes: [fn(&mut StabilityTrial); 7] = [
        |t| t.resolved_descent = true,
        |t| {
            t.split_checks[0].insert("admitted".into(), 0.);
        },
        |t| t.split_checks.clear(),
        |t| t.evidence = "negative_plane_without_positive_donor".into(),
        |t| t.composition[0] += 2e-6,
        |t| *t.quantities.get_mut("molar_density_mol_m3").unwrap() *= 1. + 2e-6,
        |t| t.phase.kind = Liquid,
    ];
    for change in changes {
        let mut bad = trial.clone();
        change(&mut bad);
        assert_eq!(update(Accepted(0), true, vec![trial.clone(), bad]), refusal);
    }
    for optimizer in [false, true] {
        let mut bad = trial.clone();
        if optimizer {
            bad.quantities.insert("optimizer_success".into(), 0.);
        } else {
            bad.evidence = "unresolved".into();
        }
        assert_eq!(
            update(Accepted(0), true, vec![bad]),
            Err(refused("unresolved full trial"))
        );
    }
}
