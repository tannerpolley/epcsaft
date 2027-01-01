use epcsaft_eq::{driver::*, layout::Coordinate::*, nlp::PounceBackend, problem::PhaseKind::*, *};
#[allow(dead_code)]
#[path = "common/diagrams.rs"]
mod diagrams;
use diagrams::*;
#[test]
fn packet7() {
    let Some(m) = try_packet(false) else { return };
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    let s = DiagramSeed {
        temperature: 364.2,
        pressure: 98e3,
        phases: vec![
            phase(Liquid, 0.65, 23000.),
            phase(Liquid, 0.975, 49000.),
            phase(Vapor, 0.73, 33.),
        ],
    };
    let fixed = FixedSection::Temperature(s.temperature);
    let r = three_phase_point(b, &m, &s, fixed, 1e-5, w).unwrap();
    assert!(r.success, "{:?} {:?}", r.failure, r.raw_residuals);
    let point = DiagramSeed::from_result(&r).unwrap();
    assert_eq!((point.pressure * 100.).round(), 9821414.);
    for (p, x) in point.phases.iter().zip([647669., 975294., 732028.]) {
        assert_eq!((p.composition[0] * 1e6).round(), x)
    }
    let h = azeotrope_point(b, &m, &s, fixed, w).unwrap();
    assert!(h.success, "{:?} {:?}", h.failure, h.raw_residuals);
    let q = DiagramSeed::from_result(&h).unwrap();
    same(q.pressure, point.pressure);
    for (a, b) in q.phases.iter().zip(&point.phases) {
        same(a.composition[0], b.composition[0]);
    }
}
#[test]
fn a1() {
    let m = gross(&[0, 1]);
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    for (t, p, fixed) in [
        (343.15, 73000., FixedSection::Temperature(343.15)),
        (351., 101325., FixedSection::Pressure(101325.)),
    ] {
        let s = DiagramSeed {
            temperature: t,
            pressure: p,
            phases: vec![phase(Liquid, 0.8, 20000.), phase(Vapor, 0.8, 30.)],
        };
        let r = azeotrope_point(b, &m, &s, fixed, w).unwrap();
        assert!(r.success, "{:?} {:?}", r.failure, r.raw_residuals);
        let a = DiagramSeed::from_result(&r).unwrap();
        // Independent ordinary bubble solve on the emitted composition.
        let mut inputs = gibbs::inputs(&m, a.phases[0].composition.clone());
        inputs.specification.temperature = Intensive::Fixed(a.temperature);
        inputs.specification.pressure = Intensive::Free(Some(p));
        let mut vapor = gibbs::phase(Vapor, Pinned(0.), &[0, 1]);
        vapor.composition_guess = vec![0.8, 0.2];
        let c = gibbs::compile(
            &m,
            DeclaredTopology::new(gibbs::phase(Liquid, Free, &[0, 1]), vec![vapor]).unwrap(),
            inputs,
        );
        let bubble = solve_compiled(&c).unwrap();
        assert!(bubble.success);
        let q = DiagramSeed::from_result(&bubble).unwrap();
        same(q.pressure, a.pressure);
        same(q.phases[1].composition[0], a.phases[0].composition[0]);
        same(a.phases[0].composition[0], a.phases[1].composition[0]);
        let mut out = SegmentResult::default();
        azeotrope_line(
            b,
            &m,
            &a,
            &opts(Temperature, a.temperature + 1.),
            w,
            &mut out,
        )
        .unwrap();
        for r in &out.path.states {
            let at = DiagramSeed::from_result(r).unwrap();
            let check =
                azeotrope_point(b, &m, &at, FixedSection::Temperature(at.temperature), w).unwrap();
            assert!(check.success, "{:?}", check.failure);
            let q = DiagramSeed::from_result(&check).unwrap();
            same(at.pressure, q.pressure);
            same(at.phases[0].composition[0], q.phases[1].composition[0]);
        }
        assert!(
            out.path.success(),
            "{:?} {:?}",
            out.path.stop,
            out.path.failure
        );
    }
}
#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;
use AmountKind::{Free, Pinned};
use epcsaft_eq::{compile::*, declared::*};
use epcsaft_props::HelmholtzModel;
fn flash(
    m: &HelmholtzModel,
    t: f64,
    p: f64,
    z: Vec<f64>,
    phases: Vec<(PhaseKind, Vec<f64>)>,
) -> EquilibriumResult {
    let mut a = gibbs::inputs(m, z);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(p);
    let mut ps = phases
        .into_iter()
        .enumerate()
        .map(|(i, (kind, composition_guess))| PhaseSpec {
            name: format!("p{i}"),
            kind,
            composition_guess,
            amount: Free,
            packing_guess: None,
            support: (0..m.parameters().component_count()).collect(),
        })
        .collect::<Vec<_>>();
    let c = gibbs::compile(m, DeclaredTopology::new(ps.remove(0), ps).unwrap(), a);
    let r = solve_compiled(&c).unwrap();
    assert!(r.success, "{:?} {:?}", r.failure, r.raw_residuals);
    r
}
#[test]
fn ternary() {
    let Some(m) = try_packet(true) else { return };
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    let l1 = (Liquid, vec![0.98, 0.01, 0.01]);
    let l2 = (Liquid, vec![0.5, 0.03, 0.47]);
    let v = (Vapor, vec![0.713829, 0.039282, 0.246889]);
    for (t, phases) in [
        (364., vec![l1.clone(), l2.clone()]),
        (364.2, vec![l1.clone(), l2, v.clone()]),
        (365., vec![l1, v]),
    ] {
        let r = flash(&m, t, 1e5, vec![0.8, 0.02, 0.18], phases);
        let seed = DiagramSeed::from_result(&r).unwrap();
        let fixed = FixedSection::Both(t, 1e5);
        if t == 364.2 {
            let tri = three_phase_point(b, &m, &seed, fixed, 1e-5, w).unwrap();
            assert!(tri.success, "{:?}", tri.failure);
            let at = tri.state.as_ref().unwrap();
            for (i, x) in [0.8, 0.02, 0.18].iter().enumerate() {
                let mut z = 0.;
                for (q, f) in at.phases.iter().zip(&r.state.as_ref().unwrap().phases) {
                    assert!(f.amount > 0.);
                    same(q.composition[i], f.composition[i]);
                    z += q.composition[i] * f.amount;
                }
                same(z, *x);
            }
            let mut out = SegmentResult::default();
            three_phase_line(
                b,
                &m,
                &seed,
                FixedSection::Pressure(1e5),
                &opts(Temperature, t + 0.01),
                w,
                &mut out,
            )
            .unwrap();
            assert!(
                out.path.success(),
                "{:?} {:?}",
                out.path.stop,
                out.path.failure
            );
            for state in &out.path.states {
                let s = DiagramSeed::from_result(state).unwrap();
                let g =
                    three_phase_point(b, &m, &s, FixedSection::Both(s.temperature, 1e5), 1e-5, w)
                        .unwrap();
                assert!(g.success);
                for (p, q) in g.state.unwrap().phases.iter().zip(s.phases) {
                    for (x, y) in p.composition.iter().zip(q.composition) {
                        same(*x, y)
                    }
                }
            }
        } else {
            let c = coexistence_cell(&m, &seed, fixed, 1e-5, Some(Lever(1))).unwrap();
            let s = StartPoint::coordinates(cold_start(&c).unwrap());
            let mut trace = epcsaft_eq::continuation::ContinuationResult::default();
            epcsaft_eq::continuation::trace_arclength_into(
                b,
                &c,
                &s,
                &opts(Lever(1), 0.0001).arc,
                w,
                &mut trace,
            )
            .unwrap();
            assert!(trace.success(), "{:?} {:?}", trace.stop, trace.failure);
            for r in trace.states {
                let tie = DiagramSeed::from_result(&r).unwrap();
                let z = tie.phases[0]
                    .composition
                    .iter()
                    .zip(&tie.phases[1].composition)
                    .map(|(a, b)| (a + b) / 2.)
                    .collect();
                let g = flash(
                    &m,
                    t,
                    1e5,
                    z,
                    tie.phases
                        .iter()
                        .map(|p| (p.kind, p.composition.clone()))
                        .collect(),
                );
                for (f, p) in g.state.unwrap().phases.iter().zip(&tie.phases) {
                    for (x, y) in f.composition.iter().zip(&p.composition) {
                        same(*x, *y)
                    }
                }
            }
        }
    }
}
#[test]
fn binary_builders() {
    let m = gross(&[0, 1]);
    let ethanol = gross(&[0]);
    let water = gross(&[1]);
    let b = &mut PounceBackend;
    for (t, p, fixed) in [
        (343.15, 73378., FixedSection::Temperature(343.15)),
        (351.21, 101325., FixedSection::Pressure(101325.)),
    ] {
        let mut line = opts(Lever(0), 0.01);
        line.arc.target = None;
        line.arc.options.max_steps = 6;
        let s = DiagramSeed {
            temperature: t,
            pressure: p,
            phases: vec![phase(Liquid, 0.79, 18800.), phase(Vapor, 0.79, 30.)],
        };
        let o = DiagramOptions {
            line,
            feeds: vec![],
            seeds: vec![s],
            discovery: Default::default(),
            max_searches: 1,
            max_branches: 4,
        };
        let mut out = PhaseDiagram::default();
        binary_phase_diagram(
            b,
            &m,
            [&ethanol, &water],
            fixed,
            &o,
            &mut DriverLimits::default(),
            &mut out,
        )
        .unwrap();
        assert_eq!(out.pure.len(), 2);
        assert!(out.pure.iter().all(|(_, r, _)| r.is_ok()));
        assert_eq!(out.searches.len(), 1);
        let branch = &out.branches[0].trace;
        assert!(branch.path.states.len() > 1, "{:?}", branch.path.failure);
        assert_eq!(
            out.exhausted,
            Some(epcsaft_eq::continuation::ArcLimit::Steps)
        );
        for r in &branch.path.states {
            let seed = DiagramSeed::from_result(r).unwrap();
            let mut a = gibbs::inputs(&m, seed.phases[0].composition.clone());
            a.specification = match fixed {
                FixedSection::Temperature(t) => Specification {
                    temperature: Intensive::Fixed(t),
                    pressure: Intensive::Free(Some(seed.pressure)),
                    targets: vec![],
                },
                _ => Specification {
                    temperature: Intensive::Free(Some(seed.temperature)),
                    pressure: Intensive::Fixed(p),
                    targets: vec![],
                },
            };
            let mut v = gibbs::phase(Vapor, Pinned(0.), &[0, 1]);
            v.composition_guess = seed.phases[1].composition.clone();
            let c = gibbs::compile(
                &m,
                DeclaredTopology::new(gibbs::phase(Liquid, Free, &[0, 1]), vec![v]).unwrap(),
                a,
            );
            let q = solve_compiled(&c).unwrap();
            assert!(q.success, "{:?}", q.failure);
            let point = DiagramSeed::from_result(&q).unwrap();
            same(point.pressure, seed.pressure);
            same(point.temperature, seed.temperature);
            for (p, q) in point.phases.iter().zip(&seed.phases) {
                same(p.composition[0], q.composition[0]);
                same(p.density, q.density);
            }
        }
    }
}
#[test]
fn plait() {
    let Some(m) = try_packet(true) else { return };
    let s = CriticalSeed {
        state: DiagramSeed {
            temperature: 364.,
            pressure: 1e5,
            phases: vec![PhaseSeed {
                kind: Liquid,
                composition: vec![0.82, 0.076, 0.104],
                density: 31500.,
            }],
        },
        mode: vec![],
    };
    let r = critical_section(
        &mut PounceBackend,
        &m,
        &s,
        FixedSection::Both(364., 1e5),
        1e-5,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(
        r.success,
        "{:?}",
        r.failure
            .as_ref()
            .map(|e| format!("{e:?}").chars().take(240).collect::<String>())
    );
    assert!(matches!(r.null_mode,Some(NullMode::Critical(ref c)) if c.accepted()));
}

#[test]
fn invariant_and_metastable_extension() {
    use epcsaft_eq::{
        continuation::*,
        stability::{StabilityOptions, stability_test},
    };
    let Some(m) = try_packet(false) else { return };
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    let mut a = gibbs::inputs(&m, vec![0.8, 0.2]);
    a.specification.temperature = Intensive::Fixed(364.2);
    a.specification.pressure = Intensive::Free(Some(98200.));
    let p = |name: &str, kind, x, amount| {
        let mut f = gibbs::phase(kind, amount, &[0, 1]);
        f.name = name.into();
        f.composition_guess = vec![x, 1. - x];
        f
    };
    let c = gibbs::compile(
        &m,
        DeclaredTopology::new(
            p("L1", Liquid, 0.65, Free),
            vec![
                p("L2", Liquid, 0.975, Free),
                p("V", Vapor, 0.73, Pinned(0.1)),
            ],
        )
        .unwrap(),
        a,
    );
    let r = solve_compiled(&c).unwrap();
    assert!(r.success, "{:?}", r.failure);
    let s = DiagramSeed::from_result(&r).unwrap();
    let point = three_phase_point(b, &m, &s, FixedSection::Temperature(364.2), 1e-5, w).unwrap();
    let triple = DiagramSeed::from_result(&point).unwrap();
    same(s.pressure, triple.pressure);
    for (f, q) in s.phases.iter().zip(&triple.phases) {
        same(f.composition[0], q.composition[0]);
        same(f.density, q.density);
    }
    let j = c.layout().primal_size();
    let n = c.layout().unknown_count() + 1;
    let mut eq = Section {
        normal: vec![0.; n],
        origin: vec![0.; n],
    };
    eq.normal[j] = 1.;
    eq.origin[j] = 0.1;
    let path = c.path_cell(vec![], &[Amount(2)], vec![], eq).unwrap();
    let mut arc = opts(Pressure, 100000.).arc;
    arc.target = None;
    arc.options.max_steps = 3;
    let mut out = ContinuationResult::default();
    trace_arclength_into(
        b,
        &path,
        &path_start(&path, &c, r.coordinates()).unwrap(),
        &arc,
        w,
        &mut out,
    )
    .unwrap();
    assert!(out.states.len() > 1, "{:?}", out.failure);
    for state in &out.states {
        let at = state.state.as_ref().unwrap();
        same(at.pressure, s.pressure);
        assert!(state.redistribution.is_some());
        for (i, z) in [0.8, 0.2].iter().enumerate() {
            let sum = at
                .phases
                .iter()
                .map(|f| f.composition[i] * f.amount)
                .sum::<f64>();
            assert!((sum - z).abs() < 1e-12);
        }
    }
    assert_ne!(
        out.states[0].coordinates()[j],
        out.states[1].coordinates()[j]
    );
    let mut pair = s.clone();
    pair.phases.remove(1);
    let cell = coexistence_cell(
        &m,
        &pair,
        FixedSection::Temperature(364.2),
        1e-5,
        Some(Lever(0)),
    )
    .unwrap();
    let mut extension = ContinuationResult::default();
    trace_arclength_into(
        b,
        &cell,
        &StartPoint::coordinates(cold_start(&cell).unwrap()),
        &opts(Lever(0), 0.01).arc,
        w,
        &mut extension,
    )
    .unwrap();
    assert!(extension.success(), "{:?}", extension.failure);
    assert!(extension.arc.log.iter().all(|a| a.trials == 0));
    let last = extension.states.last().unwrap();
    let report = stability_test(b, &last.compiled, last, &StabilityOptions::default(), w).unwrap();
    assert!(
        report
            .trials
            .iter()
            .any(|t| t.quantities.get("tpd_over_rt").is_some_and(|v| *v
                < -t.quantities["tpd_error_estimate_over_rt"]
                    - t.quantities["plane_value_error_estimate_over_rt"]))
    );
}
#[test]
fn triangle_launches_positive_removed_phase_distance() {
    let Some(m) = try_packet(true) else { return };
    let r = flash(
        &m,
        364.2,
        1e5,
        vec![0.8, 0.02, 0.18],
        vec![
            (Liquid, vec![0.98, 0.01, 0.01]),
            (Liquid, vec![0.5, 0.03, 0.47]),
            (Vapor, vec![0.713829, 0.039282, 0.246889]),
        ],
    );
    let mut line = opts(Lever(1), 0.0001);
    line.arc.target = None;
    line.arc.options.max_steps = 2;
    let o = DiagramOptions {
        line,
        seeds: vec![DiagramSeed::from_result(&r).unwrap()],
        feeds: vec![],
        discovery: Default::default(),
        max_searches: 3,
        max_branches: 3,
    };
    let mut out = PhaseDiagram::default();
    ternary_phase_diagram(
        &mut PounceBackend,
        &m,
        364.2,
        1e5,
        &o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    assert_eq!(out.searches.len(), 3);
    assert!(out.points[0].result.as_ref().unwrap().success);
    let pair = &out.branches[0];
    assert!(
        pair.trace.incident_slope.is_some_and(|(v, e)| v > e),
        "{:?} {:?}",
        pair.trace.path.failure,
        out.failures
    );
    assert!(
        pair.trace.path.states.len() > 1,
        "{:?}",
        pair.trace.path.failure
    );
    let at = pair.trace.path.states.last().unwrap();
    let status = epcsaft_eq::stability::stability_test(
        &mut PounceBackend,
        &at.compiled,
        at,
        &Default::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(status.trials.iter().any(|t| t.phase.kind == Liquid
        && t.quantities.get("tpd_over_rt").is_some_and(|v| *v
            > t.quantities["tpd_error_estimate_over_rt"]
                + t.quantities["plane_value_error_estimate_over_rt"])));
}

fn weighted_split(r: &EquilibriumResult) {
    let [a, b, v] = r.state.as_ref().unwrap().phases.as_slice() else {
        panic!()
    };
    assert!(a.amount > 0. && b.amount > 0. && v.amount == 0.);
    for i in 0..2 {
        same(
            v.composition[i],
            (a.amount * a.composition[i] + b.amount * b.composition[i]) / (a.amount + b.amount),
        );
    }
}

#[test]
fn monitored_binary_invariant() {
    use epcsaft_eq::characteristic::ContinuationStop;
    let Some((binary, pure)) = try_binary_with_pure() else {
        return;
    };
    let mut o = diagram_options(true);
    o.seeds.push(packet_triple());
    o.line.arc.pressure = [50_000., 110_000.];
    let mut out = PhaseDiagram::default();
    binary_phase_diagram(
        &mut PounceBackend,
        &binary,
        pure.each_ref(),
        FixedSection::Temperature(364.2),
        &o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    assert_eq!(out.exhausted, None);
    assert!(out.pure.len() == 2 && out.pure.iter().all(|(_, r, _)| r.is_ok()));
    let point = |kind| {
        out.points
            .iter()
            .find(|p| p.kind == kind)
            .unwrap()
            .result
            .as_ref()
            .unwrap()
    };
    let invariant = point(SpecialPoint::ThreePhase);
    let h = point(SpecialPoint::Heteroazeotrope);
    assert!(invariant.success && h.success);
    weighted_split(h);
    same(
        invariant.state.as_ref().unwrap().pressure,
        h.state.as_ref().unwrap().pressure,
    );
    for i in 0..3 {
        let b = out
            .branches
            .iter()
            .find(|b| b.incident == Some((0, i)))
            .unwrap();
        assert!(b.trace.incident_slope.is_some_and(|(s, e)| s > e));
        assert_eq!(
            b.trace.path.stop,
            ContinuationStop::LeftDomain,
            "{i} {:?}",
            b.trace.path.failure
        );
        assert!(b.trace.path.states.len() > 1 && b.trace.status.is_none());
        assert!(b.trace.monitor.minima.iter().any(|(record, m)| matches!(
            record,
            epcsaft_eq::continuation::Record::Accepted(1)
        ) && m.distance > m.error));
    }
}

#[test]
fn vanishing_heterogeneous_split() {
    // Packet-7 section just below the crossing y_water = x_alpha.
    // Locate both liquid compositions independently of the split cell.
    let t = 391.17779487371445;
    let seed = DiagramSeed {
        temperature: t,
        pressure: 249722.,
        phases: vec![
            phase(Liquid, 0.73861, 24907.),
            phase(Liquid, 0.95521, 44383.),
            phase(Vapor, 0.73861, 79.32),
        ],
    };
    let Some(m) = try_packet(false) else { return };
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    let fixed = FixedSection::Temperature(t);
    let r = three_phase_point(b, &m, &seed, fixed, 1e-5, w).unwrap();
    assert!(r.success);
    let s = DiagramSeed::from_result(&r).unwrap();
    assert!((s.phases[2].composition[0] - s.phases[0].composition[0]).abs() < 1e-10);
    let h = azeotrope_point(b, &m, &s, fixed, w).unwrap();
    assert!(
        !h.success && format!("{:?}", h.failure).contains("unresolved heteroazeotrope split"),
        "{:?}",
        h.failure
    );
}

#[test]
fn lifted_edges_and_plait() {
    let Some(m) = try_packet(true) else { return };
    for t in [364., 364.2, 365.] {
        let mut o = diagram_options(false);
        o.line.arc.initial_axis = Lever(1);
        if t == 364. {
            o.feeds.push(vec![0.80, 0.02, 0.18]);
        }
        let mut out = PhaseDiagram::default();
        ternary_phase_diagram(
            &mut PounceBackend,
            &m,
            t,
            1e5,
            &o,
            &mut DriverLimits::default(),
            &mut out,
        )
        .unwrap();
        assert!(out.failures.is_empty(), "{:?}", out.failures);
        let edge = out
            .branches
            .iter()
            .find(|b| b.seed.phases[0].composition[0] == o.line.floor && b.sign > 0.)
            .unwrap();
        assert!(
            edge.trace.path.states.len() > 1,
            "{t} {:?}",
            edge.trace.path.failure
        );
        let x =
            |i: usize| edge.trace.path.states[i].state.as_ref().unwrap().phases[0].composition[0];
        same(x(0), o.line.floor);
        assert!(x(1) > x(0));
        if t == 364. {
            let p = out
                .points
                .iter()
                .find(|p| p.kind == SpecialPoint::Plait)
                .unwrap()
                .result
                .as_ref()
                .unwrap();
            assert!(
                p.success && matches!(&p.null_mode,Some(NullMode::Critical(c)) if c.accepted())
            );
            let a = p.state.as_ref().unwrap();
            same(a.temperature, t);
            same(a.pressure, 1e5);
        }
    }
}

#[test]
fn azeotrope_duplicates_and_nested_budget() {
    use epcsaft_eq::continuation::ArcLimit;
    let m = gross(&[0, 1]);
    let pure = [&gross(&[0]), &gross(&[1])];
    let fixed = FixedSection::Temperature(343.15);
    let s = DiagramSeed {
        temperature: 343.15,
        pressure: 73378.,
        phases: vec![phase(Liquid, 0.8, 18800.), phase(Vapor, 0.8, 30.)],
    };
    let mut o = diagram_options(false);
    o.seeds = vec![s.clone(), s.clone()];
    o.line.arc.target = Some((Lever(0), -0.025));
    let build = |w: &mut DriverLimits| {
        let mut out = PhaseDiagram::default();
        binary_phase_diagram(&mut PounceBackend, &m, pure, fixed, &o, w, &mut out).unwrap();
        out
    };
    let out = build(&mut DriverLimits::default());
    assert!(
        out.branches
            .iter()
            .all(|b| b.trace.path.critical_points.is_empty())
    );
    assert_eq!(out.branches[2].duplicate_of, Some(0));
    assert_eq!(out.branches[3].duplicate_of, Some(1));
    let a = out
        .points
        .iter()
        .find(|p| p.kind == SpecialPoint::Azeotrope)
        .unwrap()
        .result
        .as_ref()
        .unwrap();
    let direct = azeotrope_point(
        &mut PounceBackend,
        &m,
        &s,
        fixed,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(a.success && direct.success);
    let a = DiagramSeed::from_result(a).unwrap();
    let q = DiagramSeed::from_result(&direct).unwrap();
    same(a.pressure, q.pressure);
    same(a.phases[0].composition[0], q.phases[1].composition[0]);

    let mut w = DriverLimits::default();
    let prefix = out
        .pure
        .iter()
        .map(|(_, _, work)| work.attempts)
        .sum::<usize>()
        + out.searches[0].work.attempts;
    w.remaining.attempts = prefix + out.branches[0].work.attempts - 1;
    let cut = build(&mut w);
    let cause = Some(ArcLimit::Driver(WorkLimit::Attempts));
    assert_eq!(cut.exhausted, cause);
    assert_eq!(cut.branches.len(), 1);
    let short = &cut.branches[0].trace.path;
    let full = &out.branches[0].trace.path;
    assert_eq!(short.arc.exhausted, cause);
    assert!(!short.states.is_empty() && short.states.len() < full.states.len());
    for (u, v) in short.states.iter().zip(&full.states) {
        assert_eq!(u.coordinates(), v.coordinates());
    }
}

fn assert_stop_evidence(path: &continuation::ContinuationResult) {
    use characteristic::ContinuationStop::*;
    use continuation::{ArcLimit, Record};

    let lost = matches!(path.arc.lost_minimum, Some(Record::Rejected(i))
        if path.rejected[i].unstable);
    assert_eq!(path.stop == BranchLost, lost, "{:?}", path.stop);
    if path.stop != BranchLost {
        assert!(!path.rejected.iter().any(|r| r.unstable));
        assert!(path.failure.is_some());
        assert!(
            matches!(path.stop, StepTooSmall | PhasesCoalesced)
                || (path.stop == BudgetExhausted && path.arc.exhausted == Some(ArcLimit::Retries))
        );
    }
}

// A liquid/vapor pair on the 220 K methane/ethane section.
fn solved_pair(m: &HelmholtzModel) -> EquilibriumResult {
    let seed = DiagramSeed {
        temperature: 220.,
        pressure: 6203607.079953076,
        phases: vec![
            phase(Liquid, 0.8389362573425763, 10298.344529973025),
            phase(Vapor, 0.8402532852758542, 10210.422370585057),
        ],
    };
    let c = coexistence_cell(
        m,
        &seed,
        FixedSection::Temperature(220.),
        1e-5,
        Some(Lever(0)),
    )
    .unwrap();
    let r = continue_compiled(
        &c,
        &StartPoint::coordinates(cold_start(&c).unwrap()),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(r.success, "{:?}", r.failure);
    r
}

#[test]
fn diagram_seed_normalizes_only_the_physical_compositions() {
    let m = gibbs::model(&[0, 0]);
    let mut r = solved_pair(&m);
    let mut y = r.coordinates().to_vec();
    let target = 1. + 5e-11;
    for f in r.compiled.layout().phases() {
        let x = &mut y[f.composition.clone()];
        let shift = (target / x.iter().map(|v| v.exp()).sum::<f64>()).ln();
        for v in x {
            *v += shift;
        }
    }
    r.state = Some(rows::prepare_point(&r.compiled, &y, Default::default()).unwrap());
    let before = r.warm_start();
    let seed = DiagramSeed::from_result(&r).unwrap();
    let mut unnormalized = seed.clone();
    for (i, f) in r.state.as_ref().unwrap().phases.iter().enumerate() {
        let sum = f.composition.iter().sum::<f64>();
        assert!((sum - target).abs() <= f64::EPSILON);
        let p = &seed.phases[i];
        assert_eq!(p.density, sum / f.volume);
        assert!((p.composition.iter().sum::<f64>() - 1.).abs() <= f64::EPSILON);
        for (x, y) in f.composition.iter().zip(&p.composition) {
            assert_eq!(*y, x / sum);
        }
        unnormalized.phases[i]
            .composition
            .clone_from(&f.composition);
    }
    assert_eq!(before.coordinates, r.coordinates());
    assert_eq!(before.warm, r.warm_start().warm);
    let cell = |s| coexistence_cell(&m, s, FixedSection::Temperature(220.), 1e-5, Some(Lever(0)));
    cell(&seed).unwrap();
    assert_eq!(
        cell(&unnormalized).err(),
        Some(problem::DeclaredError::InvalidInput(
            "invalid seed composition".into()
        ))
    );
}

#[test]
fn branch_lost_near_plait() {
    use epcsaft_eq::characteristic::ContinuationStop;
    let hc = gibbs::model(&[0; 3]);
    for (m, t, p) in [(try_packet(true), 300., 1e5), (Some(hc), 250., 8e6)] {
        let Some(m) = m else { continue };
        let mut o = diagram_options(false);
        o.line.arc.initial_axis = Lever(1);
        if t == 250. {
            o.seeds.push(DiagramSeed {
                temperature: t,
                pressure: p,
                phases: vec![
                    PhaseSeed {
                        kind: Liquid,
                        composition: vec![0.64697, 0.00001, 0.35302],
                        density: 14056.,
                    },
                    PhaseSeed {
                        kind: Vapor,
                        composition: vec![0.89708, 0.00001, 0.10291],
                        density: 6895.,
                    },
                ],
            });
        }
        let mut out = PhaseDiagram::default();
        ternary_phase_diagram(
            &mut PounceBackend,
            &m,
            t,
            p,
            &o,
            &mut DriverLimits::default(),
            &mut out,
        )
        .unwrap();
        let point = out
            .points
            .iter()
            .find(|a| a.kind == SpecialPoint::Plait)
            .unwrap();
        let branch = out
            .branches
            .iter()
            .find(|b| {
                b.trace.path.states.last().is_some_and(|r| {
                    DiagramSeed::from_result(r).unwrap().phases[0].composition
                        == point.seed.phases[0].composition
                })
            })
            .unwrap();
        if t == 250. {
            assert_eq!(branch.trace.path.stop, ContinuationStop::BranchLost);
        }
        assert_stop_evidence(&branch.trace.path);
        let r = point.result.as_ref().unwrap();
        assert!(r.success && matches!(&r.null_mode,Some(NullMode::Critical(c)) if c.accepted()));
        let state = r.state.as_ref().unwrap();
        same(state.temperature, t);
        same(state.pressure, p);
    }
}

#[test]
fn monitored_packet_ties_retain_fixed_tp_prefix() {
    use continuation::ArcLimit;
    let Some(m) = try_packet(true) else { return };
    // Keep the metastable liquid-only extensions above 0.025 ethanol
    // out of the 364 K stable tie comparison.
    for (t, x) in [(364., 0.02), (364.2, 0.009)] {
        let [off, on] = [false, true].map(|monitored| {
            let mut o = diagram_options(monitored);
            o.feeds.push(vec![0.8, x, 0.2 - x]);
            o.line.arc.initial_axis = Lever(1);
            o.line.arc.temperature = [80., 800.];
            o.line.arc.maximum_step = 0.05;
            o.line.arc.options.max_steps = 6;
            let mut out = PhaseDiagram::default();
            ternary_phase_diagram(
                &mut PounceBackend,
                &m,
                t,
                1e5,
                &o,
                &mut DriverLimits::default(),
                &mut out,
            )
            .unwrap();
            assert_eq!(out.exhausted, Some(ArcLimit::Steps));
            assert!(out.failures.is_empty());
            out
        });
        let a = &off.branches[0].trace;
        let b = &on.branches[0].trace;
        assert!(a.monitor.scans.is_empty() && !b.monitor.scans.is_empty());
        assert_eq!(a.path.states.len(), b.path.states.len());
        assert!(b.path.states.len() > 1 && b.status.is_none());
        for (r, s) in a.path.states.iter().zip(&b.path.states) {
            let tie = DiagramSeed::from_result(s).unwrap();
            same(tie.temperature, t);
            same(tie.pressure, 1e5);
            let other = DiagramSeed::from_result(r).unwrap();
            for i in 0..3 {
                let midpoint = |d: &DiagramSeed| {
                    (d.phases[0].composition[i] + d.phases[1].composition[i]) / 2.
                };
                same(midpoint(&tie), midpoint(&other));
            }
        }
    }
}

fn section(
    m: &HelmholtzModel,
    pure: [&HelmholtzModel; 2],
    t: f64,
    step: f64,
    monitor: bool,
) -> PhaseDiagram {
    let mut o = diagram_options(monitor);
    o.max_branches = 2;
    o.max_searches = 1;
    o.line.arc.options.max_steps = 500;
    o.line.arc.temperature = [80., 800.];
    o.line.arc.maximum_step = step;
    let mut out = PhaseDiagram::default();
    binary_phase_diagram(
        &mut PounceBackend,
        m,
        pure,
        FixedSection::Temperature(t),
        &o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    out
}

fn a1_spectrum(m: &HelmholtzModel, f: &PhaseSeed) -> spinodal::HelmholtzSpectrum {
    let x = &f.composition;
    let h = m
        .evaluate(
            343.15,
            1. / f.density,
            x,
            epcsaft_props::DerivativeOrder::IsothermalPhaseHessian,
        )
        .unwrap();
    spinodal::HelmholtzSpectrum::from_hessian(
        &h,
        x,
        x,
        None,
        math::JacobiControls {
            tolerance: f64::EPSILON,
            max_sweeps: 100,
        },
    )
    .unwrap()
}

#[test]
fn unseeded_a1_gap_requires_matched_appearance() {
    let m = gross(&[0, 1]);
    let pure = [&gross(&[0]), &gross(&[1])];
    let off = section(&m, pure, 343.15, 0.1, false);
    let on = section(&m, pure, 343.15, 0.1, true);
    assert!(
        off.branches.iter().all(|b| b.trace.monitor.scans.is_empty()
            && b.trace.path.arc.log.iter().all(|a| a.trials == 0))
    );
    assert!(
        !off.points
            .iter()
            .any(|p| p.kind == SpecialPoint::ThreePhase)
    );
    assert!(
        off.branches
            .iter()
            .chain(&on.branches)
            .all(|b| b.trace.path.critical_points.is_empty())
    );
    let mut gap = off
        .branches
        .iter()
        .map(|b| {
            let p = &b.trace.path;
            assert_eq!(p.stop, characteristic::ContinuationStop::BranchLost);
            assert_eq!(p.retries, 0);
            let mut unstable = p.rejected.iter().enumerate().filter(|(_, r)| r.unstable);
            let (i, r) = unstable.next().unwrap();
            assert!(unstable.next().is_none());
            assert_eq!(p.arc.lost_minimum, Some(continuation::Record::Rejected(i)));
            assert!(format!("{:?}", r.failure).contains("local phase instability"));
            assert!(DiagramSeed::from_result(r).unwrap().phases.iter().any(|f| {
                let h = a1_spectrum(&m, f);
                h.lowest_eigenvalue() < -h.band
            }));
            DiagramSeed::from_result(p.states.last().unwrap()).unwrap()
        })
        .collect::<Vec<_>>();
    gap.sort_by(|a, b| a.phases[0].composition[0].total_cmp(&b.phases[0].composition[0]));
    assert!(gap[0].phases[0].composition[0] < 0.13 && gap[1].phases[0].composition[0] > 0.24);
    // The initial metastable tie has a negative minimum but no positive
    // side. A scan of historical minima would falsely report a triple.
    let mut o = diagram_options(true);
    o.max_branches = 1;
    o.seeds.push(gap.remove(0));
    let mut unpaired = PhaseDiagram::default();
    binary_phase_diagram(
        &mut PounceBackend,
        &m,
        pure,
        FixedSection::Temperature(343.15),
        &o,
        &mut DriverLimits::default(),
        &mut unpaired,
    )
    .unwrap();
    let trace = &unpaired.branches[0].trace;
    assert_eq!(trace.status, Some(EventStatus::UnresolvedTrial));
    assert!(
        trace
            .monitor
            .minima
            .iter()
            .any(|(_, m)| m.distance < -m.error)
    );
    assert!(
        !unpaired
            .points
            .iter()
            .any(|p| p.kind == SpecialPoint::ThreePhase)
    );
    let triples: Vec<_> = on
        .points
        .iter()
        .filter(|p| p.kind == SpecialPoint::ThreePhase)
        .collect();
    assert_eq!(triples.len(), 1);
    let crossing = on
        .branches
        .iter()
        .map(|b| &b.trace)
        .find(|b| b.status == Some(EventStatus::CriticalCandidate))
        .unwrap();
    let [left, right] = crossing.path.arc.bracket.unwrap();
    let seed = &triples[0].seed;
    same(
        seed.pressure,
        crossing.path.result(left).state.as_ref().unwrap().pressure,
    );
    assert!(crossing.monitor.minima.iter().any(|(q, m)| *q == left
        && m.distance > m.error
        && crossing.monitor.minima.iter().any(|(r, n)| *r == right
            && n.lineage == m.lineage
            && n.distance < -n.error
            && seed.phases[2].composition == n.trial.composition)));
    let r = triples[0].result.as_ref().unwrap();
    assert!(r.success);
    let mut q = DiagramSeed::from_result(r).unwrap();
    let at = r.state.as_ref().unwrap();
    for f in &at.phases {
        assert!((f.composition.iter().sum::<f64>() - 1.).abs() <= 1e-12);
    }
    for (i, z) in at.feed.iter().enumerate() {
        let total = at
            .phases
            .iter()
            .map(|f| f.amount * f.composition[i])
            .sum::<f64>();
        assert!((total - z).abs() <= 1e-12);
    }
    assert_eq!(q.temperature, 343.15);
    assert_eq!(q.phases.iter().filter(|f| f.kind == Liquid).count(), 2);
    let mut fugacities: Vec<[f64; 2]> = vec![];
    for f in &q.phases {
        let state = m
            .state(
                q.temperature,
                f.density,
                &f.composition,
                false,
                Default::default(),
            )
            .unwrap();
        assert!((state.pressure / q.pressure - 1.).abs() <= 1e-10);
        let phi = state.log_fugacity_coefficient.unwrap();
        let log_f = std::array::from_fn(|i| phi[i].unwrap() + f.composition[i].ln());
        for other in &fugacities {
            assert!((0..2).all(|i| (log_f[i] - other[i]).abs() <= 1e-10));
        }
        fugacities.push(log_f);
        if f.kind == Liquid {
            assert!(a1_spectrum(&m, f).lowest_eigenvalue() > 0.);
        }
    }
    q.phases
        .sort_by(|a, b| a.composition[0].total_cmp(&b.composition[0]));
    assert!(
        q.phases
            .windows(2)
            .all(|p| p[1].composition[0] - p[0].composition[0] > 0.1)
    );
    assert_eq!((q.pressure * 1e4).round(), 682756752.);
    for (p, x) in q.phases.iter().zip([113988., 278183., 558561.]) {
        assert_eq!((p.composition[0] * 1e6).round(), x);
    }
}

#[test]
fn e1_approach_closes_on_independent_critical_line() {
    let m = gibbs::model(&[0, 0]);
    let methane = gibbs::model(&[0]);
    let mut p = methane.parameters().clone();
    p.segment_count[0] = 1.6069;
    p.sigma_constant[0] = 3.5206;
    p.dispersion_energy_over_k[0] = 191.42;
    let ethane = HelmholtzModel::new(p, vec![]).unwrap();
    let seed = CriticalSeed {
        state: DiagramSeed {
            temperature: 308.89208246848193,
            pressure: 5166853.656648522,
            phases: vec![phase(Liquid, 0.0009757023533758291, 6393.636273363455)],
        },
        mode: vec![],
    };
    for t in [220., 260.] {
        let out = section(&m, [&methane, &ethane], t, 0.22, false);
        let path = &out.branches[0].trace.path;
        assert_stop_evidence(path);
        assert!(path.arc.log.iter().any(|a|a.result==Some(continuation::Record::Critical(0)) && a.work.attempts>0));
        let [r] = path.critical_points.as_slice() else {
            panic!("missing closure at {t}")
        };
        assert!(
            r.success
                && matches!(&r.null_mode,Some(NullMode::Critical(c)) if c.accepted() && c.cubic.abs()<=1e-10)
        );
        let mut o = diagram_options(false).line;
        o.arc.temperature = [80., 800.];
        o.arc.target = Some((Temperature, t));
        let mut line = SegmentResult::default();
        critical_line(
            &mut PounceBackend,
            &m,
            &seed,
            &o,
            &mut DriverLimits::default(),
            &mut line,
        )
        .unwrap();
        assert!(line.path.success(), "{:?}", line.path.failure);
        let a = DiagramSeed::from_result(r).unwrap();
        let q = DiagramSeed::from_result(line.path.states.last().unwrap()).unwrap();
        same(a.temperature, t);
        same(a.pressure, q.pressure);
        same(a.phases[0].density, q.phases[0].density);
        same(a.phases[0].composition[0], q.phases[0].composition[0]);
    }
}

#[test]
fn e1_refined_step_keeps_critical_closure() {
    let m = gibbs::model(&[0, 0]);
    let methane = gibbs::model(&[0]);
    let mut p = methane.parameters().clone();
    p.segment_count[0] = 1.6069;
    p.sigma_constant[0] = 3.5206;
    p.dispersion_energy_over_k[0] = 191.42;
    let ethane = HelmholtzModel::new(p, vec![]).unwrap();
    let seed = CriticalSeed {
        state: DiagramSeed {
            temperature: 308.89208246848193,
            pressure: 5166853.656648522,
            phases: vec![phase(Liquid, 0.0009757023533758291, 6393.636273363455)],
        },
        mode: vec![],
    };
    let t = 260.;
    let mut o = diagram_options(false).line;
    o.arc.temperature = [80., 800.];
    o.arc.target = Some((Temperature, t));
    let mut line = SegmentResult::default();
    critical_line(
        &mut PounceBackend,
        &m,
        &seed,
        &o,
        &mut DriverLimits::default(),
        &mut line,
    )
    .unwrap();
    assert!(line.path.success(), "{:?}", line.path.failure);
    let q = DiagramSeed::from_result(line.path.states.last().unwrap()).unwrap();
    let out = section(&m, [&methane, &ethane], t, 0.05, false);
    let path = &out.branches[0].trace.path;
    let [r] = path.critical_points.as_slice() else {
        panic!("expected one critical point")
    };
    assert!(r.success && matches!(&r.null_mode, Some(NullMode::Critical(c)) if c.accepted()));
    let a = DiagramSeed::from_result(r).unwrap();
    same(a.temperature, t);
    same(a.pressure, q.pressure);
    same(a.phases[0].density, q.phases[0].density);
    same(a.phases[0].composition[0], q.phases[0].composition[0]);

    let last = DiagramSeed::from_result(path.states.last().unwrap()).unwrap();
    let [l, v] = last.phases.as_slice() else {
        panic!("expected a pair")
    };
    let limit = o.arc.options.envelope_straddle;
    assert!((l.density / v.density).ln().abs() <= limit);
    assert!(
        l.composition
            .iter()
            .zip(&v.composition)
            .all(|(x, y)| (x - y).abs() <= limit)
    );
    assert!(path.states.iter().all(|s| !s.unstable));
    assert_eq!(
        path.stop == characteristic::ContinuationStop::BranchLost,
        path.arc.lost_minimum.is_some()
    );
    assert!(path.rejected.iter().enumerate().any(
        |(i, s)| s.unstable && path.arc.lost_minimum != Some(continuation::Record::Rejected(i))
    ));
}

#[test]
fn a1_stationary_minima_near_criticality() {
    use epcsaft_core::numerical_policy::{
        EQUILIBRIUM_POLISH_CORRECTION, PHASE_COINCIDENCE_DISTANCE,
    };
    use problem::TrialDisposition::{Distinct, ReturnedToParent};
    let m = gross(&[0, 1]);
    let trial = |p, x| {
        let mut input = gibbs::inputs(&m, vec![x, 1. - x]);
        input.specification.temperature = Intensive::Fixed(343.15);
        input.specification.pressure = Intensive::Fixed(p);
        let c = gibbs::compile(&m, gibbs::one(2), input);
        let sol = solve_compiled(&c).unwrap();
        assert!(sol.success, "{:?}", sol.failure);
        let path = continuation::release_intensive(&c, Temperature).unwrap();
        let start = continuation::path_start(&path, &c, sol.coordinates()).unwrap();
        let work = &mut DriverLimits::default();
        let r = driver::try_solve_compiled(&path, &start, &mut PounceBackend, work).unwrap();
        assert!(r.success, "{:?}", r.failure);
        let report =
            stability::stability_test(&mut PounceBackend, &path, &r, &Default::default(), work)
                .unwrap();
        report
            .trials
            .into_iter()
            .find(|t| t.phase.kind == Vapor && t.seed == "ideal-gas")
            .unwrap()
    };
    // Replay the ethanol-rich liquid of the approaching pair as the sole parent.
    let copy = trial(85843821.4086897, 0.18198550304262978);
    let d = &copy.present_phase_comparisons[0];
    assert!(d.composition_max_distance < PHASE_COINCIDENCE_DISTANCE.value);
    assert!(d.volume_log_distance < PHASE_COINCIDENCE_DISTANCE.value);
    assert!(
        copy.quantities["reconstructed_stationarity_residual"]
            < EQUILIBRIUM_POLISH_CORRECTION.value
    );
    assert_eq!(copy.disposition, ReturnedToParent);

    // Inside the gap a nearby minimum still gives a conserving Gibbs decrease.
    let other = trial(85.5e6, 0.179);
    assert_eq!(other.disposition, Distinct);
    assert!(
        other.present_phase_comparisons[0].composition_max_distance
            > PHASE_COINCIDENCE_DISTANCE.value
    );
    assert!(other.quantities["tpd_over_rt"] < 0. && other.resolved_descent);
}

#[test]
fn a1_incident_coverage() {
    let m = gross(&[0, 1]);
    let mut o = diagram_options(true);
    o.max_branches = 6;
    o.line.arc.maximum_step = 0.1;
    let mut out = PhaseDiagram::default();
    binary_phase_diagram(
        &mut PounceBackend,
        &m,
        [&gross(&[0]), &gross(&[1])],
        FixedSection::Temperature(343.15),
        &o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    use continuation::{
        Operation,
        Record::{Accepted, Auxiliary},
    };
    assert_eq!(out.branches.len(), 5);
    for b in &out.branches {
        let t = &b.trace;
        assert!(!t.path.states.is_empty());
        for (i, r) in t.path.states.iter().enumerate() {
            let s = DiagramSeed::from_result(r).unwrap();
            assert!(
                s.phases
                    .iter()
                    .all(|f| a1_spectrum(&m, f).lowest_eigenvalue() > 0.),
                "unstable {:?} state {i}",
                b.incident
            );
            assert!(t.monitor.scans.iter().any(|scan| scan.state == Accepted(i)));
        }
        for scan in &t.monitor.scans {
            if matches!(scan.state, Accepted(_)) {
                assert!(scan.report.completed);
                for j in scan.report.undecided() {
                    assert!(b.incident.is_some() && scan.state == Accepted(0));
                    let trial = &scan.report.trials[j];
                    let q = &trial.quantities;
                    assert!(
                        q["tpd_over_rt"].abs()
                            <= q["tpd_error_estimate_over_rt"]
                                + q["plane_value_error_estimate_over_rt"]
                    );
                    assert!(t.monitor.minima.iter().any(|(id, m)| {
                        *id == scan.state
                            && m.distance.abs() <= m.error
                            && m.trial.phase.kind == trial.phase.kind
                            && m.trial
                                .composition
                                .iter()
                                .zip(&trial.composition)
                                .all(|(a, b)| {
                                    (a - b).abs()
                                    <= epcsaft_core::numerical_policy::PHASE_COINCIDENCE_DISTANCE
                                        .value
                                })
                    }));
                }
                assert!(scan.report.witnesses().next().is_none());
            }
        }
        assert!(
            t.monitor
                .minima
                .iter()
                .all(|(id, a)| !matches!(id, Accepted(_)) || a.distance >= -a.error)
        );
    }
    // Identify the incident arms by their physical seeds, independently of queue order.
    let mut lv = out
        .branches
        .iter()
        .filter(|b| {
            matches!(b.seed.phases.as_slice(),
        [l,v] if l.kind == Liquid && v.kind == Vapor)
        })
        .collect::<Vec<_>>();
    lv.sort_by(|a, b| a.seed.phases[0].composition[0].total_cmp(&b.seed.phases[0].composition[0]));
    let [reverse, water, ethanol, initial] = lv.as_slice() else {
        panic!("expected four LV arms")
    };
    assert!(initial.incident.is_none() && initial.seed.phases[0].composition[0] > 0.99);
    assert!(reverse.incident.is_none() && reverse.seed.phases[0].composition[0] < 0.01);
    let (parent, removed) = water.incident.unwrap();
    assert_eq!(out.points[parent].kind, SpecialPoint::ThreePhase);
    let ll = out
        .branches
        .iter()
        .find(|b| matches!(b.seed.phases.as_slice(),[a,b] if a.kind==Liquid && b.kind==Liquid))
        .unwrap();
    assert!(ll.incident.is_some_and(|(i, _)| i == parent));
    assert!(ethanol.incident.is_some_and(|(i, _)| i == parent));
    assert!(water.seed.phases[0].composition[0] < ethanol.seed.phases[0].composition[0]);
    let path = &ll.trace.path;
    let mut swapped = false;
    for (i, r) in path.rejected.iter().enumerate() {
        let attempt = path
            .arc
            .log
            .iter()
            .find(|a| a.result == Some(continuation::Record::Rejected(i)))
            .unwrap();
        assert!(attempt.failure.is_some());
        assert_eq!(attempt.failure, r.failure);
        if matches!(&r.failure, Some(problem::DeclaredError::RefusedOperation { detail, .. })
            if detail.contains("swapped") && detail.contains("progress"))
        {
            assert!(r.converged && !r.success);
            swapped = true;
        }
    }
    assert!(swapped);
    // The fixed-section critical solve retains the preceding continuation stop.
    let last = path
        .arc
        .log
        .iter()
        .rfind(|a| a.operation == Operation::Step)
        .unwrap();
    if path.cause == Some(characteristic::ContinuationStop::PhasesCoalesced) {
        assert!(
            matches!(last.result, Some(continuation::Record::Rejected(i))
            if matches!(path.rejected[i].topology_event, TopologyEvent::Coalescence(..)))
        );
        assert_eq!(last.failure, path.failure);
    }
    let [r] = ll.trace.path.critical_points.as_slice() else {
        panic!("missing LL closure")
    };
    assert!(
        r.success
            && r.residual_norm <= 1e-12
            && matches!(&r.null_mode, Some(NullMode::Critical(c)) if c.accepted())
    );
    let s = DiagramSeed::from_result(r).unwrap();
    assert!((s.pressure - 85.847e6).abs() < 500.);
    assert!((s.phases[0].composition[0] - 0.181615).abs() < 5e-7);
    assert!((s.phases[0].density - 38128.1).abs() < 0.05);

    let mut scans = 0;
    let mut failures = Vec::new();
    for scan in ll
        .trace
        .monitor
        .scans
        .iter()
        .filter(|scan| scan.lineage.is_none())
    {
        let pressure = path.result(scan.state).state.as_ref().unwrap().pressure;
        if pressure > 85e6 && pressure <= s.pressure - 2000. {
            scans += 1;
            for t in &scan.report.trials {
                if !(t.disposition == problem::TrialDisposition::ReturnedToParent
                    || t.quantities["tpd_over_rt"].abs()
                        > t.quantities["tpd_error_estimate_over_rt"]
                            + t.quantities["plane_value_error_estimate_over_rt"])
                {
                    failures.push((scan.state, t.disposition));
                }
            }
        }
    }
    assert!(scans > 0);
    let mut sections = failures.iter().map(|a| a.0).collect::<Vec<_>>();
    sections.dedup();
    assert!(
        failures.is_empty(),
        "{} failing trials in {} sections across {scans} scans: {failures:?}",
        failures.len(),
        sections.len()
    );

    let t = &water.trace;
    let p = &t.path;
    assert_eq!(p.stop, characteristic::ContinuationStop::LeftDomain);
    assert!(t.status.is_none() && p.cause.is_none());
    assert!(
        (p.states.last().unwrap().state.as_ref().unwrap().phases[0].composition[0] - 1e-5).abs()
            < 1e-12
    );
    assert!(p.failure.is_none(), "{:?}", p.failure);
    assert!(p.arc.log.iter().any(|a| {
        a.operation == Operation::Trial && a.result == Some(Auxiliary(0))
            && matches!(&a.failure, Some(problem::DeclaredError::InvalidInput(msg)) if msg.starts_with("ambiguous minimum identity: displacement"))
    }));
    // The initial lever coordinate is zero, so the projected coordinates
    // measure the ratio of attempted arclengths.
    let mut steps = p.arc.log.iter().filter(|a| a.operation == Operation::Step);
    let rejected = steps.next().unwrap();
    let accepted = steps.next().unwrap();
    assert_eq!(rejected.result, Some(Auxiliary(0)));
    assert_eq!(accepted.result, Some(Accepted(1)));
    assert!((accepted.coordinate / rejected.coordinate - 0.5).abs() < 1e-12);
    let pin = DiagramSeed::from_result(out.points[parent].result.as_ref().unwrap()).unwrap();
    let old = &pin.phases[removed];
    assert_eq!(old.kind, Liquid);
    same(old.composition[0], ethanol.seed.phases[0].composition[0]);
    let [(retired, lineage)] = t.monitor.retired.as_slice() else {
        panic!("missing retirement")
    };
    let displacement = |id| {
        let scan = t
            .monitor
            .scans
            .iter()
            .find(|s| s.state == id && s.lineage == Some(*lineage))
            .unwrap();
        let trial = &scan.report.trials[0];
        let dx = (trial.composition[0] - old.composition[0]).abs();
        let drho = (trial.quantities["molar_density_mol_m3"] / old.density)
            .ln()
            .abs();
        dx.max(drho)
    };
    assert!(displacement(Auxiliary(0)) > 1.01_f64.ln());
    assert!(displacement(Accepted(1)) <= 1.01_f64.ln());
    assert!(
        matches!(retired, Accepted(_))
            && t.monitor
                .scans
                .iter()
                .any(|s| s.state == *retired && s.lineage.is_none() && s.report.completed)
    );
}
