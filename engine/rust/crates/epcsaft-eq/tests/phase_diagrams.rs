use epcsaft_eq::{driver::*, layout::Coordinate::*, nlp::PounceBackend, problem::PhaseKind::*, *};
#[allow(dead_code)]
#[path = "common/diagrams.rs"]
mod diagrams;
use diagrams::*;
#[test]
fn packet7() {
    let m = packet(false);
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
    for (t, p, x, fixed) in [
        (
            343.15,
            73377.95467480272,
            0.7912786135777201,
            FixedSection::Temperature(343.15),
        ),
        (
            351.2092202913194,
            101325.,
            0.802916090415992,
            FixedSection::Pressure(101325.),
        ),
    ] {
        let s = DiagramSeed {
            temperature: t,
            pressure: p,
            phases: vec![phase(Liquid, 0.8, 20000.), phase(Vapor, 0.8, 30.)],
        };
        let r = azeotrope_point(b, &m, &s, fixed, w).unwrap();
        assert!(r.success, "{:?} {:?}", r.failure, r.raw_residuals);
        let a = DiagramSeed::from_result(&r).unwrap();
        for (u, v) in [
            (a.temperature, t),
            (a.pressure, p),
            (a.phases[0].composition[0], x),
        ] {
            assert!((u / v - 1.).abs() < 1e-8);
        }
        let mut out = SegmentResult::default();
        azeotrope_line(b, &m, &a, &opts(Temperature, t + 1.), w, &mut out).unwrap();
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
    let m = packet(true);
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
    let m = packet(true);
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
    let m = packet(false);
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
    let m = packet(true);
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
