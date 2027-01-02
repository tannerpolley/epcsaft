//! Pseudo-arclength on the equimolar Gross methane/ethane envelope.
use AmountKind::{Free, Pinned};
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::{
    CriticalSeed, DiagramSeed, LineOptions, PhaseSeed, SegmentResult,
    boundary::boundary_start,
    boundary_event::{EventPolicy, SegmentRequest, trace_segments},
    characteristic::{ContinuationOptions, ContinuationStop},
    compile::*,
    continuation::*,
    critical_line,
    declared::*,
    driver::*,
    layout::{Coordinate::*, RowKind},
    mixture_critical_point,
    nlp::PounceBackend,
    rows::*,
};
use epcsaft_props::HelmholtzModel;
#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;
use gibbs::*;
#[path = "common/thermal.rs"]
mod thermal;
use thermal::thermal;

fn options() -> ArclengthRequest {
    ArclengthRequest {
        options: ContinuationOptions {
            initial_step: 0.05,
            minimum_step: 1e-6,
            max_steps: 600,
            max_retries_per_step: 10,
            envelope_max_log_step: 0.05,
            envelope_straddle: 0.01,
        },
        maximum_step: 0.05,
        resolution: 1e-6,
        max_refinements: 32,
        initial_axis: Pressure,
        sign: 1.,
        temperature: [80., 400.],
        pressure: [1e4, 1e7],
        target: Some((Pressure, 1e5)),
        straddle: true,
    }
}
fn envelope(dew: bool) -> (CompiledSystem, StartPoint) {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Free(Some(if dew { 175. } else { 120. }));
    a.specification.pressure = Intensive::Fixed(1e5);
    let top = if dew {
        DeclaredTopology::new(
            phase(Liquid, Pinned(0.), &[0, 1]),
            vec![phase(Vapor, Free, &[0, 1])],
        )
        .unwrap()
    } else {
        vle(2, Pinned(0.))
    };
    let physical = compile(&m, top, a);
    let c = release_intensive(&physical, Pressure).unwrap();
    let seed = boundary_start(&physical).unwrap();
    let start = path_start(&c, &physical, &seed.coordinates).unwrap();
    (c, start)
}
fn at(r: &EquilibriumResult) -> &PhasePoint {
    r.state.as_ref().unwrap()
}
fn segments(c: &CompiledSystem, start: &StartPoint, arc: ArclengthRequest) -> ContinuationResult {
    let req = SegmentRequest {
        arc,
        policy: EventPolicy::Stop,
        monitor: None,
        max_branches: 1,
        max_subsets: 0,
    };
    trace_segments(
        &mut PounceBackend,
        c,
        start,
        &req,
        &mut DriverLimits::default(),
    )
    .unwrap()
    .path
}

#[test]
fn segment_cricondentherm() {
    let (c, seed) = envelope(true);
    let path = segments(
        &c,
        &seed,
        ArclengthRequest {
            straddle: false,
            target: None,
            ..options()
        },
    );
    let turn = path
        .arc
        .turns
        .iter()
        .find(|t| t.coordinate == Temperature)
        .unwrap();
    eprintln!("segment fold {} K", turn.extremum);
    assert!(turn.simple && turn.second_derivative < 0.);
    assert!((turn.extremum - 270.01312).abs() < 1e-5);
}

#[test]
fn folds() {
    let (c, seed) = envelope(true);
    let mut w = DriverLimits::default();
    let mut r = ContinuationResult::default();
    let status = trace_arclength_into(&mut PounceBackend, &c, &seed, &options(), &mut w, &mut r);
    let sections = pressure_sections(&r);
    eprintln!(
        "stop {:?} work {:?} points {} rejected {} retries {} failure {:?} last {:?} turns {:?} critical {:?}",
        r.stop,
        w.budget_spent(),
        r.states.len(),
        r.rejected.len(),
        r.retries,
        r.failure,
        r.states.last().map(|r| (at(r).temperature, at(r).pressure)),
        r.arc.turns,
        r.critical_points
            .iter()
            .map(|r| (
                &r.failure,
                r.state.as_ref().map(|p| (p.temperature, p.pressure))
            ))
            .collect::<Vec<_>>()
    );
    for attempt in &r.arc.log {
        if attempt.failure.is_some() || matches!(attempt.result, Some(Record::Rejected(_))) {
            eprintln!("full refused {attempt:?}");
        }
    }
    for v in &r.rejected {
        eprintln!(
            "rejected {:?} {:?} {:?}",
            v.failure,
            v.classified_residuals,
            v.state.as_ref().map(|p| (p.temperature, p.pressure))
        );
    }
    status.unwrap();
    assert_eq!(r.stop, ContinuationStop::ReachedTarget);
    assert_eq!(r.arc.turns.len(), 2);
    for axis in [Temperature, Pressure] {
        assert!(
            r.arc
                .turns
                .iter()
                .any(|e| e.coordinate == axis && e.simple && e.second_derivative < 0.)
        );
    }
    assert_eq!(r.critical_points.len(), 1);
    assert!(r.critical_points[0].success);
    assert_eq!(r.arc.tangents.len(), r.states.len());
    // Recorded full E1 sweep, including both corrected brackets and
    // the independently solved critical cell.
    let work = w.budget_spent();
    assert!(
        r.arc
            .log
            .iter()
            .all(|a| a.searches == 0 && a.trials == 0 && a.subsets == 0)
    );
    assert!(work.attempts <= 310 && work.iterations <= 631);
    assert!(work.evaluations <= 3274 && work.hessian_calls <= 944);
    let mut max_error = 0_f64;
    for (i, t) in r.arc.tangents.iter().enumerate() {
        let state = &r.states[i];
        let pt = at(state);
        let n = pt.point.len();
        let jac = jacobian_at(&state.compiled, pt, false).unwrap();
        let section = state.compiled.layout().section_row().unwrap();
        for (k, row) in jac.chunks_exact(n).enumerate() {
            if k != section {
                let (s, scale) = row
                    .iter()
                    .zip(&t.direction)
                    .fold((0., 0.), |(s, scale), (a, b)| {
                        (s + a * b, scale + (a * b).abs())
                    });
                assert!(s.abs() <= 1e-12 + 1e-10 * scale);
            }
        }
        let overlap = |v: &[f64]| {
            t.direction
                .iter()
                .zip(&t.metric)
                .zip(v)
                .map(|((x, w), y)| x * w * y)
                .sum::<f64>()
        };
        max_error = max_error.max((overlap(&t.direction) - 1.).abs());
        assert!(max_error <= 1e-12);
        if i > 0 {
            assert!(overlap(&r.arc.tangents[i - 1].direction) > 0.);
        }
        assert!(r.states[i].residual_norm <= c.inputs().policy.tolerances.row);
    }
    eprintln!("max tangent norm error {max_error:e}");
    let t_max = r
        .arc
        .turns
        .iter()
        .find(|e| e.coordinate == Temperature)
        .unwrap()
        .extremum;
    let t = at(&r.critical_points[0]).temperature.midpoint(t_max);
    let dew = dew_sections(&r, t);
    retrograde(&dew);
    compare_envelope(&r, &c, &seed);
    assert!(sections);
}

#[test]
fn bubble_corrector_iteration_cap_retries_before_both_folds() {
    let (c, seed) = envelope(false);
    for step in [0.2, 0.5, 2.0] {
        let mut o = options();
        o.options.initial_step = step;
        o.maximum_step = step;
        let r = trace_arclength(
            &mut PounceBackend,
            &c,
            &seed,
            &o,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert_eq!(r.stop, ContinuationStop::ReachedTarget);
        assert_eq!(r.arc.exhausted, None);
        assert!(r.retries > 0);
        assert!(
            r.arc
                .log
                .iter()
                .any(|a| matches!(a.failure, Some(DeclaredError::Budget(_))))
        );
        assert_eq!(r.arc.turns.len(), 2);
        for axis in [Pressure, Temperature] {
            assert!(r.arc.turns.iter().any(|t| t.coordinate == axis && t.simple));
        }
    }
}

#[test]
fn affine_caloric_derivatives() {
    let m = thermal();
    let make = |q: f64| {
        let mut a = inputs(&m, vec![1. + q, 3.]);
        a.specification.temperature = Intensive::Free(Some(280.));
        a.specification.pressure = Intensive::Fixed(5e6 + 1e6 * q);
        a.specification.targets =
            vec![(TargetKind::Enthalpy, TargetValue::Molar(-250. + 100. * q))];
        compile(&m, one(2), a)
    };
    let c = straight_cell(&make(0.), &make(1.), &[]).unwrap();
    let mut y = c.generic_point().unwrap();
    let l = c.layout();
    let j = l.column(Lever(0)).unwrap();
    y[j] = 0.4;
    let n = y.len();
    let p = prepare_point(&c, &y, Default::default()).unwrap();
    let jac = jacobian_at(&c, &p, false).unwrap();
    let tie = l.tie_rows().next().unwrap();
    assert_eq!(jac[tie * n + j], -0.2);
    let mut lambda = vec![0.; n];
    let h = l.row_index(RowKind::Enthalpy, 0).unwrap();
    lambda[h] = 2.;
    lambda[tie] = 3.;
    lambda[l.section_row().unwrap()] = 5.;
    let hess = constraint_hessian_at(&c, &p, &lambda).unwrap();
    let mut misplaced = lambda.clone();
    misplaced.swap(h, tie);
    let bad = constraint_hessian_at(&c, &p, &misplaced).unwrap();
    let mut caught_multiplier = false;
    let mut caught_sign = false;
    let sample = |x: &[f64]| {
        let at = prepare_point(&c, x, Default::default()).unwrap();
        let a = jacobian_at(&c, &at, false).unwrap();
        let mut out = evaluate_at(&c, &at).unwrap().values;
        out.extend((0..n).map(|i| (0..n).map(|k| lambda[k] * a[k * n + i]).sum::<f64>()));
        out
    };
    for k in 0..n {
        let derivative = |d: f64| {
            let mut x = y.clone();
            x[k] += d;
            let plus = sample(&x);
            x[k] = y[k] - d;
            let minus = sample(&x);
            plus.iter()
                .zip(minus)
                .map(|(a, b)| (a - b) / (2. * d))
                .collect::<Vec<_>>()
        };
        let d = 0.0003 * y[k].abs().max(1.);
        let a = derivative(d);
        let b = derivative(d / 2.);
        for i in 0..2 * n {
            let fd = (4. * b[i] - a[i]) / 3.;
            let exact = if i < n {
                jac[i * n + k]
            } else {
                hess[(i - n) * n + k]
            };
            let passes = |v: f64| (fd - v).abs() <= 1e-8 * fd.abs().max(1.);
            if i >= n {
                caught_multiplier |= !passes(bad[(i - n) * n + k]);
            }
            if i == tie && k == j {
                caught_sign = !passes(-exact);
            }
            assert!(passes(exact), "{i} {k} {fd} {exact}");
        }
    }
    assert!(caught_multiplier && caught_sign);
}

#[test]
fn frozen_admission_matches_live_flashes() {
    use TargetKind::*;
    use epcsaft_props::PropertyObservable as Obs;
    let m = thermal();
    for pair in [
        vec![Enthalpy],
        vec![Entropy],
        vec![Volume],
        vec![Volume, InternalEnergy],
    ] {
        let make = |q: f64| {
            let feed = vec![1. + q, 3.];
            let total = feed.iter().sum::<f64>();
            let x = feed.iter().map(|v| v / total).collect::<Vec<_>>();
            let temp = 340. + q;
            let state = m.state(temp, 500., &x, true, Default::default()).unwrap();
            let mut a = inputs(&m, feed);
            a.specification.temperature = if pair == [Volume] {
                Intensive::Fixed(temp)
            } else {
                Intensive::Free(Some(temp))
            };
            a.specification.pressure = if pair.contains(&Volume) {
                Intensive::Free(Some(state.pressure))
            } else {
                Intensive::Fixed(state.pressure)
            };
            for &k in &pair {
                let v = match k {
                    Volume => 1. / 500.,
                    Enthalpy => state.caloric(Obs::TotalEnthalpy).unwrap(),
                    Entropy => state.caloric(Obs::TotalEntropy).unwrap(),
                    InternalEnergy => state.caloric(Obs::TotalInternalEnergy).unwrap(),
                };
                let target = if matches!(k, Entropy | InternalEnergy) {
                    TargetValue::Extensive(total * v)
                } else {
                    TargetValue::Molar(v)
                };
                a.specification.targets.push((k, target));
            }
            compile(&m, one(2), a)
        };
        let a = make(0.);
        let b = make(1.);
        let c = straight_cell(&a, &b, &[]).unwrap();
        let initial = solve_compiled(&a).unwrap();
        let independent = solve_compiled(&b).unwrap();
        assert!(
            initial.success && independent.success,
            "{:?} {:?} {:?}",
            pair,
            initial.failure,
            independent.failure
        );
        let start = path_start(&c, &a, &at(&initial).point).unwrap();
        let o = ArclengthRequest {
            initial_axis: Lever(0),
            straddle: false,
            target: Some((Lever(0), 1.)),
            ..options()
        };
        let r = trace_arclength(
            &mut PounceBackend,
            &c,
            &start,
            &o,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert_eq!(
            r.stop,
            ContinuationStop::ReachedTarget,
            "{pair:?} {:?} {:?} {:?}",
            r.failure,
            r.path_values,
            r.rejected.last().map(|r| r.residual_norm)
        );
        let last = r.states.last().unwrap();
        assert!(last.reduced_hessian_ok);
        assert!((at(last).feed_total - 5.).abs() <= 5e-10);
        let compare =
            |a: f64, b: f64| assert!((a - b).abs() <= 1e-12 + 1e-10 * b.abs(), "{pair:?} {a} {b}");
        compare(at(last).temperature, at(&independent).temperature);
        compare(at(last).pressure, at(&independent).pressure);
        let minima = [last, &independent].map(|r| r.reduced_hessian_minimum.unwrap());
        let scaled = [last, &independent].map(|r| r.reduced_hessian_equilibrated.unwrap());
        eprintln!("{pair:?} minimum {minima:?} scaled {scaled:?}");
        compare(minima[0], minima[1]);
        compare(scaled[0], scaled[1]);
    }
}

#[test]
fn critical_rows_precede_section() {
    use epcsaft_eq::layout::Condition;
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Free(Some(265.));
    a.specification.pressure = Intensive::Free(Some(7e6));
    let physical = compile_special(
        &CompiledModel::Helmholtz(m),
        &one(2),
        &a,
        &Condition::Critical {
            density_guess: 9000.,
            mode_guess: vec![0.45, 0.89],
        },
    )
    .unwrap();
    let n = physical.layout().unknown_count() + 1;
    let mut eq = Section {
        normal: vec![0.; n],
        origin: vec![0.; n],
    };
    eq.normal[physical.layout().primal_size()] = 1.;
    let lever = AffineLever {
        direction: vec![0.1, -0.1],
        bounds: [-1., 1.],
        composition: true,
    };
    let c = physical.path_cell(vec![lever], &[], vec![], eq).unwrap();
    let seed = boundary_start(&physical).unwrap();
    let y = path_start(&c, &physical, &seed.coordinates)
        .unwrap()
        .coordinates;
    let expected = evaluate(&physical, &seed.coordinates).unwrap().values;
    let actual = evaluate(&c, &y).unwrap().values;
    let cubic = c.layout().row_index(RowKind::CriticalCubic, 3).unwrap();
    let section = c.layout().section_row().unwrap();
    let correct_order = |values: &[f64]| values[cubic] == expected[cubic] && values[section] == 0.;
    assert!(correct_order(&actual));
    let mut misplaced = actual;
    misplaced.swap(cubic, section);
    assert!(!correct_order(&misplaced));
    let mut moved = y;
    moved[c.layout().column(Lever(0)).unwrap()] = 0.5;
    let at = prepare_point(&c, &moved, Default::default()).unwrap();
    let jac = jacobian_at(&c, &at, false).unwrap();
    let j = c.layout().column(Lever(0)).unwrap();
    assert_eq!(jac[section * n + j], 1.);
    assert_ne!(jac[cubic * n + j], 0.);
}

struct FailAt {
    call: usize,
    target: usize,
    status: Option<epcsaft_eq::nlp::Status>,
}
impl epcsaft_eq::nlp::NlpBackend for FailAt {
    fn solve(
        &mut self,
        p: std::rc::Rc<std::cell::RefCell<dyn epcsaft_eq::nlp::NlpProblem>>,
        s: &epcsaft_eq::nlp::Start,
        o: &epcsaft_eq::nlp::Options,
    ) -> Result<epcsaft_eq::nlp::SolveOutcome, epcsaft_eq::nlp::DriverDefect> {
        use epcsaft_eq::nlp::*;
        self.call += 1;
        if self.call == self.target {
            let Some(status) = self.status else {
                return Err(DriverDefect {
                    cause: Cause::MissingSlack(2),
                    evidence: Box::default(),
                });
            };
            return Ok(SolveOutcome {
                status,
                stop: (status == Status::UserRequestedStop).then_some(Stop::Cancelled),
                evidence: Default::default(),
            });
        }
        if self.call == self.target + 1 {
            assert!(s.warm.is_none());
        }
        PounceBackend.solve(p, s, o)
    }
}
#[test]
fn retry_keeps_failed_attempt() {
    let (c, start) = envelope(true);
    let mut w = DriverLimits::default();
    w.remaining.attempts = 3;
    let path = trace_arclength(
        &mut FailAt {
            call: 0,
            target: 2,
            status: Some(epcsaft_eq::nlp::Status::UserRequestedStop),
        },
        &c,
        &start,
        &options(),
        &mut w,
    )
    .unwrap();
    assert_eq!(
        path.arc.exhausted,
        Some(ArcLimit::Driver(WorkLimit::Attempts)),
        "{:?}",
        path.failure
    );
    assert_eq!(path.retries, 1);
    assert_eq!(path.rejected.len(), 1);
    assert_eq!(path.states.len(), 2);
    assert_eq!(
        path.arc.log.iter().map(|a| a.work.attempts).sum::<usize>(),
        3
    );
    assert!(path.rejected[0].dual.is_none());
}

fn matching_start(from: &EquilibriumResult, to: &CompiledSystem) -> StartPoint {
    let p = at(from);
    let y = to
        .layout()
        .columns()
        .iter()
        .map(|&col| p.point[from.compiled.layout().column(col).unwrap()])
        .collect();
    StartPoint {
        anchors: p.phases.iter().map(|f| 1. / f.volume).collect(),
        ..StartPoint::coordinates(y)
    }
}
fn matched(from: &EquilibriumResult, to: &CompiledSystem) -> EquilibriumResult {
    let r = continue_compiled(
        to,
        &matching_start(from, to),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(r.success, "{:?} {}", r.failure, r.residual_norm);
    r
}
fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 + 1e-10 * b.abs(), "{a} {b}");
}

fn dew_sections(path: &ContinuationResult, temp: f64) -> [EquilibriumResult; 2] {
    let mut dew = vec![];
    for pair in path.states.windows(2) {
        let p = at(&pair[0]);
        let next = at(&pair[1]);
        if (p.temperature - temp) * (next.temperature - temp) >= 0. {
            continue;
        }
        let c = &pair[0].compiled;
        let mut a = c.inputs().clone();
        a.specification.temperature = Intensive::Fixed(temp);
        let physical = compile(c.model().helmholtz().unwrap(), c.topology().clone(), a);
        let mut eq = Section {
            normal: vec![0.; p.point.len()],
            origin: p.point.clone(),
        };
        let j = c.layout().column(Temperature).unwrap();
        eq.normal[j] = 1. / temp;
        eq.origin[j] = temp;
        let cell = c.with_section(eq).unwrap();
        let mut start = matching_start(&pair[0], &cell);
        let f = (temp - p.temperature) / (next.temperature - p.temperature);
        for (x, y) in start.coordinates.iter_mut().zip(&next.point) {
            *x += f * (y - *x);
        }
        start.anchors = p
            .phases
            .iter()
            .zip(&next.phases)
            .map(|(a, b)| 1. / (a.volume + f * (b.volume - a.volume)))
            .collect();
        let arc = continue_compiled(
            &cell,
            &start,
            &mut PounceBackend,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert!(arc.success, "{:?}", arc.failure);
        let fixed = matched(&arc, &physical);
        close(at(&arc).pressure, at(&fixed).pressure);
        dew.push(fixed);
    }
    assert_eq!(dew.len(), 2);
    dew.sort_by(|a, b| at(a).pressure.total_cmp(&at(b).pressure));
    assert!(at(&dew[0]).pressure < at(&dew[1]).pressure);
    eprintln!(
        "dew T={temp} P={:?}",
        dew.iter().map(|r| at(r).pressure).collect::<Vec<_>>()
    );
    dew.try_into().ok().unwrap()
}

fn retrograde(dew: &[EquilibriumResult; 2]) {
    let m = dew[0].compiled.model().helmholtz().unwrap();
    let [lo, hi] = dew.each_ref().map(|r| at(r).pressure);
    let temperature = at(&dew[0]).temperature;
    let make = |p: f64, top| {
        let mut a = inputs(m, vec![0.5, 0.5]);
        a.specification.temperature = Intensive::Fixed(temperature);
        a.specification.pressure = Intensive::Fixed(p);
        compile(m, top, a)
    };
    let vapor = DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap();
    for p in [lo - (hi - lo) / 2., hi + (hi - lo) / 2.] {
        let r = solve_compiled(&make(p, vapor.clone())).unwrap();
        assert!(r.success, "{:?}", r.failure);
        close(at(&r).phases[0].amount, 1.);
    }
    let p = lo + (hi - lo) / 4.;
    let physical = make(p, vle(2, Free));
    let mut y = physical.generic_point().unwrap();
    for (i, block) in physical.layout().phases().iter().enumerate() {
        let f = &at(&dew[0]).phases[i];
        for (j, x) in block.composition.clone().zip(&f.composition) {
            y[j] = x.ln();
        }
        y[block.amount.unwrap()] = if i == 0 { 0.1 } else { 0.9 };
        y[block.volume.unwrap()] = f.eta.ln();
    }
    let seed = continue_compiled(
        &physical,
        &StartPoint::coordinates(y),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(seed.success, "{:?}", seed.failure);
    let cell = release_intensive(&physical, Pressure).unwrap();
    let start = path_start(&cell, &physical, &at(&seed).point).unwrap();
    let mut liquid = vec![];
    for (direction, target) in [(-1., lo + (hi - lo) / 20.), (1., hi - (hi - lo) / 20.)] {
        let o = ArclengthRequest {
            sign: direction,
            straddle: false,
            target: Some((Pressure, target)),
            ..options()
        };
        let split = trace_arclength(
            &mut PounceBackend,
            &cell,
            &start,
            &o,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert_eq!(
            split.stop,
            ContinuationStop::ReachedTarget,
            "{:?} {:?}",
            split.failure,
            split.path_values
        );
        for r in &split.states {
            let p = at(r);
            let fixed = make(p.pressure, vle(2, Free));
            let mut initial = matching_start(r, &fixed);
            // Use the ordinary fixed-TP defining equations from the matched
            // physical state. A cold minimization can coalesce the phases.
            initial.origin = SolveOrigin::Declaration;
            assert!(newton_eligible(&fixed));
            let tp = continue_compiled(
                &fixed,
                &initial,
                &mut PounceBackend,
                &mut DriverLimits::default(),
            )
            .unwrap();
            assert!(
                tp.success,
                "P={} beta={} {:?} residual={} {:?}",
                p.pressure, p.phases[0].amount, tp.failure, tp.residual_norm, tp.attempts
            );
            close(at(&tp).phases[0].amount, p.phases[0].amount);
            close(
                tp.reduced_hessian_equilibrated.unwrap(),
                r.reduced_hessian_equilibrated.unwrap(),
            );
            assert!(r.reduced_hessian_equilibrated.unwrap() > r.reduced_hessian_band.unwrap());
            liquid.push(p.phases[0].amount);
        }
        if direction < 0. {
            liquid.reverse();
        }
    }
    let peak = liquid.iter().copied().fold(0., f64::max);
    assert!(peak > liquid[0] && peak > *liquid.last().unwrap());
    eprintln!("retrograde liquid peak {peak}");
}

// Refine a maximum on the independent legacy trace. Each half-section is
// solved with LogK rather than the path's frozen tangent plane.
fn legacy_maximum(old: &ContinuationResult, axis: epcsaft_eq::layout::Coordinate) -> (f64, f64) {
    use epcsaft_eq::layout::{Condition, EnvelopeCoordinate};
    let value = |r: &EquilibriumResult| at(r).point[r.compiled.layout().column(axis).unwrap()];
    let logk = |r: &EquilibriumResult| {
        let f = &at(r).phases;
        (f[0].composition[0] / f[1].composition[0]).ln()
    };
    let index = |x: &[EquilibriumResult]| {
        (0..x.len())
            .max_by(|&i, &j| value(&x[i]).total_cmp(&value(&x[j])))
            .unwrap()
    };
    let i = index(&old.states);
    let mut triple = old.states[i - 1..=i + 1].to_vec();
    let mut change = f64::INFINITY;
    for _ in 0..options().max_refinements {
        if (logk(&triple[2]) - logk(&triple[0])).abs() <= options().resolution {
            let v = value(&triple[1]);
            let err = triple
                .iter()
                .map(|r| {
                    let j = r.compiled.layout().column(axis).unwrap();
                    (v - value(r)).abs() + r.correction.get(j).map_or(0., |x| x.abs())
                })
                .fold(change, f64::max);
            return (v, err);
        }
        let before = value(&triple[1]);
        let mut samples = vec![triple[0].clone()];
        for pair in triple.windows(2) {
            let c = &pair[0].compiled;
            let local = compile_special(
                c.model(),
                c.topology(),
                c.inputs(),
                &Condition::Envelope {
                    coordinate: EnvelopeCoordinate::LogK(0),
                    target: logk(&pair[0]).midpoint(logk(&pair[1])),
                },
            )
            .unwrap();
            let mut start = matching_start(&pair[0], &local);
            let end = matching_start(&pair[1], &local);
            for (a, b) in start.coordinates.iter_mut().zip(end.coordinates) {
                *a = a.midpoint(b);
            }
            for (a, b) in start.anchors.iter_mut().zip(end.anchors) {
                *a = (*a * b).sqrt();
            }
            let corrected = continue_compiled(
                &local,
                &start,
                &mut PounceBackend,
                &mut DriverLimits::default(),
            )
            .unwrap();
            assert!(corrected.success, "{:?} {:?}", axis, corrected.failure);
            samples.push(corrected);
            samples.push(pair[1].clone());
        }
        let i = index(&samples);
        assert!((1..4).contains(&i));
        triple = samples[i - 1..=i + 1].to_vec();
        change = (value(&triple[1]) - before).abs();
    }
    panic!("legacy refinement exhausted")
}

fn compare_envelope(path: &ContinuationResult, c: &CompiledSystem, start: &StartPoint) {
    use epcsaft_eq::layout::{Condition, EnvelopeCoordinate};
    let mut o = options();
    o.maximum_step /= 2.;
    let fine = trace_arclength(
        &mut PounceBackend,
        c,
        start,
        &o,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(
        fine.stop,
        ContinuationStop::ReachedTarget,
        "{:?}",
        fine.failure
    );
    assert_eq!(fine.arc.turns.len(), 2);
    let other = compile_special(
        c.model(),
        c.topology(),
        c.inputs(),
        &Condition::Envelope {
            coordinate: EnvelopeCoordinate::LogPressure,
            target: 1e5_f64.ln(),
        },
    )
    .unwrap();
    let old = epcsaft_eq::envelope::trace_envelope(
        &mut PounceBackend,
        &other,
        options().options,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(
        old.stop,
        ContinuationStop::ReachedTarget,
        "{:?}",
        old.failure
    );
    for (a, b) in path.arc.turns.iter().zip(&fine.arc.turns) {
        assert_eq!(a.coordinate, b.coordinate);
        let value =
            |r: &EquilibriumResult| at(r).point[r.compiled.layout().column(a.coordinate).unwrap()];
        let delta = (a.extremum - b.extremum).abs();
        let paired = a.location_error + b.location_error;
        eprintln!(
            "turn {:?} T={} P={} delta={} paired={}",
            a.coordinate,
            at(path.result(a.best)).temperature,
            at(path.result(a.best)).pressure,
            delta,
            paired
        );
        assert!(delta <= paired);
        let (reference, error) = legacy_maximum(&old, a.coordinate);
        eprintln!(
            "legacy {:?} delta={} paired={}",
            a.coordinate,
            (reference - a.extremum).abs(),
            error + a.location_error
        );
        assert!((reference - a.extremum).abs() <= error + a.location_error);
        // Independently correct a logarithmic K section through each solved
        // side and the best state, with the legacy envelope row.
        for id in [a.sides[0], a.best, a.sides[1]] {
            let r = path.result(id);
            let phases = &at(r).phases;
            let target = (phases[0].composition[0] / phases[1].composition[0]).ln();
            let local = compile_special(
                c.model(),
                c.topology(),
                c.inputs(),
                &Condition::Envelope {
                    coordinate: EnvelopeCoordinate::LogK(0),
                    target,
                },
            )
            .unwrap();
            let corrected = matched(r, &local);
            close(value(&corrected), value(r));
        }
    }
    for r in [&fine, &old] {
        let p = at(&path.critical_points[0]);
        let q = at(&r.critical_points[0]);
        close(p.temperature, q.temperature);
        close(p.pressure, q.pressure);
        close(1. / p.phases[0].volume, 1. / q.phases[0].volume);
        close(
            at(path.states.last().unwrap()).temperature,
            at(r.states.last().unwrap()).temperature,
        );
        close(at(r.states.last().unwrap()).pressure, 1e5);
    }
}

fn phase_gap(p: &PhasePoint) -> [f64; 3] {
    let [a, b] = [&p.phases[0], &p.phases[1]];
    let x = |f: &PhaseEvaluation, i: usize| f.composition[i] / f.composition.iter().sum::<f64>();
    [
        (a.molar_density() / b.molar_density()).ln(),
        x(a, 0) - x(b, 0),
        x(a, 1) - x(b, 1),
    ]
}

fn unmonitored(r: &EquilibriumResult) -> bool {
    r.recovery_stability.is_none() && r.vanished_phase_stability.is_none()
}

fn add_work(w: &mut Work, v: Work) {
    w.attempts += v.attempts;
    w.iterations += v.iterations;
    w.evaluations += v.evaluations;
    w.hessian_calls += v.hessian_calls;
}

fn pin(c: &CompiledSystem) -> usize {
    usize::from(matches!(c.phases()[1].amount, Pinned(_)))
}

fn envelope_values(r: &EquilibriumResult) -> [f64; 6] {
    let p = at(r);
    let x = p.phases[pin(&r.compiled)].normalized_composition().unwrap();
    let rho = |i: usize| p.phases[i].molar_density();
    [p.temperature, p.pressure, rho(0), rho(1), x[0], x[1]]
}

// Project the same six physical quantities for both the predictor and error estimates.
fn envelope_direction(c: &CompiledSystem, p: &PhasePoint, d: &[f64]) -> Option<[f64; 6]> {
    let y = [p.point.clone(), d.to_vec()];
    let s = evaluate_row_series(c, p, &y, &vec![0.; control_width(c)])
        .inspect_err(|e| eprintln!("series refused {e:?}"))
        .ok()?;
    if let Some(err) = s.unavailable {
        eprintln!("series unavailable {err:?}");
        return None;
    }
    let mut out = [s.temperature[1], s.pressure[1], 0., 0., 0., 0.];
    for (i, f) in p.phases.iter().enumerate() {
        let v = &s.phase[1][i];
        let ds = v[2] + v[3];
        out[2 + i] = (ds - f.molar_density() * v[1]) / f.volume;
        if i == pin(c) {
            let sum = f.composition.iter().sum::<f64>();
            for k in 0..2 {
                out[4 + k] = (v[2 + k] - f.composition[k] / sum * ds) / sum;
            }
        }
    }
    Some(out)
}

fn envelope_errors(r: &EquilibriumResult) -> Option<Vec<f64>> {
    use epcsaft_eq::sensitivity::{equilibrium_numerical_estimates, project_numerical_estimate};
    let e = equilibrium_numerical_estimates(&r.action_state())
        .inspect_err(|e| eprintln!("estimate refused {e:?}"))
        .ok()?;
    let n = at(r).point.len();
    let mut g = epcsaft_eq::math::Matrix::from_fn(6, n, |_, _| 0.);
    let mut axis = vec![0.; n];
    for j in 0..n {
        axis[j] = 1.;
        for (i, value) in envelope_direction(&r.compiled, at(r), &axis)?
            .into_iter()
            .enumerate()
        {
            g[(i, j)] = value;
        }
        axis[j] = 0.;
    }
    project_numerical_estimate(&e, &g)
        .inspect_err(|e| eprintln!("projection refused {e:?}"))
        .ok()
        .map(|e| e.radius)
}

fn envelope_seed(
    a: &ContinuationResult,
    r: &EquilibriumResult,
    side: std::ops::Range<usize>,
    overshoot: bool,
    endpoints: &mut usize,
) -> Option<StartPoint> {
    use epcsaft_eq::layout::{Condition, EnvelopeCoordinate::*};
    let ratio = |s: &EquilibriumResult| {
        let x = &at(s).phases[1].composition;
        (x[0] / x[1]).ln()
    };
    let q = ratio(r);
    let first = side.start;
    let last = side.end - 1;
    let state = |i: usize| &a.states[i];
    let col = |i: usize, c| state(i).compiled.layout().column(c).unwrap();
    let tangent = |i: usize| &a.arc.tangents[i].direction;
    let cell = &r.compiled;
    let qs = |i| ratio(state(i));
    // Half-open in trace order, except that the final node belongs to the last interval.
    let hits: Vec<_> = (first..last)
        .filter(|&i| {
            let (l, u) = (qs(i), qs(i + 1));
            (q - l) * (q - u) <= 0. && (q != u || i + 1 == last)
        })
        .collect();
    if let [i] = hits[..]
        && !overshoot
        && qs(i) != qs(i + 1)
    {
        let j = i + 1;
        let t = (q - qs(i)) / (qs(j) - qs(i));
        let h = a.arc.distance[j] - a.arc.distance[i];
        let mut seed = matching_start(state(i), cell);
        let end = matching_start(state(j), cell);
        for ((x, y), &c) in seed
            .coordinates
            .iter_mut()
            .zip(end.coordinates)
            .zip(cell.layout().columns())
        {
            let (u, v) = (tangent(i)[col(i, c)], tangent(j)[col(j, c)]);
            *x += t * t * (3. - 2. * t) * (y - *x) + h * t * (1. - t) * ((1. - t) * u - t * v);
        }
        for (x, y) in seed.anchors.iter_mut().zip(end.anchors) {
            *x = ((1. - t) * x.ln() + t * y.ln()).exp();
        }
        return Some(seed);
    }
    // Outside the sampled range the nearest extreme must be a unique endpoint.
    let outside = |i| {
        side.clone()
            .all(|j| j == i || (q - qs(i)) * (qs(i) - qs(j)) > 0.)
    };
    let i = match (hits.is_empty(), outside(first), outside(last), overshoot) {
        (true, true, false, false) => first,
        (true, false, true, _) => last,
        _ => {
            eprintln!(
                "undecided q={q} side={side:?} hits={hits:?} neighbors={:?}",
                side.clone().map(qs).collect::<Vec<_>>()
            );
            return None;
        }
    };
    if !overshoot {
        *endpoints += 1;
        eprintln!(
            "unchanged endpoint A{i} q={q} outside {:?}",
            [qs(first), qs(last)]
        );
        return Some(matching_start(state(i), cell));
    }
    let p = at(state(i));
    let d = tangent(i);
    let rates = envelope_direction(&state(i).compiled, p, d)?;
    let Some(&Condition::Envelope { coordinate, target }) = cell.condition() else {
        return None;
    };
    let (value, rate) = match coordinate {
        LogTemperature => (p.temperature.ln(), rates[0] / p.temperature),
        LogPressure => (p.pressure.ln(), rates[1] / p.pressure),
        LogK(k) => {
            let phases = state(i).compiled.layout().phases();
            let pin = phases[1].composition.start + k;
            let feed = phases[0].composition.start + k;
            (p.point[pin] - p.point[feed], d[pin] - d[feed])
        }
    };
    let h = (target - value) / rate;
    let seed = tangent_seed(state(i), d, rates, h, cell)?;
    eprintln!(
        "overshoot A{i} P={} {coordinate:?} target={target} rate={rate} h={h} seed={seed:?}",
        at(r).pressure
    );
    rate.is_finite().then_some(seed)
}

fn tangent_seed(
    r: &EquilibriumResult,
    d: &[f64],
    rates: [f64; 6],
    h: f64,
    cell: &CompiledSystem,
) -> Option<StartPoint> {
    let p = at(r);
    let mut seed = matching_start(r, cell);
    for (x, &c) in seed.coordinates.iter_mut().zip(cell.layout().columns()) {
        *x += h * d[r.compiled.layout().column(c)?];
    }
    for (k, f) in p.phases.iter().enumerate() {
        let rho = f.molar_density();
        seed.anchors[k] = (rho.ln() + h * rates[2 + k] / rho).exp();
    }
    (h.is_finite()
        && seed.coordinates.iter().all(|x| x.is_finite())
        && seed.anchors.iter().all(|x| x.is_finite() && *x > 0.))
    .then_some(seed)
}

fn pressure_cell(r: &EquilibriumResult) -> Option<CompiledSystem> {
    use epcsaft_eq::layout::{Condition, EnvelopeCoordinate};
    let c = &r.compiled;
    compile_special(
        c.model(),
        c.topology(),
        c.inputs(),
        &Condition::Envelope {
            coordinate: EnvelopeCoordinate::LogPressure,
            target: at(r).pressure.ln(),
        },
    )
    .inspect_err(|e| eprintln!("pressure cell refused {e:?}"))
    .ok()
}

// The original tangent section would omit uncertainty along the path at a pressure fold.
fn log_errors(label: &str, cell: &CompiledSystem, r: &EquilibriumResult) -> Option<Vec<f64>> {
    use epcsaft_eq::sensitivity::{
        QualifiedState, equilibrium_numerical_estimates, project_numerical_estimate,
    };
    let y = matching_start(r, cell).coordinates;
    let p = prepare_point(cell, &y, Default::default())
        .inspect_err(|e| eprintln!("point refused {e:?}"))
        .ok()?;
    let rows = evaluate_at(cell, &p).map(|v| classified_residuals(cell, &p, &v.values));
    eprintln!("{label} pressure estimate rows={rows:?}");
    let e = equilibrium_numerical_estimates(&QualifiedState::new(cell, &y))
        .inspect_err(|e| eprintln!("{label} pressure estimate refused {e:?}"))
        .ok()?;
    let mut g = epcsaft_eq::math::Matrix::from_fn(5, y.len(), |_, _| 0.);
    let mut d = vec![0.; y.len()];
    for (j, &col) in cell.layout().columns().iter().enumerate() {
        d[j] = 1.;
        let v = envelope_direction(cell, &p, &d)?;
        d[j] = 0.;
        g[(0, j)] = v[0] / p.temperature;
        for k in 0..2 {
            g[(1 + k, j)] = v[2 + k] / p.phases[k].molar_density();
            // d ln(x_k / sum x) in the independent log-composition chart.
            if let LogMoleFraction { phase, species } = col {
                let x = p.phases[phase].normalized_composition().ok()?;
                g[(3 + k, j)] = (if phase == 0 { 1. } else { -1. })
                    * ((if species == k { 1. } else { 0. }) - x[species]);
            }
        }
    }
    project_numerical_estimate(&e, &g)
        .inspect_err(|e| eprintln!("{label} pressure projection refused {e:?}"))
        .ok()
        .map(|e| e.radius)
}

fn dew_logs(r: &EquilibriumResult) -> [f64; 5] {
    let [t, _, a, b, x, y] = envelope_values(r);
    let feed = at(r).phases[1].normalized_composition().unwrap();
    [t, a, b, x / feed[0], y / feed[1]].map(f64::ln)
}

fn pressure_sections(path: &ContinuationResult) -> bool {
    use epcsaft_eq::comparison::*;
    let mut ok = path
        .states
        .iter()
        .chain(&path.rejected)
        .chain(&path.critical_points)
        .chain(&path.arc.auxiliary)
        .all(unmonitored);
    let states = &path.states;
    let kind = |r: &EquilibriumResult| r.compiled.phases()[0].kind;
    let split = states.iter().take_while(|r| kind(r) == Liquid).count();
    ok &= split > 0 && split < states.len() && states[split..].iter().all(|r| kind(r) == Vapor);
    let ratio = |r: &EquilibriumResult| {
        let x = &at(r).phases[0].composition;
        (x[0] / x[1]).ln()
    };
    let turn = path
        .arc
        .turns
        .iter()
        .find(|t| t.coordinate == Pressure)
        .map(|t| (ratio(path.result(t.best)), t.extremum));
    let on_start_pressure =
        |r: &EquilibriumResult| (at(r).pressure - 1e5).abs() <= 1e-10 * at(r).pressure.max(1e5);
    ok &= states.first().is_some_and(on_start_pressure)
        && states.last().is_some_and(on_start_pressure);
    // Indices are ln T, ln rho0, ln rho1, ln K0, ln K1.
    let mut worst = [(0., 0); 5];
    let (mut work, mut zero, mut solves, mut paired, mut undecided, mut missed) =
        (Work::default(), 0, 0, 0, 0, 0);
    let mut compare = |i: usize,
                       a: &EquilibriumResult,
                       b: &EquilibriumResult,
                       cell: &CompiledSystem,
                       control: bool| {
        let left = std::cell::LazyCell::new(|| {
            log_errors(&format!("full {i} control={control} original"), cell, a)
        });
        let right = std::cell::LazyCell::new(|| {
            let label = format!("full {i} control={control} other");
            if control {
                log_errors(&label, &pressure_cell(b)?, b)
            } else {
                log_errors(&label, cell, b)
            }
        });
        let mut pass = true;
        let mut resolved = true;
        for (k, (x, y)) in dew_logs(a)
            .into_iter()
            .zip(dew_logs(b))
            .enumerate()
            .take(if control { 3 } else { 5 })
        {
            let delta = (x - y).abs();
            let scale = x.abs().max(y.abs());
            let allowance = (1e-12 * scale).max(1e-10 * scale);
            if !control && delta > worst[k].0 {
                worst[k] = (delta, i);
            }
            if x.is_finite() && y.is_finite() && delta <= allowance {
                pass &= !control;
                continue;
            }
            let estimate = |errors: &Option<Vec<f64>>| {
                let Some(errors) = errors else {
                    return NumericalEstimate::default();
                };
                let radius = errors[k];
                let limit = if k < 3 { 1. } else { x.abs().min(y.abs()) };
                NumericalEstimate {
                    absolute: radius,
                    chart: radius,
                    available: true,
                    resolved: radius.is_finite() && radius >= 0. && radius < limit,
                    cause: String::new(),
                }
            };
            let (l, r) = (estimate(&left), estimate(&right));
            let test = compare_equilibrium_quantity(
                Quantity::LogPositive,
                x,
                y,
                allowance,
                &l,
                &r,
                ComparisonEligibility::default(),
                ComparisonMode::EstimatedError,
            );
            eprintln!(
                "full pair={i} control={control} k={k} x={x} y={y} allowance={allowance} {l:?} {r:?} {test:?}"
            );
            resolved &= l.resolved && r.resolved;
            if control {
                pass &= delta > l.absolute + r.absolute
                    && matches!(test.cause, "ordinary_achievable" | "outside_estimates");
            } else {
                paired += usize::from(test.judgment == "estimated_error");
                pass &= test.judgment == "estimated_error";
            }
        }
        resolved.then_some(pass)
    };
    for (i, r) in states.iter().enumerate() {
        let p = at(r);
        eprintln!(
            "full state={i} pin={:?} values={:?} gap={:?} amount={} rows={:?} work={:?}",
            r.compiled.phases()[0].kind,
            envelope_values(r),
            phase_gap(p),
            p.phases[0].amount,
            r.classified_residuals,
            r.work_consumed
        );
        ok &= r.success
            && r.residual_norm <= 1e-10
            && p.phases[0].amount == 0.
            && r.compiled.phases()[0].amount == Pinned(0.)
            && kind(r) != r.compiled.phases()[1].kind;
        let mut solve = || {
            let cell = pressure_cell(r)?;
            // Predict from a neighbor on the same branch, using distance even at a fold.
            let j = if states.get(i + 1).is_some_and(|s| kind(s) == kind(r)) {
                i + 1
            } else {
                i.checked_sub(1)?
            };
            if kind(&states[j]) != kind(r) {
                return None;
            }
            let h = path.arc.distance.get(i)? - path.arc.distance.get(j)?;
            let neighbor = &states[j];
            let d = &path.arc.tangents.get(j)?.direction;
            let rates = envelope_direction(&neighbor.compiled, at(neighbor), d)?;
            let seed = tangent_seed(neighbor, d, rates, h, &cell)?;
            let mut w = DriverLimits::default();
            let solved = continue_compiled(&cell, &seed, &mut PounceBackend, &mut w);
            let cost = w.budget_spent();
            add_work(&mut work, cost);
            solves += 1;
            zero += usize::from(cost.iterations == 0);
            eprintln!(
                "full section={i} neighbor={j} h={h} {cost:?} error={:?}",
                solved.as_ref().err()
            );
            if !solved.as_ref().is_ok_and(|s| s.success) {
                let rows =
                    prepare_point(&cell, &seed.coordinates, Default::default()).and_then(|p| {
                        evaluate_at(&cell, &p).map(|v| classified_residuals(&cell, &p, &v.values))
                    });
                eprintln!("full section={i} seed={seed:?} seed_rows={rows:?}");
            }
            let s = solved.ok()?;
            if !(s.success && unmonitored(&s) && s.residual_norm <= 1e-10) {
                eprintln!(
                    "full refused={i} seed={seed:?} point={:?} rows={:?} failure={:?} attempts={:?}",
                    s.coordinates(),
                    s.classified_residuals,
                    s.failure,
                    s.attempts
                );
                return None;
            }
            // Two bubble roots can share a pressure on opposite sides of the maximum.
            let side = kind(r) == Liquid
                || turn.is_some_and(|(q, _)| (ratio(r) - q) * (ratio(&s) - q) > 0.);
            let result = compare(i, r, &s, &cell, false);
            eprintln!(
                "full solved={i} side={side} turn_delta={:?} logs={:?} corrected={:?} rows={:?}",
                turn.map(|(q, max)| (ratio(r) - q, ratio(&s) - q, max - p.pressure)),
                dew_logs(r),
                dew_logs(&s),
                s.classified_residuals
            );
            result.filter(|_| side)
        };
        let section = solve();
        eprintln!("full verdict={i} {section:?}");
        match section {
            Some(true) => (),
            Some(false) => missed += 1,
            None => undecided += 1,
        }
    }
    let control = states.first().zip(states.last()).is_some_and(|(a, b)| {
        pressure_cell(a).is_some_and(|cell| compare(0, a, b, &cell, true) == Some(true))
    });
    eprintln!(
        "full dew={split} bubble={} solves={solves} {work:?} zero={zero} paired={paired} undecided={undecided} missed={missed} worst={worst:?} control={control} trace_ok={ok}",
        states.len() - split
    );
    ok && control && undecided == 0 && missed == 0
}

#[test]
fn bubble_start_matches_every_envelope_state() {
    use Operation::*;
    use epcsaft_eq::{
        comparison::*,
        layout::{Condition, EnvelopeCoordinate},
    };
    let (c, start) = envelope(false);
    let cell = compile_special(
        c.model(),
        c.topology(),
        c.inputs(),
        &Condition::Envelope {
            coordinate: EnvelopeCoordinate::LogPressure,
            target: 1e5_f64.ln(),
        },
    )
    .unwrap();
    let (mut wa, mut we) = (DriverLimits::default(), DriverLimits::default());
    let (mut a, mut e) = (ContinuationResult::default(), ContinuationResult::default());
    let arc = trace_arclength_into(&mut PounceBackend, &c, &start, &options(), &mut wa, &mut a);
    let env = epcsaft_eq::envelope::trace_envelope_into(
        &mut PounceBackend,
        &cell,
        options().options,
        &mut we,
        &mut e,
    );
    let mut solves = Work::default();
    let charged = [Seed, Step, Bound, Target, Critical];
    for op in charged
        .into_iter()
        .chain([Locate, Tangent, Curvature, CriticalSeed])
    {
        let mut work = Work::default();
        for l in a.arc.log.iter().filter(|l| l.operation == op) {
            add_work(&mut work, l.work);
        }
        eprintln!("A {op:?} {work:?}");
        if charged.contains(&op) {
            add_work(&mut solves, work);
        }
    }
    eprintln!(
        "A solves {solves:?} include density checks. E excludes tangent, chart and critical start and does not locate maxima."
    );
    let kind = |r: &EquilibriumResult| r.compiled.phases()[0].kind;
    let no_trials = |l: &ArcAttempt| l.searches == 0 && l.trials == 0 && l.subsets == 0;
    let mut ok = a.arc.log.iter().all(no_trials);
    eprintln!("turns={:?}", a.arc.turns);
    for (name, t, w, status) in [("A", &a, wa, arc), ("E", &e, we, env)] {
        let n = t.states.len();
        let work = w.budget_spent();
        eprintln!(
            "{name} {status:?} {:?} states={n} retries={} {work:?}",
            t.stop, t.retries
        );
        eprintln!("{name} cause={:?} failure={:?}", t.cause, t.failure);
        for (i, r) in t.states.iter().enumerate() {
            let p = at(r);
            let x = p.phases[0].normalized_composition().unwrap();
            let (row, pin) = (r.residual_norm, p.phases[1].amount);
            let values = envelope_values(r);
            eprintln!(
                "{name}{i} {:?} {:?} row={row} feed={x:?} pinned={pin} values={values:?}",
                kind(r),
                r.compiled.condition()
            );
            ok &= r.success
                && r.residual_norm <= 1e-10
                && x.iter().all(|v| (v - 0.5).abs() <= 1e-10)
                && p.phases[1].amount == 0.
                && kind(r) != r.compiled.phases()[1].kind;
        }
        let switches = t.states.windows(2).filter(|s| kind(&s[0]) != kind(&s[1]));
        ok &= status.is_ok() && t.stop == ContinuationStop::ReachedTarget && switches.count() == 1;
        ok &= matches!(&t.critical_points[..],[r] if r.success);
        for r in &t.critical_points {
            let critical = r
                .state
                .as_ref()
                .map(|p| (p.temperature, p.pressure, p.phases[0].molar_density()));
            eprintln!("{name} critical {critical:?} {:?}", r.failure);
        }
    }
    let mut retained = e.states.iter().chain(&e.rejected).chain(&e.critical_points);
    ok &= retained.all(unmonitored);
    let turns = &a.arc.turns;
    ok &= turns.len() == 2 && turns.iter().all(|t| t.simple && t.second_derivative < 0.);
    for c in [Temperature, Pressure] {
        ok &= turns.iter().any(|t| t.coordinate == c);
    }
    let split = a.states.partition_point(|r| kind(r) == Liquid);
    assert!(
        split > 0
            && split < a.states.len()
            && !e.states.is_empty()
            && a.arc.tangents.len() == a.states.len(),
        "undecided branch coverage"
    );
    let mut worst = [(0., 0); 6];
    let mut paired = 0;
    let mut compare = |i: usize, l: &EquilibriumResult, r: &EquilibriumResult, control: bool| {
        let left = std::cell::LazyCell::new(|| envelope_errors(l));
        let right = std::cell::LazyCell::new(|| envelope_errors(r));
        let mut pass = true;
        let values = envelope_values(l).into_iter().zip(envelope_values(r));
        for (k, (x, y)) in values.enumerate() {
            if control && !matches!(k, 0 | 2 | 3) {
                continue;
            }
            let delta = (x - y).abs();
            let scale = x.abs().max(y.abs());
            let allowance = (1e-12 * scale).max(1e-10 * scale);
            if !control && delta > worst[k].0 {
                worst[k] = (delta, i);
            }
            if x.is_finite() && y.is_finite() && delta <= allowance {
                pass &= !control;
                continue;
            }
            paired += usize::from(!control);
            let estimate = |errors: &Option<Vec<f64>>| {
                let Some(e) = errors else {
                    return NumericalEstimate::default();
                };
                let absolute = e[k];
                NumericalEstimate {
                    absolute,
                    chart: absolute,
                    available: true,
                    resolved: absolute.is_finite()
                        && absolute >= 0.
                        && absolute < x.abs().min(y.abs()),
                    cause: String::new(),
                }
            };
            let (ea, eb) = (estimate(&left), estimate(&right));
            let result = compare_equilibrium_quantity(
                Quantity::Linear,
                x,
                y,
                allowance,
                &ea,
                &eb,
                ComparisonEligibility::default(),
                ComparisonMode::EstimatedError,
            );
            eprintln!("pair {i} control={control} k={k} x={x} y={y} {ea:?} {eb:?} {result:?}");
            pass &= if control {
                matches!(result.cause, "ordinary_achievable" | "outside_estimates")
                    && delta > ea.absolute + eb.absolute
            } else {
                result.judgment == "estimated_error"
            };
        }
        pass
    };
    let mut corrections = Work::default();
    let mut max_distance = 0_f64;
    let mut endpoints = 0;
    for (i, r) in e.states.iter().enumerate() {
        let side = if kind(r) == Liquid {
            0..split
        } else {
            split..a.states.len()
        };
        let overshoot = kind(r) == Vapor && i + 2 == e.states.len() && at(r).pressure < 1e5;
        let Some(seed) = envelope_seed(&a, r, side, overshoot, &mut endpoints) else {
            eprintln!("E{i} undecided seed");
            ok = false;
            continue;
        };
        let distance = |p: &PhasePoint| {
            seed.coordinates
                .iter()
                .zip(&p.point)
                .map(|(x, y)| (x - y).abs() / y.abs().max(1.))
                .fold(0., f64::max)
        };
        let mut w = DriverLimits::default();
        let solved = continue_compiled(&r.compiled, &seed, &mut PounceBackend, &mut w);
        add_work(&mut corrections, w.budget_spent());
        match solved {
            Ok(s) if s.success => {
                let d = distance(at(&s));
                max_distance = max_distance.max(d);
                let pass = compare(i, &s, r, false) && unmonitored(&s);
                eprintln!(
                    "S{i} pass={pass} overshoot={overshoot} distance={d} row={} values={:?}",
                    s.residual_norm,
                    envelope_values(&s)
                );
                ok &= pass;
            }
            other => {
                let dist = distance(at(r));
                eprintln!("S{i} undecided seed={seed:?} distance_E={dist}");
                match other {
                    Err(err) => eprintln!("refused {err:?}"),
                    Ok(s) => {
                        let rho = s.state.map(|p| {
                            p.phases
                                .iter()
                                .map(PhaseEvaluation::molar_density)
                                .collect::<Vec<_>>()
                        });
                        eprintln!(
                            "failure={:?} rho={rho:?} rows={:?} norm={}",
                            s.failure, s.classified_residuals, s.residual_norm
                        );
                    }
                }
                ok = false;
            }
        }
    }
    let last = e.states.last().unwrap();
    let end = a.states.last().unwrap();
    let closure = compare(e.states.len(), end, last, false);
    let control = compare(0, &e.states[0], last, true);
    eprintln!(
        "closure={closure} wrong_branch_rejected={control} corrections={corrections:?} endpoints={endpoints} max_distance={max_distance} paired={paired} max_abs_and_index={worst:?}"
    );
    for t in [&a, &e] {
        assert_eq!(kind(&t.states[0]), Liquid);
        assert_eq!(kind(t.states.last().unwrap()), Vapor);
        close(at(&t.states[0]).pressure, 1e5);
        close(at(t.states.last().unwrap()).pressure, 1e5);
    }
    if let ([l], [r]) = (&a.critical_points[..], &e.critical_points[..])
        && l.success
        && r.success
    {
        close(at(l).temperature, at(r).temperature);
        close(at(l).pressure, at(r).pressure);
        close(
            at(l).phases[0].molar_density(),
            at(r).phases[0].molar_density(),
        );
    }
    assert!(ok && closure && control);
}

#[test]
fn locator_budget_keeps_both_sides() {
    let (cell, start) = envelope(true);
    let o = ArclengthRequest {
        max_refinements: 1,
        ..options()
    };
    let mut w = DriverLimits::default();
    let r = trace_arclength(&mut PounceBackend, &cell, &start, &o, &mut w).unwrap();
    assert_eq!(
        r.arc.exhausted,
        Some(ArcLimit::Refinements),
        "{:?}",
        r.failure
    );
    assert_eq!(r.stop, ContinuationStop::BudgetExhausted);
    assert_eq!(r.arc.auxiliary.len(), 1);
    let sides = r.arc.bracket.unwrap();
    assert!(sides.iter().all(|&id| r.result(id).success));
    assert!(sides.contains(&Record::Auxiliary(0)));
    let work = w.budget_spent();
    assert_eq!(
        work.attempts,
        r.arc.log.iter().map(|v| v.work.attempts).sum::<usize>()
    );
    assert_eq!(
        work.evaluations,
        r.arc.log.iter().map(|v| v.work.evaluations).sum::<usize>()
    );
    assert_eq!(
        work.hessian_calls,
        r.arc
            .log
            .iter()
            .map(|v| v.work.hessian_calls)
            .sum::<usize>()
    );
}
#[test]
fn active_bounds_and_inventory_validation() {
    let m = model(&[0, 0]);
    let a = inputs(&m, vec![1., 1.]);
    let physical = compile(&m, one(2), a);
    let lift = |directions: Vec<Vec<f64>>| {
        let n = physical.layout().unknown_count() + directions.len();
        let levers = directions
            .into_iter()
            .map(|direction| AffineLever {
                direction,
                bounds: [0., 1.],
                composition: true,
            })
            .collect::<Vec<_>>();
        let mut rows = (0..levers.len())
            .map(|i| {
                let mut normal = vec![0.; n];
                normal[physical.layout().primal_size() + i] = 1.;
                Section {
                    normal,
                    origin: vec![0.; n],
                }
            })
            .collect::<Vec<_>>();
        let section = rows.pop().unwrap();
        physical.path_cell(levers, &[], rows, section)
    };
    assert!(lift(vec![vec![-0.1, 0.1]]).is_ok());
    assert!(lift(vec![vec![-1., 1.]]).is_err());
    assert!(lift(vec![vec![-0.1, 0.1], vec![0.2, -0.2]]).is_err());
    assert!(lift(vec![vec![0.1, 0.1]]).is_err());
    assert!(straight_cell(&physical, &physical, &[1.]).is_err());
    let ion = model(&[0, 1, -1]);
    let a = inputs(&ion, vec![1., 0.1, 0.1]);
    let salt = compile(&ion, one(3), a);
    let n = salt.layout().unknown_count() + 1;
    let eq = Section {
        normal: vec![1.; n],
        origin: vec![0.; n],
    };
    let direction = AffineLever {
        direction: vec![-0.1, 0.1, 0.],
        bounds: [0., 1.],
        composition: true,
    };
    assert!(salt.path_cell(vec![direction], &[], vec![], eq).is_err());
}

#[test]
fn free_amount_stops_on_loss_of_local_stability() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    // Just above the equimolar critical temperature, the homogeneous
    // vapor can be followed beyond the dew pressure into the spinodal.
    a.specification.temperature = Intensive::Fixed(266.);
    a.specification.pressure = Intensive::Fixed(6e6);
    let physical = compile(
        &m,
        DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
        a,
    );
    let c = release_intensive(&physical, Pressure).unwrap();
    let start = path_start(
        &c,
        &physical,
        &boundary_start(&physical).unwrap().coordinates,
    )
    .unwrap();
    let o = ArclengthRequest {
        straddle: false,
        target: Some((Pressure, 8e6)),
        ..options()
    };
    let path = trace_arclength(
        &mut PounceBackend,
        &c,
        &start,
        &o,
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "minimum {:?} {:?} last {:?} rejected {:?}",
        path.stop,
        path.failure,
        path.path_values.last(),
        path.rejected.last().map(|r| (
            &r.failure,
            r.unstable,
            r.state.as_ref().map(|a| a.pressure)
        ))
    );
    assert_eq!(path.stop, ContinuationStop::BranchLost);
    let rejected = path.result(path.arc.lost_minimum.unwrap());
    assert!(rejected.unstable && rejected.converged);
    assert!(
        path.states
            .iter()
            .all(
                |r| r.reduced_hessian_equilibrated.unwrap() > r.reduced_hessian_band.unwrap()
                    && !r.unstable
            )
    );
    assert!(at(path.states.last().unwrap()).pressure < at(rejected).pressure);
    let segmented = segments(&c, &start, o.clone());
    assert_eq!(segmented.stop, ContinuationStop::BranchLost);
    let lost = segmented.result(segmented.arc.lost_minimum.unwrap());
    assert!(lost.unstable && lost.converged);
    assert!(at(segmented.states.last().unwrap()).pressure < at(lost).pressure);
    assert!(segmented.states.iter().all(|r| !r.unstable));

    // A one-phase spinodal is not an overshoot: no smaller step is tried.
    for p in [&path, &segmented] {
        assert_eq!(p.rejected.iter().filter(|r| r.unstable).count(), 1);
        assert!(p.rejected.last().unwrap().unstable && p.arc.exhausted.is_none());
    }
    // An unstable seed is refused before any step.
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(266.);
    a.specification.pressure = Intensive::Fixed(at(rejected).pressure);
    let beyond = release_intensive(
        &compile(
            &m,
            DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
            a,
        ),
        Pressure,
    )
    .unwrap();
    let seed = StartPoint::coordinates(rejected.coordinates().to_vec());
    for p in [
        trace_arclength(
            &mut PounceBackend,
            &beyond,
            &seed,
            &o,
            &mut DriverLimits::default(),
        )
        .unwrap(),
        segments(&beyond, &seed, o.clone()),
    ] {
        assert!(p.states.is_empty() && p.retries == 0);
        assert!(p.rejected.len() == 1 && p.rejected[0].unstable);
    }
}

#[test]
fn driver_defect_preserves_prefix() {
    let (c, start) = envelope(true);
    let mut out = ContinuationResult::default();
    let mut w = DriverLimits::default();
    let fault = trace_arclength_into(
        &mut FailAt {
            call: 0,
            target: 2,
            status: None,
        },
        &c,
        &start,
        &options(),
        &mut w,
        &mut out,
    );
    assert!(matches!(fault, Err(DeclaredError::DriverDefect(_))));
    assert_eq!(out.states.len(), 1);
    assert_eq!(w.consumed.attempts, 2);
    let last = out.arc.log.last().unwrap();
    assert!(last.result.is_none() && matches!(last.failure, Some(DeclaredError::DriverDefect(_))));
}
#[test]
fn independent_amount_section_releases_only_one_extra_phase() {
    let m = model(&[0]);
    let mut a = inputs(&m, vec![1.]);
    a.specification.temperature = Intensive::Fixed(150.);
    a.specification.pressure = Intensive::Free(Some(1e6));
    let pinned = compile(&m, vle(1, Pinned(0.5)), a.clone());
    a.specification.pressure = Intensive::Fixed(1e6);
    assert!(DeclaredProblem::new(vle(1, Free), a).is_err());
    let n = pinned.layout().unknown_count() + 1;
    let mut section = Section {
        normal: vec![0.; n],
        origin: vec![0.; n],
    };
    section.normal[pinned.layout().column(Pressure).unwrap()] = 1.;
    assert!(
        pinned
            .path_cell(vec![], &[Amount(1)], vec![], section.clone())
            .is_err()
    );
    section.normal.fill(0.);
    let j = pinned.layout().primal_size();
    section.normal[j] = 1.;
    section.origin[j] = 0.5;
    let cell = pinned
        .path_cell(vec![], &[Amount(1)], vec![], section)
        .unwrap();
    let seed = path_start(&cell, &pinned, &pinned.generic_point().unwrap()).unwrap();
    assert_eq!(seed.coordinates[j], 0.5);
    assert_eq!(cell.layout().free_amounts().count(), 2);
    assert_eq!(cell.layout().rows().len(), cell.layout().unknown_count());
}

#[test]
fn physical_admission_is_independent_of_path_chart() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![2., 3.]);
    a.specification.temperature = Intensive::Fixed(340.);
    a.specification.pressure = Intensive::Fixed(1e6);
    let physical = compile(&m, one(2), a);
    let independent = solve_compiled(&physical).unwrap();
    assert!(independent.success);
    for release in [[Temperature, Pressure], [Pressure, Temperature]] {
        let offset = physical.layout().primal_size();
        let n = physical.layout().unknown_count() + 2;
        let equation = |t, p| {
            let mut normal = vec![0.; n];
            let mut origin = vec![0.; n];
            for (i, col) in release.iter().enumerate() {
                let (x, weight) = if *col == Temperature {
                    (340., t)
                } else {
                    (1e6, p)
                };
                normal[offset + i] = weight / x;
                origin[offset + i] = x;
            }
            Section { normal, origin }
        };
        for (tie, section) in [
            (equation(1., 0.), equation(0., 1.)),
            (equation(1., -1.), equation(1., 2.)),
        ] {
            let path = physical
                .path_cell(vec![], &release, vec![tie], section)
                .unwrap();
            let start = path_start(&path, &physical, &at(&independent).point).unwrap();
            let result = continue_compiled(
                &path,
                &start,
                &mut PounceBackend,
                &mut DriverLimits::default(),
            )
            .unwrap();
            assert!(
                result.success && result.reduced_hessian_ok,
                "{:?}",
                result.failure
            );
            close(at(&result).temperature, at(&independent).temperature);
            close(at(&result).pressure, at(&independent).pressure);
            close(
                result.reduced_hessian_minimum.unwrap(),
                independent.reduced_hessian_minimum.unwrap(),
            );
            close(
                result.reduced_hessian_equilibrated.unwrap(),
                independent.reduced_hessian_equilibrated.unwrap(),
            );
        }
    }
}

#[test]
fn two_composition_axes_share_the_dependent_inventory() {
    let m = model(&[0, 0, 1, -1]);
    let a = inputs(&m, vec![1., 1., 0.1, 0.1]);
    let physical = compile(&m, one(4), a);
    let n = physical.layout().unknown_count() + 2;
    let equation = |i: usize| {
        let mut normal = vec![0.; n];
        normal[physical.layout().primal_size() + i] = 1.;
        Section {
            normal,
            origin: vec![0.; n],
        }
    };
    let levers = [vec![-0.7, 0.7, 0., 0.], vec![-0.7, 0., 0.35, 0.35]]
        .into_iter()
        .map(|direction| AffineLever {
            direction,
            bounds: [0., 1.],
            composition: true,
        })
        .collect();
    let c = physical
        .path_cell(levers, &[], vec![equation(0)], equation(1))
        .unwrap();
    let mut y = c.generic_point().unwrap();
    let mut trial = |u, v| {
        y[c.layout().column(Lever(0)).unwrap()] = u;
        y[c.layout().column(Lever(1)).unwrap()] = v;
        prepare_point(&c, &y, Default::default())
    };
    let p = trial(0.5, 0.5).unwrap();
    close(p.feed[0], 0.3);
    close(p.feed_total, 2.2);
    assert!(matches!(trial(0.9,0.9), Err(DeclaredError::InvalidInput(s)) if s.contains("simplex")));
}

#[test]
fn singular_initial_axis_uses_the_physical_kernel() {
    let m = model(&[0, 0]);
    let physical = compile(&m, one(2), inputs(&m, vec![1., 1.]));
    let solution = solve_compiled(&physical).unwrap();
    assert!(solution.success);
    let j = physical.layout().primal_size();
    let n = physical.layout().unknown_count() + 2;
    let axis = |i: usize, target: f64| {
        let mut normal = vec![0.; n];
        let mut origin = vec![0.; n];
        normal[i] = 1. / target;
        origin[i] = target;
        Section { normal, origin }
    };
    let c = physical
        .path_cell(
            vec![],
            &[Temperature, Pressure],
            vec![axis(j, 280.)],
            axis(j + 1, 5e6),
        )
        .unwrap();
    let seed = path_start(&c, &physical, &at(&solution).point).unwrap();
    let o = ArclengthRequest {
        initial_axis: Temperature,
        straddle: false,
        target: None,
        options: ContinuationOptions {
            max_steps: 1,
            ..options().options
        },
        ..options()
    };
    let r = trace_arclength(
        &mut PounceBackend,
        &c,
        &seed,
        &o,
        &mut DriverLimits::default(),
    )
    .unwrap();
    let t = &r.arc.tangents[0];
    let i = c.layout().column(t.pivot.unwrap()).unwrap();
    assert!(t.direction[i] > 0.);
    assert!(t.direction[j].abs() <= t.uncertainty[j]);
    assert_eq!(t.rank, n - 1);
    assert_eq!(r.arc.exhausted, Some(ArcLimit::Steps));
}

fn e1_seed() -> CriticalSeed {
    CriticalSeed {
        state: DiagramSeed {
            temperature: 308.89208246848193,
            pressure: 5166853.656648522,
            phases: vec![PhaseSeed {
                kind: Liquid,
                composition: vec![0.0009757023533758291, 0.9990242976466241],
                density: 6393.636273363455,
            }],
        },
        mode: vec![0.011572105931677616, 0.9999330409403957],
    }
}
fn e1_options(step: f64) -> LineOptions {
    let mut arc = options();
    arc.initial_axis = Lever(0);
    arc.options.initial_step = step;
    arc.maximum_step = step;
    arc.options.max_steps = 400;
    arc.temperature = [80., 800.];
    arc.pressure = [1e3, 2e8];
    arc.target = Some((Lever(0), 0.9971151051354699));
    arc.straddle = false;
    LineOptions {
        arc,
        floor: 1e-9,
        monitor: None,
    }
}
// The 3B validation driver leaves the temperature metric at its default
// [80, 800] K. The lever target is a displacement from the ethane-rich seed.
#[test]
fn reverse_binary_critical_pressure_turn() {
    let m = model(&[0, 0]);
    let seed = e1_seed();
    let mut target = seed.clone();
    target.state.temperature = 191.81525816833005;
    target.state.pressure = 4699346.348679782;
    target.state.phases[0].density = 9255.227280390984;
    let x = 0.9980908074888457;
    target.state.phases[0].composition = vec![x, 1. - x];
    target.mode.clear();
    let fixed = mixture_critical_point(
        &mut PounceBackend,
        &m,
        &target,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(fixed.success && fixed.residual_norm <= 1e-10);
    let fixed = DiagramSeed::from_result(&fixed).unwrap();
    let [coarse, fine] = [0.15, 0.075].map(|step| {
        let mut out = SegmentResult::default();
        critical_line(
            &mut PounceBackend,
            &m,
            &seed,
            &e1_options(step),
            &mut DriverLimits::default(),
            &mut out,
        )
        .unwrap();
        let path = out.path;
        assert_eq!(
            path.stop,
            ContinuationStop::ReachedTarget,
            "{:?}",
            path.failure
        );
        assert!(path.states.iter().all(|r| r.residual_norm <= 1e-10));
        assert_eq!(path.states[0].attempts[0].kind, AttemptKind::Cold);
        assert_eq!(path.states[1].attempts[0].kind, AttemptKind::Warm);
        let [turn] = path.arc.turns.as_slice() else {
            panic!("one pressure maximum expected")
        };
        assert_eq!(turn.coordinate, Pressure);
        assert!(turn.simple && turn.second_derivative < 0.);
        assert!(path.result(turn.best).residual_norm <= 1e-10);
        let last = DiagramSeed::from_result(path.states.last().unwrap()).unwrap();
        assert!((last.phases[0].composition[0] - x).abs() <= 1e-10);
        let values = |s: &DiagramSeed| [s.temperature, s.pressure, s.phases[0].density];
        for (v, reference) in values(&last).into_iter().zip(values(&fixed)) {
            assert!((v / reference - 1.).abs() <= 1e-10);
        }
        (turn.extremum, values(&last))
    });
    assert!((coarse.0 / fine.0 - 1.).abs() <= 1e-10);
    for (a, b) in coarse.1.into_iter().zip(fine.1) {
        assert!((a / b - 1.).abs() <= 1e-10);
    }
}

#[test]
fn locator_miss_retries_the_parent_and_preserves_evidence() {
    let (c, seed) = envelope(true);
    // Locate the first midpoint independently of the number of preceding steps.
    let o = ArclengthRequest {
        max_refinements: 1,
        ..options()
    };
    let mut w = DriverLimits::default();
    let reference = trace_arclength(&mut PounceBackend, &c, &seed, &o, &mut w).unwrap();
    assert_eq!(reference.arc.exhausted, Some(ArcLimit::Refinements));
    let target = w.budget_spent().attempts;
    use epcsaft_eq::nlp::Status::*;
    for (retries, minimum, stop, status) in [
        (
            0,
            1e-6,
            ContinuationStop::BudgetExhausted,
            UserRequestedStop,
        ),
        (10, 0.05, ContinuationStop::StepTooSmall, UserRequestedStop),
        (10, 1e-6, ContinuationStop::ReachedTarget, UserRequestedStop),
        (
            10,
            1e-6,
            ContinuationStop::ReachedTarget,
            MaximumIterationsExceeded,
        ),
    ] {
        let mut o = options();
        o.options.max_retries_per_step = retries;
        o.options.minimum_step = minimum;
        let mut w = DriverLimits::default();
        let path = trace_arclength(
            &mut FailAt {
                call: 0,
                target,
                status: Some(status),
            },
            &c,
            &seed,
            &o,
            &mut w,
        )
        .unwrap();
        assert_eq!(path.stop, stop, "{:?}", path.failure);
        let log = &path.arc.log;
        let i = log
            .iter()
            .position(|a| a.operation == Operation::Locate)
            .unwrap();
        let miss = &log[i];
        if status == MaximumIterationsExceeded {
            assert_eq!(
                path.rejected[0].attempts.last().unwrap().limit,
                WorkLimit::AttemptIterations
            );
            assert_eq!(path.arc.exhausted, None);
        } else {
            assert!(
                matches!(&miss.failure,Some(DeclaredError::NumericalStop(e)) if e.stop==Some(epcsaft_eq::nlp::Stop::Cancelled))
            );
        }
        assert_eq!(miss.work.attempts, 1);
        assert_eq!(miss.result, Some(Record::Rejected(0)));
        assert!(path.rejected[0].dual.is_none());
        assert_eq!(
            w.budget_spent().attempts,
            log.iter().map(|a| a.work.attempts).sum::<usize>()
        );
        assert_eq!(
            w.budget_spent().iterations,
            log.iter().map(|a| a.work.iterations).sum::<usize>()
        );
        let parent = log[..i]
            .iter()
            .rfind(|a| a.operation == Operation::Step)
            .unwrap();
        let far = parent.result.unwrap();
        assert!(matches!(far, Record::Auxiliary(_)) && path.result(far).success);
        if path.success() {
            assert_eq!(path.retries, 1);
            assert_eq!(log[i + 1].operation, Operation::Step);
            let left = reference.path_values[reference.path_values.len() - 2];
            close(log[i + 1].coordinate, left.midpoint(parent.coordinate));
            assert_eq!(path.arc.turns.len(), 2);
        } else {
            assert_eq!(path.failure, miss.failure);
            assert_eq!(path.retries, 0);
            assert_eq!(
                path.arc.exhausted,
                (retries == 0).then_some(ArcLimit::Retries)
            );
            assert_eq!(
                path.arc.bracket,
                Some([Record::Accepted(path.states.len() - 1), far])
            );
            assert_eq!(path.states.len(), path.arc.tangents.len());
        }
    }
}
