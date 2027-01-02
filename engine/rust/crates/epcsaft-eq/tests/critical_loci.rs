use AmountKind::Free;
use epcsaft_eq::problem::PhaseKind::Vapor;
use epcsaft_eq::{compile::*, declared::*};
use epcsaft_eq::{
    driver::*, layout::Coordinate::*, nlp::PounceBackend, problem::PhaseKind::Liquid, *,
};
use epcsaft_props::HelmholtzModel;
#[allow(dead_code)]
#[path = "common/diagrams.rs"]
mod diagrams;
use diagrams::*;
// FeOs anchors (ethanol mole fraction, K, Pa, mol/m³), k_ij = 0.028.
const ETHANOL_BUTANE: [(f64, f64, f64, f64); 3] = [
    (
        0.25,
        441.1774713501257,
        4950700.279670203,
        4356.910133652628,
    ),
    (
        0.5,
        468.3269228816098,
        6263253.226963902,
        5209.6343102081355,
    ),
    (
        0.75,
        500.37028614670476,
        7532121.211634256,
        5613.138856880682,
    ),
];

#[test]
fn c2() {
    let m = gross(&[0, 2]);
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    for (x, t, p, d) in ETHANOL_BUTANE {
        let s = CriticalSeed {
            state: DiagramSeed {
                temperature: 480.,
                pressure: 5e6,
                phases: vec![phase(Liquid, x, 4700.)],
            },
            mode: vec![],
        };
        let r = mixture_critical_point(b, &m, &s, w).unwrap();
        assert!(r.success, "{:?} {:?}", r.failure, r.raw_residuals);
        let fixed = DiagramSeed::from_result(&r).unwrap();
        for (a, b) in [
            (fixed.temperature, t),
            (fixed.pressure, p),
            (fixed.phases[0].density, d),
        ] {
            assert!((a / b - 1.).abs() < 1e-8);
        }
        let seed = CriticalSeed {
            state: fixed.clone(),
            mode: vec![],
        };
        let rr = critical_section(
            b,
            &m,
            &seed,
            FixedSection::Temperature(fixed.temperature),
            1e-5,
            w,
        )
        .unwrap();
        assert!(rr.success, "{:?}", rr.failure);
        let q = DiagramSeed::from_result(&rr).unwrap();
        same(q.pressure, fixed.pressure);
        same(q.phases[0].composition[0], x);
        if x == 0.5 {
            let mut out = SegmentResult::default();
            critical_line(b, &m, &seed, &opts(Lever(0), 0.01), w, &mut out).unwrap();
            assert!(
                out.path.success(),
                "{:?} {:?}",
                out.path.stop,
                out.path.failure
            );
            assert!(out.path.states.len() > 1);
            let mut last = None::<Vec<f64>>;
            for state in &out.path.states {
                let Some(NullMode::Critical(record)) = &state.null_mode else {
                    panic!("missing critical admission")
                };
                let u = &record.diagnostics.mode;
                if let Some(old) = last {
                    assert!(old.iter().zip(u).map(|(a, b)| a * b).sum::<f64>() > 0.);
                }
                last = Some(u.clone());
                let at = DiagramSeed::from_result(state).unwrap();
                let check = mixture_critical_point(
                    b,
                    &m,
                    &CriticalSeed {
                        state: at.clone(),
                        mode: u.iter().map(|v| -v).collect(),
                    },
                    w,
                )
                .unwrap();
                assert!(check.success, "{:?}", check.failure);
                let repeated = DiagramSeed::from_result(&check).unwrap();
                same(at.temperature, repeated.temperature);
                same(at.pressure, repeated.pressure);
                same(at.phases[0].density, repeated.phases[0].density);
            }
        }
    }
}

/// G2, #473. Unmonitored critical candidates only. The first state of each
/// leg is checked but is a seeded start or a repeated arrival.
#[test]
fn ethanol_butane_critical_line_at_fixed_compositions() -> Result<(), DeclaredError> {
    use characteristic::ContinuationStop;
    let m = gross(&[0, 2]);
    let solve = |x| {
        let guess = CriticalSeed {
            state: DiagramSeed {
                temperature: 480.,
                pressure: 5e6,
                phases: vec![phase(Liquid, x, 4700.)],
            },
            mode: vec![],
        };
        let mut w = DriverLimits::default();
        let result = mixture_critical_point(&mut PounceBackend, &m, &guess, &mut w);
        (result, w.consumed)
    };
    let admitted = |r: &EquilibriumResult, line: bool| {
        let layout = r.compiled.layout();
        r.success
            && r.residual_norm <= 1e-10
            && matches!(&r.null_mode, Some(NullMode::Critical(c)) if c.accepted())
            && layout.column(Temperature).is_some()
            && layout.column(Pressure).is_some()
            && layout.column(Lever(0)).is_some() == line
            && (line || !layout.columns().iter().any(|c| matches!(c, Lever(_))))
    };
    let values = |s: &DiagramSeed| [s.temperature, s.pressure, s.phases[0].density];
    let differences =
        |a: [f64; 3], b: [f64; 3]| [0, 1, 2].map(|i| (a[i] - b[i]).abs() / b[i].abs().max(1e-12));
    let (start, work) = solve(0.25);
    let start = start?;
    record_cell("G2 initial", &start);
    assert!(admitted(&start, false) && work.iterations > 0);
    let mut seed = CriticalSeed {
        state: DiagramSeed::from_result(&start)?,
        mode: vec![],
    };
    let mut ok = true;
    for leg in 1..=2 {
        let mut out = SegmentResult::default();
        let mut w = DriverLimits::default();
        let trace = critical_line(
            &mut PounceBackend,
            &m,
            &seed,
            &opts(Lever(0), 0.25),
            &mut w,
            &mut out,
        );
        let path = &out.path;
        eprintln!(
            "leg={leg} trace={trace:?} stop={:?} failure={:?} work={:?} attempts={} retries={}",
            path.stop, path.failure, w.consumed, path.attempts, path.retries
        );
        trace?;
        let last = path.states.last().expect("empty critical line");
        let end = DiagramSeed::from_result(last)?;
        ok &= path.stop == ContinuationStop::ReachedTarget && path.states.len() >= 2;
        let mut previous = None;
        for (i, line) in path.states.iter().enumerate() {
            let at = DiagramSeed::from_result(line)?;
            let x = at.phases[0].composition[0];
            let (point, work) = solve(x);
            let point = point.inspect_err(|e| {
                eprintln!(
                    "leg={leg} i={i} line={at:?} row={} fixed={e:?} work={work:?}",
                    line.residual_norm
                )
            })?;
            if !point.success {
                record_cell("G2 refused", &point);
            }
            let fixed = DiagramSeed::from_result(&point)?;
            let [t, p, d] = values(&at);
            let [ft, fp, fd] = values(&fixed);
            let diff = differences(values(&at), values(&fixed));
            let [dt, dp, dd] = diff;
            let [a, b] = [&at, &fixed].map(|s| &s.phases[0].composition);
            let lw = line.work_consumed;
            eprintln!(
                "G2,{leg},{i},{x},{},{t},{p},{d},{},{},{ft},{fp},{fd},{},{},{dt},{dp},{dd},{},{},{},{},{},{}",
                a[1],
                b[0],
                b[1],
                line.residual_norm,
                point.residual_norm,
                lw.iterations,
                lw.attempts,
                work.iterations,
                work.attempts,
                path.attempts,
                path.retries
            );
            assert!(
                [&at, &fixed].iter().all(|s| s.phases.len() == 1
                    && s.phases[0].kind == Liquid
                    && s.phases[0].composition.len() == 2),
                "phase identity changed"
            );
            ok &= admitted(line, true)
                && admitted(&point, false)
                && work.iterations > 0
                && previous.is_none_or(|old| x > old)
                && a.iter().zip(b).all(|(u, v)| (u - v).abs() <= 1e-12)
                && diff.iter().all(|&v| v <= 1e-10);
            previous = Some(x);
            if i == 0 || i + 1 == path.states.len() {
                let (target, t, p, d) = ETHANOL_BUTANE[if i == 0 { leg - 1 } else { leg }];
                let anchor = differences(values(&at), [t, p, d]);
                eprintln!("leg={leg} i={i} target={target} anchor={anchor:?}");
                ok &= (x - target).abs() <= 1e-12 && anchor.iter().all(|&v| v <= 1e-8);
            }
            if i == 0 {
                let control = differences(values(&end), values(&fixed));
                eprintln!("leg={leg} control={control:?}");
                ok &= control.iter().all(|&v| v > 1e-10);
            }
        }
        let Some(NullMode::Critical(c)) = &last.null_mode else {
            panic!("missing critical mode")
        };
        seed = CriticalSeed {
            state: end,
            mode: c.diagnostics.mode.clone(),
        };
    }
    assert!(ok, "G2 critical line comparison failed");
    Ok(())
}

#[test]
fn both_endpoints() {
    use epcsaft_eq::problem::PhaseKind::Vapor;
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    // The lower-side falsifier uses a manufactured reciprocal-temperature
    // interaction on the packet model. It is not a packet-7 prediction.
    for (m, side, t, p, x1, x2, d1, d2, target, xc, tc, pc, dc) in [
        (
            try_packet(false),
            EndpointSide::Upper,
            415.642,
            511340.,
            0.87383,
            0.8832,
            33672.,
            34583.,
            415.68,
            0.8785825,
            415.39,
            1850000.,
            34174.,
        ),
        (
            try_lower(),
            EndpointSide::Lower,
            416.165,
            519029.,
            0.87082,
            0.88609,
            33370.,
            34854.,
            416.13,
            0.878615,
            416.2,
            1527000.,
            34142.,
        ),
    ] {
        let Some(m) = m else { continue };
        let llv = DiagramSeed {
            temperature: t,
            pressure: p,
            phases: vec![
                phase(Liquid, x1, d1),
                phase(Liquid, x2, d2),
                phase(Vapor, 0.7523, 157.),
            ],
        };
        let mut line = opts(Temperature, target);
        line.arc.sign = (target - t).signum();
        let mut out = SegmentResult::default();
        three_phase_line(b, &m, &llv, FixedSection::Neither, &line, w, &mut out).unwrap();
        assert!(
            out.path.success(),
            "{:?} {:?}",
            out.path.stop,
            out.path.failure
        );
        let near = out.path.states.last().unwrap();
        let neighbor = AdjacentTemperature::from_result(near).unwrap();
        let seed =
            CriticalSeed::from_pair(&DiagramSeed::from_result(near).unwrap(), [0, 1]).unwrap();
        let a =
            critical_endpoint(b, &m, &seed, [Liquid, Liquid], &[neighbor], line.floor, w).unwrap();
        assert!(
            a.result.success,
            "{:?} {:?}",
            a.result.failure, a.result.raw_residuals
        );
        assert_eq!(a.side, side);
        // Exchange component coordinates and approach the neighbor in
        // reverse arclength orientation. Endpoint labels use temperature.
        let Some(rev) = (if side == EndpointSide::Upper {
            try_packet_order(false, true)
        } else {
            try_lower_order(true)
        }) else {
            continue;
        };
        let mut back = DiagramSeed::from_result(near).unwrap();
        for f in &mut back.phases {
            f.composition.reverse();
        }
        let mut backward = opts(Temperature, t);
        backward.arc.sign = -line.arc.sign;
        let mut trace = SegmentResult::default();
        three_phase_line(
            b,
            &rev,
            &back,
            FixedSection::Neither,
            &backward,
            w,
            &mut trace,
        )
        .unwrap();
        assert!(trace.path.success(), "{:?}", trace.path.failure);
        let other = trace.path.states.last().unwrap();
        let reversed = critical_endpoint(
            b,
            &rev,
            &CriticalSeed::from_pair(&DiagramSeed::from_result(other).unwrap(), [1, 0]).unwrap(),
            [Liquid; 2],
            &[AdjacentTemperature::from_result(other).unwrap()],
            line.floor,
            w,
        )
        .unwrap();
        assert!(reversed.result.success, "{:?}", reversed.result.failure);
        assert_eq!(
            (reversed.side, reversed.pair, reversed.spectator),
            (side, a.pair, a.spectator)
        );
        let bwd = DiagramSeed::from_result(&reversed.result).unwrap();
        let fwd = DiagramSeed::from_result(&a.result).unwrap();
        same(bwd.pressure, fwd.pressure);
        same(bwd.temperature, fwd.temperature);
        for (p, q) in bwd.phases.iter().zip(&fwd.phases) {
            same(p.composition[1], q.composition[0]);
            same(p.density, q.density);
        }
        let mut cl = SegmentResult::default();
        let start = CriticalSeed {
            state: DiagramSeed {
                temperature: tc,
                pressure: pc,
                phases: vec![phase(Liquid, xc, dc)],
            },
            mode: vec![],
        };
        let mut path = opts(Lever(0), -0.000002);
        let mut vapor = gibbs::phase(Vapor, Free, &[0, 1]);
        vapor.composition_guess = vec![0.75, 0.25];
        path.monitor = Some(MonitorOptions {
            cadence: 1,
            searches: 100,
            trials: 100,
            phases: Some(vec![vapor]),
        });
        path.arc.sign = -1.;
        critical_line(b, &m, &start, &path, w, &mut cl).unwrap();
        assert!(cl.path.arc.bracket.is_some());
        let (_, minimum) = cl
            .monitor
            .minima
            .iter()
            .find(|(_, m)| m.distance < -m.error)
            .unwrap_or_else(|| {
                panic!(
                    "{:?} {:?} {:?} {:?}",
                    cl.path.stop,
                    cl.path.failure,
                    cl.monitor
                        .minima
                        .iter()
                        .map(|(_, m)| m.distance)
                        .collect::<Vec<_>>(),
                    cl.monitor
                        .scans
                        .iter()
                        .map(|s| &s.report.message)
                        .collect::<Vec<_>>()
                )
            });
        assert!(cl.monitor.minima.iter().any(|(_, m)| m.distance > m.error));
        let mut state = DiagramSeed::from_result(cl.path.states.last().unwrap()).unwrap();
        state.phases.push(PhaseSeed {
            kind: minimum.trial.phase.kind,
            composition: minimum.trial.composition.clone(),
            density: minimum.trial.quantities["molar_density_mol_m3"],
        });
        let c = critical_endpoint(
            b,
            &m,
            &CriticalSeed {
                state,
                mode: vec![],
            },
            [Liquid, Vapor], // Incoming pure-line label, not the endpoint pair.
            &[neighbor],
            line.floor,
            w,
        )
        .unwrap();
        assert!(
            c.result.success,
            "{:?} {:?}",
            c.result.failure, c.result.raw_residuals
        );
        assert_eq!((c.side, c.pair, c.spectator), (side, a.pair, Vapor));
        let from_line = DiagramSeed::from_result(&c.result).unwrap();
        let from_three = DiagramSeed::from_result(&a.result).unwrap();
        let mut critical = from_three.clone();
        critical.phases.truncate(1);
        let independent = mixture_critical_point(
            b,
            &m,
            &CriticalSeed {
                state: critical,
                mode: vec![],
            },
            w,
        )
        .unwrap();
        assert!(independent.success, "{:?}", independent.failure);
        let check = DiagramSeed::from_result(&independent).unwrap();
        same(check.temperature, from_three.temperature);
        same(check.pressure, from_three.pressure);
        // A conventional bubble calculation fixes the critical composition
        // and T. Its vapor has zero inventory and its own density root.
        let mut a = gibbs::inputs(&m, from_three.phases[0].composition.clone());
        a.specification.temperature = Intensive::Fixed(from_three.temperature);
        a.specification.pressure = Intensive::Free(Some(from_three.pressure));
        let mut v = gibbs::phase(Vapor, AmountKind::Pinned(0.), &[0, 1]);
        v.composition_guess = from_three.phases[1].composition.clone();
        let bubble = gibbs::compile(
            &m,
            DeclaredTopology::new(gibbs::phase(Liquid, Free, &[0, 1]), vec![v]).unwrap(),
            a,
        );
        let other = solve_compiled(&bubble).unwrap();
        assert!(other.success, "{:?}", other.failure);
        let flash = DiagramSeed::from_result(&other).unwrap();
        same(flash.pressure, from_three.pressure);
        same(
            flash.phases[1].composition[0],
            from_three.phases[1].composition[0],
        );
        same(from_line.temperature, from_three.temperature);
        same(from_line.pressure, from_three.pressure);
        for (p, q) in from_line.phases.iter().zip(&from_three.phases) {
            same(p.density, q.density);
            same(p.composition[0], q.composition[0]);
        }
        if side == EndpointSide::Upper {
            let forward = fixed_temperature_points(&m, &out.path.states, 0);
            let backward = fixed_temperature_points(&rev, &trace.path.states, 1);
            assert!(
                forward && backward,
                "fixed-temperature three-phase comparison"
            );
        }
    }
}

// DiagramSeed reports sum(x)/V and x_i/sum(x), not the independent log coordinates.
// Project the row errors onto those physical quantities, including the free T column.
fn point_errors(r: &EquilibriumResult, intensive: layout::Coordinate) -> Option<Vec<f64>> {
    use sensitivity::{equilibrium_numerical_estimates, project_numerical_estimate};
    let at = r.state.as_ref()?;
    let c = &r.compiled;
    let e = equilibrium_numerical_estimates(&r.action_state())
        .inspect_err(|e| eprintln!("row estimate refused {e:?}"))
        .ok()?;
    let n = at.point.len();
    let mut g = math::Matrix::from_fn(1 + 3 * at.phases.len(), n, |_, _| 0.);
    let mut y = [at.point.clone(), vec![0.; n]];
    let control = vec![0.; rows::extended_control_width(c)];
    for j in 0..n {
        y[1][j] = 1.;
        let series = rows::evaluate_row_series(c, at, &y, &control)
            .inspect_err(|e| eprintln!("projection column {j} refused {e:?}"))
            .ok()?;
        y[1][j] = 0.;
        g[(0, j)] = match intensive {
            Temperature => *series.temperature.get(1)?,
            Pressure => *series.pressure.get(1)?,
            _ => return None,
        };
        for (p, f) in at.phases.iter().enumerate() {
            let d = &series.phase.get(1)?[p];
            let sum = f.composition.iter().sum::<f64>();
            let ds = d[2] + d[3];
            g[(1 + 3 * p, j)] = (ds - f.molar_density() * d[1]) / f.volume;
            for k in 0..2 {
                g[(2 + 3 * p + k, j)] = (d[2 + k] - f.composition[k] / sum * ds) / sum;
            }
        }
    }
    Some(
        project_numerical_estimate(&e, &g)
            .inspect_err(|e| eprintln!("projection refused {e:?}"))
            .ok()?
            .radius,
    )
}

fn paired_point(
    index: usize,
    x: f64,
    y: f64,
    allowance: f64,
    line_error: &Option<Vec<f64>>,
    point_error: &Option<Vec<f64>>,
) -> EquilibriumComparison {
    let estimate = |errors: &Option<Vec<f64>>| {
        let Some(e) = errors else {
            return NumericalEstimate::default();
        };
        let absolute = e[index];
        NumericalEstimate {
            absolute,
            chart: absolute,
            available: true,
            resolved: absolute.is_finite() && absolute >= 0. && absolute < x.abs().min(y.abs()),
            cause: String::new(),
        }
    };
    let ea = estimate(line_error);
    let eb = estimate(point_error);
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
    eprintln!(
        "paired delta={} left={ea:?} right={eb:?} cause={}",
        result.difference, result.cause
    );
    result
}

// Packet 7, extrapolated near the upper endpoint. Keep the two liquids in trace order.
fn fixed_temperature_points(
    m: &HelmholtzModel,
    states: &[EquilibriumResult],
    water: usize,
) -> bool {
    let ordered = |s: &DiagramSeed| {
        let [a, b, v] = s.phases.as_slice() else {
            return false;
        };
        [a.kind, b.kind, v.kind] == [Liquid, Liquid, Vapor]
            && s.phases.iter().all(|p| p.composition.len() == 2)
            && v.composition[water] < a.composition[water]
            && a.composition[water] < b.composition[water]
            && v.density < a.density
            && a.density < b.density
    };
    let mut ok = states.len() >= 2;
    let last = states.last().and_then(|r| DiagramSeed::from_result(r).ok());
    for (i, line) in states.iter().enumerate() {
        let label = format!("water={water} state={i}/{}", states.len());
        let solve = || -> Result<_, epcsaft_eq::problem::DeclaredError> {
            let s = DiagramSeed::from_result(line)?;
            let mut seed = s.clone();
            seed.pressure *= 1.0001;
            seed.phases[2].density *= 0.9999;
            let mut limits = DriverLimits::default();
            let point = three_phase_point(
                &mut PounceBackend,
                m,
                &seed,
                FixedSection::Temperature(seed.temperature),
                1e-5,
                &mut limits,
            )?;
            eprintln!(
                "{label} T={} residuals={:e},{:e} work={:?} failure={:?}",
                seed.temperature,
                line.residual_norm,
                point.residual_norm,
                limits.consumed,
                point.failure
            );
            let at = DiagramSeed::from_result(&point)?;
            Ok((point, at, s))
        };
        let (point, at, s) = match solve() {
            Ok(solved) => solved,
            Err(err) => {
                eprintln!("{label} {err:?}");
                ok = false;
                continue;
            }
        };
        for (r, state, free_t) in [(line, &s, true), (&point, &at, false)] {
            let layout = r.compiled.layout();
            ok &= r.success
                && r.residual_norm <= 1e-10
                && layout.column(Temperature).is_some() == free_t
                && layout.column(Pressure).is_some()
                && state.temperature.to_bits() == s.temperature.to_bits()
                && ordered(state);
        }
        if !ordered(&at) || !ordered(&s) {
            continue;
        }
        let point_error = std::cell::LazyCell::new(|| point_errors(&point, Pressure));
        let mut compare = |r: &EquilibriumResult, a: &DiagramSeed, control: bool| {
            let line_error = std::cell::LazyCell::new(|| point_errors(r, Pressure));
            let mut worst = (0., String::new());
            let mut check = |index: usize, name: String, x: f64, y: f64, required: bool| {
                let delta = (x - y).abs();
                let scale = x.abs().max(y.abs());
                let rel = delta / scale;
                let allowance = 1e-10 * scale;
                eprintln!("{label} control={control} {name} {x} {y} {rel:e}");
                if rel > worst.0 {
                    worst = (rel, name.clone());
                }
                if !x.is_finite() || !y.is_finite() {
                    ok = false;
                    return;
                }
                if delta <= allowance || (control && !required) {
                    ok &= !control || !required;
                    return;
                }
                eprintln!("{label} control={control} paired {name}");
                let result = paired_point(index, x, y, allowance, &line_error, &point_error);
                ok &= if control {
                    matches!(result.cause, "outside_estimates" | "ordinary_achievable")
                } else {
                    result.judgment == "estimated_error"
                };
            };
            check(0, "P".into(), a.pressure, at.pressure, true);
            for (j, (p, q)) in a.phases.iter().zip(&at.phases).enumerate() {
                check(1 + 3 * j, format!("rho{j}"), p.density, q.density, j < 2);
                for k in 0..2 {
                    check(
                        2 + 3 * j + k,
                        format!("x{j}{k}"),
                        p.composition[k],
                        q.composition[k],
                        j < 2 && k == water,
                    );
                }
            }
            eprintln!("{label} control={control} worst={} {:e}", worst.1, worst.0);
        };
        compare(line, &s, false);
        if i == 0
            && let Some(last) = last.as_ref().filter(|s| ordered(s))
        {
            compare(states.last().unwrap(), last, true);
        }
    }
    ok
}

#[test]
fn retained_branch_rejections_and_rank() {
    use epcsaft_eq::{declared::Section, problem::PhaseKind::Vapor};
    let Some(m) = try_packet(false) else { return };
    let b = &mut PounceBackend;
    let w = &mut DriverLimits::default();
    let mut seed = CriticalSeed {
        state: DiagramSeed {
            temperature: 415.69,
            pressure: 512036.,
            phases: vec![phase(Liquid, 0.87858, 34126.), phase(Vapor, 0.7523, 155.79)],
        },
        mode: vec![],
    };
    let ep = critical_endpoint(b, &m, &seed, [Liquid; 2], &[], 1e-5, w)
        .unwrap()
        .result;
    assert!(ep.success);
    let exact = DiagramSeed::from_result(&ep).unwrap();
    for wrong in 0..2 {
        let mut start = ep.warm_start();
        start.anchors = exact.phases.iter().map(|f| f.density).collect();
        start.anchors[wrong] *= 1.1;
        let failed = solve_policy(&ep.compiled, &start, b, w, None, false, false).unwrap();
        assert!(!failed.success && failed.converged && failed.null_mode.is_none());
        assert!(
            format!("{:?}", failed.failure)
                .to_lowercase()
                .contains("density")
        );
    }
    seed.state = exact;
    seed.state.phases[1].kind = Liquid;
    let wrong = critical_endpoint(b, &m, &seed, [Liquid; 2], &[], 1e-5, w)
        .unwrap()
        .result;
    assert!(!wrong.success && wrong.converged && wrong.null_mode.is_none());
    assert!(
        format!("{:?}", wrong.failure).contains("density"),
        "{:?}",
        wrong.failure
    );
    seed.state.phases.truncate(1);
    let mut line = SegmentResult::default();
    critical_line(b, &m, &seed, &opts(Lever(0), 0.0001), w, &mut line).unwrap();
    let r = &line.path.states[0];
    let mut s = Section {
        origin: r.coordinates().to_vec(),
        normal: vec![0.; r.coordinates().len()],
    };
    for i in 0..2 {
        let j = r.compiled.layout().column(Mode(i)).unwrap();
        s.normal[j] = s.origin[j];
    }
    let deficient = r.compiled.with_section(s.clone()).unwrap();
    let failed = solve_policy(
        &deficient,
        &StartPoint::coordinates(s.origin),
        b,
        w,
        None,
        false,
        false,
    )
    .unwrap();
    assert!(!failed.success && failed.failure.is_some());
    assert!(
        matches!(failed.null_mode,Some(NullMode::Critical(ref r)) if r.diagnostics.rank<r.diagnostics.dimension)
    );
}

#[test]
fn critical_derivative_ladders() {
    use epcsaft_eq::{problem::SolvedStateObservableKind, rows::*, sensitivity::*};
    let m = gross(&[0, 2]);
    let d = SolvedStateActionDirection {
        feed_amounts_mol: vec![1., -1.],
        ..Default::default()
    };
    let o = [
        SolvedStateObservable::new(SolvedStateObservableKind::Temperature),
        SolvedStateObservable::new(SolvedStateObservableKind::Pressure),
        SolvedStateObservable::new(SolvedStateObservableKind::PhaseMolarDensity),
    ];
    let h = f64::EPSILON.powf(0.2);
    // Neighbours below x = 0.25 only verify the derivative at the anchor.
    let checks = [(0.5, 468., 6263000., 5210.), ETHANOL_BUTANE[0]].map(
        |(x, temperature, pressure, density)| {
            let solve = |composition| {
                let r = mixture_critical_point(
                    &mut PounceBackend,
                    &m,
                    &CriticalSeed {
                        state: DiagramSeed {
                            temperature,
                            pressure,
                            phases: vec![phase(Liquid, composition, density)],
                        },
                        mode: vec![],
                    },
                    &mut DriverLimits::default(),
                )
                .unwrap();
                let accepted = matches!(&r.null_mode, Some(NullMode::Critical(c)) if c.accepted());
                eprintln!(
                    "x={composition} state={:?} scaled_residual={:e} success={} accepted={accepted}",
                    DiagramSeed::from_result(&r), r.residual_norm, r.success
                );
                assert!(r.success && accepted, "{:?}", r.failure);
                r
            };
            let center = solve(x);
            let second = solved_state_actions(&center.action_state(), &o, &[d.clone(), d.clone()]).unwrap();
            let samples = [-2., -1., 1., 2.].map(|v| {
                solved_state_actions(
                    &solve(x + h * v).action_state(),
                    &o,
                    std::slice::from_ref(&d),
                )
                .unwrap()
            });
            let comparisons = [0, 1, 2].map(|i| {
                let [a, b, c, e] = samples.each_ref().map(|v| {
                    let first = v.results[i].action.unwrap();
                    assert_ne!(first, 0., "x={x} {:?}", o[i].kind);
                    first
                });
                let approx = (8. * (c - b) - (e - a)) / (12. * h);
                let exact = second.results[i].action.unwrap();
                let limit = if x == 0.5 && i < 2 { 1e-8 } else { 1e-6 };
                (exact, approx, limit)
            });
            (x, center, comparisons)
        },
    );
    let mut agree = true;
    for (x, _, comparisons) in &checks {
        for (i, &(exact, approx, limit)) in comparisons.iter().enumerate() {
            let error = (approx / exact - 1.).abs();
            eprintln!(
                "x={x} {:?} exact={exact:e} estimate={approx:e} error={error:e} limit={limit:e}",
                o[i].kind
            );
            agree &= error < limit;
        }
    }
    assert!(agree);
    let seed = CriticalSeed {
        state: DiagramSeed::from_result(&checks[0].1).unwrap(),
        mode: vec![],
    };
    // Release composition at fixed temperature. Check d²P/dT²
    // against the independent first actions at neighboring sections.
    let section = |t| {
        critical_section(
            &mut PounceBackend,
            &m,
            &seed,
            FixedSection::Temperature(t),
            1e-5,
            &mut DriverLimits::default(),
        )
        .unwrap()
    };
    let dt = SolvedStateActionDirection {
        temperature_k: 1.,
        ..Default::default()
    };
    let t = seed.state.temperature;
    let pressure = &o[1..2];
    let q = solved_state_actions(
        &section(t).action_state(),
        pressure,
        &[dt.clone(), dt.clone()],
    )
    .unwrap();
    let step = t * h / 2.;
    let [a, b, c, d] = [-2., -1., 1., 2.].map(|v| {
        solved_state_actions(
            &section(t + step * v).action_state(),
            pressure,
            std::slice::from_ref(&dt),
        )
        .unwrap()
        .results[0]
            .action
            .unwrap()
    });
    let approx = (8. * (c - b) - (d - a)) / (12. * step);
    assert!((approx / q.results[0].action.unwrap() - 1.).abs() < 1e-8);
    let c = critical_cell(&m, &seed, FixedSection::Neither, 1e-5, Some(Lever(0))).unwrap();
    let mut y = epcsaft_eq::boundary::boundary_start(&c)
        .unwrap()
        .coordinates;
    y[c.layout().column(Lever(0)).unwrap()] = 0.03;
    y[c.layout().column(Mode(0)).unwrap()] += 0.025;
    let at = prepare_point(&c, &y, Default::default()).unwrap();
    let n = y.len();
    let lambda = (1..=n).map(|i| i as f64 / n as f64).collect::<Vec<_>>();
    let jac = jacobian_at(&c, &at, false).unwrap();
    let hess = hessian_at(&c, &at, &lambda).unwrap();
    for j in 0..n {
        let step = h * y[j].abs().max(1.);
        let samples = [-2., -1., 1., 2.].map(|s| {
            let mut z = y.clone();
            z[j] += step * s;
            let p = prepare_point(&c, &z, Default::default()).unwrap();
            let mut rows = evaluate_at(&c, &p).unwrap().values;
            let jac = jacobian_at(&c, &p, false).unwrap();
            rows.extend((0..n).map(|i| {
                lambda
                    .iter()
                    .enumerate()
                    .map(|(k, w)| w * jac[k * n + i])
                    .sum::<f64>()
            }));
            rows
        });
        for (k, exact) in [jac.as_slice(), hess.as_slice()].iter().enumerate() {
            for i in 0..n {
                let [a, b, c, d] = samples.each_ref().map(|s| s[k * n + i]);
                let approx = (8. * (c - b) - (d - a)) / (12. * step);
                assert!(
                    (approx - exact[i * n + j]).abs() <= 1e-8 * exact[i * n + j].abs().max(1.),
                    "{k} {i} {j} {approx} {}",
                    exact[i * n + j]
                );
            }
        }
    }
}
#[test]
fn censored_topology() {
    use Node::*;
    use epcsaft_eq::{continuation::ArcLimit, problem::PhaseKind::Vapor};
    let edge = |from, to| Edge {
        from,
        to,
        connection: Connection::Critical([Liquid, Vapor]),
        trace: 0,
    };
    let mut g = Connectivity {
        edges: vec![edge(Pure(1), Bound(Pressure))],
        ..Default::default()
    };
    assert_eq!(g.classify().compatible.len(), 6);
    assert!(g.classify().unique.is_none());
    g.edges.push(edge(Pure(0), Endpoint(0)));
    g.sides.push(EndpointSide::Upper);
    assert!(g.classify().compatible.contains(&ScottType::III));
    assert!(g.classify().unique.is_none());
    g.edges[0] = edge(Pure(1), Endpoint(1));
    g.edges.push(Edge {
        from: ThreePhase(0),
        to: Bound(Temperature),
        connection: Connection::ThreePhase,
        trace: 2,
    });
    g.sides.push(EndpointSide::Lower);
    assert_eq!(g.classify().compatible, [ScottType::IV, ScottType::V]);
    assert!(g.classify().unique.is_none());
    g.edges.pop();
    for i in 0..2 {
        g.edges.push(Edge {
            from: ThreePhase(0),
            to: Endpoint(i),
            connection: Connection::ThreePhase,
            trace: i + 2,
        });
    }
    assert_eq!(g.classify().unique, Some(ScottType::V));
    let o = DiagramOptions {
        line: opts(Lever(0), 0.5),
        feeds: vec![],
        seeds: vec![],
        discovery: Default::default(),
        max_searches: 0,
        max_branches: 10,
    };
    let mut out = GlobalDiagram::default();
    global_phase_diagram(
        &mut PounceBackend,
        &gross(&[0, 1]),
        [&gross(&[0]), &gross(&[1])],
        &[],
        &o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    assert_eq!(out.graph.exhausted, Some(ArcLimit::Searches));
    assert_eq!(out.work, Work::default());
    assert!(out.classification().undetermined && out.classification().unique.is_none());
}

#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;

#[test]
fn unstable_roots_do_not_recover_at_null_admission() {
    use epcsaft_eq::problem::PhaseKind::Vapor;
    use epcsaft_props::HelmholtzModel;
    // Symmetric demixing mode. The antisymmetric cubic vanishes identically
    // at x=1/2, including when a mechanical slope has the wrong sign.
    for (k, d, e, t, cause, index) in [
        (0.4, 5500., 20000., 130., "mechanical slope / RT", 0),
        (0.3, 14395., 14360., 148.91, "mechanical slope / RT", 1),
        (0.8, 5500., 20000., 130., "local phase instability", 1),
    ] {
        let mut p = gibbs::model(&[0, 0]).parameters().clone();
        p.segment_count[1] = p.segment_count[0];
        p.sigma_constant[1] = p.sigma_constant[0];
        p.dispersion_energy_over_k[1] = p.dispersion_energy_over_k[0];
        p.k_ij[1] = k;
        p.k_ij[2] = k;
        let m = HelmholtzModel::new(p, vec![]).unwrap();
        let seed = CriticalSeed {
            state: DiagramSeed {
                temperature: t,
                pressure: 2e6,
                phases: vec![
                    phase(if d < e { Vapor } else { Liquid }, 0.5, d),
                    phase(if d < e { Liquid } else { Vapor }, 0.5, e),
                ],
            },
            mode: vec![1., -1.],
        };
        let r = critical_endpoint(
            &mut PounceBackend,
            &m,
            &seed,
            [Liquid, Vapor],
            &[],
            1e-5,
            &mut DriverLimits::default(),
        )
        .unwrap()
        .result;
        assert!(
            r.converged && !r.success && r.null_mode.is_none(),
            "{:?}",
            r.failure
        );
        if index == 0 {
            let mut state = DiagramSeed::from_result(&r).unwrap();
            state.phases.truncate(1);
            let single = mixture_critical_point(
                &mut PounceBackend,
                &m,
                &CriticalSeed {
                    state,
                    mode: seed.mode.clone(),
                },
                &mut DriverLimits::default(),
            )
            .unwrap();
            assert!(
                single.converged && !single.success && single.null_mode.is_none(),
                "{:?}",
                single.failure
            );
            assert!(format!("{:?}", single.failure).contains("mechanical slope / RT"));
        }
        let msg = format!("{:?}", r.failure);
        assert!(
            msg.contains(cause) && msg.contains(&format!(", {index}, -")),
            "{msg}"
        );
    }
}
#[test]
fn admissible_phase_zero_spectrum_and_side() {
    use epcsaft_eq::problem::PhaseKind::Vapor;
    use epcsaft_props::density::*;
    for (m, x, t, p, d) in [
        (try_packet(false), 0.88, 410., 20000000., 34000.),
        (Some(gross(&[0, 2])), 0.5, 468., 6263000., 5200.),
    ] {
        let Some(m) = m else { continue };
        let seed = CriticalSeed {
            state: DiagramSeed {
                temperature: t,
                pressure: p,
                phases: vec![phase(Vapor, x, d)],
            },
            mode: vec![],
        };
        let r = mixture_critical_point(&mut PounceBackend, &m, &seed, &mut DriverLimits::default())
            .unwrap();
        assert!(
            r.success && matches!(r.null_mode, Some(NullMode::Critical(_))),
            "{:?}",
            r.failure
        );
        let at = r.state.as_ref().unwrap();
        let f = &at.phases[0];
        if x == 0.5 {
            let sp = spinodal::HelmholtzSpectrum::from_hessian(
                &f.derivative,
                &f.composition,
                &at.feed,
                None,
                math::JacobiControls {
                    tolerance: f64::EPSILON,
                    max_sweeps: 100,
                },
            )
            .unwrap();
            assert!(
                sp.eigenvalues[0] < -sp.band
                    && sp.eigenvalues[0].abs() < r.compiled.inputs().policy.tolerances.row
            );
        } else {
            let branch = DensityBranch::Vapor;
            let root = m
                .density_root(
                    at.temperature,
                    f.pressure,
                    &f.composition,
                    DensityRequest {
                        branch,
                        ..Default::default()
                    },
                )
                .unwrap();
            assert!(
                root.density_loop
                    .density_reference_refusal(root.branch, root.molar_density, branch)
                    .is_some()
            );
        }
    }
}
#[test]
fn pure_critical_lifts_refine_before_connecting() {
    let mut line = opts(Lever(0), 0.1);
    line.arc.target = None;
    line.arc.options.max_steps = 2;
    let o = DiagramOptions {
        line,
        seeds: vec![],
        feeds: vec![],
        discovery: Default::default(),
        max_searches: 3,
        max_branches: 3,
    };
    let mut out = GlobalDiagram::default();
    global_phase_diagram(
        &mut PounceBackend,
        &gross(&[0, 2]),
        [&gross(&[0]), &gross(&[2])],
        &[],
        &o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    assert_eq!(out.lifts.len(), 6);
    assert!(out.pure_connections.iter().all(Option::is_some));
    assert!(out.lines[0].path.states.len() > 1);
    assert!(out.classification().undetermined);
}

fn global(
    m: &HelmholtzModel,
    pure: [&HelmholtzModel; 2],
    temps: &[f64],
    o: &DiagramOptions,
) -> GlobalDiagram {
    let mut out = GlobalDiagram::default();
    let mut work = DriverLimits::default();
    global_phase_diagram(&mut PounceBackend, m, pure, temps, o, &mut work, &mut out).unwrap();
    assert_eq!(out.work, work.budget_spent());
    assert!(
        out.lines.len() + out.sections.iter().map(|s| s.branches.len()).sum::<usize>()
            <= o.max_branches
    );
    assert!(out.sections.iter().map(|s| s.searches.len()).sum::<usize>() <= o.max_searches);
    out
}

#[test]
fn global_endpoints() {
    use epcsaft_eq::characteristic::ContinuationStop;
    let Some((binary, pure)) = try_binary_with_pure() else {
        return;
    };
    let pure = pure.each_ref();
    for monitored in [false, true] {
        let mut o = diagram_options(monitored);
        if let Some(m) = &mut o.line.monitor {
            m.cadence = 10;
        }
        o.line.arc.temperature[0] = 364.2;
        o.seeds.push(packet_triple());
        let later: &[f64] = if monitored {
            o.max_searches = 1;
            &[365., 370.]
        } else {
            &[]
        };
        let out = global(&binary, pure, later, &o);
        let mut lines = out
            .graph
            .edges
            .iter()
            .filter(|e| e.from == Node::ThreePhase(0));
        let exit = lines.next().unwrap();
        assert_eq!(exit.to, Node::Bound(Temperature));
        assert_eq!(
            out.lines[exit.trace].path.stop,
            ContinuationStop::LeftDomain
        );
        assert_eq!(out.lines[exit.trace].path.states.len(), 1);
        let up = lines.next().unwrap();
        assert_eq!(up.to, Node::Endpoint(0));
        assert_eq!(!out.lines[up.trace].monitor.scans.is_empty(), monitored);
        assert_eq!(out.graph.sides, [EndpointSide::Upper]);
        let ep = &out.endpoints[out.endpoint_nodes[0]];
        assert!(ep.result.success && ep.pair == [Liquid; 2]);
        assert_eq!(
            out.graph.exhausted,
            monitored.then_some(continuation::ArcLimit::Searches)
        );
        assert_eq!(out.sections.len(), 1);
        assert!(
            out.sections[0]
                .branches
                .iter()
                .all(|b| b.incident.is_none())
        );
        assert!(
            out.sections[0]
                .points
                .iter()
                .all(|p| p.kind != SpecialPoint::Heteroazeotrope)
        );
        assert!(out.classification().undetermined);
    }
    let mut o = diagram_options(false);
    o.line.arc.temperature[0] = 416.;
    o.seeds.push(DiagramSeed {
        temperature: 416.165,
        pressure: 519029.,
        phases: vec![
            phase(Liquid, 0.87082, 33370.),
            phase(Liquid, 0.88609, 34854.),
            phase(Vapor, 0.7523, 157.),
        ],
    });
    let Some(lower) = try_lower() else { return };
    let out = global(&lower, pure, &[416.165], &o);
    assert_eq!(out.graph.sides, [EndpointSide::Lower, EndpointSide::Upper]);
    let ep = &out.endpoints[out.endpoint_nodes[0]];
    assert!(ep.result.success && ep.pair == [Liquid; 2] && ep.spectator == Vapor);
    assert!(ep.adjacent[0].kelvin > ep.result.state.as_ref().unwrap().temperature);
    assert!(
        out.graph
            .edges
            .iter()
            .any(|e| e.from == Node::ThreePhase(0) && e.to == Node::Endpoint(0))
    );
}

/// Accepted methane/n-pentane L1-V-L2 states below the UCEP (Gross and
/// Sadowski 2001 parameters, k_ij = 0). T in K, P in Pa, density in mol/m³.
fn low_t_triples() -> [DiagramSeed; 4] {
    [
        (
            115.99700657451514,
            129525.89213500067,
            [
                (0.7034874005709355, 18526.830331636313),
                (0.9999999995820432, 139.7083856703315),
                (0.6832923339089306, 18161.198172531167),
            ],
            [0.2965125994290646, 4.17956837034837e-10, 0.3167076660910694],
        ),
        (
            115.91769360920082,
            128784.35001214467,
            [
                (0.7189461580279467, 18819.527805328747),
                (0.9999999995904554, 138.9809040561705),
                (0.6668389090356602, 17876.31875345229),
            ],
            [
                0.2810538419720534,
                4.095446223910744e-10,
                0.3331610909643397,
            ],
        ),
        (
            115.96488243533786,
            129225.17187356541,
            [
                (0.7115086274459319, 18677.258608349643),
                (0.9999999995854696, 139.4134124114161),
                (0.6748680793302636, 18013.935937824783),
            ],
            [
                0.28849137255406804,
                4.145304219201284e-10,
                0.3251319206697364,
            ],
        ),
        (
            115.9995504888242,
            129549.72794635195,
            [
                (0.7025411142832311, 18509.284543433314),
                (0.9999999995817707, 139.73176334083527),
                (0.6842705451498002, 18178.493270584604),
            ],
            [
                0.2974588857167688,
                4.182292998854904e-10,
                0.31572945485019965,
            ],
        ),
    ]
    .map(|(temperature, pressure, phases, pentane)| DiagramSeed {
        temperature,
        pressure,
        phases: phases
            .into_iter()
            .zip(pentane)
            .zip([Liquid, Vapor, Liquid])
            .map(|(((x, density), y), kind)| PhaseSeed {
                kind,
                composition: vec![x, y],
                density,
            })
            .collect(),
    })
}
const METHANE: (f64, f64, f64) = (1., 3.7039, 150.03);
const PENTANE: (f64, f64, f64) = (2.6896, 3.7729, 231.2);
/// The path metric uses the bounds, so each pair gives different steps.
const LOW_T_BOUNDS: [([f64; 2], [f64; 2]); 2] =
    [([100., 1000.], [1., 2e8]), ([115.8, 117.], [1., 1e6])];

fn low_t_options(monitored: bool, (t, p): ([f64; 2], [f64; 2])) -> LineOptions {
    let mut o = opts(Temperature, 0.);
    o.arc.target = None;
    o.arc.temperature = t;
    o.arc.pressure = p;
    o.arc.maximum_step = 0.2;
    o.monitor = monitored.then_some(MonitorOptions {
        cadence: 10,
        searches: 10000,
        trials: 100000,
        phases: None,
    });
    o
}
// F-P3.4. The two-liquid path has no vapor and does no trial work. The
// separate critical candidate cannot establish connectivity or passage.
fn record_cell(label: &str, r: &EquilibriumResult) {
    eprintln!(
        "{label} success={} state={:?} amounts={:?} coordinates={:?} norm={} scaled={:?} raw={:?} unstable={} minimum={:?} band={:?} topology={:?} work={:?} attempts={:?} first={:?} numerical={:?} failure={:?} estimate={:?}",
        r.success,
        DiagramSeed::from_result(r),
        r.state
            .as_ref()
            .map(|s| s.phases.iter().map(|p| p.amount).collect::<Vec<_>>()),
        r.coordinates(),
        r.residual_norm,
        r.classified_residuals,
        r.raw_residuals,
        r.unstable,
        r.reduced_hessian_equilibrated,
        r.reduced_hessian_band,
        r.topology_event,
        r.work_consumed,
        r.attempts,
        r.first_failure,
        r.first_numerical_failure,
        r.failure,
        r.estimate_failure
    );
}

fn fixed_pressure_pair(
    m: &HelmholtzModel,
    z: &[f64],
    s: &DiagramSeed,
) -> Result<EquilibriumResult, DeclaredError> {
    eprintln!("fixed-P cold seed={s:?} feed={z:?}");
    let mut a = gibbs::inputs(m, z.to_vec());
    a.specification.temperature = Intensive::Free(Some(s.temperature));
    a.specification.pressure = Intensive::Fixed(s.pressure);
    let liquid = |f: &PhaseSeed, amount| {
        let mut p = gibbs::phase(Liquid, amount, &[0, 1]);
        p.name = if amount == Free { "feed" } else { "incipient" }.into();
        p.composition_guess = f.composition.clone();
        p.packing_guess = Some(
            f.density
                * m.packing_fraction_coefficient(s.temperature, &f.composition)
                    .map_err(|e| DeclaredError::InvalidInput(format!("{e:?}")))?,
        );
        Ok::<_, DeclaredError>(p)
    };
    let top = DeclaredTopology::new(
        liquid(&s.phases[0], Free)?,
        vec![liquid(&s.phases[1], AmountKind::Pinned(0.))?],
    )?;
    let c = compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::new(top, a)?,
    )?;
    let mut w = DriverLimits::default();
    let result = driver::try_solve_compiled(&c, &StartPoint::default(), &mut PounceBackend, &mut w);
    eprintln!(
        "fixed-P work={:?} refusal={:?}",
        w.consumed,
        result.as_ref().err()
    );
    if let Ok(r) = &result {
        record_cell("fixed-P", r);
    }
    result
}

fn pair_gap(a: &PhaseSeed, b: &PhaseSeed) -> f64 {
    a.composition
        .iter()
        .zip(&b.composition)
        .map(|(x, y)| (x - y).abs())
        .fold((a.density / b.density).ln().abs(), f64::max)
}

fn same_feed(f: &PhaseSeed, z: &[f64]) -> bool {
    f.composition.len() == z.len()
        && f.composition
            .iter()
            .zip(z)
            .all(|(&x, &y)| x.is_finite() && (x - y).abs() <= 1e-10 * x.abs().max(y.abs()))
}

fn admitted_pair(r: &EquilibriumResult, s: &DiagramSeed, z: &[f64]) -> bool {
    matches!(s.phases.as_slice(), [a,b] if a.kind == Liquid && b.kind == Liquid
        && same_feed(a,z) && pair_gap(a,b) > epcsaft_core::numerical_policy::PHASE_COINCIDENCE_DISTANCE.value)
        && r.success
        && !r.unstable
        && r.residual_norm <= 1e-10
        && r.state.as_ref().is_some_and(|at| at.phases[1].amount == 0.)
        && r.compiled.phases()[0].amount == Free
        && r.compiled.phases()[1].amount == AmountKind::Pinned(0.)
}

// Compare by declaration index. Only a direct miss needs the two projections,
// each on its original cell. None means there was no usable comparison.
fn compare_pair(
    line: &EquilibriumResult,
    point: &EquilibriumResult,
    z: &[f64],
    control: bool,
) -> Option<bool> {
    let a = DiagramSeed::from_result(line).ok()?;
    let b = DiagramSeed::from_result(point).ok()?;
    if !admitted_pair(line, &a, z) || !admitted_pair(point, &b, z) {
        eprintln!(
            "control={control} undecided pair gaps={},{}",
            pair_gap(&a.phases[0], &a.phases[1]),
            pair_gap(&b.phases[0], &b.phases[1])
        );
        return None;
    }
    let left = std::cell::LazyCell::new(|| point_errors(line, Temperature));
    let right = std::cell::LazyCell::new(|| point_errors(point, Temperature));
    let mut ok = control || a.pressure == b.pressure;
    let (u, v) = (&a.phases[1].composition, &b.phases[1].composition);
    for (i, name, x, y) in [
        (0, "T", a.temperature, b.temperature),
        (1, "rho0", a.phases[0].density, b.phases[0].density),
        (4, "rho1", a.phases[1].density, b.phases[1].density),
        (5, "x10", u[0], v[0]),
        (6, "x11", u[1], v[1]),
    ] {
        if control && i > 4 {
            continue;
        }
        let scale = x.abs().max(y.abs());
        let delta = (x - y).abs();
        let allowance = 1e-10 * scale;
        eprintln!(
            "control={control} {name} path={x} fixed={y} relative={:e}",
            delta / scale
        );
        if !x.is_finite() || !y.is_finite() {
            ok = false;
        } else if delta <= allowance {
            ok &= !control;
        } else {
            let result = paired_point(i, x, y, allowance, &left, &right);
            ok &= if control {
                matches!(result.cause, "outside_estimates" | "ordinary_achievable")
            } else {
                result.judgment == "estimated_error"
            };
        }
    }
    Some(ok)
}

fn pair_searches(m: &HelmholtzModel, r: &EquilibriumResult) {
    use stability::*;
    let no_witness = |s: &StabilityReport| {
        s.completed
            && s.descent() == StabilityDescent::NoWitness
            && s.undecided().is_empty()
            && s.projection_failure.is_none()
    };
    let record_trials = |s: &StabilityReport| {
        for i in 0..s.trials.len() {
            if let Some(t) = s.optimizer(i) {
                record_cell(&format!("trial {i}"), t);
            }
        }
    };
    let mut w = DriverLimits::default();
    let options = GlobalStabilityOptions {
        full: Default::default(),
        restarts: 8,
        iterations: 2048,
        evaluations: 4096,
    };
    match stability_test_global(&mut PounceBackend, &r.compiled, r, &options, &mut w) {
        Ok(g) => {
            eprintln!(
                "Global Full descent={:?} undecided={:?} reasons={:?} no_witness={} full={:?}",
                g.full.descent(),
                g.full.undecided(),
                g.full.unresolved_reasons(),
                no_witness(&g.full),
                g.full
            );
            record_trials(&g.full);
            for i in 0..g.additional_witnesses.len() {
                if let Some(t) = g.additional_witness_optimizer(i) {
                    record_cell(&format!("added witness {i}"), t);
                }
            }
            eprintln!(
                "Global added={:?} restarts={} iterations={} evaluations={} unresolved={} exhausted={}",
                g.additional_witnesses,
                g.restarts,
                g.iterations,
                g.evaluations,
                g.unresolved,
                g.exhausted
            );
        }
        Err(e) => eprintln!("Global refused {e:?}"),
    }
    eprintln!("Global work={:?}", w.consumed);

    let Ok(s) = DiagramSeed::from_result(r) else {
        return;
    };
    let mid = s.phases[0]
        .composition
        .iter()
        .zip(&s.phases[1].composition)
        .map(|(x, y)| (x + y) / 2.)
        .collect();
    let mut a = gibbs::inputs(m, mid);
    a.specification.temperature = Intensive::Fixed(s.temperature);
    a.specification.pressure = Intensive::Fixed(s.pressure);
    let mut w = DriverLimits::default();
    let flash = discover_phases(&mut PounceBackend, m, &a, &Default::default(), &mut w);
    eprintln!("Full flash feed={:?} work={:?}", a.feed.values, w.consumed);
    match flash {
        Err(e) => eprintln!("Full flash refused {e:?}"),
        Ok(d) => {
            for (i, r) in d.declarations.iter().enumerate() {
                record_cell(&format!("flash declaration {i}"), r);
            }
            if let Some(r) = &d.candidate {
                record_cell("flash candidate", r);
            }
            for (i, s) in d.rounds.iter().enumerate() {
                eprintln!(
                    "flash round={i} descent={:?} undecided={:?} causes={:?}",
                    s.descent(),
                    s.undecided(),
                    s.unresolved_reasons()
                );
                record_trials(s);
            }
            let checked = d.completed()
                && d.candidate.as_ref().is_some_and(|c| {
                    c.success
                        && d.final_round
                            .and_then(|i| d.rounds.get(i))
                            .is_some_and(|s| {
                                s.parent_coordinates == c.coordinates() && no_witness(s)
                            })
                });
            eprintln!(
                "Full flash checked_no_witness={checked} termination={:?} message={} failures={:?} unsearched={:?} seeds={:?} roles={:?} final={:?} rounds={:?}",
                d.termination,
                d.message,
                d.failures,
                d.unsearched,
                d.declaration_attempt_coordinates,
                d.declaration_roles,
                d.final_round,
                d.rounds
            );
        }
    }
}

#[test]
fn fixed_feed_liquid_liquid_pt() -> Result<(), DeclaredError> {
    use continuation::*;
    let m = chains(&[METHANE, PENTANE], 0.);
    let mut triple = low_t_triples()[1].clone();
    // L1–V–L2 in the fixture. L2 is the methane-lean feed.
    triple.phases = vec![triple.phases[2].clone(), triple.phases[0].clone()];
    let x = triple.phases[0].composition[0];
    let z = [x, 1. - x];
    let start = fixed_pressure_pair(&m, &z, &triple)?;
    let initial = DiagramSeed::from_result(&start)?;
    eprintln!(
        "start T={} triple T={}",
        initial.temperature, triple.temperature
    );
    assert!(
        admitted_pair(&start, &initial, &z)
            && initial.temperature.is_finite()
            && (initial.temperature - triple.temperature).abs()
                <= 1e-10 * initial.temperature.max(triple.temperature),
        "start refused or off triple, boundary undecided"
    );

    let c = release_intensive(&start.compiled, Pressure)?;
    let seed = path_start(&c, &start.compiled, start.coordinates())?;
    let mut arc = low_t_options(false, LOW_T_BOUNDS[0]).arc;
    arc.initial_axis = Pressure;
    let mut path = ContinuationResult::default();
    let mut w = DriverLimits::default();
    let trace = trace_arclength_into(&mut PounceBackend, &c, &seed, &arc, &mut w, &mut path);
    eprintln!(
        "trace={trace:?} stop={:?} cause={:?} failure={:?} exhausted={:?} attempts={} retries={} work={:?} turns={:?} log={:?}",
        path.stop,
        path.cause,
        path.failure,
        path.arc.exhausted,
        path.attempts,
        path.retries,
        w.consumed,
        path.arc.turns,
        path.arc.log
    );
    for (kind, cells) in [
        ("accepted", &path.states),
        ("rejected", &path.rejected),
        ("auxiliary", &path.arc.auxiliary),
    ] {
        for (i, r) in cells.iter().enumerate() {
            record_cell(&format!("{kind} {i}"), r);
        }
    }
    let Some(last) = path.states.last() else {
        panic!("no accepted state, boundary undecided")
    };
    let end = DiagramSeed::from_result(last)?;
    let gap = pair_gap(&end.phases[0], &end.phases[1]);
    let approach = gap <= arc.options.envelope_straddle;
    eprintln!(
        "last T={} P={} separation={gap} approach={approach}",
        end.temperature, end.pressure
    );

    let mut matches = 0;
    let mut misses = 0;
    let mut control = None;
    for (i, r) in path.states.iter().enumerate() {
        let mut cold = DiagramSeed::from_result(r)?;
        let valid = admitted_pair(r, &cold, &z)
            && r.compiled.layout().column(Temperature).is_some()
            && r.compiled.layout().column(Pressure).is_some();
        eprintln!("state={i} valid={valid}");
        cold.temperature *= 0.9999;
        cold.phases[1].density *= 0.9999;
        let point = fixed_pressure_pair(&m, &z, &cold);
        let comparison = match point {
            Ok(p) => {
                if i == 0 {
                    control = compare_pair(last, &p, &z, true);
                }
                compare_pair(r, &p, &z, false)
            }
            Err(e) => {
                eprintln!("state={i} refused {e:?}");
                None
            }
        };
        eprintln!("state={i} match={comparison:?}");
        matches += usize::from(valid && comparison == Some(true));
        misses += usize::from(!valid || comparison == Some(false));
    }
    let n = path.states.len();
    eprintln!(
        "boundary states={n} matches={matches} misses={misses} undecided={} negative_control={control:?}",
        n - matches - misses
    );

    let mut w = DriverLimits::default();
    let critical = CriticalSeed::from_pair(&end, [0, 1]).and_then(|mut seed| {
        seed.state.phases[0].composition = z.to_vec();
        eprintln!("critical seed={seed:?}");
        mixture_critical_point(&mut PounceBackend, &m, &seed, &mut w)
    });
    eprintln!(
        "critical work={:?} refusal={:?}",
        w.consumed,
        critical.as_ref().err()
    );
    let verdict = critical.as_ref().ok().and_then(|r| {
        record_cell("critical", r);
        eprintln!("null mode={:?}", r.null_mode);
        let s = DiagramSeed::from_result(r).ok()?;
        let admitted = r.success
            && matches!(&r.null_mode,Some(NullMode::Critical(q)) if q.accepted())
            && same_feed(&s.phases[0], &z);
        // FeOs and teqp LL-Pmax rows bracketing this methane fraction (#473).
        let bracket = (119.872..=121.067).contains(&s.temperature)
            && (74.97e6..=89.73e6).contains(&s.pressure);
        eprintln!(
            "critical ln(Tc/T)={} ln(Pc/P)={} phase gaps={:?}",
            (s.temperature / end.temperature).ln(),
            (s.pressure / end.pressure).ln(),
            end.phases
                .iter()
                .map(|p| pair_gap(p, &s.phases[0]))
                .collect::<Vec<_>>()
        );
        Some((admitted, bracket))
    });
    eprintln!("critical (admission, bracket)={verdict:?}");
    if let Some((i, r)) = path
        .states
        .iter()
        .enumerate()
        .find(|(_, r)| r.state.as_ref().is_some_and(|s| s.pressure > 5e6))
    {
        eprintln!("search state={i}");
        pair_searches(&m, r);
    } else {
        eprintln!("searches not run, no state above 5 MPa");
    }
    trace?;
    assert_eq!(matches, n, "boundary agreement incomplete");
    assert_eq!(control, Some(true), "wrong-state control");
    assert!(approach, "critical approach incomplete");
    assert!(path.arc.exhausted.is_none(), "work limit, undecided");
    assert_eq!(
        verdict,
        Some((true, true)),
        "critical admission and independent bracket"
    );
    Ok(())
}

fn low_t_line(m: &HelmholtzModel, s: &DiagramSeed, o: &LineOptions) -> SegmentResult {
    let mut out = SegmentResult::default();
    three_phase_line(
        &mut PounceBackend,
        m,
        s,
        FixedSection::Neither,
        o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    out
}
/// Same measure as `PhaseSeed::separation`, for the two liquids.
fn liquid_separation(s: &DiagramSeed) -> f64 {
    let (a, b) = (&s.phases[0], &s.phases[2]);
    (a.density / b.density)
        .ln()
        .abs()
        .max((a.composition[0] - b.composition[0]).abs())
}
/// Refused correctors, split by whether they refined a bracket.
fn refusals(path: &continuation::ContinuationResult, locate: bool) -> Vec<usize> {
    use continuation::{Operation, Record};
    path.arc
        .log
        .iter()
        .filter(|a| (a.operation == Operation::Locate) == locate)
        .filter_map(|a| match a.result {
            Some(Record::Rejected(i)) => Some(i),
            _ => None,
        })
        .collect()
}
/// Unstable steps that did not end the trace.
fn recovered(path: &continuation::ContinuationResult) -> usize {
    use continuation::Record;
    refusals(path, false)
        .into_iter()
        .filter(|&i| {
            path.rejected[i].unstable && path.arc.lost_minimum != Some(Record::Rejected(i))
        })
        .count()
}

#[test]
fn unstable_three_phase_overshoot_is_halved() {
    use characteristic::ContinuationStop;
    let m = chains(&[METHANE, PENTANE], 0.);
    let mut halved = [0; 2];
    for bounds in LOW_T_BOUNDS {
        for monitored in [false, true] {
            for s in low_t_triples() {
                let path = low_t_line(&m, &s, &low_t_options(monitored, bounds)).path;
                let last = path.states.last().unwrap();
                let near = DiagramSeed::from_result(last).unwrap();
                let gap = liquid_separation(&near);
                let case = format!(
                    "monitored {monitored} bounds {bounds:?} start {} K: {:?} at {} K, separation {gap}, {:?}",
                    s.temperature, path.stop, near.temperature, path.failure
                );
                // Either condition lets the graph solve the endpoint.
                assert!(
                    path.stop == ContinuationStop::PhasesCoalesced || gap <= 0.01,
                    "{case}"
                );
                assert_eq!(
                    path.stop == ContinuationStop::BranchLost,
                    path.arc.lost_minimum.is_some(),
                    "{case}"
                );
                halved[usize::from(monitored)] += recovered(&path);
                // The refused correctors must never enter the prefix.
                for r in &path.states {
                    assert!(
                        r.success && !r.unstable && r.residual_norm <= 1e-10,
                        "{case}"
                    );
                    let at = DiagramSeed::from_result(r).unwrap();
                    for f in &at.phases {
                        let h = m
                            .evaluate(
                                at.temperature,
                                f.density.recip(),
                                &f.composition,
                                epcsaft_props::DerivativeOrder::IsothermalPhaseHessian,
                            )
                            .unwrap();
                        let h = spinodal::HelmholtzSpectrum::from_hessian(
                            &h,
                            &f.composition,
                            &f.composition,
                            None,
                            math::JacobiControls {
                                tolerance: f64::EPSILON,
                                max_sweeps: 100,
                            },
                        )
                        .unwrap();
                        assert!(h.lowest_eigenvalue() > h.band, "{case}");
                    }
                }
                // The last temperature interval can overlap the endpoint.
                // Include its predecessor on this approach to resolve the side.
                let adjacent: Vec<_> = path
                    .states
                    .iter()
                    .rev()
                    .take(2)
                    .map(|r| AdjacentTemperature::from_result(r).unwrap())
                    .collect();
                let ep = critical_endpoint(
                    &mut PounceBackend,
                    &m,
                    &CriticalSeed::from_pair(&near, [0, 2]).unwrap(),
                    [Liquid; 2],
                    &adjacent,
                    1e-5,
                    &mut DriverLimits::default(),
                )
                .unwrap();
                assert!(
                    ep.result.success && ep.result.residual_norm <= 1e-10,
                    "{case}"
                );
                let q = DiagramSeed::from_result(&ep.result).unwrap();
                same(q.temperature, 116.01102133106525);
                same(q.pressure, 129657.24638017641);
                assert_eq!(
                    (ep.side, ep.spectator),
                    (EndpointSide::Upper, Vapor),
                    "{case}"
                );
            }
        }
    }
    // Otherwise the loop never met the refusal it is meant to test.
    assert!(halved.iter().all(|&n| n > 0), "{halved:?}");
}

/// The step can also land just past the UCEP on an admitted pair. The
/// determinant then reverses and a `Locate` corrector is refused. Whether a
/// start does so depends on its last digits, so this checks recovery only.
/// The retry rule itself is tested in `continuation/locate.rs`.
#[test]
fn refused_locator_after_an_endpoint_overshoot_is_halved() {
    use characteristic::ContinuationStop;
    let m = chains(&[METHANE, PENTANE], 0.);
    let [.., base] = low_t_triples();
    // Refusals seen on one build: instability, coalescence and iteration cap.
    for (scale, step) in [(1. + 3e-13, 0.05), (1. + 2e-12, 0.05), (1. + 1e-13, 0.047)] {
        let mut s = base.clone();
        s.temperature *= scale;
        for f in &mut s.phases {
            f.density *= scale;
        }
        for monitored in [false, true] {
            let mut o = low_t_options(monitored, LOW_T_BOUNDS[0]);
            o.arc.options.initial_step = step;
            let path = low_t_line(&m, &s, &o).path;
            let gap =
                liquid_separation(&DiagramSeed::from_result(path.states.last().unwrap()).unwrap());
            let case = format!(
                "monitored {monitored} scale {scale:e} step {step}: {:?}, {} states, {} retries, separation {gap}, {:?}",
                path.stop,
                path.states.len(),
                path.retries,
                path.failure
            );
            assert!(
                path.stop == ContinuationStop::PhasesCoalesced || gap <= 0.01,
                "{case}"
            );
            // The withdrawn far state leaves no trace in the prefix.
            let n = path.states.len();
            assert_eq!(
                [
                    path.path_values.len(),
                    path.arc.tangents.len(),
                    path.arc.distance.len()
                ],
                [n; 3],
                "{case}"
            );
            assert!(path.arc.branch_point.is_none(), "{case}");

            // If a refusal occurs, it must stop as it does today without retries.
            // Unmonitored, a refused turning point reports `Retries` instead.
            o.arc.options.max_retries_per_step = 0;
            let stopped = low_t_line(&m, &s, &o).path;
            if !refusals(&stopped, true).is_empty()
                && stopped.arc.exhausted.is_none()
                && stopped.arc.unlocated
                && liquid_separation(
                    &DiagramSeed::from_result(stopped.states.last().unwrap()).unwrap(),
                ) > 0.01
            {
                assert_eq!(stopped.retries, 0, "{case}");
                assert!(stopped.arc.lost_minimum.is_none(), "{case}");
                assert!(!refusals(&path, true).is_empty(), "{case}");
                assert!(path.retries > 0, "{case}");
                // The withdrawn reversal is not the reason this trace ended.
                if !monitored && path.stop == ContinuationStop::BranchLost {
                    assert!(!path.arc.unlocated, "{case}");
                }
            }
        }
    }
}

#[test]
fn three_phase_recovery_follows_the_straddle_threshold() {
    let m = chains(&[METHANE, PENTANE], 0.);
    let [.., s] = low_t_triples();
    let mut o = low_t_options(false, LOW_T_BOUNDS[0]);
    o.arc.options.envelope_straddle = 1e-3;
    let path = low_t_line(&m, &s, &o).path;
    let near = DiagramSeed::from_result(path.states.last().unwrap()).unwrap();
    assert!(
        near.temperature > 116.0109,
        "{:?} at {} K, {:?}",
        path.stop,
        near.temperature,
        path.failure
    );
}

#[test]
fn three_phase_branch_loss_stays_terminal_at_its_limits() {
    use characteristic::ContinuationStop;
    use continuation::Record;
    let m = chains(&[METHANE, PENTANE], 0.);
    let no_retry = |o: &mut LineOptions| o.arc.options.max_retries_per_step = 0;
    let no_half_step = |o: &mut LineOptions| {
        o.arc.options.minimum_step = 0.04;
        o.arc.maximum_step = 0.07;
    };
    let near = |o: &mut LineOptions| o.arc.options.envelope_straddle = 0.1;
    let limits = [
        ("no retry", no_retry as fn(&mut LineOptions)),
        ("no admissible half step", no_half_step),
        ("pair inside the straddle threshold", near),
    ];
    for (name, limit) in limits {
        for monitored in [false, true] {
            let mut lost = 0;
            for bounds in LOW_T_BOUNDS {
                for s in low_t_triples() {
                    let mut o = low_t_options(monitored, bounds);
                    limit(&mut o);
                    let path = low_t_line(&m, &s, &o).path;
                    assert_eq!(recovered(&path), 0, "{name}");
                    if let Some(r) = path.arc.lost_minimum {
                        lost += 1;
                        assert_eq!(path.stop, ContinuationStop::BranchLost, "{name}");
                        assert_eq!(r, Record::Rejected(path.rejected.len() - 1), "{name}");
                        let r = path.result(r);
                        assert!(r.unstable && r.converged, "{name}");
                        assert!(path.arc.exhausted.is_none(), "{name}");
                    }
                }
            }
            assert!(lost > 0, "{name} monitored {monitored}");
        }
    }
}

#[test]
fn global_three_phase_lines_reach_the_low_temperature_ucep() {
    let m = chains(&[METHANE, PENTANE], 0.);
    let pure = [&chains(&[METHANE], 0.), &chains(&[PENTANE], 0.)];
    let [a, _, b, _] = low_t_triples();
    for s in [a, b] {
        for monitored in [false, true] {
            let mut o = diagram_options(monitored);
            if let Some(m) = &mut o.line.monitor {
                m.cadence = 10;
            }
            (o.line.arc.temperature, o.line.arc.pressure) = LOW_T_BOUNDS[1];
            o.line.arc.options.max_steps = 100;
            o.max_searches = 3;
            o.seeds.push(s.clone());
            let out = global(&m, pure, &[s.temperature], &o);
            let ends: Vec<_> = out
                .graph
                .edges
                .iter()
                .filter(|e| e.connection == Connection::ThreePhase)
                .map(|e| e.to)
                .collect();
            let case = format!(
                "start {} K monitored {monitored}: {ends:?} {:?}",
                s.temperature, out.failures
            );
            // The graph may record a nearly identical second triple and
            // trace it both ways. Every pair must join the same endpoint.
            assert!(!ends.is_empty() && ends.len() % 2 == 0, "{case}");
            let Node::Endpoint(k) = ends[1] else {
                panic!("{case}")
            };
            for pair in ends.chunks(2) {
                assert_eq!(
                    pair,
                    [Node::Bound(Temperature), Node::Endpoint(k)],
                    "{case}"
                );
            }
            let ep = &out.endpoints[out.endpoint_nodes[k]];
            assert_eq!(
                (ep.side, ep.pair, ep.spectator),
                (EndpointSide::Upper, [Liquid; 2], Vapor)
            );
            let q = DiagramSeed::from_result(&ep.result).unwrap();
            same(q.temperature, 116.01102133106525);
            same(q.pressure, 129657.24638017641);
            // The bounded graph says nothing about the global topology.
            assert!(out.classification().undetermined);
        }
    }
}

fn chains(models: &[(f64, f64, f64)], k: f64) -> HelmholtzModel {
    let mut p = gibbs::model(&vec![0; models.len()]).parameters().clone();
    for (i, &(m, sigma, epsilon)) in models.iter().enumerate() {
        p.segment_count[i] = m;
        p.sigma_constant[i] = sigma;
        p.dispersion_energy_over_k[i] = epsilon;
    }
    if models.len() == 2 {
        p.k_ij[1] = k;
        p.k_ij[2] = k;
    }
    HelmholtzModel::new(p, vec![]).unwrap()
}

#[test]
fn monitored_pure_connections() {
    let methane = (1., 3.7039, 150.03);
    let ethane = (1.6069, 3.5206, 191.42);
    let mut o = diagram_options(true);
    o.line.arc.temperature = [150., 500.];
    let out = global(
        &chains(&[methane, ethane], 0.),
        [&chains(&[methane], 0.), &chains(&[ethane], 0.)],
        &[],
        &o,
    );
    const TOL: f64 = 1e-10;
    let lift = |component, fraction| {
        let (_, _, result) = out
            .lifts
            .iter()
            .find(|(k, x, _)| *k == component && *x == fraction)
            .unwrap();
        result.as_ref().unwrap()
    };
    let differences = |a: [f64; 3], b: [f64; 3]| {
        [0, 1, 2].map(|k| (a[k] - b[k]).abs() / a[k].abs().max(b[k].abs()).max(1e-12))
    };
    // Record both directions before asserting agreement. The finer lifts are
    // independent fixed-composition solves, not states visited by the trace.
    let checks = [0, 1].map(|i| {
        let j = 1 - i;
        let states = &out.lines[out.graph.edges[i].trace].path.states;
        eprintln!("{i}->{j} states={} [T_K, P_Pa, rho_mol_m3]", states.len());
        let values = |name: &str, r: &EquilibriumResult| {
            let s = DiagramSeed::from_result(r).unwrap();
            let v = [s.temperature, s.pressure, s.phases[0].density];
            eprintln!("{name} {v:?} scaled_residual={:e} success={}", r.residual_norm, r.success);
            v
        };
        let first = values("first", states.first().unwrap());
        let last = values("last", states.last().unwrap());
        let start = values("source 1e-5", lift(i, 1e-5));
        let source = values("pure source", out.pure[i].as_ref().unwrap());
        let solves = [lift(j, 1e-5), lift(j, 5e-6), lift(j, 2.5e-6), out.pure[j].as_ref().unwrap()];
        let [a, b, c, pure] = solves;
        let floor = values("arrival 1e-5", a);
        let mid = values("arrival 5e-6", b);
        let fine = values("arrival 2.5e-6", c);
        let target = values("pure arrival", pure);
        let limit = [0, 1, 2].map(|k| 2. * fine[k] - mid[k]);
        let errors = [differences(first, start), differences(last, floor), differences(limit, target)];
        let controls = [differences(last, target), differences(limit, source)];
        eprintln!("2c-b {limit:?} relative FIRST LAST LIMIT {errors:?} LAST-pure LIMIT-source {controls:?}");
        (solves, errors, controls)
    });
    for (solves, errors, controls) in checks {
        assert!(solves.iter().all(|r| r.success && r.residual_norm <= TOL));
        assert!(errors.into_iter().flatten().all(|d| d <= TOL));
        assert!(controls.into_iter().flatten().all(|d| d > TOL));
    }
    for i in 0..2 {
        let e = &out.graph.edges[i];
        assert_eq!((e.from, e.to), (Node::Pure(i), Node::Pure(1 - i)));
        let l = &out.lines[e.trace];
        assert!(l.path.states.len() > 2 && l.status.is_none());
        assert!(l.monitor.scans.len() >= l.path.states.len());
        assert!(
            l.path
                .states
                .iter()
                .all(|r| matches!(&r.null_mode,Some(NullMode::Critical(c)) if c.accepted()))
        );
    }
    assert!(out.classification().undetermined);
    // Refuse the initial trial while the first state is still at a floor.
    // Its location alone must not manufacture a successful bound exit.
    o.line.monitor.as_mut().unwrap().phases = Some(vec![]);
    o.max_branches = 2;
    let stalled = global(
        &chains(&[methane, ethane], 0.),
        [&chains(&[methane], 0.), &chains(&[ethane], 0.)],
        &[],
        &o,
    );
    assert_eq!(stalled.graph.edges[0].to, Node::Unlocated);
    assert_eq!(stalled.lines[0].status, Some(EventStatus::UnresolvedTrial));
    assert!(
        stalled
            .failures
            .iter()
            .any(|e| format!("{e:?}").contains("empty trial family"))
    );
}

#[test]
fn censored_low_temperature_sections() {
    // Nonpolar CO2/octane-like counterexample, without association or QQ.
    let a = (2.0729, 2.7852, 169.21);
    let b = (3.8176, 3.8373, 242.78);
    for t in [200., 240.] {
        let mut o = diagram_options(false);
        o.line.arc.temperature = [t, 700.];
        let out = global(
            &chains(&[a, b], 0.12),
            [&chains(&[a], 0.), &chains(&[b], 0.)],
            &[],
            &o,
        );
        assert!(
            out.graph
                .edges
                .iter()
                .any(|e| matches!((e.from, e.to), (Node::Pure(0), Node::Pure(1))))
        );
        assert!(!out.sections.is_empty());
        let c = out.classification();
        assert!(c.undetermined && c.unique.is_none());
        assert!(c.compatible.contains(&ScottType::II) && c.compatible.contains(&ScottType::VI));
    }
}

#[test]
fn censored_methane_ethane() {
    let a = (1., 3.7039, 150.03);
    let b = (1.6069, 3.5206, 191.42);
    for p in [5e6, 6e6] {
        let mut o = diagram_options(false);
        o.line.arc.temperature = [250., 500.];
        o.line.arc.pressure[1] = p;
        let out = global(
            &chains(&[a, b], 0.),
            [&chains(&[a], 0.), &chains(&[b], 0.)],
            &[],
            &o,
        );
        let c = out.classification();
        let d = out.sections[0].searches[0].result.as_ref().unwrap();
        let r = d.candidate.as_ref().unwrap();
        assert!(d.completed() && r.success && r.compiled.phases().len() == 2);
        assert!(r.compiled.phases().iter().all(|p| p.kind == Liquid));
        assert!(c.undetermined && c.unique.is_none() && c.compatible.contains(&ScottType::I));
    }
}

const CO2: (f64, f64, f64) = (2.0729, 2.7852, 169.21);
const TRIDECANE: (f64, f64, f64) = (5.6877, 3.9143, 249.78);
#[test]
fn monitored_heavy_critical_interceptions() {
    use epcsaft_core::numerical_policy::EQUILIBRIUM_MAX_ITERATIONS;
    let methane = (1., 3.7039, 150.03);
    let mut coarse = None;
    for (a, b, cadence, step, branches) in [
        (methane, (3.0576, 3.7983, 236.77), 10, 0.2, 2),
        (CO2, TRIDECANE, 10, 0.2, 2),
        (methane, (2.6896, 3.7729, 231.2), 10, 0.2, 1),
        (CO2, TRIDECANE, 1, 0.05, 1),
    ] {
        let mut o = diagram_options(true);
        o.line.monitor.as_mut().unwrap().cadence = cadence;
        o.line.arc.maximum_step = step;
        assert!(o.seeds.is_empty());
        o.line.arc.temperature = [100., 1000.];
        o.line.arc.pressure = [1., 2e8];
        o.max_branches = branches;
        let out = global(
            &chains(&[a, b], 0.),
            [&chains(&[a], 0.), &chains(&[b], 0.)],
            &[],
            &o,
        );
        assert_eq!(out.graph.exhausted, Some(continuation::ArcLimit::Branches));
        assert!(out.classification().undetermined);
        for line in &out.lines {
            for scan in &line.monitor.scans {
                assert!(scan.report.trials.iter().all(|t| {
                    t.quantities
                        .get("tangent_plane_iterations")
                        .is_none_or(|&n| n < EQUILIBRIUM_MAX_ITERATIONS.value)
                }));
            }
            assert!(
                line.monitor
                    .minima
                    .iter()
                    .all(|(q, m)| !matches!(q, continuation::Record::Accepted(_))
                        || m.distance >= -m.error)
            );
        }
        let light = &out.lines[0];
        assert!(
            light
                .monitor
                .minima
                .iter()
                .any(|(_, m)| m.distance < -m.error)
        );
        if a == CO2 || branches == 1 {
            for (i, line) in out.lines.iter().enumerate() {
                let (t, p) = if a == methane {
                    (195.751270, 5.145829)
                } else if i == 0 {
                    (312.897872, 8.445611)
                } else {
                    (312.655014, 8.399775)
                };
                assert_eq!(
                    line.status,
                    Some(EventStatus::CriticalCandidate),
                    "{:?}",
                    line.path.failure
                );
                assert_eq!(out.graph.edges[i].to, Node::Endpoint(i));
                let ep = &out.endpoints[out.endpoint_nodes[i]];
                assert!(ep.result.success);
                assert!(
                    matches!(&ep.result.null_mode, Some(NullMode::Critical(c)) if c.accepted())
                );
                let state = ep.result.state.as_ref().unwrap();
                let (temperature, pressure) = (state.temperature, state.pressure);
                // Independently solved from the opposite-sign sections (K, MPa).
                assert_eq!(format!("{temperature:.6}"), format!("{t:.6}"));
                assert_eq!(format!("{:.6}", pressure / 1e6), format!("{p:.6}"));
                if a == CO2 {
                    if i == 0 && cadence == 10 {
                        coarse = Some((temperature, pressure));
                    } else {
                        let (reference_t, reference_p) = if i == 1 {
                            (312.6550138198952, 8399774.77695539)
                        } else {
                            coarse.unwrap()
                        };
                        assert!((temperature / reference_t - 1.).abs() <= 1e-8);
                        assert!((pressure / reference_p - 1.).abs() <= 1e-8);
                    }
                }
                if cadence == 10 {
                    check_fold_witness(line);
                }
            }
        } else {
            let heavy = &out.lines[1];
            // Independent FeOs/teqp references, upper then lower (K, Pa).
            for (i, line, t, p) in [
                (0, light, 193.34110387, 4_882_692.530),
                (1, heavy, 189.92947788, 4_385_968.142),
            ] {
                assert_eq!(line.status, Some(EventStatus::CriticalCandidate));
                assert_eq!(out.graph.edges[i].to, Node::Endpoint(i));
                let ep = &out.endpoints[out.endpoint_nodes[i]];
                assert!(ep.result.success);
                assert!(matches!(&ep.result.null_mode, Some(NullMode::Critical(c))
                    if c.accepted() && c.diagnostics.rank == 14));
                let state = ep.result.state.as_ref().unwrap();
                assert!((state.temperature / t - 1.).abs() <= 1e-8);
                assert!((state.pressure / p - 1.).abs() <= 1e-8);
                let [left, right] = line.path.arc.bracket.unwrap();
                for kind in [Liquid, Vapor] {
                    assert!(line.monitor.minima.iter().any(|(q, m)| {
                        *q == left
                            && m.trial.phase.kind == kind
                            && m.distance > m.error
                            && line.monitor.minima.iter().any(|(r, n)| {
                                *r == right
                                    && n.lineage == m.lineage
                                    && n.trial.phase.kind == kind
                                    && n.distance < -n.error
                            })
                    }));
                }
            }
            let ep = &out.endpoints[out.endpoint_nodes[1]];
            assert_eq!(
                (ep.spectator, ep.pair, ep.side),
                (Vapor, [Liquid; 2], EndpointSide::Unresolved)
            );
        }
        assert_eq!(out.classification().unique, None);
        if branches == 2 {
            assert!(
                out.lines[1]
                    .monitor
                    .minima
                    .iter()
                    .any(|(_, m)| m.distance < -m.error)
            );
        }
    }
}

fn check_fold_witness(line: &SegmentResult) {
    use continuation::Record::Accepted;
    let path = &line.path;
    let n = path.states.len();
    assert_eq!(path.arc.tangents.len(), n);
    assert_eq!(path.arc.distance.len(), n);
    assert_eq!(path.path_values.len(), n);
    assert!(path.arc.distance.windows(2).all(|s| s[0] < s[1]));
    assert!(line.metastable.iter().all(|r| !matches!(r, Accepted(_))));
    let [Accepted(left), right] = path.arc.bracket.unwrap() else {
        panic!("expected accepted left section")
    };
    let evidence = &line.monitor;
    let &(retirement, retired) = evidence.retired.last().unwrap();
    // Count only scans after the retirement trial. The old forward pass
    // may already have made a cadence scan at the restart anchor.
    let at = evidence
        .scans
        .iter()
        .rposition(|s| s.state == retirement && s.lineage == Some(retired))
        .unwrap();
    let scans = &evidence.scans[at + 1..];
    assert_eq!(scans[0].state, retirement);
    assert!(scans[0].lineage.is_none() && scans[0].report.completed);
    let anchor = scans
        .iter()
        .find_map(|s| match s.state {
            Accepted(i) => Some(i),
            _ => None,
        })
        .unwrap();
    assert!(anchor < left);
    for id in (anchor..=left).map(Accepted).chain([right]) {
        assert!(
            scans
                .iter()
                .any(|s| s.state == id && s.lineage.is_none() && s.report.completed),
            "missing Full scan at {id:?}"
        );
    }
    // Coincident liquid and vapor labels can represent one appearance.
    let mut crossings = 0;
    for (_, m) in evidence
        .minima
        .iter()
        .filter(|(id, m)| *id == right && m.distance < -m.error)
    {
        crossings += 1;
        assert!(!evidence.retired.iter().any(|(_, l)| *l == m.lineage));
        assert!(
            !evidence
                .minima
                .iter()
                .any(|(id, n)| *id == Accepted(anchor) && n.lineage == m.lineage)
        );
        for k in anchor + 1..=left {
            assert!(
                evidence.minima.iter().any(|(id, n)| *id == Accepted(k)
                    && n.lineage == m.lineage
                    && n.distance > n.error),
                "missing positive lineage {} at section {k}",
                m.lineage
            );
        }
    }
    assert!(crossings > 0);
}

#[test]
fn co2_tridecane_sole_root_spectator_is_lighter_than_the_liquids() {
    // Independent 600 mol/m³ split extrapolation from the #473 comparison.
    let m = chains(&[CO2, TRIDECANE], 0.);
    let seed = CriticalSeed {
        state: DiagramSeed {
            temperature: 312.67028750589515,
            pressure: 8402653.337168183,
            phases: vec![
                phase(Liquid, 0.9956632541464446, 14069.899375743029),
                phase(Liquid, 0.9996028143420017, 10245.609363423227),
            ],
        },
        mode: vec![0.8463253828396512, 0.5326662617073826],
    };
    let ep = critical_endpoint(
        &mut PounceBackend,
        &m,
        &seed,
        [Liquid, Vapor],
        &[AdjacentTemperature {
            kelvin: 312.7,
            error: 0.,
        }],
        1e-5,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(ep.result.success, "{:?}", ep.result.failure);
    assert_eq!(
        (ep.side, ep.spectator, ep.pair),
        (EndpointSide::Lower, Vapor, [Liquid; 2])
    );
    let q = DiagramSeed::from_result(&ep.result).unwrap();
    let phases = &ep.result.state.as_ref().unwrap().phases;
    assert!(phases[1].eta < phases[0].eta);
    same(q.temperature, 312.6550138198952);
    same(q.pressure, 8399774.77695539);
    same(q.phases[0].density, 14093.949575057643);
    same(q.phases[1].density, 10204.699167590694);
    assert!(q.phases[1].composition[0] > q.phases[0].composition[0]);
}

#[test]
fn collapsed_co2_tridecane_liquids_do_not_define_a_triple() {
    // Replay the collapsed state of the 312.776799 K correction, not
    // the distinct input seed that a better initializer should recover.
    let m = chains(&[CO2, TRIDECANE], 0.);
    let seed = DiagramSeed {
        temperature: 312.7767992600545,
        pressure: 494860520.4537068,
        phases: [Liquid, Liquid, Vapor]
            .map(|kind| phase(kind, 0.54565951649988, 9330.3246671422))
            .into(),
    };
    let r = three_phase_point(
        &mut PounceBackend,
        &m,
        &seed,
        FixedSection::Temperature(seed.temperature),
        1e-5,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(!r.success && r.converged, "{:?}", r.failure);
    assert_eq!(r.topology_event, TopologyEvent::Coalescence(0, 1));
}

#[test]
fn global_incident_lines_precede_later_sections() {
    let a = (1., 3.7039, 150.03);
    let b = (3.0576, 3.7983, 236.77);
    let mut o = diagram_options(true);
    o.line.monitor.as_mut().unwrap().cadence = 10;
    o.line.arc.temperature = [100., 1000.];
    o.line.arc.pressure = [1., 2e8];
    o.max_searches = 2;
    let t = 190.08027010041536;
    o.seeds.push(DiagramSeed {
        temperature: t,
        pressure: 4407634.02517882,
        phases: vec![
            phase(Liquid, 0.9472136948616812, 18022.79368872312),
            phase(Liquid, 0.9726812325757138, 17209.37936996681),
            phase(Vapor, 0.9998937377293204, 6090.982330948736),
        ],
    });
    let out = global(
        &chains(&[a, b], 0.),
        [&chains(&[a], 0.), &chains(&[b], 0.)],
        &[t, 191., 192.],
        &o,
    );
    // At 190.08 K the next exploratory binary branch spends all 1000
    // steps. The downward VLLE edge must already share the heavy endpoint.
    assert!(out.classification().undetermined);
    assert_eq!(out.sections.len(), 2);
    assert_eq!(out.graph.edges[1].to, Node::Endpoint(1));
    let incident: Vec<_> = out
        .graph
        .edges
        .iter()
        .filter(|e| e.from == Node::ThreePhase(0))
        .collect();
    assert_eq!(
        incident.len(),
        2,
        "{:?} {:?} {:?}",
        out.graph.edges,
        out.graph.exhausted,
        out.failures
    );
    assert_eq!(
        incident[0].to,
        Node::Endpoint(1),
        "{:?} {:?} {:?}",
        out.graph.edges,
        out.graph.exhausted,
        out.failures
    );
    let ep = &out.endpoints[out.endpoint_nodes[1]];
    assert_eq!(ep.side, EndpointSide::Lower);
    assert_eq!(out.graph.sides[1], ep.side);
    assert!(
        ep.adjacent
            .iter()
            .any(|a| a.kelvin > ep.result.state.as_ref().unwrap().temperature)
    );
    assert!(out.graph.exhausted.is_some());
}

#[test]
fn methane_dodecane_ucep() {
    let m = chains(&[(1., 3.7039, 150.03), (5.306, 3.8959, 249.21)], 0.);
    let seed = CriticalSeed {
        state: DiagramSeed {
            temperature: 191.,
            pressure: 4.7e6,
            phases: vec![phase(Liquid, 1. - 1e-7, 9228.), phase(Liquid, 0.48, 7872.)],
        },
        mode: vec![],
    };
    let ep = critical_endpoint(
        &mut PounceBackend,
        &m,
        &seed,
        [Liquid, Vapor],
        &[AdjacentTemperature {
            kelvin: 190.,
            error: 0.,
        }],
        1e-12,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(ep.result.success, "{:?}", ep.result.failure);
    let q = DiagramSeed::from_result(&ep.result).unwrap();
    let phases = &ep.result.state.as_ref().unwrap().phases;
    assert!(q.phases[1].density < q.phases[0].density);
    assert!(phases[1].eta > phases[0].eta);
    assert_eq!(
        (ep.side, ep.spectator, ep.pair),
        (EndpointSide::Upper, Liquid, [Liquid, Vapor])
    );
}

#[test]
fn methane_nonane_fold_preserves_supplied_mode() {
    // Gross and Sadowski (2001), Table 2. Both basins occur at the same feed.
    let m = chains(&[(1., 3.7039, 150.03), (4.2079, 3.8448, 244.51)], 0.);
    let methane = 0.9310002674988992;
    let solve = |scale: f64, mode| {
        let seed = CriticalSeed {
            state: DiagramSeed {
                temperature: 231.691714 * scale,
                pressure: 23.330324e6 * scale,
                phases: vec![phase(Liquid, methane, 16973.737 * scale)],
            },
            mode,
        };
        let r = mixture_critical_point(&mut PounceBackend, &m, &seed, &mut DriverLimits::default())
            .unwrap();
        assert!(r.success, "{:?}", r.failure);
        let Some(NullMode::Critical(c)) = &r.null_mode else {
            panic!("missing critical mode")
        };
        assert!(c.accepted());
        (
            DiagramSeed::from_result(&r).unwrap(),
            c.diagnostics.mode.clone(),
        )
    };
    let (upper, mode) = solve(1., vec![]);
    let (lower, _) = solve(1.01, vec![]);
    for (s, t, p, rho) in [
        (&upper, 231.6917, 23.3303e6, 16973.74),
        (&lower, 213.9572, 19.2010e6, 17636.85),
    ] {
        let f = &s.phases[0];
        assert!(
            (s.temperature - t).abs() < 1e-4
                && (s.pressure - p).abs() < 100.
                && (f.density - rho).abs() < 0.01,
            "{} {} {}",
            s.temperature,
            s.pressure,
            f.density
        );
        let x = &f.composition;
        assert!((x[0] - methane).abs() <= 1e-12);
        let v = 1. / f.density;
        // Reconstruct sqrt(x) H sqrt(x) and its null direction independently
        // of the solved mode. The ideal term contributes the identity.
        let h = m
            .evaluate(s.temperature, v, x, epcsaft_props::DerivativeOrder::Hessian)
            .unwrap();
        // The derivative axes are (T, V, n_methane, n_nonane).
        let amount = |i: usize, j: usize| h.hessian[(i + 2) * h.gradient.len() + j + 2];
        let a = 1. + x[0] * amount(0, 0);
        let b = (x[0] * x[1]).sqrt() * amount(0, 1);
        let d = 1. + x[1] * amount(1, 1);
        assert!((a * d - b * b).abs() <= 1e-10 && a + d > 0.);
        let norm = a.hypot(b);
        let u = [0., 0., -b * x[0].sqrt() / norm, a * x[1].sqrt() / norm];
        let w = [0., 0., a * x[0].sqrt() / norm, b * x[1].sqrt() / norm];
        let residual = |dirs: &[&[f64]]| m.residual_contraction(s.temperature, v, x, dirs).unwrap();
        // Add ideal amount derivatives at fixed T,V before relaxing the
        // transverse mode, whose eigenvalue is the trace at det(H) = 0.
        let cubic = |z: &[f64]| {
            residual(&[&u, &u, z])
                - (0..2)
                    .map(|i| (u[i + 2] / x[i]).powi(2) * z[i + 2])
                    .sum::<f64>()
        };
        let fourth = residual(&[&u, &u, &u, &u])
            + 2. * (0..2).map(|i| u[i + 2].powi(4) / x[i].powi(3)).sum::<f64>();
        assert!(cubic(&u).abs() <= 1e-10);
        assert!(fourth - 3. * cubic(&w).powi(2) / (a + d) > 1.);
    }
    for (s, _) in [solve(1.001, vec![]), solve(1.01, mode)] {
        assert!((s.temperature / upper.temperature - 1.).abs() <= 1e-10);
        assert!((s.pressure / upper.pressure - 1.).abs() <= 1e-10);
        assert!((s.phases[0].density / upper.phases[0].density - 1.).abs() <= 1e-10);
    }
}

#[test]
fn near_coincident_ucep_keeps_its_critical_line() {
    let a = (1., 3.7039, 150.03);
    let b = (2.6896, 3.7729, 231.2);
    let mut o = diagram_options(true);
    o.line.monitor.as_mut().unwrap().cadence = 10;
    o.line.arc.temperature = [100., 1000.];
    o.line.arc.pressure = [1., 2e8];
    o.max_searches = 35;
    o.max_branches = 1000;
    let out = global(
        &chains(&[a, b], 0.),
        [&chains(&[a], 0.), &chains(&[b], 0.)],
        &[115.96796299999994],
        &o,
    );
    let (i, &index) = out
        .endpoint_nodes
        .iter()
        .enumerate()
        .find(|&(_, &j)| {
            (out.endpoints[j].result.state.as_ref().unwrap().temperature - 116.011021).abs() < 1e-6
        })
        .unwrap();
    assert_eq!(out.graph.sides[i], EndpointSide::Upper);
    assert_eq!(out.endpoints[index].side, EndpointSide::Upper);
    assert!(out.graph.edges.iter().any(|e|e.from==Node::Endpoint(i)&&matches!(e.connection,Connection::Critical(_))));
}

// Gross and Sadowski (2001), neutral PC-SAFT, k_ij = 0.
const HEXADECANE: (f64, f64, f64) = (6.6485, 3.9552, 254.7);

#[test]
fn hexadecane_global_endpoints() {
    let mut o = diagram_options(true);
    o.line.monitor.as_mut().unwrap().cadence = 10;
    o.line.arc.maximum_step = 0.2;
    o.line.arc.temperature = [100., 1000.];
    o.line.arc.pressure = [1., 2e8];
    o.max_branches = 2;
    // Independent coupled critical endpoint solves (K, Pa), indexed by pure origin.
    let references = [
        (311.2589969877, 8205391.6935),
        (308.7068267313, 7763489.90385),
    ];
    for [a, b] in [[CO2, HEXADECANE], [HEXADECANE, CO2]] {
        let out = global(
            &chains(&[a, b], 0.),
            [&chains(&[a], 0.), &chains(&[b], 0.)],
            &[],
            &o,
        );
        assert_eq!(out.lines.len(), 2);
        for (i, line) in out.lines.iter().enumerate() {
            let edge = &out.graph.edges[i];
            assert_eq!(edge.from, Node::Pure(i));
            assert_eq!(
                line.status,
                Some(EventStatus::CriticalCandidate),
                "{:?}",
                line.path.failure
            );
            let Node::Endpoint(node) = edge.to else {
                panic!("missing endpoint")
            };
            let result = &out.endpoints[out.endpoint_nodes[node]].result;
            let state = result.state.as_ref().unwrap();
            assert!(result.success && result.residual_norm <= 1e-10);
            let (t, p) = references[if a == CO2 { i } else { 1 - i }];
            assert!((state.temperature / t - 1.).abs() <= 1e-8);
            assert!((state.pressure / p - 1.).abs() <= 1e-8);
            assert!(
                line.monitor
                    .minima
                    .iter()
                    .all(|(id, m)| !matches!(id, continuation::Record::Accepted(_))
                        || m.distance >= -m.error)
            );
        }
    }
}

fn hexadecane_cooling(kind: Option<PhaseKind>, negative: bool) -> SegmentResult {
    let model = chains(&[CO2, HEXADECANE], 0.);
    let (temperature, pressure, x, density) = if negative {
        (306.0980570934, 7003615.538, 0.995656419379, 15541.781779)
    } else {
        (309.6773815464, 8043170.014, 0.994140105909, 15637.586390)
    };
    let start = CriticalSeed {
        state: DiagramSeed {
            temperature,
            pressure,
            phases: vec![phase(Liquid, x, density)],
        },
        mode: vec![],
    };
    let mut o = diagram_options(true).line;
    o.arc.initial_axis = Temperature;
    o.arc.sign = -1.;
    o.arc.target = Some((Temperature, if negative { 306. } else { 306.098184 }));
    o.arc.temperature = [100., 1000.];
    o.arc.pressure = [1., 2e8];
    let monitor = o.monitor.as_mut().unwrap();
    monitor.cadence = 10;
    monitor.phases = kind.map(|k| vec![gibbs::phase(k, Free, &[0, 1])]);
    let mut line = SegmentResult::default();
    critical_line(
        &mut PounceBackend,
        &model,
        &start,
        &o,
        &mut DriverLimits::default(),
        &mut line,
    )
    .unwrap();
    line
}

#[test]
fn hexadecane_monitored_spectator() {
    for kind in [Some(Liquid), Some(Vapor), None] {
        let line = hexadecane_cooling(kind, false);
        let temperature = |id| line.path.result(id).state.as_ref().unwrap().temperature;
        let minima = &line.monitor.minima;
        assert_eq!(
            line.status,
            Some(EventStatus::CriticalCandidate),
            "{kind:?}, {:?}, last tracked minimum at {:?} K",
            line.path.failure,
            minima.last().map(|(id, _)| temperature(*id))
        );
        let [left, right] = line.path.arc.bracket.unwrap();
        let endpoint = 308.7068267313;
        assert!(
            temperature(left) >= endpoint && temperature(right) <= endpoint,
            "{} {}",
            temperature(left),
            temperature(right)
        );
        let (_, negative) = minima
            .iter()
            .find(|(id, m)| *id == right && m.distance < -m.error)
            .unwrap();
        assert!(
            minima.iter().any(|(id, m)| *id == left
                && m.lineage == negative.lineage
                && m.distance > m.error)
        );
        // On reverse tracking, the vapor minimum survives the birth of a liquid root.
        let fold = 308.69889;
        assert!(minima.windows(2).any(|pair| {
            let [(a, m), (b, n)] = pair else {
                unreachable!()
            };
            let density = |t: &StabilityTrial| t.quantities["molar_density_mol_m3"];
            m.lineage == n.lineage
                && temperature(*a) < fold
                && temperature(*b) >= fold
                && m.trial.quantities["density_side"] == -1.
                && n.trial.quantities["density_side"] == -1.
                && (density(&m.trial) / density(&n.trial)).ln().abs()
                    <= epcsaft_core::numerical_policy::DENSITY_ANCHOR_LOG_WINDOW.value
        }));
    }
}

#[test]
fn hexadecane_negative_start_is_refused() {
    let line = hexadecane_cooling(Some(Liquid), true);
    assert!(
        line.monitor
            .minima
            .iter()
            .any(|(_, m)| m.distance < -m.error)
    );
    assert!(matches!(
        line.path.failure,
        Some(DeclaredError::RefusedOperation { detail, .. })
            if detail.contains("initial stationary distance not positive")
    ));
}

#[test]
fn methane_heptane_line_brackets_the_lcep_from_the_pressure_floor() {
    use continuation::Record::{Accepted, Auxiliary};
    for (reverse, retries) in [(false, 10), (true, 10), (false, 20)] {
        let mut components = [(1., 3.7039, 150.03), (3.4831, 3.8049, 238.4)];
        if reverse {
            components.reverse();
        }
        let seed = CriticalSeed {
            state: DiagramSeed {
                temperature: 552.1017214357283,
                pressure: 3249262.2821962917,
                phases: vec![PhaseSeed {
                    kind: Liquid,
                    composition: if reverse {
                        vec![0.99999, 1e-5]
                    } else {
                        vec![1e-5, 0.99999]
                    },
                    density: 2296.987921055984,
                }],
            },
            mode: vec![],
        };
        let mut o = diagram_options(true).line;
        o.arc.temperature = [100., 1000.];
        o.arc.pressure = [1., 2e8];
        o.arc.sign = if reverse { -1. } else { 1. };
        o.arc.options.max_retries_per_step = retries;
        o.monitor.as_mut().unwrap().cadence = 10;
        let mut line = SegmentResult::default();
        critical_line(
            &mut PounceBackend,
            &chains(&components, 0.),
            &seed,
            &o,
            &mut DriverLimits::default(),
            &mut line,
        )
        .unwrap();
        let path = &line.path;
        let [left, right] = path.arc.bracket.unwrap();
        let state = |id| path.result(id).state.as_ref().unwrap();
        let minima = &line.monitor.minima;
        let vapor = |id, positive| {
            minima
                .iter()
                .find(|(r, m)| {
                    *r == id
                        && m.trial.quantities["density_side"] == -1.
                        && if positive {
                            m.distance > m.error
                        } else {
                            m.distance < -m.error
                        }
                })
                .map(|(_, m)| m.lineage)
        };
        let floor = minima
            .iter()
            .find(|(r, m)| {
                state(*r).pressure == 1.
                    && m.distance < -m.error
                    && m.trial.quantities["density_side"] == -1.
            })
            .map(|(_, m)| m.lineage);
        let onset = vapor(left, true).unwrap();
        let lcep = 182.059746588;
        assert_eq!(
            line.status,
            Some(EventStatus::CriticalCandidate),
            "reverse={reverse}, retries={retries}"
        );
        assert!(path.arc.exhausted.is_none() && path.cause.is_none());
        assert!(state(left).temperature > lcep && state(right).temperature < lcep);
        assert!(matches!(left, Accepted(_)) && matches!(right, Auxiliary(_)));
        assert_eq!(onset, vapor(right, false).unwrap());
        assert_ne!(floor.unwrap(), onset);
        assert!(
            minima
                .iter()
                .all(|(r, m)| !matches!(r, Accepted(_)) || m.distance >= -m.error)
        );
        assert!(
            line.metastable
                .iter()
                .any(|r| (state(*r).temperature - 175.44).abs() < 0.01)
        );
    }
}
