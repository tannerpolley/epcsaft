//! Located changes of the declared equilibrium phase set.
use AmountKind::{Free, Pinned};
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::{
    boundary_event::*, characteristic::ContinuationOptions, compile::*, continuation::*,
    declared::*, driver::*, layout::Coordinate::*, nlp::PounceBackend, rows::*,
};
use epcsaft_props::HelmholtzModel;
#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;
#[path = "common/sulfate.rs"]
mod sulfate;
use gibbs::*;
#[path = "common/thermal.rs"]
mod thermal;
use thermal::thermal;

fn sulfate_input(m: &HelmholtzModel, t: f64) -> DeclaredInputs {
    let mut a = inputs(m, vec![1. / 0.01801528, 6., 3.]);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(101325.);
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0., 2., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    // PHREEQC pitzer.dat log10 K coefficients, as in test_mirabilite_thenardite.py.
    for (name, water, volume, a1, a2, a4, a6) in [
        ("mirabilite", 10., 216e-6, -301.9326, -0.16232, 141.078, 0.),
        (
            "thenardite",
            0.,
            52.9e-6,
            57.185,
            0.086024,
            -30.8341,
            -7.6905e-5,
        ),
    ] {
        let ln10 = std::f64::consts::LN_10;
        let law = ReactionLaw::Correlation(ReactionLogPolynomial {
            coefficients: [
                ln10 * a1 + a4 * 298.15f64.ln(),
                0.,
                a4,
                ln10 * a2,
                0.,
                ln10 * a6,
            ],
            reference_temperature: 298.15,
            temperature_min: 293.15,
            temperature_max: 313.15,
            standard_state_id: "molality-infinite-dilution".into(),
        });
        a.solids.push(SolidSpec {
            cage: None,
            dissolution: ReactionSpec {
                name: name.into(),
                stoichiometry: vec![water, 2., 1.],
                law,
                reference: Some(ReactionReference {
                    reference_pressure_pa: Some(101325.),
                    source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                }),
            },
            amount: Free,
            molar_volume_m3_per_mol: volume,
            pressure_min_pa: None,
            pressure_max_pa: None,
        });
    }
    a
}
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
        initial_axis: Temperature,
        sign: 1.,
        temperature: [293.15, 313.15],
        pressure: [1e4, 1e7],
        target: Some((Temperature, 308.15)),
        straddle: false,
    }
}
fn request(arc: ArclengthRequest) -> SegmentRequest {
    SegmentRequest {
        arc,
        policy: EventPolicy::Cross,
        monitor: None,
        max_branches: 4,
        max_subsets: 32,
    }
}
fn check_balances(r: &EquilibriumResult) {
    let c = &r.compiled;
    let at = r.state.as_ref().unwrap();
    let tol = c.inputs().policy.tolerances.row;
    let mut residual = at.feed.clone();
    for phase in &at.phases {
        let charge: f64 = phase
            .composition
            .iter()
            .zip(&c.inputs().species)
            .map(|(x, s)| x * f64::from(s.charge))
            .sum();
        assert!(charge.abs() <= tol);
        for (v, x) in residual.iter_mut().zip(&phase.composition) {
            *v -= phase.amount * x;
        }
    }
    for (s, spec) in c.solids().iter().zip(&c.inputs().solids) {
        let n = s.column.map_or(0., |j| at.point[j]);
        for (v, x) in residual.iter_mut().zip(&spec.dissolution.stoichiometry) {
            *v -= n * x;
        }
    }
    for k in 0..c.rank() {
        let value: f64 = c.b().row(k).iter().zip(&residual).map(|(b, x)| b * x).sum();
        assert!(
            value.abs() <= tol * at.feed_total,
            "conserved row {k}: {value}"
        );
    }
}
fn run(path: &CompiledSystem, start: &StartPoint, o: &SegmentRequest) -> SegmentResult {
    let (result, work, status) = trace(path, start, o);
    status.unwrap();
    check_trace(&result, work, o);
    result
}

fn trace(
    path: &CompiledSystem,
    start: &StartPoint,
    o: &SegmentRequest,
) -> (SegmentResult, Work, Result<(), DeclaredError>) {
    let mut w = DriverLimits::default();
    let mut result = SegmentResult::default();
    let status = trace_segments_into(&mut PounceBackend, path, start, o, &mut w, &mut result);
    let r = &result.path;
    eprintln!(
        "stop {:?} {:?} failure {:?} states {} rejected {} work {:?} scans {} last {:?} {:?}",
        r.stop,
        result.status,
        r.failure,
        r.states.len(),
        r.rejected.len(),
        w.budget_spent(),
        result.monitor.scans.len(),
        r.states.last().and_then(|r| {
            let a = r.state.as_ref()?;
            Some((a.temperature, a.pressure, &r.active_solids))
        }),
        r.rejected
            .last()
            .map(|r| (&r.failure, r.residual_norm, r.topology_event))
    );
    (result, w.budget_spent(), status)
}

fn check_trace(result: &SegmentResult, work: Work, o: &SegmentRequest) {
    let r = &result.path;
    let mut logged = Work::default();
    for a in &r.arc.log {
        logged.attempts += a.work.attempts;
        logged.iterations += a.work.iterations;
        logged.evaluations += a.work.evaluations;
        logged.hessian_calls += a.work.hessian_calls;
        if let Some(id) = a.result {
            r.result(id);
        }
    }
    assert_eq!(logged, work);
    assert_eq!(
        result
            .monitor
            .scans
            .iter()
            .map(|s| s.report.trial_invocations)
            .sum::<usize>(),
        r.arc.log.iter().map(|a| a.trials).sum::<usize>()
    );
    for state in &r.states {
        check_balances(state);
    }
    for e in &result.events {
        let pin = r.result(e.located);
        check_balances(pin);
        let at = pin.state.as_ref().unwrap();
        eprintln!(
            "{:?} {} T={} P={} residual={} slopes {:?} errors {:?}",
            e.transition,
            e.ordinal,
            at.temperature,
            at.pressure,
            pin.residual_norm,
            [e.before.slope, e.after.slope],
            [e.before.error, e.after.error]
        );
        assert!(e.before.slope < -e.before.error && e.after.slope > e.after.error);
        assert!(pin.residual_norm <= pin.compiled.inputs().policy.tolerances.row);
        assert!(e.restart.is_some() || o.policy == EventPolicy::Stop);
        verify_sides(e, pin);
    }
    if o.monitor.is_none() {
        assert!(r.arc.log.iter().all(|a| a.trials == 0 && a.searches == 0));
    }
}
#[test]
fn sulfate_invariant() {
    let m = sulfate::model();
    let grid = [293.15, 298.15, 303.15, 308.15, 313.15];
    let faces = grid.map(|t| {
        let r = solved(&compile(&m, one(3), sulfate_input(&m, t)));
        eprintln!(
            "T {t} active {:?} affinities {:?}",
            r.active_solids,
            r.solid_candidate
                .as_ref()
                .unwrap()
                .rows
                .iter()
                .map(|s| s.affinity)
                .collect::<Vec<_>>()
        );
        r.active_solids
    });
    assert!(faces[..4].iter().all(|face| face == &[true, false]));
    assert_eq!(faces[4], [false, true]);
    let (low, high) = (grid[3], grid[4]);
    for (t, target) in [(low, high), (high, low)] {
        let c = compile(&m, one(3), sulfate_input(&m, t));
        let r = solve_compiled(&c).unwrap();
        assert!(r.success, "{:?}", r.failure);
        eprintln!(
            "{t} K face {:?} {:?}",
            r.active_solids,
            r.solid_candidate.as_ref().unwrap().rows
        );
        let path = release_intensive(&c, Temperature)
            .unwrap()
            .with_solid_presence(&r.active_solids)
            .unwrap();
        let start = path_start(&path, &c, r.coordinates()).unwrap();
        let mut o = options();
        o.target = Some((Temperature, target));
        o.sign = (target - t).signum();
        let trace = run(&path, &start, &request(o));
        assert_eq!(trace.events.len(), 2);
        for e in &trace.events {
            let pin = trace.path.result(e.located);
            let at = pin.state.as_ref().unwrap();
            assert!((low..high).contains(&at.temperature));
            assert!(pin.compiled.solids()[e.ordinal].column.is_none());
            for i in 0..2 {
                let g = solid_affinity(&pin.compiled, at, i).unwrap();
                eprintln!("affinity {i} {g}");
                assert!(g.abs() <= c.inputs().policy.tolerances.row);
            }
        }
        let mid = trace.path.result(trace.events[0].restart.unwrap());
        let info = mid.redistribution.as_ref().unwrap();
        eprintln!(
            "rank {} null {:?} residuals {:?} spectrum {:?} band {:?}",
            info.rank,
            info.directions,
            info.projected_residuals,
            info.spectrum,
            mid.reduced_hessian_band
        );
        assert_eq!(
            (info.rank, info.columns.len(), info.directions.len()),
            (2, 3, 1)
        );
        let band = mid.reduced_hessian_band.unwrap();
        assert!(info.spectrum[0].abs() <= band);
        assert!(info.projected_residuals[0] <= band);
        assert!(info.spectrum[1..].iter().all(|&v| v > band));
        let end = trace.path.states.last().unwrap();
        let cold = solve_compiled(&compile(&m, one(3), sulfate_input(&m, target))).unwrap();
        assert_eq!(end.active_solids, cold.active_solids);
        assert!((end.state.as_ref().unwrap().temperature - target).abs() < 1e-10);
    }
}

fn binary() -> (CompiledSystem, StartPoint) {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![2., 2.]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(1e6);
    let c = compile(&m, vle(2, Free), a);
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
    y.resize(c.layout().unknown_count(), 0.);
    let path = release_intensive(&c, Pressure).unwrap();
    let start = path_start(&path, &c, &y).unwrap();
    (path, start)
}
#[test]
fn bubble_and_dew() {
    for sign in [-1., 1.] {
        let (path, start) = binary();
        let mut o = options();
        o.initial_axis = Pressure;
        o.temperature = [100., 350.];
        o.sign = sign;
        o.target = None;
        let mut req = request(o);
        req.policy = EventPolicy::Stop;
        let trace = run(&path, &start, &req);
        assert_eq!(trace.events.len(), 1);
        let event = &trace.events[0];
        assert_eq!(event.transition, Transition::FluidDisappears);
        let pin = trace.path.result(event.located);
        let at = pin.state.as_ref().unwrap();
        assert_eq!(at.phases[event.ordinal].amount, 0.);
        assert_eq!(pin.compiled.phases()[event.ordinal].amount, Pinned(0.));
        assert_eq!(
            pin.compiled.phases()[event.ordinal].kind,
            if sign < 0. { Liquid } else { Vapor }
        );
        let mut a = inputs(&model(&[0, 0]), vec![2., 2.]);
        a.specification.temperature = Intensive::Fixed(200.);
        a.specification.pressure = Intensive::Free(Some(at.pressure));
        let cold = compile_declared(
            path.model(),
            &DeclaredProblem::new(pin.compiled.topology().clone(), a).unwrap(),
        )
        .unwrap();
        let cold = solve_compiled(&cold).unwrap();
        assert!(cold.success, "{:?}", cold.failure);
        assert!((cold.state.as_ref().unwrap().pressure / at.pressure - 1.).abs() < 1e-10);
    }
}
#[test]
fn search_budget_retains_seed() {
    let (path, start) = binary();
    let mut o = options();
    o.initial_axis = Pressure;
    o.temperature = [100., 350.];
    o.target = None;
    let mut req = request(o);
    req.monitor = Some(MonitorOptions {
        cadence: 1,
        searches: 0,
        trials: 10,
        phases: None,
    });
    let trace = run(&path, &start, &req);
    assert_eq!(trace.path.arc.exhausted, Some(ArcLimit::Searches));
    assert_eq!(trace.path.states.len(), 1);
    let monitor = req.monitor.as_mut().unwrap();
    monitor.searches = 10;
    monitor.trials = 1;
    let interrupted = run(&path, &start, &req);
    assert_eq!(interrupted.path.arc.exhausted, Some(ArcLimit::Trials));
    assert_eq!(interrupted.monitor.scans[0].report.trial_invocations, 1);
    assert_eq!(interrupted.path.states.len(), 1);
}

#[path = "common/mea.rs"]
mod mea;
fn mea_search(c: &CompiledSystem) -> SaturationSearch {
    let mut initial = c.n_feed().to_vec();
    initial[0] = 0.;
    let mut direction = vec![0.; initial.len()];
    direction[0] = 1.;
    SaturationSearch {
        affine: AffineLoading {
            initial,
            direction,
            lower: 0.105,
            upper: 0.115,
            seed: 0.11,
            pressure_pa: 6483.9064166368,
        },
        grid: vec![0.105, 0.115],
        loading_cap: None,
    }
}

#[test]
fn mea_bubble_loading() {
    use epcsaft_eq::loading::search_loading;
    let m = mea::model();
    let (mut a, l, v) = mea::bubble(&m);
    let topology = DeclaredTopology::new(l, vec![v]).unwrap();
    let c = compile(&m, topology.clone(), a.clone());
    let search = mea_search(&c);
    let reference = search_loading(
        &mut PounceBackend,
        &c,
        &search,
        &mut DriverLimits::default(),
    )
    .unwrap();
    let candidate = &reference.candidates[reference.accepted.unwrap()];
    a.feed.values[0] = 0.105;
    let left = compile(&m, topology.clone(), a.clone());
    a.feed.values[0] = 0.115;
    let right = compile(&m, topology, a);
    let r = solve_compiled(&left).unwrap();
    assert!(r.success, "{:?}", r.failure);
    let path = straight_cell(&left, &right, &[]).unwrap();
    let start = path_start(&path, &left, r.coordinates()).unwrap();
    let mut o = options();
    o.initial_axis = Lever(0);
    o.temperature = [300., 330.];
    o.pressure = [1e3, 1e5];
    o.target = Some((Pressure, search.affine.pressure_pa));
    let trace = trace_arclength(
        &mut PounceBackend,
        &path,
        &start,
        &o,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(trace.success(), "{:?} {:?}", trace.stop, trace.failure);
    let at = trace.states.last().unwrap().state.as_ref().unwrap();
    eprintln!(
        "MEA loading {} reference {} pressure {}",
        at.feed[0], candidate.loading, at.pressure
    );
    assert!((at.feed[0] - candidate.loading).abs() <= c.inputs().policy.tolerances.row);
}

// #473 F-P4.2. Local reacting flash at fixed T,P. The two finite searches
// below describe the endpoints separately from the crossing test.
#[test]
fn mea_loading_crosses_bubble_both_ways() {
    use epcsaft_eq::{loading::search_loading, stability::*};
    let m = mea::model();
    let (mut a, l, mut v) = mea::bubble(&m);
    let bubble = compile(
        &m,
        DeclaredTopology::new(l.clone(), vec![v.clone()]).unwrap(),
        a.clone(),
    );
    let search = mea_search(&bubble);
    let (low, high) = (search.affine.lower, search.affine.upper);
    a.specification.pressure = Intensive::Fixed(search.affine.pressure_pa);
    v.amount = Free;
    let liquid = DeclaredTopology::new(l.clone(), vec![]).unwrap();
    let split = DeclaredTopology::new(l, vec![v.clone()]).unwrap();
    let cell = |loading, top: &DeclaredTopology| {
        let mut input = a.clone();
        input.feed.values[0] = loading;
        compile(&m, top.clone(), input)
    };
    v.composition_guess.clear();
    let mut req = request(ArclengthRequest {
        initial_axis: Lever(0),
        target: Some((Lever(0), 1.)),
        temperature: [300., 330.],
        pressure: [1e3, 1e5],
        ..options()
    });
    req.monitor = vapor_monitor();
    if let Some(mon) = &mut req.monitor {
        mon.phases = Some(vec![v]);
    }

    let mut work = DriverLimits::default();
    let search_result = search_loading(&mut PounceBackend, &bubble, &search, &mut work);
    eprintln!(
        "B work {:?} error {:?}",
        work.budget_spent(),
        search_result.as_ref().err()
    );
    let reference = search_result.as_ref().ok().and_then(|b| {
        eprintln!(
            "B complete {} accepted {:?} unresolved {:?} rejected {:?}",
            b.complete, b.accepted, b.unresolved, b.rejected_loadings
        );
        for node in &b.nodes {
            eprintln!(
                "B node {} mismatch {} +/- {}",
                node.loading, node.mismatch, node.pressure_error
            );
            record_state("node", &node.state);
        }
        for r in &b.rejected {
            record_state("B rejected", r);
        }
        for k in &b.candidates {
            eprintln!(
                "B loading {} admitted {} radius {:?}",
                k.loading, k.admitted, k.radius
            );
            record_state("candidate", &k.state);
        }
        let k = b.candidates.get(b.accepted?)?;
        (b.complete && k.admitted && k.state.success)
            .then_some(&k.state)
            .and_then(|r| MeasuredPoint::new("B", r, Some(&k.radius)))
    });

    let left = cell(low, &liquid);
    let right = cell(high, &split);
    let c1 = cold_solve("C1", solve_compiled(&left));
    let c2 = cold_solve("C2", solve_compiled(&right));
    let metastable = cold_solve("M", solve_compiled(&cell(high, &liquid)));
    let vapor = |label, state: Option<&EquilibriumResult>| {
        let Some(r) = state else {
            eprintln!("{label} vapor control unavailable without liquid solve");
            return None;
        };
        let mut work = DriverLimits::default();
        let report = stability_test(
            &mut PounceBackend,
            &r.compiled,
            r,
            &StabilityOptions {
                trials: req.monitor.as_ref()?.phases.clone(),
                ..Default::default()
            },
            &mut work,
        );
        eprintln!(
            "{label} vapor work {:?} error {:?}",
            work.budget_spent(),
            report.as_ref().err()
        );
        let s = report.ok()?;
        record_search(label, &s);
        Some(s)
    };
    let no_vapor = vapor("C1", c1.as_ref());
    let descent = vapor("M", metastable.as_ref());
    for (label, c, r) in [("C1", &left, &c1), ("C2", &right, &c2)] {
        endpoint_searches(label, &m, c.inputs(), r.as_ref());
    }

    let forward = follow("forward", c1.as_ref(), &cell(high, &liquid), &req);
    let reverse = follow("reverse", c2.as_ref(), &cell(low, &split), &req);

    let cold = [
        c1.as_ref().and_then(|r| MeasuredPoint::new("C1", r, None)),
        c2.as_ref().and_then(|r| MeasuredPoint::new("C2", r, None)),
    ];
    let mut ok = reference.is_some() && metastable.is_some();
    let mut checks = Vec::new();
    for (label, path, direction, start) in [
        ("forward", &forward, Transition::FluidAppears, 0),
        ("reverse", &reverse, Transition::FluidDisappears, 1),
    ] {
        let Some((out, _, status)) = path else {
            eprintln!("{label} endpoint and pin checks unavailable");
            ok = false;
            continue;
        };
        let p = &out.path;
        let reached = p.stop == epcsaft_eq::characteristic::ContinuationStop::ReachedTarget
            && p.path_values
                .last()
                .is_some_and(|q| (q - 1.).abs() <= 1e-10);
        ok &= status.is_ok() && reached && out.events.len() == 1;
        for (name, r, expected) in [
            ("start", p.states.first(), start),
            ("end", p.states.last().filter(|_| reached), 1 - start),
        ] {
            let point = r.and_then(|r| MeasuredPoint::new(name, r, None));
            ok &= point
                .as_ref()
                .is_some_and(|v| mea_topology(v.r, expected + 1));
            ok &= mea_compare(
                &format!("{label} {name}"),
                point.as_ref(),
                cold[expected].as_ref(),
                expected + 1,
            );
        }
        let Some(event) = out.events.first() else {
            eprintln!("{label} pin, S and limit unavailable");
            continue;
        };
        let pin = p.result(event.located);
        let measured = MeasuredPoint::new(label, pin, None);
        ok &= mea_compare(
            &format!("{label} B"),
            measured.as_ref(),
            reference.as_ref(),
            2,
        );
        let Some(at) = pin.state.as_ref() else {
            ok = false;
            continue;
        };
        let loading = at.feed[0];
        ok &= event.transition == direction
            && event.ordinal == 1
            && event.status == EventStatus::Crossed
            && event
                .restart
                .is_some_and(|id| mea_topology(p.result(id), 2 - start))
            && event.before.declaration.phases().len() == start + 1
            && event.after.declaration.phases().len() == 2 - start
            && at.phases.len() == 2
            && at.phases[1].amount == 0.;
        for r in &p.states {
            let Some(s) = r.state.as_ref() else {
                ok = false;
                continue;
            };
            let count = if s.feed[0] < loading { 1 } else { 2 };
            ok &= s.feed[0] != loading
                && mea_topology(r, count)
                && s.phases.iter().all(|f| f.amount > 0.);
        }
        let mut local_input = a.clone();
        local_input.feed.values.clone_from(&at.feed);
        local_input.specification.temperature = Intensive::Fixed(at.temperature);
        local_input.specification.pressure = Intensive::Fixed(at.pressure);
        let s = cold_solve(
            "cold at pin",
            solve_compiled(&compile(&m, liquid.clone(), local_input)),
        );
        let local = s.as_ref().and_then(|r| MeasuredPoint::new("S", r, None));
        ok &= mea_compare(&format!("{label} S"), measured.as_ref(), local.as_ref(), 1);
        checks.extend(s);
        if direction == Transition::FluidAppears {
            let seed = p.states.iter().find(|r| mea_topology(r, 2));
            let Some(seed) = seed else {
                eprintln!("D1-D3 unavailable without a corrected two-phase state");
                ok = false;
                continue;
            };
            let solve = |name, loading, seed: &EquilibriumResult| {
                let c = cell(loading, &split);
                let y = c
                    .layout()
                    .columns()
                    .iter()
                    .map(|&col| {
                        seed.compiled
                            .layout()
                            .column(col)
                            .map(|j| seed.coordinates()[j])
                    })
                    .collect::<Option<Vec<_>>>()?;
                cold_solve(
                    name,
                    continue_compiled(
                        &c,
                        &StartPoint::coordinates(y),
                        &mut PounceBackend,
                        &mut DriverLimits::default(),
                    ),
                )
            };
            let offsets = [("D1", 4e-5), ("D2", 2e-5), ("D3", 1e-5)]
                .map(|(name, h)| solve(name, loading + h, seed));
            let points = offsets
                .each_ref()
                .map(|s| s.as_ref().and_then(|r| MeasuredPoint::new("D", r, None)));
            ok &= mea_limit(measured.as_ref(), points.each_ref().map(Option::as_ref));
            checks.extend(offsets.into_iter().flatten());
            if c2.is_none()
                && reached
                && let Some(end) = p.states.last()
            {
                let _ = solve("C2 from forward endpoint", high, end);
            }
        }
    }

    // All independent controls, both directions and every available comparison
    // are recorded before any check can terminate the test.
    for r in checks
        .iter()
        .chain(c1.iter())
        .chain(c2.iter())
        .chain(metastable.iter())
    {
        check_balances(r);
    }
    for (out, work, _) in [&forward, &reverse].into_iter().flatten() {
        check_trace(out, *work, &req);
    }
    assert!(no_vapor.as_ref().is_some_and(decided), "C1 vapor control");
    assert!(
        descent.is_some_and(|s| s.descent() == StabilityDescent::ResolvedDescent),
        "M vapor control"
    );
    assert!(
        ok,
        "MEA crossing or state comparison failed, see recorded evidence"
    );
}

fn follow(
    label: &str,
    seed: Option<&EquilibriumResult>,
    end: &CompiledSystem,
    req: &SegmentRequest,
) -> Option<(SegmentResult, Work, Result<(), DeclaredError>)> {
    let Some(r) = seed else {
        eprintln!("{label} unavailable without cold seed");
        return None;
    };
    let setup = straight_cell(&r.compiled, end, &[]).and_then(|path| {
        let start = path_start(&path, &r.compiled, r.coordinates())?;
        Ok((path, start))
    });
    let (path, start) = setup
        .inspect_err(|e| eprintln!("{label} setup {e:?}"))
        .ok()?;
    Some(recorded_trace(label, &path, &start, req))
}

fn recorded_trace(
    label: &str,
    path: &CompiledSystem,
    start: &StartPoint,
    req: &SegmentRequest,
) -> (SegmentResult, Work, Result<(), DeclaredError>) {
    eprintln!(
        "{label} declaration {:?} amount rank {} columns {:?}",
        path.phases(),
        path.layout().amount_rank(),
        path.layout().columns()
    );
    let (out, work, status) = trace(path, start, req);
    eprintln!(
        "{label} {status:?} q {:?} retries {} bracket {:?} exhausted {:?}",
        out.path.path_values.last(),
        out.path.retries,
        out.path.arc.bracket,
        out.path.arc.exhausted
    );
    for (kind, states) in [
        ("accepted", &out.path.states),
        ("rejected", &out.path.rejected),
        ("auxiliary", &out.path.arc.auxiliary),
        ("critical", &out.path.critical_points),
    ] {
        for (i, s) in states.iter().enumerate() {
            record_state(&format!("{kind} {i}"), s);
        }
    }
    eprintln!(
        "competing {:?} {:?} cause {:?} unlocated {}",
        out.competing, out.competing_lineages, out.path.cause, out.path.arc.unlocated
    );
    for contact in &out.contacts {
        eprintln!(
            "contact {} {:?} {:?} slopes {:?} +/- {:?}",
            contact.lineage, contact.bracket, contact.distance, contact.slopes, contact.errors
        );
    }
    for (i, t) in out.path.arc.tangents.iter().enumerate() {
        eprintln!("tangent {i} {:?} metric {:?}", t.direction, t.metric);
    }
    for op in &out.path.arc.log {
        eprintln!("{op:?}");
    }
    eprintln!(
        "{label} monitor trials {} retired {:?} metastable {:?}",
        out.path.arc.log.iter().map(|a| a.trials).sum::<usize>(),
        out.monitor.retired,
        out.metastable
    );
    for scan in &out.monitor.scans {
        eprintln!("scan {:?} lineage {:?}", scan.state, scan.lineage);
        record_search("monitor", &scan.report);
        if scan.lineage.is_some() {
            for trial in &scan.report.trials {
                eprintln!(
                    "tracked x {:?} rho {:?} parent distances {:?}",
                    trial.composition,
                    trial.quantities.get("molar_density_mol_m3"),
                    trial.present_phase_comparisons
                );
            }
        }
    }
    for (id, x) in &out.monitor.minima {
        eprintln!(
            "minimum {id:?} {:?} {} {} +/- {} x {:?}",
            x.trial.phase.kind, x.lineage, x.distance, x.error, x.trial.composition
        );
    }
    for e in &out.events {
        eprintln!(
            "{label} {:?} {} {:?} cause {:?} pin {:?} restart {:?} bracket {:?}",
            e.transition, e.ordinal, e.status, e.cause, e.located, e.restart, e.bracket
        );
        eprintln!(
            "distance {} lineage {:?} fixed fluid {:?}",
            e.distance,
            e.lineage,
            e.fixed_fluid.as_ref().map(|a| a.status)
        );
        for side in [&e.before, &e.after] {
            eprintln!(
                "slope {} +/- {} rows {:?}",
                side.slope,
                side.error,
                evaluate_at(&side.declaration, &side.center).map(|r| r.values)
            );
        }
    }
    (out, work, status)
}

fn record_state(label: &str, r: &EquilibriumResult) {
    eprintln!(
        "{label} success {} residual {} cause {:?} {:?} work {:?} point {:?}",
        r.success,
        r.residual_norm,
        r.failure,
        r.topology_event,
        r.work_consumed,
        r.coordinates()
    );
    eprintln!(
        "classified {:?} raw {:?} rank {:?}",
        r.classified_residuals, r.raw_residuals, r.generic_rank
    );
    if !r.success {
        eprintln!(
            "rows {:?} columns {:?} optimizer {:?}",
            r.compiled.layout().rows(),
            r.compiled.layout().columns(),
            r.optimizer_outcome.as_ref().map(|o| (
                o.status,
                o.evidence.iterations.last(),
                &o.evidence.endpoint
            ))
        );
    }
    if let Some(s) = &r.state {
        eprintln!(
            "feed {:?} T {} P {} (mol, mol/m3) {:?}",
            s.feed,
            s.temperature,
            s.pressure,
            s.phases
                .iter()
                .zip(r.compiled.phases())
                .map(|(p, f)| (&f.name, f.kind, p.amount, p.molar_density(), &p.composition))
                .collect::<Vec<_>>()
        );
    }
    for a in &r.attempts {
        eprintln!(
            "attempt {:?} {:?} {:?} residual {} {:?} {:?}",
            a.kind, a.origin, a.status, a.residual_norm, a.failure, a.work
        );
    }
}

fn cold_solve(
    label: &str,
    solve: Result<EquilibriumResult, DeclaredError>,
) -> Option<EquilibriumResult> {
    let r = solve.inspect_err(|e| eprintln!("{label} {e:?}")).ok()?;
    record_state(label, &r);
    (r.success && r.state.is_some()).then_some(r)
}

fn decided(r: &StabilityReport) -> bool {
    r.completed
        && r.descent() == StabilityDescent::NoWitness
        && r.undecided().is_empty()
        && r.projection_failure.is_none()
}

fn record_search(label: &str, r: &StabilityReport) {
    eprintln!(
        "{label} completed {} {:?} undecided {:?} projection {:?} {} trials {}",
        r.completed,
        r.descent(),
        r.undecided(),
        r.projection_failure,
        r.message,
        r.trial_invocations
    );
    let unresolved = r.undecided();
    eprintln!("parent coordinates {:?}", r.parent_coordinates);
    for (i, t) in r.trials.iter().enumerate() {
        if unresolved.contains(&i) || t.resolved_descent {
            eprintln!(
                "trial {i} x {:?} residuals {:?} quantities {:?} splits {:?} optimizer {:?}",
                t.composition,
                t.raw_residuals,
                t.quantities,
                t.split_checks,
                t.optimizer.as_ref().map(|o| (
                    o.status,
                    o.evidence.iterations.last(),
                    &o.evidence.endpoint
                ))
            );
        }
        eprintln!(
            "{:?} {} {} {:?} TPD/RT {:?} error {:?} plane {:?} {} {}",
            t.phase.kind,
            t.seed,
            t.evidence,
            t.disposition,
            t.quantities.get("tpd_over_rt"),
            t.quantities.get("tpd_error_estimate_over_rt"),
            t.quantities.get("plane_value_error_estimate_over_rt"),
            t.message,
            t.diagnostic_cause
        );
    }
}

#[derive(Default)]
struct EndpointSearch {
    full: Option<StabilityDescent>,
    added_witness: bool,
    checked: bool,
    candidate: Option<EquilibriumResult>,
}

fn endpoint_searches(
    label: &str,
    m: &HelmholtzModel,
    a: &DeclaredInputs,
    state: Option<&EquilibriumResult>,
) -> EndpointSearch {
    use epcsaft_eq::stability::*;
    let mut search = EndpointSearch::default();
    let full = StabilityOptions {
        mode: StabilitySearchMode::Full,
        ..Default::default()
    };
    if let Some(r) = state {
        let options = GlobalStabilityOptions {
            full: full.clone(),
            restarts: 8,
            iterations: 2048,
            evaluations: 4096,
        };
        let mut work = DriverLimits::default();
        match stability_test_global(&mut PounceBackend, &r.compiled, r, &options, &mut work) {
            Err(e) => eprintln!("{label} Global refused {e:?}"),
            Ok(g) => {
                record_search("Global Full", &g.full);
                search.added_witness = !g.additional_witnesses.is_empty();
                search.full = Some(
                    if decided(&g.full) && g.full.parent_coordinates == r.coordinates() {
                        StabilityDescent::NoWitness
                    } else if g.full.descent() == StabilityDescent::ResolvedDescent {
                        StabilityDescent::ResolvedDescent
                    } else {
                        StabilityDescent::Undecided
                    },
                );
                eprintln!(
                    "{label} Global restarts {} iterations {} evaluations {} additional {} unresolved {} exhausted {}",
                    g.restarts,
                    g.iterations,
                    g.evaluations,
                    g.additional_witnesses.len(),
                    g.unresolved,
                    g.exhausted
                );
                for t in g.additional_witnesses {
                    eprintln!("witness {:?} {:?}", t.composition, t.quantities);
                }
            }
        }
        eprintln!("{label} Global work {:?}", work.budget_spent());
    } else {
        eprintln!("{label} Global unavailable without declared solve");
    }

    let mut work = DriverLimits::default();
    let result = discover_phases(&mut PounceBackend, m, a, &full, &mut work);
    eprintln!(
        "{label} discovery work {:?} error {:?}",
        work.budget_spent(),
        result.as_ref().err()
    );
    let Ok(d) = result else {
        return search;
    };
    eprintln!(
        "discovery {:?} {} failures {:?} unsearched {:?} final {:?} vanished {:?}",
        d.termination, d.message, d.failures, d.unsearched, d.final_round, d.vanished_rounds
    );
    for (role, r) in d.declaration_roles.iter().zip(&d.declarations) {
        record_state(role, r);
    }
    for round in &d.rounds {
        record_search("Full", round);
    }
    // Same checked Full admission as epcsaft-py, including a partitioned
    // endpoint search after a vanished phase.
    let checked = d.candidate.as_ref().is_some_and(|r| {
        record_state("discovery candidate", r);
        let at_candidate =
            |s: &StabilityReport| decided(s) && s.parent_coordinates == r.coordinates();
        d.completed()
            && r.success
            && match d.final_round {
                Some(i) => d.rounds.get(i).is_some_and(at_candidate),
                None => d.vanished_rounds.last().is_some_and(|&(_, i)| {
                    i < d.rounds.len() && d.rounds[i..].iter().all(at_candidate)
                }),
            }
    });
    eprintln!(
        "{label} Global Full {:?} checked Full flash {checked}",
        search.full
    );
    search.checked = checked;
    search.candidate = d.candidate;
    search
}

fn mea_topology(r: &EquilibriumResult, count: usize) -> bool {
    let p = r.compiled.phases();
    r.success
        && (1..=2).contains(&count)
        && p.len() == count
        && p[0].kind == Liquid
        && p[0].support == [0, 1, 2, 3, 4, 5, 6, 7, 8]
        && r.state.as_ref().is_some_and(|s| {
            s.phases.len() == count
                && (count == 1
                    || (p[1].kind == Vapor
                        && p[1].support == [0, 1, 2]
                        && s.phases[0].molar_density() > s.phases[1].molar_density()))
        })
}

struct MeasuredPoint<'a> {
    r: &'a EquilibriumResult,
    at: &'a PhasePoint,
    estimate: Option<EquilibriumNumericalEstimates>,
    reference: Option<&'a [f64]>,
}

impl<'a> MeasuredPoint<'a> {
    fn new(label: &str, r: &'a EquilibriumResult, reference: Option<&'a [f64]>) -> Option<Self> {
        let at = r.state.as_ref()?;
        let estimate = if reference.is_none() {
            Some(
                epcsaft_eq::sensitivity::equilibrium_numerical_estimates(&r.action_state())
                    .inspect_err(|e| eprintln!("{label} estimate refused {e:?}"))
                    .ok()?,
            )
        } else {
            None
        };
        let point = Self {
            r,
            at,
            estimate,
            reference,
        };
        let radius = point.radius();
        eprintln!("{label} radius {radius:?}");
        (r.success
            && radius.len() == at.point.len()
            && radius.iter().all(|e| e.is_finite() && *e >= 0.))
        .then_some(point)
    }
    fn radius(&self) -> &[f64] {
        self.estimate.as_ref().map_or_else(
            || self.reference.unwrap_or_default(),
            |e| e.coordinates.radius.as_slice(),
        )
    }
    // Fixed coordinates (including the zero vapor pin) have zero radius.
    fn error(&self, col: epcsaft_eq::layout::Coordinate) -> f64 {
        let layout = self.r.compiled.layout();
        if col == Loading
            && let Some(j) = layout.column(Lever(0))
        {
            return 0.01 * self.radius()[j];
        }
        layout.column(col).map_or(0., |j| self.radius()[j])
    }
}

fn mea_compare(
    label: &str,
    a: Option<&MeasuredPoint>,
    b: Option<&MeasuredPoint>,
    phases: usize,
) -> bool {
    let (Some(a), Some(b)) = (a, b) else {
        eprintln!("{label} unavailable");
        return false;
    };
    if !mea_topology(a.r, a.at.phases.len())
        || !mea_topology(b.r, phases)
        || a.at.phases.len() < phases
    {
        return false;
    }
    let mut ok = true;
    let mut compare = |col, x: f64, y: f64| {
        let delta = (x - y).abs();
        let limit = if matches!(col, LogMoleFraction { .. }) {
            1e-10
        } else {
            1e-12_f64.max(1e-10 * x.abs().max(y.abs()))
        };
        // Only log-packing errors may be used for the packing comparison.
        let paired = match col {
            LogPacking(i) => (a.at.phases[i].eta.ln() - b.at.phases[i].eta.ln()).abs(),
            _ => delta,
        };
        let error = a.error(col) + b.error(col);
        let pass = delta <= limit || paired <= error;
        eprintln!(
            "{label} {col:?} delta {delta:e} limit {limit:e} coordinate delta {paired:e} radius {error:e} pass {pass}"
        );
        ok &= pass;
    };
    let loading = |p: &MeasuredPoint| {
        p.r.compiled
            .layout()
            .column(Loading)
            .map_or(p.at.feed[0], |j| p.at.point[j])
    };
    compare(Loading, loading(a), loading(b));
    compare(Temperature, a.at.temperature, b.at.temperature);
    compare(Pressure, a.at.pressure, b.at.pressure);
    for phase in 0..phases {
        let (x, y) = (&a.at.phases[phase], &b.at.phases[phase]);
        compare(Amount(phase), x.amount, y.amount);
        compare(LogPacking(phase), x.molar_density(), y.molar_density());
        for &species in &b.r.compiled.phases()[phase].support {
            compare(
                LogMoleFraction { phase, species },
                x.composition[species].ln(),
                y.composition[species].ln(),
            );
        }
    }
    ok
}

// rho = sum(x)/V. Use the original row-series projection for the ladder's
// density units, since a log-packing radius is not a density error.
fn density_errors(p: &MeasuredPoint, count: usize) -> Option<Vec<f64>> {
    let c = &p.r.compiled;
    let n = p.at.point.len();
    let mut y = [p.at.point.clone(), vec![0.; n]];
    let control = vec![0.; extended_control_width(c)];
    let mut g = epcsaft_eq::math::Matrix::from_fn(count, n, |_, _| 0.);
    for j in 0..n {
        y[1][j] = 1.;
        let series = evaluate_row_series(c, p.at, &y, &control)
            .inspect_err(|e| eprintln!("density action {e:?}"))
            .ok()?;
        y[1][j] = 0.;
        for (i, f) in p.at.phases.iter().take(count).enumerate() {
            let d = &series.phase.get(1)?[i];
            let ds = d[2..2 + f.composition.len()].iter().sum::<f64>();
            g[(i, j)] = (ds - f.molar_density() * d[1]) / f.volume;
        }
    }
    let err = epcsaft_eq::sensitivity::project_numerical_estimate(p.estimate.as_ref()?, &g)
        .inspect_err(|e| eprintln!("density estimate {e:?}"))
        .ok()?
        .radius;
    eprintln!("density radius {err:?}");
    err.iter().all(|e| e.is_finite() && *e >= 0.).then_some(err)
}

fn mea_limit(pin: Option<&MeasuredPoint>, d: [Option<&MeasuredPoint>; 3]) -> bool {
    let (Some(pin), [Some(a), Some(b), Some(c)]) = (pin, d) else {
        eprintln!("limit unavailable");
        return false;
    };
    let points = [pin, a, b, c];
    if !points.iter().all(|p| mea_topology(p.r, 2)) {
        return false;
    }
    let mut ok = [a, b, c].iter().all(|p| p.at.phases[1].amount > 0.);
    let mut limit = |col, [p, x, y, z]: [f64; 4], error: f64| {
        let e1 = 2. * z - y;
        let delta = (e1 - p).abs();
        let truncation = (e1 - (2. * y - x)).abs();
        eprintln!("limit {col:?} delta {delta:e} truncation {truncation:e} propagated {error:e}");
        ok &= delta <= truncation + error;
    };
    let error = |col| pin.error(col) + 2. * c.error(col) + b.error(col);
    for species in 0..9 {
        let col = LogMoleFraction { phase: 0, species };
        limit(
            col,
            points.map(|p| p.at.phases[0].composition[species].ln()),
            error(col),
        );
    }
    limit(
        Amount(1),
        points.map(|p| p.at.phases[1].amount),
        error(Amount(1)),
    );
    let [Some(ep), Some(eb), Some(ec)] = [pin, b, c].map(|p| density_errors(p, 1).map(|e| e[0]))
    else {
        eprintln!("density limit unresolved");
        return false;
    };
    limit(
        LogDensity(0),
        points.map(|p| p.at.phases[0].molar_density()),
        ep + eb + 2. * ec,
    );
    ok
}

#[allow(dead_code)]
#[allow(clippy::duplicate_mod)]
#[path = "common/vlle.rs"]
mod vlle;
fn ionic(m: &HelmholtzModel) -> (DeclaredTopology, DeclaredInputs) {
    let mut a = inputs(
        m,
        vec![
            0.646925133827633,
            0.07045345803743744,
            0.22564721508764596,
            0.028487096523641797,
            0.028487096523641797,
        ],
    );
    a.specification.temperature = Intensive::Fixed(293.15);
    a.specification.pressure = Intensive::Fixed(1e5);
    let mut water = phase(Liquid, Free, &[0, 1, 2, 3, 4]);
    let mut organic = water.clone();
    organic.name = "organic".into();
    water.composition_guess = vec![0.8, 0.05, 0.05, 0.05, 0.05];
    organic.composition_guess = vec![0.2, 0.1, 0.6998, 0.0001, 0.0001];
    (DeclaredTopology::new(water, vec![organic]).unwrap(), a)
}
fn solved(c: &CompiledSystem) -> EquilibriumResult {
    let r = solve_compiled(c).unwrap();
    assert!(r.success, "{:?}", r.failure);
    r
}
#[test]
fn salt_temperature_and_prescribed_lle() {
    let Some(m) = vlle::try_khudaida() else {
        return;
    };
    let (top, a) = ionic(&m);
    let c = compile(&m, top.clone(), a.clone());
    let reference = solved(&c);
    let mut salt = a.clone();
    salt.feed.values[3] += 0.001;
    salt.feed.values[4] += 0.001;
    let mut hot = a.clone();
    hot.specification.temperature = Intensive::Fixed(294.15);
    let mut endpoints = vec![];
    for end in [salt, hot] {
        let right = compile(&m, top.clone(), end);
        let cold = solved(&right);
        let path = straight_cell(&c, &right, &[]).unwrap();
        let start = path_start(&path, &c, reference.coordinates()).unwrap();
        let mut o = options();
        o.temperature = [280., 310.];
        o.initial_axis = Lever(0);
        o.target = Some((Lever(0), 1.));
        let trace = trace_arclength(
            &mut PounceBackend,
            &path,
            &start,
            &o,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert!(trace.success(), "{:?} {:?}", trace.stop, trace.failure);
        let at = trace.states.last().unwrap().state.as_ref().unwrap();
        for (p, q) in at.phases.iter().zip(&cold.state.as_ref().unwrap().phases) {
            assert!((p.composition[3] - p.composition[4]).abs() < 1e-12);
            assert!((p.amount - q.amount).abs() < 1e-10);
        }
        eprintln!(
            "ionic T {} salt {} amounts {:?}",
            at.temperature,
            at.feed[3],
            at.phases.iter().map(|p| p.amount).collect::<Vec<_>>()
        );
        endpoints.push(cold);
    }
    let prescribed = |r: &EquilibriumResult| {
        let mut x = a.clone();
        x.specification.pressure = Intensive::Free(Some(1e5));
        x.feed.values.clear();
        let f = &r.state.as_ref().unwrap().phases;
        x.prescribed_liquid_composition = Some(f[0].composition.clone());
        let mut conjugate = top.phases()[1].clone();
        conjugate.composition_guess = f[1].composition.clone();
        let top = DeclaredTopology::new(top.phases()[0].clone(), vec![conjugate]).unwrap();
        compile(&m, top, x)
    };
    let start = prescribed(&reference);
    let end = prescribed(&endpoints[0]);
    let left = solved(&start);
    let right = solved(&end);
    let path = straight_cell(&start, &end, &[]).unwrap();
    let seed = path_start(&path, &start, left.coordinates()).unwrap();
    let mut o = options();
    o.temperature = [280., 310.];
    o.initial_axis = Lever(0);
    o.target = Some((Lever(0), 1.));
    let trace = trace_arclength(
        &mut PounceBackend,
        &path,
        &seed,
        &o,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(trace.success(), "{:?} {:?}", trace.stop, trace.failure);
    let pt = trace.states.last().unwrap().state.as_ref().unwrap();
    eprintln!(
        "prescribed pressure {} cold {}",
        pt.pressure,
        right.state.as_ref().unwrap().pressure
    );
    assert!((pt.pressure / right.state.as_ref().unwrap().pressure - 1.).abs() < 1e-10);
}

#[allow(dead_code)]
#[path = "common/held.rs"]
mod held;
#[test]
fn evaporation_two_salts() {
    use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
    for salts in [1, 2] {
        let Some(m) = held::try_chlorides(salts) else {
            return;
        };
        let feed = if salts == 1 {
            vec![2. / 0.01801528, 8., 8.]
        } else {
            vec![2. / 0.01801528, 8., 2.25, 10.25]
        };
        let mut a = inputs(&m, feed);
        a.specification.temperature = Intensive::Fixed(298.15);
        a.specification.pressure = Intensive::Fixed(101325.);
        a.source_reference = Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: if salts == 1 {
                vec![0., 1., 1.]
            } else {
                vec![0., 1., 1., 2.]
            },
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![],
        });
        for (name, stoichiometry, law, volume) in [
            (
                "halite",
                if salts == 1 {
                    vec![0., 1., 1.]
                } else {
                    vec![0., 1., 0., 1.]
                },
                ReactionLaw::EquilibriumConstant((9038.7 / (R * 298.15)).exp()),
                2.71e-5,
            ),
            (
                "sylvite",
                vec![0., 0., 1., 1.],
                ReactionLaw::Correlation(ReactionLogPolynomial {
                    coefficients: [
                        -116.4440307378019,
                        30244.455196476792,
                        0.,
                        0.22752994596420664,
                        -3166975.536904011,
                        -0.00017023011592504983,
                    ],
                    reference_temperature: 298.15,
                    temperature_min: 273.15,
                    temperature_max: 373.15,
                    standard_state_id: "molality-infinite-dilution".into(),
                }),
                3.75e-5,
            ),
        ]
        .into_iter()
        .take(salts)
        {
            a.solids.push(SolidSpec {
                cage: None,
                dissolution: ReactionSpec {
                    name: name.into(),
                    stoichiometry,
                    law,
                    reference: Some(ReactionReference {
                        reference_pressure_pa: Some(101325.),
                        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                    }),
                },
                amount: Free,
                molar_volume_m3_per_mol: volume,
                pressure_min_pa: None,
                pressure_max_pa: None,
            });
        }
        let dilute = compile(&m, one(salts + 2), a.clone());
        a.feed.values[0] /= 2.;
        let concentrated = compile(&m, one(salts + 2), a);
        for (start, end) in [(&dilute, &concentrated), (&concentrated, &dilute)] {
            let left = solved(start);
            let right = solved(end);
            let path = straight_cell(start, end, &[])
                .unwrap()
                .with_solid_presence(&left.active_solids)
                .unwrap();
            let seed = path_start(&path, start, left.coordinates()).unwrap();
            let mut o = options();
            o.initial_axis = Lever(0);
            o.target = Some((Lever(0), 1.));
            let mut req = request(o);
            let result = run(&path, &seed, &req);
            assert_eq!(result.events.len(), salts);
            let mut expected = (0..salts).collect::<Vec<_>>();
            if left.active_solids[0] {
                expected.reverse();
            }
            assert_eq!(
                result.events.iter().map(|e| e.ordinal).collect::<Vec<_>>(),
                expected
            );
            for event in &result.events {
                assert!(event.fixed_solid.is_some());
                let state = result.path.result(event.located).state.as_ref().unwrap();
                eprintln!(
                    "Na/K salts {salts} ordinal {} water kg {}",
                    event.ordinal,
                    state.feed[0] * 0.01801528
                );
            }
            if salts == 1 && !left.active_solids[0] {
                req.max_subsets = 1;
                let limited = trace_segments(
                    &mut PounceBackend,
                    &path,
                    &seed,
                    &req,
                    &mut DriverLimits::default(),
                )
                .unwrap();
                assert_eq!(limited.path.arc.exhausted, Some(ArcLimit::Subsets));
                assert_eq!(
                    limited
                        .path
                        .arc
                        .log
                        .iter()
                        .map(|a| a.subsets)
                        .sum::<usize>(),
                    1
                );
                assert!(limited.events[0].restart.is_none());
            }
            assert_eq!(
                result.path.states.last().unwrap().active_solids,
                right.active_solids
            );
        }
    }
}

#[test]
fn monitored_reverse_bubble_and_dew() {
    for (kind, p, sign, expected) in [
        (Vapor, 4e5, 1., 439950.1117671224),
        (Liquid, 2.8e6, -1., 2671240.2930012722),
    ] {
        let m = model(&[0, 0]);
        let mut a = inputs(&m, vec![2., 2.]);
        a.specification.temperature = Intensive::Fixed(200.);
        a.specification.pressure = Intensive::Fixed(p);
        let c = compile(
            &m,
            DeclaredTopology::new(phase(kind, Free, &[0, 1]), vec![]).unwrap(),
            a,
        );
        let r = solved(&c);
        let path = release_intensive(&c, Pressure).unwrap();
        let start = path_start(&path, &c, r.coordinates()).unwrap();
        let mut o = options();
        o.initial_axis = Pressure;
        o.temperature = [100., 350.];
        o.sign = sign;
        o.target = Some((Pressure, 1e6));
        let mut req = request(o);
        req.monitor = Some(MonitorOptions {
            cadence: 5,
            searches: 1000,
            trials: 1000,
            phases: Some(vec![phase(
                if kind == Liquid { Vapor } else { Liquid },
                Free,
                &[0, 1],
            )]),
        });
        let trace = run(&path, &start, &req);
        if trace.events.is_empty() {
            for scan in trace.monitor.scans.iter().take(2) {
                eprintln!("projection {:?}", scan.report.projection_failure);
                for t in scan.report.trials.iter().take(3) {
                    eprintln!(
                        "trial {} {} {:?} {:?} {:?}",
                        t.evidence,
                        t.message,
                        t.disposition,
                        t.quantities.get("tpd_over_rt"),
                        t.quantities.get("reconstructed_stationarity_residual")
                    );
                }
            }
        }
        assert!(trace.path.success());
        let event = &trace.events[0];
        assert_eq!(event.transition, Transition::FluidAppears);
        let pin = trace.path.result(event.located);
        assert!((pin.state.as_ref().unwrap().pressure / expected - 1.).abs() < 1e-10);
        let lineage = event.lineage.unwrap();
        let readings: Vec<_> = trace
            .monitor
            .minima
            .iter()
            .filter(|(_, x)| x.lineage == lineage)
            .collect();
        assert!(readings.iter().any(|(_, x)| x.distance > x.error));
        assert!(readings.iter().any(|(_, x)| x.distance < -x.error));
        if kind == Vapor {
            req.arc.target = Some((Pressure, pin.state.as_ref().unwrap().pressure));
            let unresolved = run(&path, &start, &req);
            assert_eq!(unresolved.status, Some(EventStatus::UnresolvedTrial));
            assert!(unresolved.path.arc.unlocated && unresolved.events.is_empty());
            let bracket = unresolved.path.arc.bracket.unwrap();
            assert!(
                unresolved
                    .monitor
                    .minima
                    .iter()
                    .any(|(id, m)| *id == bracket[1] && m.distance.abs() <= m.error)
            );
        }
    }
}

#[test]
fn solid_boundary_temperature_pressure_ladders() {
    use epcsaft_eq::layout::RowKind;
    let m = sulfate::model();
    let left = compile(&m, one(3), sulfate_input(&m, 298.15));
    let mut input = sulfate_input(&m, 303.15);
    input.specification.pressure = Intensive::Fixed(2e5);
    let right = compile(&m, one(3), input);
    let path = straight_cell(&left, &right, &[])
        .unwrap()
        .with_solid_presence(&[true, false])
        .unwrap();
    let pin = path.boundary_pin(SolidAmount(1)).unwrap();
    for c in [&path, &pin] {
        let mut y = c.generic_point().unwrap();
        y[c.layout().column(Temperature).unwrap()] = 301.;
        y[c.layout().column(Pressure).unwrap()] = 1.5e5;
        y[c.layout().column(Lever(0)).unwrap()] = 0.4;
        let at = prepare_point(c, &y, Default::default()).unwrap();
        let n = y.len();
        let jac = jacobian_at(c, &at, false).unwrap();
        for i in 0..2 {
            if i == 1 && c.solids()[i].column.is_some() {
                continue;
            }
            let row = c.layout().row_index(RowKind::SolidAffinity, i).unwrap();
            let mut lambda = vec![0.; n];
            lambda[row] = 1.;
            let h = constraint_hessian_at(c, &at, &lambda).unwrap();
            for col in [Temperature, Pressure] {
                let j = c.layout().column(col).unwrap();
                let sample = |delta: f64| {
                    let mut z = y.clone();
                    z[j] += delta;
                    let p = prepare_point(c, &z, Default::default()).unwrap();
                    let mut vals =
                        jacobian_at(c, &p, false).unwrap()[row * n..(row + 1) * n].to_vec();
                    vals.push(evaluate_at(c, &p).unwrap().values[row]);
                    vals
                };
                let derivative = |d: f64| {
                    sample(d)
                        .iter()
                        .zip(sample(-d))
                        .map(|(x, y)| (x - y) / (2. * d))
                        .collect::<Vec<_>>()
                };
                let d = 0.0003 * y[j];
                let coarse = derivative(d);
                let fine = derivative(d / 2.);
                for k in 0..=n {
                    let fd = (4. * fine[k] - coarse[k]) / 3.;
                    let exact = if k == n {
                        jac[row * n + j]
                    } else {
                        h[k * n + j]
                    };
                    assert!(
                        (fd - exact).abs() <= 1e-8 * fd.abs().max(1.),
                        "{i} {col:?} {k} {fd} {exact}"
                    );
                }
                if col == Pressure {
                    let v = c.inputs().solids[i].molar_volume_m3_per_mol;
                    let rt =
                        epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K * at.temperature;
                    assert!((jac[row * n + j] * rt / v - 1.).abs() < 1e-12);
                    assert!(
                        (h[c.layout().column(Temperature).unwrap() * n + j] * rt * at.temperature
                            / v
                            + 1.)
                            .abs()
                            < 1e-12
                    );
                }
            }
        }
    }
}

fn c4_phases() -> [PhaseSpec; 3] {
    let mut a = phase(Liquid, Free, &[0, 1]);
    let mut b = a.clone();
    b.name = "organic".into();
    let mut v = phase(Vapor, Pinned(0.1), &[0, 1]);
    a.composition_guess = vec![0.99936, 0.00064];
    b.composition_guess = vec![0.31960, 0.68040];
    v.composition_guess = vec![0.98, 0.02];
    [a, b, v]
}

#[test]
fn vlle_redistribution_to_both_ends() {
    let m = vlle::c4();
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(298.15);
    a.specification.pressure = Intensive::Free(Some(3200.));
    let [l1, l2, v] = c4_phases();
    let c = compile(&m, DeclaredTopology::new(l1, vec![l2, v]).unwrap(), a);
    let s = solved(&c);
    let n = c.layout().unknown_count() + 1;
    let mut section = Section {
        normal: vec![0.; n],
        origin: vec![0.; n],
    };
    section.normal[c.layout().primal_size()] = 1.;
    section.origin[c.layout().primal_size()] = 0.1;
    let path = c.path_cell(vec![], &[Amount(2)], vec![], section).unwrap();
    let seed = path_start(&path, &c, s.coordinates()).unwrap();
    let mut vanished = vec![];
    for sign in [-1., 1.] {
        let mut o = options();
        o.sign = sign;
        o.initial_axis = Pressure;
        o.pressure = [1e3, 1e4];
        let target = if sign < 0. { 5000. } else { 2000. };
        o.target = Some((Pressure, target));
        let req = request(o);
        let trace = run(&path, &seed, &req);
        let event = &trace.events[0];
        assert_eq!(event.status, EventStatus::Crossed);
        assert_eq!(event.ordinal, if sign < 0. { 2 } else { 0 });
        assert!(trace.path.success());
        assert!(
            (trace
                .path
                .states
                .last()
                .unwrap()
                .state
                .as_ref()
                .unwrap()
                .pressure
                - target)
                .abs()
                < 1e-6
        );
        vanished.push(event.ordinal);
        let pin = trace.path.result(event.located);
        let pt = pin.state.as_ref().unwrap();
        assert_eq!(pt.phases[event.ordinal].amount, 0.);
        for r in trace
            .path
            .states
            .iter()
            .take_while(|r| r.compiled.phases().len() == 3)
        {
            let redis = r.redistribution.as_ref().unwrap();
            assert_eq!((redis.rank, redis.directions.len()), (2, 1));
            let at = r.state.as_ref().unwrap();
            assert!((at.pressure / pt.pressure - 1.).abs() < 1e-10);
            for (p, q) in at.phases.iter().zip(&pt.phases) {
                assert!((p.composition[0] - q.composition[0]).abs() < 1e-10);
            }
        }
    }
    assert_ne!(vanished[0], vanished[1]);
}

#[test]
fn lle_feed_disappearance() {
    let m = vlle::c4();
    let [l1, l2, _] = c4_phases();
    let top = DeclaredTopology::new(l1, vec![l2]).unwrap();
    let cell = |x: f64| {
        let mut a = inputs(&m, vec![x, 1. - x]);
        a.specification.temperature = Intensive::Fixed(298.15);
        a.specification.pressure = Intensive::Fixed(1e5);
        compile(&m, top.clone(), a)
    };
    let c = cell(0.5);
    let left = solved(&c);
    let path = straight_cell(&c, &cell(0.25), &[]).unwrap();
    let seed = path_start(&path, &c, left.coordinates()).unwrap();
    let mut o = options();
    o.initial_axis = Lever(0);
    o.target = Some((Lever(0), 1.));
    let trace = run(&path, &seed, &request(o));
    let event = &trace.events[0];
    let pin = trace.path.result(event.located);
    let pt = pin.state.as_ref().unwrap();
    assert_eq!(pt.phases[event.ordinal].amount, 0.);
    assert!(
        (pt.feed[0] - left.state.as_ref().unwrap().phases[1 - event.ordinal].composition[0]).abs()
            < 1e-10
    );
    assert_eq!(trace.path.states.last().unwrap().compiled.phases().len(), 1);
    assert_eq!(event.status, EventStatus::Crossed);
    assert!(event.fixed_fluid.is_some());
    let survivor = &left.compiled.phases()[1 - event.ordinal];
    let single = |x: f64| {
        let mut a = inputs(&m, vec![x, 1. - x]);
        a.specification.temperature = Intensive::Fixed(298.15);
        a.specification.pressure = Intensive::Fixed(1e5);
        compile(
            &m,
            DeclaredTopology::new(survivor.clone(), vec![]).unwrap(),
            a,
        )
    };
    let c = single(0.25);
    let s = solved(&c);
    let rev = straight_cell(&c, &single(0.5), &[]).unwrap();
    let start = path_start(&rev, &c, s.coordinates()).unwrap();
    let mut options = request(options());
    options.arc.initial_axis = Lever(0);
    options.arc.target = Some((Lever(0), 1.));
    options.monitor = Some(MonitorOptions {
        cadence: 5,
        searches: 1000,
        trials: 2000,
        phases: Some(vec![left.compiled.phases()[event.ordinal].clone()]),
    });
    let back = run(&rev, &start, &options);
    let onset = &back.events[0];
    assert_eq!(onset.transition, Transition::FluidAppears);
    let reverse = back.path.result(onset.located).state.as_ref().unwrap();
    assert!((reverse.feed[0] - pt.feed[0]).abs() < 1e-10);
    assert_eq!(back.path.states.last().unwrap().compiled.phases().len(), 2);
}

/// Re-solve independent one-sided sections. For a removed fluid, minimize
/// against the displaced parent plane rather than replaying the path tangent.
fn verify_sides(e: &PathEvent, pin: &EquilibriumResult) {
    use epcsaft_eq::stability::{StabilityOptions, stability_test};
    for (side, sign) in [(&e.before, -1.), (&e.after, 1.)] {
        let c = &side.declaration;
        let central = evaluate_at(c, &side.center).unwrap();
        assert!(
            central
                .values
                .iter()
                .all(|r| r.abs() <= c.inputs().policy.tolerances.row),
            "{:?}",
            central.values
        );
        let t = &side.tangent;
        let active = (sign > 0.)
            == matches!(
                e.transition,
                Transition::FluidAppears | Transition::SolidAppears
            );
        let estimate = |h: f64| {
            let origin: Vec<_> = side
                .center
                .point
                .iter()
                .zip(&t.direction)
                .map(|(x, v)| x + h * v)
                .collect();
            let start = StartPoint::coordinates(origin.clone());
            let cell = c
                .with_section(Section {
                    origin,
                    normal: t
                        .metric
                        .iter()
                        .zip(&t.direction)
                        .map(|(x, v)| x * v)
                        .collect(),
                })
                .unwrap();
            let r = continue_compiled(
                &cell,
                &start,
                &mut PounceBackend,
                &mut DriverLimits::default(),
            )
            .unwrap();
            assert!(
                r.success,
                "{:?} {sign} {h}: {:?} {:?}",
                e.transition, r.failure, r.residual_norm
            );
            let pt = r.state.as_ref().unwrap();
            eprintln!(
                "side section {sign} h {h} residual {} rows {:?}",
                r.residual_norm, r.classified_residuals
            );
            let v = match e.transition {
                Transition::SolidAppears | Transition::SolidExhausts if active => {
                    pt.point[c.solids()[e.ordinal].column.unwrap()] / pt.feed_total
                }
                Transition::SolidAppears | Transition::SolidExhausts => {
                    -solid_affinity(&cell, pt, e.ordinal).unwrap()
                }
                _ if active => pt.phases[e.ordinal].amount / pt.feed_total,
                _ => {
                    let phase = pin.compiled.phases()[e.ordinal].clone();
                    let q = &pin.state.as_ref().unwrap().phases[e.ordinal];
                    let report = stability_test(
                        &mut PounceBackend,
                        &cell,
                        &r,
                        &StabilityOptions {
                            trials: Some(vec![phase]),
                            ..Default::default()
                        },
                        &mut DriverLimits::default(),
                    )
                    .unwrap();
                    let closest = report
                        .trials
                        .iter()
                        .filter(|p| {
                            p.quantities.get("optimizer_success") == Some(&1.)
                                && p.quantities.contains_key("tpd_over_rt")
                        })
                        .min_by(|a, b| {
                            let dist = |p: &StabilityTrial| {
                                p.composition
                                    .iter()
                                    .zip(&q.composition)
                                    .map(|(x, y)| (x - y).abs())
                                    .sum::<f64>()
                            };
                            dist(a).total_cmp(&dist(b))
                        })
                        .expect("stationary shadow");
                    closest.quantities["tpd_over_rt"]
                }
            };
            (v - side.value) / h
        };
        let h = sign * 0.0004;
        let [a, b, d] = [h, h / 2., h / 4.].map(estimate);
        let extrapolated = 2. * d - b;
        let truncation = (extrapolated - (2. * b - a)).abs();
        let row = c.inputs().policy.tolerances.row;
        eprintln!(
            "side {:?} {sign} slope {} ladder [{a}, {b}, {d}] extrapolated {extrapolated} truncation {truncation} error {}",
            e.transition, side.slope, side.error
        );
        assert!(
            (extrapolated - side.slope).abs() <= truncation + row / (h / 4.).abs() + side.error,
            "{:?} {sign} slope {} ladder [{a}, {b}, {d}]",
            e.transition,
            side.slope
        );
    }
}

#[test]
fn branch_and_boundary_work_exhaustion() {
    let (path, start) = binary();
    let mut req = request(options());
    req.arc.initial_axis = Pressure;
    req.arc.temperature = [100., 350.];
    req.arc.target = Some((Pressure, 2.8e6));
    req.max_branches = 1;
    let trace = trace_segments(
        &mut PounceBackend,
        &path,
        &start,
        &req,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(trace.path.arc.exhausted, Some(ArcLimit::Branches));
    assert_eq!(trace.events.len(), 1);
    assert!(trace.events[0].restart.is_none());
    let prefix: usize = trace
        .path
        .arc
        .log
        .iter()
        .take_while(|a| a.operation != Operation::Boundary)
        .map(|a| a.work.evaluations)
        .sum();
    let mut work = DriverLimits::default();
    work.remaining.evaluations = prefix + 1;
    let interrupted = trace_segments(&mut PounceBackend, &path, &start, &req, &mut work).unwrap();
    assert_eq!(
        interrupted.path.arc.exhausted,
        Some(ArcLimit::Driver(WorkLimit::Evaluations))
    );
    assert_eq!(interrupted.path.states.len(), trace.path.states.len());
    assert_eq!(
        interrupted.path.arc.log.last().unwrap().operation,
        Operation::Boundary
    );
    assert_eq!(work.budget_spent().evaluations, prefix + 1);
    assert!(interrupted.events.is_empty());
    assert_eq!(interrupted.status, Some(EventStatus::Unlocated));
    assert_eq!(
        interrupted.path.arc.bracket,
        Some([
            Record::Accepted(interrupted.path.states.len() - 1),
            Record::Rejected(interrupted.path.rejected.len() - 1)
        ])
    );
    assert!(interrupted.path.arc.unlocated);
    req.max_branches = 2;
    let crossed = run(&path, &start, &req);
    assert_eq!(crossed.events[0].status, EventStatus::Crossed);
    assert!(crossed.path.success());
    req.monitor = Some(MonitorOptions {
        cadence: 10,
        searches: 1000,
        trials: 2000,
        phases: Some(vec![phase(Vapor, Free, &[0, 1])]),
    });
    let tracked = run(&path, &start, &req);
    let event = &tracked.events[0];
    assert!(
        tracked.monitor.scans[0]
            .report
            .trials
            .iter()
            .any(|t| t.disposition == epcsaft_eq::problem::TrialDisposition::ReturnedToParent)
    );
    assert!(
        tracked
            .monitor
            .minima
            .iter()
            .all(|(id, _)| *id != Record::Accepted(0))
    );
    let lineage = event.lineage.unwrap();
    assert!(
        tracked
            .monitor
            .minima
            .iter()
            .any(|(id, m)| Some(*id) == event.restart
                && m.lineage == lineage
                && m.distance > m.error)
    );
}

#[test]
fn two_liquid_minima_at_simultaneous_vlle_onset() {
    let m = vlle::c4();
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(298.15);
    a.specification.pressure = Intensive::Free(Some(3200.));
    let [l1, l2, v] = c4_phases();
    let triple = solved(&compile(
        &m,
        DeclaredTopology::new(l1, vec![l2, v]).unwrap(),
        a.clone(),
    ));
    let pt = triple.state.as_ref().unwrap();
    a.feed.values.clone_from(&pt.phases[2].composition);
    a.specification.pressure = Intensive::Fixed(0.9 * pt.pressure);
    let parent = compile(
        &m,
        DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
        a,
    );
    let c = release_intensive(&parent, Pressure).unwrap();
    let start = path_start(&c, &parent, solved(&parent).coordinates()).unwrap();
    let mut req = request(options());
    req.arc.initial_axis = Pressure;
    req.arc.pressure = [1000., 1e4];
    req.arc.target = Some((Pressure, 1.05 * pt.pressure));
    req.monitor = Some(MonitorOptions {
        cadence: 3,
        searches: 1000,
        trials: 2000,
        phases: Some(vec![phase(Liquid, Free, &[0, 1])]),
    });
    let result = run(&c, &start, &req);
    let first: Vec<_> = result
        .monitor
        .minima
        .iter()
        .filter(|(id, _)| *id == Record::Accepted(0))
        .map(|(_, m)| m)
        .collect();
    eprintln!(
        "C4 initial minima {:?}",
        first
            .iter()
            .map(|p| (p.lineage, p.trial.composition[0], p.distance))
            .collect::<Vec<_>>()
    );
    assert_eq!(first.len(), 2);
    assert_ne!(first[0].lineage, first[1].lineage);
    for (_, m) in &result.monitor.minima {
        let initial = first.iter().find(|p| p.lineage == m.lineage).unwrap();
        assert_eq!(
            initial.trial.composition[0] > 0.5,
            m.trial.composition[0] > 0.5
        );
    }
    assert!((first[0].trial.composition[0] - first[1].trial.composition[0]).abs() > 0.5);
    assert!(result.events.is_empty());
    assert_eq!(result.status, Some(EventStatus::Simultaneous));
    assert_eq!(result.competing.len(), 2);
    assert!(result.path.arc.bracket.is_some());
    assert!(
        result
            .path
            .states
            .iter()
            .all(|r| r.state.as_ref().unwrap().pressure < pt.pressure)
    );
}

struct CancelAt(usize);
mod injected_miss {
    use super::CancelAt;
    use epcsaft_eq::nlp::*;
    impl NlpBackend for CancelAt {
        fn solve(
            &mut self,
            p: std::rc::Rc<std::cell::RefCell<dyn NlpProblem>>,
            s: &Start,
            o: &Options,
        ) -> Result<SolveOutcome, DriverDefect> {
            self.0 = self.0.saturating_sub(1);
            if self.0 == 0 {
                self.0 = usize::MAX;
                return Ok(SolveOutcome {
                    status: Status::UserRequestedStop,
                    stop: Some(Stop::Cancelled),
                    evidence: Default::default(),
                });
            }
            PounceBackend.solve(p, s, o)
        }
    }
}

#[test]
fn retry_keeps_failed_section_and_shared_work() {
    let (path, start) = binary();
    let mut req = request(options());
    req.arc.initial_axis = Pressure;
    req.arc.temperature = [100., 350.];
    req.arc.target = None;
    let mut work = DriverLimits::default();
    work.remaining.attempts = 3;
    let r = trace_segments(&mut CancelAt(2), &path, &start, &req, &mut work).unwrap();
    assert_eq!(
        r.path.arc.exhausted,
        Some(ArcLimit::Driver(WorkLimit::Attempts))
    );
    assert_eq!(r.path.rejected.len(), 1);
    assert_eq!(r.path.retries, 1);
    assert_eq!(
        r.path
            .arc
            .log
            .iter()
            .map(|a| a.work.attempts)
            .sum::<usize>(),
        3
    );
    assert!(
        r.path
            .arc
            .log
            .iter()
            .any(|a| a.result == Some(Record::Rejected(0)))
    );
}

fn dew_envelope() -> (
    HelmholtzModel,
    DeclaredInputs,
    CompiledSystem,
    StartPoint,
    SegmentRequest,
) {
    use epcsaft_eq::boundary::boundary_start;
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Free(Some(175.));
    a.specification.pressure = Intensive::Fixed(1e5);
    let physical = compile(
        &m,
        DeclaredTopology::new(
            phase(Liquid, Pinned(0.), &[0, 1]),
            vec![phase(Vapor, Free, &[0, 1])],
        )
        .unwrap(),
        a.clone(),
    );
    let c = release_intensive(&physical, Pressure).unwrap();
    let start = path_start(
        &c,
        &physical,
        &boundary_start(&physical).unwrap().coordinates,
    )
    .unwrap();
    let mut req = request(options());
    req.arc.initial_axis = Pressure;
    req.arc.target = Some((Pressure, 1e5));
    req.arc.temperature = [80., 400.];
    (m, a, c, start, req)
}

#[test]
fn segment_locator_retries_from_the_near_side() {
    let (_, _, c, start, mut req) = dew_envelope();
    req.arc.target = None;
    req.arc.max_refinements = 1;
    let mut work = DriverLimits::default();
    let first = trace_segments(&mut PounceBackend, &c, &start, &req, &mut work).unwrap();
    assert_eq!(first.path.arc.exhausted, Some(ArcLimit::Refinements));
    let mut backend = CancelAt(work.budget_spent().attempts);
    req.arc.max_refinements = options().max_refinements;
    req.arc.options.max_steps = first.path.states.len() + 5;
    let trace =
        trace_segments(&mut backend, &c, &start, &req, &mut DriverLimits::default()).unwrap();
    let log = &trace.path.arc.log;
    let i = log
        .iter()
        .position(|a| a.operation == Operation::Locate)
        .unwrap();
    assert!(
        matches!(&log[i].failure, Some(DeclaredError::NumericalStop(e)) if e.stop == Some(epcsaft_eq::nlp::Stop::Cancelled))
    );
    let far = log[..i]
        .iter()
        .rfind(|a| a.operation == Operation::Step)
        .unwrap()
        .result
        .unwrap();
    assert!(matches!(far, Record::Auxiliary(_)) && trace.path.result(far).success);
    assert_eq!(log[i + 1].operation, Operation::Step);
    assert!(trace.path.retries > 0);
    assert!(
        trace
            .path
            .arc
            .turns
            .iter()
            .any(|t| t.coordinate == Temperature
                && t.simple
                && (t.extremum - 270.01312).abs() < 1e-5)
    );
}

#[test]
fn maximum_temperature_is_not_a_transverse_onset() {
    let (m, mut a, c, start, mut req) = dew_envelope();
    req.arc.straddle = true;
    let envelope = run(&c, &start, &req);
    let peak = envelope
        .path
        .arc
        .turns
        .iter()
        .find(|p| p.coordinate == Temperature)
        .unwrap();
    let at = envelope.path.result(peak.best).state.as_ref().unwrap();
    assert!(peak.simple && peak.second_derivative < 0.);
    a.specification.temperature = Intensive::Fixed(peak.extremum);
    a.specification.pressure = Intensive::Fixed(0.95 * at.pressure);
    let parent = compile(
        &m,
        DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
        a,
    );
    let path = release_intensive(&parent, Pressure).unwrap();
    let seed = path_start(&path, &parent, solved(&parent).coordinates()).unwrap();
    req.arc.straddle = false;
    req.arc.target = Some((Pressure, 1.05 * at.pressure));
    req.monitor = Some(MonitorOptions {
        cadence: 3,
        searches: 1000,
        trials: 2000,
        phases: Some(vec![phase(Liquid, Free, &[0, 1])]),
    });
    let trace = run(&path, &seed, &req);
    eprintln!(
        "maximum T {} P {} closest stationary distance {:?}",
        peak.extremum,
        at.pressure,
        trace
            .monitor
            .minima
            .iter()
            .map(|(_, m)| (m.distance, m.error))
            .min_by(|a, b| a.0.total_cmp(&b.0))
    );
    assert!(trace.events.is_empty());
    assert!(!trace.path.success());
    assert!(trace.path.arc.bracket.is_some());
    let contact = trace
        .contacts
        .last()
        .expect("resolved reversal of the distance slope");
    assert!(contact.slopes[0] < -contact.errors[0] && contact.slopes[1] > contact.errors[1]);
    assert_eq!(trace.status, Some(EventStatus::Grazing));
}

struct BinaryState {
    pressure: Reading,
    phases: Vec<Vertex<2>>,
}

impl BinaryState {
    fn read(label: &str, r: &EquilibriumResult) -> Option<Self> {
        let p = MeasuredPoint::new(label, r, None)?;
        let rho = density_errors(&p, p.at.phases.len())?;
        let mut phases: Vec<Vertex<2>> = rho
            .into_iter()
            .enumerate()
            .map(|(i, e)| vertex(&p, i, e))
            .collect();
        // The reference lists the zero-amount liquid first, the path lists it last.
        phases.sort_by(|a, b| a.n.0.total_cmp(&b.n.0));
        Some(Self {
            pressure: Reading(p.at.pressure, p.error(Pressure)),
            phases,
        })
    }

    fn agrees(&self, label: &str, other: &Self) -> bool {
        self.pressure.agrees(&format!("{label} P"), other.pressure)
            & compare_phases(label, &self.phases, &other.phases, self.phases.len() == 1)
    }
}

fn retrograde_path(
    out: &SegmentResult,
    dews: &[Option<BinaryState>; 2],
    target: Option<&BinaryState>,
    t: f64,
) -> bool {
    let p = &out.path;
    let mut ok = p.stop == epcsaft_eq::characteristic::ContinuationStop::ReachedTarget
        && p.arc.exhausted.is_none()
        && !p.arc.unlocated
        && out.contacts.is_empty()
        && out.competing.is_empty()
        && out.competing_lineages.is_empty()
        && out.events.len() == 2;
    let mut pressures = vec![];
    let mut liquid = vec![];
    let mut last = 0.;
    for r in &p.states {
        let Some(at) = &r.state else { return false };
        ok &= r.success
            && at.temperature == t
            && at.pressure > last
            && r.compiled.phases()[0].kind == Vapor
            && at.phases[0].amount > 0.;
        last = at.pressure;
        match at.phases.as_slice() {
            [v] => ok &= Reading(v.amount, 0.).agrees("outer vapor mol", Reading(1., 0.)),
            [v, l] => {
                ok &= r.compiled.phases()[1].kind == Liquid
                    && l.amount > 0.
                    && l.molar_density() > v.molar_density();
                liquid.push(l.amount);
            }
            _ => ok = false,
        }
    }
    if let Some((i, peak)) = liquid.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)) {
        eprintln!(
            "liquid maximum {peak} mol at split index {i} of {}",
            liquid.len()
        );
        ok &= i > 0
            && i + 1 < liquid.len()
            && liquid[..=i].windows(2).all(|w| w[0] < w[1])
            && liquid[i..].windows(2).all(|w| w[0] > w[1]);
    } else {
        ok = false;
    }
    for (id, m) in &out.monitor.minima {
        if matches!(id, Record::Accepted(_))
            && p.result(*id).compiled.phases().len() == 1
            && m.trial.phase.kind == Liquid
        {
            ok &= m.distance >= -m.error;
        }
    }
    for (i, e) in out.events.iter().take(2).enumerate() {
        let pin = p.result(e.located);
        let Some(at) = &pin.state else { return false };
        pressures.push(at.pressure);
        ok &= e.transition == [Transition::FluidAppears, Transition::FluidDisappears][i]
            && e.ordinal == 1
            && e.status == EventStatus::Crossed
            && at.temperature == t
            && at.phases.len() == 2
            && pin.compiled.phases()[0].kind == Vapor
            && at.phases[0].amount > 0.
            && pin.compiled.phases()[1].kind == Liquid
            && pin.compiled.phases()[1].amount == Pinned(0.)
            && at.phases[1].amount == 0.;
        // Both side centers are projections of this pin, before moving along the tangent.
        for side in [&e.before, &e.after] {
            let v = &side.center.phases[0];
            let parent = &at.phases[0];
            eprintln!(
                "side vapor x {:?} amount {} density {}",
                v.composition,
                v.amount,
                v.molar_density()
            );
            ok &= side.declaration.phases()[0].kind == Vapor
                && v.composition == parent.composition
                && v.amount == parent.amount
                && v.molar_density() == parent.molar_density();
        }
        if let (Some(x), Some(reference), Some(swapped)) =
            (BinaryState::read("pin", pin), &dews[i], &dews[1 - i])
        {
            ok &= x.agrees(&format!("dew {i}"), reference);
            ok &= !x.agrees(&format!("swapped {i}"), swapped);
        } else {
            ok = false;
        }
        let Some(Record::Accepted(j)) = e.restart else {
            ok = false;
            continue;
        };
        ok &= j > 0
            && e.bracket[0] == Record::Accepted(j - 1)
            && p.states[j - 1].state.as_ref().unwrap().pressure < at.pressure
            && at.pressure < p.states[j].state.as_ref().unwrap().pressure
            && p.states[j].compiled.phases().len() == 2 - i;
        let signed = |id, positive| {
            out.monitor.minima.iter().any(|(record, m)| {
                *record == id
                    && m.trial.phase.kind == Liquid
                    && Some(m.lineage) == e.lineage
                    && if positive {
                        m.distance > m.error
                    } else {
                        m.distance < -m.error
                    }
            })
        };
        ok &= if i == 0 {
            signed(e.bracket[0], true) && signed(e.bracket[1], false)
        } else {
            signed(Record::Accepted(j), true)
        };
    }
    if let [lo, hi] = pressures.as_slice() {
        for r in &p.states {
            let at = r.state.as_ref().unwrap();
            ok &= match at.phases.len() {
                1 => at.pressure < *lo || at.pressure > *hi,
                2 => *lo < at.pressure && at.pressure < *hi,
                _ => false,
            };
        }
    }
    let end = p.states.last().and_then(|r| BinaryState::read("last", r));
    ok & end
        .zip(target)
        .is_some_and(|(a, b)| a.agrees("target vapor", b))
}

#[test]
fn retrograde_isotherm_crosses_both_dew_points() {
    let (m, mut a, c, start, mut req) = dew_envelope();
    req.arc.straddle = true;
    let (envelope, work, status) = recorded_trace("envelope", &c, &start, &req);
    let p = &envelope.path;
    eprintln!("turns {:?}", p.arc.turns);
    status.unwrap();
    check_trace(&envelope, work, &req);
    let [critical] = p.critical_points.as_slice() else {
        panic!("missing unique critical point")
    };
    let peak = p
        .arc
        .turns
        .iter()
        .find(|x| x.coordinate == Temperature)
        .unwrap();
    assert!(critical.success && peak.simple && peak.second_derivative < 0.);
    let tc = critical.state.as_ref().unwrap().temperature;
    let t = tc.midpoint(peak.extremum);
    eprintln!(
        "Tc {tc} Tmax {} T {t} delta from #714 {} K",
        peak.extremum,
        t - 267.9899340989
    );
    assert!(tc < t && t < peak.extremum && p.arc.exhausted.is_none());
    a.specification.temperature = Intensive::Fixed(t);
    let brackets: Vec<_> = p
        .states
        .windows(2)
        .filter_map(|w| {
            let left = w[0].state.as_ref()?;
            let right = w[1].state.as_ref()?;
            ((left.temperature - t) * (right.temperature - t) < 0.).then_some((left, right))
        })
        .collect();
    let [lower, upper] = brackets.as_slice() else {
        panic!("{} dew intervals", brackets.len())
    };
    let dew = [lower, upper].map(|&(left, right)| {
        let mut input = a.clone();
        input.specification.pressure = Intensive::Free(Some(left.pressure));
        let mut l = phase(Liquid, Pinned(0.), &[0, 1]);
        l.composition_guess = left.phases[0].composition.clone();
        let top = DeclaredTopology::new(l, vec![phase(Vapor, Free, &[0, 1])]).unwrap();
        let r = cold_solve("dew", solve_compiled(&compile(&m, top, input)))?;
        let at = r.state.as_ref()?;
        let inside = left.pressure.min(right.pressure) < at.pressure
            && at.pressure < left.pressure.max(right.pressure);
        eprintln!(
            "dew interval {} {} P {} inside {inside}",
            left.pressure, right.pressure, at.pressure
        );
        (inside
            && at.temperature == t
            && r.compiled.phases()[0].kind == Liquid
            && at.phases[0].amount == 0.
            && r.compiled.phases()[1].kind == Vapor
            && at.phases[1].amount > 0.)
            .then_some(r)
    });
    let [Some(lo), Some(hi)] = &dew else {
        panic!("unresolved independent dew pair")
    };
    let [lo_p, hi_p] = [lo, hi].map(|r| r.state.as_ref().unwrap().pressure);
    eprintln!(
        "dew delta from #714 {:?} Pa",
        [lo_p - 5407391.251, hi_p - 6765179.102]
    );
    let span = hi_p - lo_p;
    assert!(span > 0.);
    let [start_p, inside, target] = [lo_p - span / 2., lo_p + span / 4., hi_p + span / 2.];
    let fixed = |pressure| {
        let mut input = a.clone();
        input.specification.pressure = Intensive::Fixed(pressure);
        input
    };
    let vapor = [start_p, target].map(|pressure| {
        let top = DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap();
        cold_solve(
            "outer vapor",
            solve_compiled(&compile(&m, top, fixed(pressure))),
        )
        .filter(|r| r.compiled.phases().len() == 1 && r.compiled.phases()[0].kind == Vapor)
    });
    let [v0, v1] = vapor.each_ref().map(Option::as_ref);
    req.arc.straddle = false;
    req.arc.target = Some((Pressure, target));
    req.monitor = Some(MonitorOptions {
        cadence: 3,
        searches: 1000,
        trials: 2000,
        phases: Some(vec![phase(Liquid, Free, &[0, 1])]),
    });
    let path = v0.filter(|_| v1.is_some()).and_then(|seed| {
        let c = release_intensive(&seed.compiled, Pressure)
            .inspect_err(|e| eprintln!("release {e:?}"))
            .ok()?;
        let start = path_start(&c, &seed.compiled, seed.coordinates())
            .inspect_err(|e| eprintln!("start {e:?}"))
            .ok()?;
        Some(recorded_trace("isotherm", &c, &start, &req))
    });
    let searches = [
        endpoint_searches("start", &m, &fixed(start_p), v0),
        endpoint_searches("interior", &m, &fixed(inside), None),
        endpoint_searches("target", &m, &fixed(target), v1),
    ];
    let outer = [v0, v1].map(|v| v.and_then(|r| BinaryState::read("outer vapor", r)));
    let mut controls = true;
    for (i, s) in searches.iter().enumerate() {
        controls &= s.checked;
        let Some(r) = s.candidate.as_ref() else {
            controls = false;
            continue;
        };
        let Some(at) = &r.state else {
            controls = false;
            continue;
        };
        if i == 1 {
            // The denser of the two admitted fluids is the liquid.
            let mut fluids: Vec<_> = at.phases.iter().zip(r.compiled.phases()).collect();
            fluids.sort_by(|(a, _), (b, _)| a.molar_density().total_cmp(&b.molar_density()));
            if let [(v, vs), (l, ls)] = fluids.as_slice() {
                eprintln!(
                    "interior by density: vapor {:?}, liquid {:?}",
                    vs.kind, ls.kind
                );
                controls &= v.amount > 0. && l.amount > 0. && l.molar_density() > v.molar_density();
            } else {
                controls = false;
            }
        } else {
            // A single root can retain discovery's initial Liquid label.
            controls &= s.full.is_some()
                && s.full != Some(StabilityDescent::ResolvedDescent)
                && !s.added_witness;
            let flash = BinaryState::read("outer flash", r);
            controls &= flash
                .zip(outer[i / 2].as_ref())
                .is_some_and(|(x, y)| x.phases.len() == 1 && x.agrees("outer flash", y));
        }
    }
    let dews = [lo, hi].map(|r| BinaryState::read("dew", r));
    let mut ok = path.is_some();
    if let Some((out, _, status)) = &path {
        ok &= status.is_ok();
        ok &= retrograde_path(out, &dews, outer[1].as_ref(), t);
    }
    eprintln!("retrograde path {ok} independent stability controls {controls}");
    for r in [Some(lo), Some(hi), v0, v1].into_iter().flatten() {
        check_balances(r);
    }
    if let Some((out, work, _)) = path {
        check_trace(&out, work, &req);
    }
    assert!(ok, "retrograde path or reference comparison failed");
    assert!(
        controls,
        "retrograde stability controls incomplete or contradictory"
    );
}

use epcsaft_eq::nlp::{DriverDefect, NlpBackend, NlpProblem, Options, SolveOutcome, Start, Status};
struct Exchange(usize, bool);
impl NlpBackend for Exchange {
    fn solve(
        &mut self,
        p: std::rc::Rc<std::cell::RefCell<dyn NlpProblem>>,
        s: &Start,
        o: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        self.0 += 1;
        if self.1 && self.0 == 3 {
            return Ok(SolveOutcome {
                status: Status::UserRequestedStop,
                stop: Some(epcsaft_eq::nlp::Stop::Cancelled),
                evidence: Default::default(),
            });
        }
        let mut out = PounceBackend.solve(p, s, o)?;
        if self.0 == 2 {
            let x = &mut out.evidence.endpoint.as_mut().unwrap().x;
            // The first two blocks are log composition, amount and packing.
            for j in 0..4 {
                x.swap(j, j + 4);
            }
        }
        Ok(out)
    }
}

fn exchanged_trace(cancel: bool) -> SegmentResult {
    // Symmetric unlike repulsion gives equal densities on opposite liquid
    // branches, so a swap passes both density anchors.
    let mut params = model(&[0, 0]).parameters().clone();
    params.segment_count[1] = params.segment_count[0];
    params.sigma_constant[1] = params.sigma_constant[0];
    params.dispersion_energy_over_k[1] = params.dispersion_energy_over_k[0];
    params.k_ij[1] = 0.5;
    params.k_ij[2] = 0.5;
    let m = HelmholtzModel::new(params, vec![]).unwrap();
    let [mut l1, mut l2, _] = c4_phases();
    l1.composition_guess = vec![0.99, 0.01];
    l2.composition_guess = vec![0.01, 0.99];
    let top = DeclaredTopology::new(l1, vec![l2]).unwrap();
    let mut input = inputs(&m, vec![0.5, 0.5]);
    input.specification.temperature = Intensive::Fixed(135.);
    let parent = compile(&m, top, input);
    let c = release_intensive(&parent, Pressure).unwrap();
    let start = path_start(&c, &parent, solved(&parent).coordinates()).unwrap();
    let mut req = request(options());
    req.arc.initial_axis = Pressure;
    req.arc.options.max_retries_per_step = usize::from(cancel);
    req.arc.temperature = [100., 350.];
    req.arc.target = Some((Pressure, 5.1e6));
    trace_segments(
        &mut Exchange(0, cancel),
        &c,
        &start,
        &req,
        &mut DriverLimits::default(),
    )
    .unwrap()
}

#[test]
fn a_refused_corrector_does_not_inherit_an_earlier_swap() {
    let result = exchanged_trace(true);
    let rejected = &result.path.rejected;
    assert_eq!(rejected.len(), 2);
    assert!(
        matches!(&rejected[0].failure, Some(DeclaredError::RefusedOperation { detail, .. }) if detail.contains("swapped"))
    );
    assert_eq!(
        rejected[1].optimizer_outcome.as_ref().unwrap().stop,
        Some(epcsaft_eq::nlp::Stop::Cancelled)
    );
    let arc = &result.path.arc;
    assert_eq!(arc.exhausted, Some(ArcLimit::Retries));
    assert!(result.status.is_none(), "status={:?}", result.status);
    assert!(arc.bracket.is_none() && !arc.unlocated);
}

#[test]
fn exchanged_liquid_labels_are_never_admitted() {
    let result = exchanged_trace(false);
    assert!(!result.path.success());
    assert_eq!(result.path.states.len(), 1);
    assert_eq!(result.path.rejected.len(), 1);
    assert_eq!(result.status, Some(EventStatus::AmbiguousIdentity));
    let rejected = &result.path.rejected[0];
    assert!(rejected.converged && !rejected.success);
    let attempt = result
        .path
        .arc
        .log
        .iter()
        .find(|a| a.result == Some(Record::Rejected(0)))
        .unwrap();
    assert_eq!(attempt.failure, rejected.failure);
    assert!(
        matches!(&attempt.failure, Some(DeclaredError::RefusedOperation { detail, .. })
        if detail.contains("swapped") && detail.contains("progress"))
    );
    let rejected = rejected.state.as_ref().unwrap();
    assert!(rejected.phases[0].composition[0] < rejected.phases[1].composition[0]);
    assert!(result.events.is_empty());
}

#[test]
fn positive_liquid_minimum_returning_to_vapor_is_rescanned() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![2., 2.]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(4e5);
    let c = compile(
        &m,
        DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
        a,
    );
    let path = release_intensive(&c, Temperature).unwrap();
    let seed = path_start(&path, &c, solved(&c).coordinates()).unwrap();
    let mut req = request(options());
    req.arc.temperature = [180., 350.];
    req.arc.target = Some((Temperature, 310.));
    req.monitor = Some(MonitorOptions {
        cadence: 1000,
        searches: 1000,
        trials: 2000,
        phases: Some(vec![phase(Liquid, Free, &[0, 1])]),
    });
    let trace = run(&path, &seed, &req);
    assert_eq!(
        trace.path.stop,
        epcsaft_eq::characteristic::ContinuationStop::ReachedTarget
    );
    assert!(trace.path.failure.is_none(), "{:?}", trace.path.failure);
    assert!(trace.path.arc.log.iter().any(|a| {
        a.operation == Operation::Trial && matches!(a.result, Some(Record::Auxiliary(_)))
            && matches!(&a.failure, Some(DeclaredError::InvalidInput(msg)) if msg.starts_with("ambiguous minimum identity: displacement Δx=")
                && msg.contains("Δlnρ=")
                && msg.ends_with(&format!("exceeds {:e}",0.01_f64.ln_1p())))
    }));
    assert!(trace.path.retries > 0);
    let initial = trace.monitor.minima.first().unwrap();
    assert!(initial.1.distance > initial.1.error);
    use epcsaft_eq::stability::StabilityDescent;
    let full = &trace.monitor.scans[0];
    let tracked = trace
        .monitor
        .scans
        .iter()
        .find(|s| s.lineage == Some(initial.1.lineage))
        .unwrap();
    for scan in [full, tracked] {
        assert!(scan.report.completed && scan.report.undecided().is_empty());
    }
    assert!(full.lineage.is_none() && full.report.no_descent_in_trial_set);
    assert_eq!(full.report.descent(), StabilityDescent::NoWitness);
    assert_eq!(tracked.report.trials.len(), 1);
    assert!(!tracked.report.no_descent_in_trial_set);
    assert_eq!(tracked.report.descent(), StabilityDescent::Undecided);
    let (id, retired) = trace.monitor.retired[0];
    assert_eq!(retired, initial.1.lineage);
    let at = &trace.path.result(id).state.as_ref().unwrap();
    eprintln!("liquid returned to parent at {} K", at.temperature);
    assert!(
        trace
            .monitor
            .scans
            .iter()
            .any(|scan| scan.state == id && scan.lineage.is_none() && scan.report.completed)
    );
    assert!(trace.events.is_empty());
    assert!(trace.path.success());
}

fn c4_lle(t: f64, p: f64, x: f64) -> CompiledSystem {
    let m = vlle::c4();
    let [l1, l2, _] = c4_phases();
    let mut a = inputs(&m, vec![x, 1. - x]);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(p);
    compile(&m, DeclaredTopology::new(l1, vec![l2]).unwrap(), a)
}

fn vapor_monitor() -> Option<MonitorOptions> {
    Some(MonitorOptions {
        cadence: 5,
        searches: 5000,
        trials: 5000,
        phases: Some(vec![phase(Vapor, Free, &[0, 1])]),
    })
}

#[test]
fn positive_vapor_shadow_on_fixed_tp_lever() {
    for p in [4000., 6000.] {
        let c = c4_lle(298.15, p, 0.5);
        let path = straight_cell(&c, &c4_lle(298.15, p, 0.6), &[]).unwrap();
        let seed = path_start(&path, &c, solved(&c).coordinates()).unwrap();
        let mut req = request(options());
        req.arc.pressure = [1e3, 1e4];
        req.arc.initial_axis = Lever(0);
        req.arc.target = Some((Lever(0), 1.));
        let reference = run(&path, &seed, &req);
        req.monitor = vapor_monitor();
        let trace = run(&path, &seed, &req);
        assert!(trace.path.success() && trace.events.is_empty());
        assert!(!trace.monitor.minima.is_empty());
        assert!(
            trace
                .monitor
                .minima
                .iter()
                .all(|(_, m)| m.distance > m.error)
        );
        assert_eq!(reference.path.states.len(), trace.path.states.len());
        for (a, b) in trace.path.states.iter().zip(reference.path.states) {
            assert_eq!(a.coordinates(), b.coordinates());
        }
    }
}

#[test]
fn vapor_onset_precedes_predicted_liquid_loss() {
    for x in [0.476318, 0.475859] {
        let c = c4_lle(366.14052, 1e5, x);
        let path = release_intensive(&c, Temperature).unwrap();
        let seed = path_start(&path, &c, solved(&c).coordinates()).unwrap();
        let mut req = request(options());
        req.arc.temperature = [310., 420.];
        req.arc.pressure = [1e4, 1e6];
        req.arc.target = Some((Temperature, 374.14052));
        req.monitor = vapor_monitor();
        let onset = [0.05, 0.002].map(|h| {
            req.arc.options.initial_step = h;
            req.arc.maximum_step = h;
            req.arc.options.max_steps = 3000;
            let trace = run(&path, &seed, &req);
            assert!(trace.path.success());
            let event = &trace.events[0];
            assert_eq!(event.transition, Transition::FluidAppears);
            assert_eq!(event.status, EventStatus::Crossed);
            let t = trace
                .path
                .result(event.located)
                .state
                .as_ref()
                .unwrap()
                .temperature;
            if h == 0.05 {
                assert!(trace.metastable.iter().any(|&id| {
                    let pin = trace.path.result(id);
                    pin.compiled.phases().iter().any(|p| p.amount == Pinned(0.))
                        && pin.state.as_ref().unwrap().temperature > t
                        && trace
                            .monitor
                            .minima
                            .iter()
                            .any(|(r, m)| *r == id && m.distance < -m.error)
                }));
            }
            t
        });
        assert!((onset[0] - 369.14052).abs() < 1e-5);
        assert!((onset[0] - onset[1]).abs() < 1e-6);
    }
}

#[test]
fn monitored_lle_crosses_vlle_to_lv() {
    let c = c4_lle(298.15, 5000., 0.5);
    let path = release_intensive(&c, Pressure).unwrap();
    let seed = path_start(&path, &c, solved(&c).coordinates()).unwrap();
    let mut req = request(options());
    req.arc.initial_axis = Pressure;
    req.arc.sign = -1.;
    req.arc.pressure = [1000., 1e4];
    req.arc.target = Some((Pressure, 2000.));
    req.monitor = vapor_monitor();
    let trace = run(&path, &seed, &req);
    assert!(trace.path.success());
    assert_eq!(trace.events.len(), 2);
    assert_eq!(trace.events[0].transition, Transition::FluidAppears);
    assert_eq!(trace.events[1].transition, Transition::FluidDisappears);
    for (i, e) in trace.events.iter().enumerate() {
        assert_eq!(e.status, EventStatus::Crossed);
        let pin = trace.path.result(e.located).state.as_ref().unwrap();
        assert!((pin.pressure - 3546.156614).abs() < 1e-6);
        assert_eq!(pin.phases[e.ordinal].amount, 0.);
        assert_eq!(
            trace
                .path
                .result(e.restart.unwrap())
                .compiled
                .phases()
                .len(),
            3 - i
        );
    }
    let end = trace.path.states.last().unwrap();
    assert_eq!(end.compiled.phases()[1].kind, Vapor);
    assert!((end.state.as_ref().unwrap().pressure - 2000.).abs() < 1e-6);
}

// Packet 7 at 364.2 K is an extrapolation. This checks the implementation only.
// Keep physical order (isobutanol-rich L1, water-rich L2, V), even when the
// liquid amounts exchange order. Retain the column map for the two tangents.
struct InvariantPoint {
    pressure: Reading,
    phases: Vec<Vertex<2>>,
    order: Vec<usize>,
}

impl InvariantPoint {
    fn read(label: &str, r: &EquilibriumResult) -> Option<Self> {
        use epcsaft_core::numerical_policy::ADDITION_MATERIAL_BALANCE;
        let at = r.state.as_ref()?;
        let balance = [0, 1].map(|i| {
            at.feed[i]
                - at.phases
                    .iter()
                    .map(|f| f.amount * f.composition[i])
                    .sum::<f64>()
        });
        eprintln!("{label} component residuals {balance:?} mol");
        if !r.success
            || at.temperature != 364.2
            || at.feed != [0.8, 0.2]
            || !r.residual_norm.is_finite()
            || r.residual_norm > r.compiled.inputs().policy.tolerances.row
            || !balance
                .iter()
                .all(|x| x.abs() <= ADDITION_MATERIAL_BALANCE.value * at.feed_total.max(1.))
        {
            return None;
        }
        // A refused estimate permits direct comparisons only. NaN prevents
        // even a large radius on the other side from deciding a direct miss.
        let unavailable = vec![f64::NAN; at.point.len()];
        let point = MeasuredPoint::new(label, r, None).unwrap_or(MeasuredPoint {
            r,
            at,
            estimate: None,
            reference: Some(&unavailable),
        });
        let count = at.phases.len();
        let rho = point
            .estimate
            .as_ref()
            .and_then(|_| density_errors(&point, count));
        let specs = r.compiled.phases();
        let mut order: Vec<_> = (0..count).collect();
        order.sort_by(|&i, &j| {
            (specs[i].kind == Vapor)
                .cmp(&(specs[j].kind == Vapor))
                .then_with(|| at.phases[i].composition[0].total_cmp(&at.phases[j].composition[0]))
        });
        let phases = order
            .iter()
            .map(|&i| vertex(&point, i, rho.as_ref().map_or(f64::NAN, |v| v[i])))
            .collect();
        Some(Self {
            pressure: Reading(at.pressure, point.error(Pressure)),
            phases,
            order,
        })
    }

    fn matches(&self, label: &str, other: &Self, amounts: bool) -> bool {
        self.pressure.agrees(&format!("{label} P"), other.pressure)
            & compare_phases(label, &self.phases, &other.phases, amounts)
    }

    fn pin(&self, r: &EquilibriumResult, zero: usize) -> bool {
        self.order.len() == 3
            && self.order.iter().enumerate().all(|(i, &j)| {
                let spec = &r.compiled.phases()[j];
                spec.kind == [Liquid, Liquid, Vapor][i]
                    && if i == zero {
                        spec.amount == Pinned(0.) && self.phases[i].n.0 == 0.
                    } else {
                        spec.amount == Free && self.phases[i].n.0 > 0.
                    }
            })
    }

    fn feos(&self) -> bool {
        // Refined FeOs binary VLLE reference at 364.2 K (#473), Pa and mol/m³.
        let reference = [
            (0.6476689511677023, 21520.311189736887),
            (0.975294036139823, 48669.661096941905),
            (0.7320280743691933, 33.041507402745424),
        ];
        let close = |a: f64, b: f64| {
            let error = (a / b - 1.).abs();
            eprintln!("FeOs {a} vs {b} relative error {error:e}");
            error <= 1e-8
        };
        let mut pass = close(self.pressure.0, 98214.13712652914);
        for (f, (x, rho)) in self.phases.iter().zip(reference) {
            pass &= close(f.x[0].0, x) & close(f.x[1].0, 1. - x) & close(f.rho.0, rho);
        }
        pass
    }

    // At zero distance Gibbs–Duhem eliminates the two chemical potential
    // slopes. Extrapolate the present molar volumes to the absent water fraction.
    fn absent_slope(&self, [absent, first, second]: [usize; 3]) -> Reading {
        use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
        let [x, x1, x2] = [absent, first, second].map(|i| self.phases[i].x[0]);
        let [v, v1, v2] = [absent, first, second].map(|i| {
            let Reading(rho, err) = self.phases[i].rho;
            Reading(rho.recip(), err / rho.powi(2))
        });
        let a = (x.0 - x1.0) / (x2.0 - x1.0);
        let da = (x.1 + (1. - a).abs() * x1.1 + a.abs() * x2.1) / (x2.0 - x1.0).abs();
        let scale = self.pressure.0 / (R * 364.2);
        Reading(
            scale * (v.0 - (1. - a) * v1.0 - a * v2.0),
            scale * (v.1 + (1. - a).abs() * v1.1 + a.abs() * v2.1 + (v2.0 - v1.0).abs() * da),
        )
    }
}

struct InvariantSegment {
    length: Reading,
    direction: [Reading; 3],
    slopes: [Reading; 2],
}

impl InvariantSegment {
    fn between(entry: &InvariantPoint, exit: &InvariantPoint) -> Self {
        // One mole of feed. For u = Δn / |Δn|, du = (I - uuᵀ) dΔn / |Δn|.
        let delta = [0, 1, 2].map(|i| {
            let (a, b) = (entry.phases[i].n, exit.phases[i].n);
            Reading(b.0 - a.0, a.1 + b.1)
        });
        let l = delta.iter().map(|d| d.0.powi(2)).sum::<f64>().sqrt();
        let u = delta.map(|d| d.0 / l);
        let length = Reading(l, (0..3).map(|i| u[i].abs() * delta[i].1).sum());
        let direction = std::array::from_fn(|i| {
            let error = (0..3)
                .map(|j| (f64::from(i == j) - u[i] * u[j]).abs() * delta[j].1)
                .sum::<f64>()
                / l;
            Reading(u[i], error)
        });
        let slopes = [entry.absent_slope([2, 0, 1]), exit.absent_slope([0, 1, 2])];
        eprintln!("independent length {length:?} direction {direction:?} P dD/dP {slopes:?}");
        Self {
            length,
            direction,
            slopes,
        }
    }

    fn redistribution(&self, r: &EquilibriumResult, order: &[usize]) -> Option<bool> {
        let info = r.redistribution.as_ref()?;
        let band = r.reduced_hessian_band?;
        let [mode] = info.directions.as_slice() else {
            return None;
        };
        let mut ok = info.rank == 2
            && info.columns.len() == 3
            && mode.len() == 3
            && info.spectrum.len() > 1
            && info.spectrum[0].abs() <= band
            && info.spectrum[1..].iter().all(|v| *v > band)
            && matches!(info.projected_residuals.as_slice(), [v] if *v <= band);
        let mut sign = 0.;
        for (i, &j) in order.iter().enumerate() {
            let v = *mode.get(info.columns.iter().position(|&c| c == Amount(j))?)?;
            if i == 0 {
                sign = -v.signum();
            }
            ok &= Reading(sign * v, 0.).agrees("redistribution mode", self.direction[i]);
        }
        Some(ok)
    }
}

fn invariant_crossing(
    out: &SegmentResult,
    pins: [&InvariantPoint; 2],
    line: &InvariantSegment,
    ends: [Option<&InvariantPoint>; 2],
) -> Option<bool> {
    let p = &out.path;
    let [entry, exit] = out.events.as_slice() else {
        return None;
    };
    let mut ok = p.stop == epcsaft_eq::characteristic::ContinuationStop::ReachedTarget
        && p.arc.exhausted.is_none()
        && !p.arc.unlocated
        && p.arc.bracket.is_none()
        && out.contacts.is_empty()
        && out.competing.is_empty()
        && out.competing_lineages.is_empty()
        && p.states.len() == p.arc.tangents.len()
        && p.states.len() == p.arc.distance.len();
    let mut restarts = [0; 2];
    for (i, e) in [entry, exit].into_iter().enumerate() {
        let zero = [2, 0][i];
        let pin = p.result(e.located);
        let at = InvariantPoint::read("located pin", pin)?;
        ok &= e.transition == [Transition::FluidAppears, Transition::FluidDisappears][i]
            && e.status == EventStatus::Crossed
            && at.pin(pin, zero)
            && at.order[zero] == e.ordinal
            && at.phases[0].name == "L1"
            && at.phases[1].name == "L2";
        ok &= at.matches("located vs cold pin", pins[i], true);
        let (absent, present) = if i == 0 {
            (&e.before, &e.after)
        } else {
            (&e.after, &e.before)
        };
        let k = absent.declaration.layout().column(Pressure)?;
        let rate = absent.tangent.direction[k];
        let err = absent.tangent.uncertainty[k];
        let scale = pins[i].pressure.0;
        let slope = absent.slope / rate;
        ok &= rate < -err && absent.center.phases.len() == 2 && present.center.phases.len() == 3;
        ok &= Reading(
            scale * slope,
            scale * (absent.error + slope.abs() * err) / rate.abs(),
        )
        .agrees("P dD/dP", line.slopes[i]);
        ok &= Reading(present.slope, present.error).agrees("amount slope", line.direction[zero]);
        let Record::Accepted(j) = e.restart? else {
            return None;
        };
        restarts[i] = j;
        ok &= j > 0 && e.bracket[0] == Record::Accepted(j - 1) && p.arc.distance[j] > e.distance;
        let signed = |id, positive| {
            out.monitor.minima.iter().any(|(record, m)| {
                *record == id
                    && Some(m.lineage) == e.lineage
                    && m.trial.phase.kind == [Vapor, Liquid][i]
                    && if positive {
                        m.distance > m.error
                    } else {
                        m.distance < -m.error
                    }
            })
        };
        if i == 0 {
            ok &= signed(e.bracket[0], true);
            if e.bracket[1] == e.located {
                eprintln!("entry located without a distinct right record");
            } else {
                ok &= signed(e.bracket[1], false);
            }
        } else {
            ok &= signed(Record::Accepted(j), true);
        }
    }
    let [start, end] = restarts;
    ok &= end >= start + 3 && end < p.states.len();
    ok &= Reading(exit.distance - entry.distance, 0.).agrees("segment length", line.length);
    for (id, m) in &out.monitor.minima {
        if let Record::Accepted(i) = *id
            && !(start..end).contains(&i)
        {
            ok &= m.distance >= -m.error;
        }
    }
    let mut previous = [0, 1, 2].map(|j| pins[0].phases[j].n.0);
    for (i, r) in p.states.iter().enumerate() {
        let label = format!("state {i}");
        let x = InvariantPoint::read(&label, r)?;
        let t = p.arc.tangents.get(i)?;
        let layout = r.compiled.layout();
        let k = layout.column(Pressure)?;
        let s = p.arc.distance[i];
        let inside = (start..end).contains(&i);
        let kinds: &[PhaseKind] = if i < start {
            &[Liquid, Liquid]
        } else if inside {
            &[Liquid, Liquid, Vapor]
        } else {
            &[Liquid, Vapor]
        };
        ok &= x.order.len() == kinds.len()
            && x.order
                .iter()
                .zip(kinds)
                .all(|(&j, &kind)| r.compiled.phases()[j].kind == kind)
            && x.phases.iter().all(|f| f.n.0 > 0.)
            && if i < end {
                x.phases[0].name == "L1" && x.phases[1].name == "L2"
            } else {
                x.phases[0].name == "L2"
            };
        if inside {
            ok &= s > entry.distance && s < exit.distance && s > p.arc.distance[i - 1];
            ok &= x.matches(&label, pins[0], false);
            ok &= line.redistribution(r, &x.order)?;
            for (j, col) in layout.columns().iter().enumerate() {
                if matches!(col, Pressure | LogMoleFraction { .. } | LogPacking(_)) {
                    ok &= t.direction[j].abs() <= t.uncertainty[j];
                }
            }
            for (j, &index) in x.order.iter().enumerate() {
                let n = x.phases[j].n;
                let n0 = pins[0].phases[j].n;
                let u = line.direction[j];
                let ds = s - entry.distance;
                ok &= n.agrees(
                    "linear amount",
                    Reading(n0.0 + ds * u.0, n0.1 + ds.abs() * u.1),
                );
                let col = layout.column(Amount(index))?;
                ok &= Reading(t.direction[col], t.uncertainty[col]).agrees("amount tangent", u);
                ok &= if j == 2 {
                    n.0 > previous[j]
                } else {
                    n.0 < previous[j]
                };
                previous[j] = n.0;
            }
        } else {
            ok &= t.direction[k] < -t.uncertainty[k]
                && if i < start {
                    x.pressure.0 > pins[0].pressure.0
                } else {
                    x.pressure.0 < pins[1].pressure.0
                };
        }
        for (j, index) in [0, p.states.len() - 1].into_iter().enumerate() {
            if i == index {
                ok &= x.matches("outer endpoint", ends[j]?, true);
            }
        }
        eprintln!("{label} cumulative pass {ok}");
    }
    Some(ok)
}

#[test]
fn binary_pressure_path_crosses_three_phase_invariant() {
    let m = diagrams::try_packet(false).expect("Packet 7 required for binary invariant");
    let cell = |pressure, specs: &[(&str, PhaseKind, f64, AmountKind)]| {
        let mut a = inputs(&m, vec![0.8, 0.2]);
        a.specification.temperature = Intensive::Fixed(364.2);
        a.specification.pressure = pressure;
        let mut phases = specs.iter().map(|&(name, kind, x, amount)| {
            let mut f = phase(kind, amount, &[0, 1]);
            f.name = name.into();
            f.composition_guess = vec![x, 1. - x];
            f
        });
        compile(
            &m,
            DeclaredTopology::new(phases.next().unwrap(), phases.collect()).unwrap(),
            a,
        )
    };
    let l1 = ("L1", Liquid, 0.65, Free);
    let l2 = ("L2", Liquid, 0.975, Free);
    let v = ("V", Vapor, 0.73, Free);
    let free = Intensive::Free(Some(98200.));
    let rin = cell(free, &[l1, l2, ("V", Vapor, 0.73, Pinned(0.))]);
    let rout = cell(free, &[l2, v, ("L1", Liquid, 0.65, Pinned(0.))]);
    let start = cell(Intensive::Fixed(105000.), &[l1, l2]);
    let target = cell(Intensive::Fixed(94000.), &[l2, v]);
    let pins =
        [("R_in", &rin), ("R_out", &rout)].map(|(label, c)| cold_solve(label, solve_compiled(c)));
    let cold =
        [("C0", &start), ("C1", &target)].map(|(label, c)| cold_solve(label, solve_compiled(c)));
    let references = [0, 1].map(|i| {
        let r = pins[i].as_ref()?;
        let x = InvariantPoint::read("cold pin", r)?;
        (x.pin(r, [2, 0][i]) & x.feos()).then_some(x)
    });
    let segment = match &references {
        [Some(a), Some(b)] if a.matches("cold pin intensives", b, false) => {
            Some(InvariantSegment::between(a, b))
        }
        _ => None,
    };
    let ends = cold
        .each_ref()
        .map(|r| InvariantPoint::read("cold endpoint", r.as_ref()?));
    let mut req = request(ArclengthRequest {
        initial_axis: Pressure,
        sign: -1.,
        pressure: [50000., 110000.],
        target: Some((Pressure, 94000.)),
        ..options()
    });
    req.monitor = Some(MonitorOptions {
        cadence: 1,
        searches: 10000,
        trials: 100000,
        phases: None,
    });
    // Stop on a conflicting reference. A cold refusal leaves independent work available.
    let path = cold[0].as_ref().and_then(|r| {
        if segment.is_none() && pins.iter().all(Option::is_some) {
            return None;
        }
        let c = release_intensive(&start, Pressure)
            .inspect_err(|e| eprintln!("release {e:?}"))
            .ok()?;
        let seed = path_start(&c, &start, r.coordinates())
            .inspect_err(|e| eprintln!("start {e:?}"))
            .ok()?;
        Some(recorded_trace("falling pressure", &c, &seed, &req))
    });
    let mut controls = true;
    for (i, c) in [&start, &target].into_iter().enumerate() {
        let label = ["C0", "C1"][i];
        let search = endpoint_searches(label, &m, c.inputs(), cold[i].as_ref());
        controls &= search.checked
            && search.full.is_some()
            && search.full != Some(StabilityDescent::ResolvedDescent)
            && !search.added_witness;
        // Discovery labels do not classify density roots. Both outer pairs
        // have the water-rich liquid at the higher density.
        let flash = search
            .candidate
            .as_ref()
            .and_then(|r| InvariantPoint::read(label, r));
        if let (Some(mut x), Some(reference)) = (flash, &ends[i]) {
            x.phases.sort_by(|a, b| a.rho.0.total_cmp(&b.rho.0));
            if i == 1 {
                x.phases.reverse();
            }
            controls &= x.phases.len() == 2 && x.matches(label, reference, true);
        } else {
            controls = false;
        }
    }
    let mut ok = false;
    if let Some((out, _, status)) = &path {
        let p = &out.path;
        let mut max_pressure_error = 0_f64;
        for (i, (r, t)) in p.states.iter().zip(&p.arc.tangents).enumerate() {
            let k = r.compiled.layout().column(Pressure).unwrap();
            eprintln!(
                "state {i} s {} pressure rate {} uncertainty {:?} curvature {:?} band {:?}",
                p.arc.distance[i],
                t.direction[k],
                t.uncertainty,
                r.redistribution,
                r.reduced_hessian_band
            );
            if r.compiled.phases().len() == 3 {
                max_pressure_error = max_pressure_error.max(t.uncertainty[k]);
            }
        }
        eprintln!(
            "maximum invariant pressure tangent uncertainty {max_pressure_error:e} searches {}",
            p.arc.log.iter().map(|a| a.searches).sum::<usize>()
        );
        if let ([Some(a), Some(b)], Some(line)) = (&references, &segment) {
            ok = status.is_ok()
                & invariant_crossing(out, [a, b], line, ends.each_ref().map(Option::as_ref))
                    .unwrap_or(false);
        }
    }
    eprintln!("binary invariant path {ok} independent stability controls {controls}");
    for r in pins.iter().chain(&cold).flatten() {
        check_balances(r);
    }
    if let Some((out, work, _)) = path {
        check_trace(&out, work, &req);
    }
    assert!(ok, "binary invariant path or reference comparison failed");
    assert!(
        controls,
        "binary invariant stability controls incomplete or contradictory"
    );
}

#[test]
fn sparse_scan_backtracks_dew_and_relabels_metastable_states() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![2., 2.]);
    a.specification.temperature = Intensive::Fixed(310.);
    a.specification.pressure = Intensive::Fixed(4e5);
    let c = compile(
        &m,
        DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
        a,
    );
    let path = release_intensive(&c, Temperature).unwrap();
    let seed = path_start(&path, &c, solved(&c).coordinates()).unwrap();
    let mut req = request(options());
    req.arc.temperature = [180., 350.];
    req.arc.sign = -1.;
    req.arc.target = Some((Temperature, 192.));
    let onset = [1000, 12].map(|cadence| {
        req.monitor = Some(MonitorOptions {
            cadence,
            searches: 1000,
            trials: 2000,
            phases: Some(vec![phase(Liquid, Free, &[0, 1])]),
        });
        let trace = run(&path, &seed, &req);
        assert!(trace.path.success());
        let event = &trace.events[0];
        assert_eq!(event.status, EventStatus::Crossed);
        let temp = |id| trace.path.result(id).state.as_ref().unwrap().temperature;
        let dew = temp(event.located);
        eprintln!(
            "cadence {cadence} dew {dew} metastable {}",
            trace.metastable.len()
        );
        if cadence == 1000 {
            assert!(trace.metastable.len() > 1);
            assert!(
                trace
                    .metastable
                    .iter()
                    .any(|&id| (temp(id) - 192.).abs() < 1e-10)
            );
            for &id in &trace.metastable {
                assert!(matches!(id, Record::Auxiliary(_)) && temp(id) < dew);
                assert!(trace.monitor.scans.iter().any(|s| s.state == id));
                assert!(
                    trace
                        .monitor
                        .minima
                        .iter()
                        .any(|(r, m)| *r == id && m.distance < -m.error)
                );
                assert!(trace.path.arc.log.iter().any(|a| a.result == Some(id)
                    && matches!(a.operation, Operation::Step | Operation::Target)));
            }
        }
        for (id, m) in &trace.monitor.minima {
            if matches!(id, Record::Accepted(_)) {
                assert!(m.distance > m.error);
            }
        }
        dew
    });
    assert!((onset[0] - 197.95102).abs() < 1e-5);
    assert!((onset[0] - onset[1]).abs() < 1e-6);
}

#[test]
fn unstationary_descent_witness_cannot_admit_a_seed() {
    use epcsaft_eq::nlp::*;
    struct Stall(usize);
    impl NlpBackend for Stall {
        fn solve(
            &mut self,
            p: std::rc::Rc<std::cell::RefCell<dyn NlpProblem>>,
            s: &Start,
            o: &Options,
        ) -> Result<SolveOutcome, DriverDefect> {
            let mut out = PounceBackend.solve(p, s, o)?;
            if out.status == Status::SolveSucceeded
                && out
                    .evidence
                    .endpoint
                    .as_ref()
                    .is_some_and(|e| e.x.len() != self.0)
            {
                out.status = Status::ErrorInStepComputation;
                if let Some(e) = out.evidence.endpoint.as_mut() {
                    for x in e.x.iter_mut().take(3) {
                        *x += 1e-2;
                    }
                }
            }
            Ok(out)
        }
    }
    let Some(m) = vlle::try_khudaida() else {
        return;
    };
    let (top, a) = ionic(&m);

    let mut l = top.phases()[0].clone();
    l.composition_guess.clear();
    let c = compile(&m, DeclaredTopology::new(l, vec![]).unwrap(), a);
    let path = release_intensive(&c, Pressure).unwrap();
    let start = path_start(&path, &c, solved(&c).coordinates()).unwrap();
    let mut req = request(options());
    req.arc.initial_axis = Pressure;
    req.arc.target = Some((Pressure, 2e5));
    req.monitor = Some(MonitorOptions {
        cadence: 5,
        searches: 1000,
        trials: 2000,
        phases: Some(top.phases().to_vec()),
    });
    let trace = trace_segments(
        &mut Stall(path.layout().unknown_count()),
        &path,
        &start,
        &req,
        &mut DriverLimits::default(),
    )
    .unwrap();
    let report = &trace.monitor.scans[0].report;
    assert!(
        report
            .witnesses()
            .any(|t| t.quantities.get("optimizer_success") == Some(&0.))
    );
    assert_eq!(trace.status, Some(EventStatus::UnresolvedTrial));
    assert!(!trace.path.success());
    assert_eq!(trace.path.states.len(), 1);
}

#[test]
fn positive_liquid_shadow_on_flash_levers() {
    use TargetKind::*;
    use epcsaft_props::{PropertyObservable as Obs, density::DensityBranch};
    let m = thermal();
    for pair in [
        vec![Enthalpy],
        vec![Entropy],
        vec![Volume],
        vec![Volume, InternalEnergy],
    ] {
        let make = |q: f64| {
            let feed = vec![2. + 0.4 * q, 2.];
            let total = feed.iter().sum::<f64>();
            let x = feed.iter().map(|v| v / total).collect::<Vec<_>>();
            let t = 215. + q;
            let p = 4e5 + 1e4 * q;
            let state = m
                .state_at_pressure(
                    t,
                    p,
                    &x,
                    DensityBranch::Vapor,
                    None,
                    true,
                    false,
                    Default::default(),
                )
                .unwrap();
            let mut a = inputs(&m, feed);
            a.specification.temperature = if pair == [Volume] {
                Intensive::Fixed(t)
            } else {
                Intensive::Free(Some(t))
            };
            a.specification.pressure = if pair.contains(&Volume) {
                Intensive::Free(Some(p))
            } else {
                Intensive::Fixed(p)
            };
            for &k in &pair {
                let v = match k {
                    Volume => 1. / state.molar_density,
                    Enthalpy => state.caloric(Obs::TotalEnthalpy).unwrap(),
                    Entropy => state.caloric(Obs::TotalEntropy).unwrap(),
                    InternalEnergy => state.caloric(Obs::TotalInternalEnergy).unwrap(),
                };
                a.specification.targets.push((k, TargetValue::Molar(v)));
            }
            compile(
                &m,
                DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
                a,
            )
        };
        let c = make(0.);
        let path = straight_cell(&c, &make(1.), &[]).unwrap();
        let seed = path_start(&path, &c, solved(&c).coordinates()).unwrap();
        let mut req = request(options());
        req.arc.temperature = [180., 350.];
        req.arc.initial_axis = Lever(0);
        req.arc.target = Some((Lever(0), 1.));
        let reference = run(&path, &seed, &req);
        req.monitor = Some(MonitorOptions {
            cadence: 1000,
            searches: 1000,
            trials: 2000,
            phases: Some(vec![phase(Liquid, Free, &[0, 1])]),
        });
        let trace = run(&path, &seed, &req);
        for r in [&reference, &trace] {
            assert_eq!(
                r.path.stop,
                epcsaft_eq::characteristic::ContinuationStop::ReachedTarget,
                "{pair:?}"
            );
        }
        assert!(trace.events.is_empty());
        assert!(!trace.monitor.minima.is_empty());
        assert!(
            trace
                .monitor
                .minima
                .iter()
                .all(|(_, m)| m.distance > m.error)
        );
        assert_eq!(reference.path.states.len(), trace.path.states.len());
        for (a, b) in trace.path.states.iter().zip(reference.path.states) {
            assert_eq!(a.coordinates(), b.coordinates());
        }
    }
}

#[allow(dead_code)]
#[path = "common/diagrams.rs"]
mod diagrams;

#[test]
fn fixed_tp_ternary_monitor_tracks_the_absent_phase() {
    use epcsaft_eq::{PhaseDiagram, ternary_phase_diagram};
    let Some(m) = diagrams::try_packet(true) else {
        return;
    };
    for t in [364., 364.2] {
        let mut o = diagrams::diagram_options(true);
        o.feeds = vec![vec![0.8, 0.02, 0.18]];
        o.max_branches = 1;
        o.line.arc.initial_axis = Lever(1);
        o.line.arc.maximum_step = 0.05;
        o.line.arc.options.max_steps = 3;
        let mut d = PhaseDiagram::default();
        ternary_phase_diagram(
            &mut PounceBackend,
            &m,
            t,
            1e5,
            &o,
            &mut DriverLimits::default(),
            &mut d,
        )
        .unwrap();
        let l = &d.branches[0].trace;
        assert!(l.path.states.len() > 1, "{:?}", l.path.failure);
        assert!(l.path.failure.is_none(), "{:?}", l.path.failure);
        let c = &l.path.states[0].compiled;
        assert!(c.layout().column(Temperature).is_none() && c.layout().column(Pressure).is_none());
        assert!(
            [Lever(0), Lever(1)]
                .iter()
                .all(|&col| c.layout().column(col).is_some())
        );
        // A zero pin adds three log mole fractions and packing, with no free amount.
        assert!(
            l.path
                .arc
                .log
                .iter()
                .any(|a| a.operation == Operation::Indicator
                    && a.seed.len() == c.layout().unknown_count() + 4
                    && a.seed.iter().all(|v| v.is_finite()))
        );
    }
}

// Packet 7, 364 K and 100000 Pa. Retained engine-ternary-onset.json A4
// (isobutanol-rich, water-rich, vapor), used only for cold phase guesses,
// the off-path centroid feed and the 1e-8 fixture comparison.
const VERTICES: [(f64, [f64; 3]); 3] = [
    (
        23359.21159751823,
        [0.6756377730674685, 0.03642972300816271, 0.28793250392436887],
    ),
    (
        46554.172455665626,
        [0.95610314988228, 0.014126289820237024, 0.029770560297482946],
    ),
    (
        33.702494096969815,
        [0.7061299201931294, 0.055925939289361466, 0.2379441405175092],
    ),
];

type Triangle = [(f64, [f64; 3]); 3];

fn ternary_cell(
    m: &HelmholtzModel,
    temperature: f64,
    triangle: &Triangle,
    feed: &[f64],
    mut phases: std::ops::Range<usize>,
) -> CompiledSystem {
    let mut a = inputs(m, feed.to_vec());
    a.specification.temperature = Intensive::Fixed(temperature);
    a.specification.pressure = Intensive::Fixed(1e5);
    let fluid = |i: usize| {
        let mut f = phase(if i == 2 { Vapor } else { Liquid }, Free, &[0, 1, 2]);
        f.name = format!("p{i}");
        f.composition_guess = triangle[i].1.to_vec();
        f
    };
    compile(
        m,
        DeclaredTopology::new(fluid(phases.next().unwrap()), phases.map(fluid).collect()).unwrap(),
        a,
    )
}

// Compare physical values and first-order radii in the same units. The
// normalized floor and paired allowance are the #473 crossing criteria.
#[derive(Clone, Copy, Debug)]
struct Reading(f64, f64);

impl Reading {
    fn agrees(self, label: &str, other: Self) -> bool {
        let delta = (self.0 - other.0).abs();
        let limit = 1e-12_f64.max(1e-10 * self.0.abs().max(other.0.abs()));
        let direct = delta <= limit;
        let pass =
            self.0.is_finite() && other.0.is_finite() && (direct || delta <= self.1 + other.1);
        eprintln!(
            "{label} {self:?} vs {other:?} delta {delta:e} limit {limit:e} direct {direct} pass {pass}"
        );
        pass
    }
}

struct Vertex<const N: usize = 3> {
    name: String,
    x: [Reading; N],
    rho: Reading,
    n: Reading,
}

fn vertex<const N: usize>(p: &MeasuredPoint, i: usize, rho: f64) -> Vertex<N> {
    let spec = &p.r.compiled.phases()[i];
    let f = &p.at.phases[i];
    Vertex {
        name: spec.name.clone(),
        x: std::array::from_fn(|species| {
            let x = f.composition[species];
            Reading(x, x * p.error(LogMoleFraction { phase: i, species }))
        }),
        rho: Reading(f.molar_density(), rho),
        n: Reading(f.amount, p.error(Amount(i))),
    }
}

fn vertices(label: &str, p: &MeasuredPoint, event: PhaseKind) -> Option<Vec<Vertex>> {
    let r = p.r;
    let count = p.at.phases.len();
    let rho = density_errors(p, count)?;
    let mut liquids = vec![];
    let mut vapor = vec![];
    for (i, spec) in r.compiled.phases().iter().enumerate() {
        let list = match spec.kind {
            Liquid => &mut liquids,
            Vapor => &mut vapor,
        };
        list.push(vertex(p, i, rho[i]));
    }
    liquids.sort_by(|a, b| a.x[0].0.total_cmp(&b.x[0].0));
    // Physical order is organic, water-rich, vapor, omitting the absent phase.
    let valid = match (liquids.as_slice(), vapor.as_slice()) {
        ([a, b], vs) => {
            a.x[0].0 < b.x[0].0
                && a.x[2].0 > b.x[2].0
                && a.rho.0 < b.rho.0
                && (vs.len() == 1 || (vs.is_empty() && event == Vapor))
                && vs.iter().all(|v| v.rho.0 < a.rho.0)
        }
        ([b], [v]) if event == Liquid => b.rho.0 > v.rho.0 && b.x[0].0 > v.x[0].0,
        _ => false,
    };
    eprintln!(
        "{label} identities {:?} valid {valid}",
        liquids
            .iter()
            .chain(&vapor)
            .map(|v| &v.name)
            .collect::<Vec<_>>()
    );
    liquids.extend(vapor);
    valid.then_some(liquids)
}

fn compare_phases<const N: usize>(
    label: &str,
    actual: &[Vertex<N>],
    reference: &[Vertex<N>],
    amounts: bool,
) -> bool {
    let mut ok = actual.len() == reference.len();
    for (i, (a, b)) in actual.iter().zip(reference).enumerate() {
        ok &= a.rho.agrees(&format!("{label} rho{i}"), b.rho);
        for j in 0..N {
            ok &= a.x[j].agrees(&format!("{label} x{i},{j}"), b.x[j]);
        }
        if amounts {
            ok &= a.n.agrees(&format!("{label} n{i}"), b.n);
        }
    }
    ok
}

// On the selected edge, use the lower water fraction first. Differentiate
// the water balance, then the ethanol interpolation, at the cold centroid.
fn onset(r: &[Vertex], event: PhaseKind) -> Reading {
    let [a, b] = [&r[if event == Vapor { 0 } else { 2 }].x, &r[1].x];
    let dw = b[0].0 - a[0].0;
    let s = (0.80 - a[0].0) / dw;
    let ds = ((1. - s) * a[0].1 + s * b[0].1) / dw;
    let de = b[1].0 - a[1].0;
    let q = Reading(
        (a[1].0 + s * de - 0.02) / 0.01,
        ((1. - s) * a[1].1 + s * b[1].1 + de.abs() * ds) / 0.01,
    );
    eprintln!("centroid s {s} +/- {ds} onset {q:?}");
    q
}

// X n = z. At the stated feed, dn = -X^{-1} (dX) n. Keep the
// contribution of R's vertex errors separate from each path amount radius.
fn triangle_amounts(label: &str, feed: &[f64], phases: &[Vertex], r: &[Vertex]) -> bool {
    use epcsaft_eq::math::{FullPivLU, LuControls, Matrix};
    let x = Matrix::from_fn(3, 3, |i, j| r[j].x[i].0);
    let balance = FullPivLU::factor(
        &x,
        LuControls {
            pivot_tolerance: 3. * f64::EPSILON,
            residual_tolerance: epcsaft_core::numerical_policy::COMPOSITION_SUM_TOLERANCE.value,
        },
    )
    .and_then(|lu| {
        let n = lu.solve(feed)?;
        let mut ok = true;
        for (i, p) in phases.iter().enumerate() {
            let mut unit = [0.; 3];
            unit[i] = 1.;
            let row = lu.solve_transpose(&unit)?;
            let radius = row
                .iter()
                .enumerate()
                .map(|(k, w)| {
                    w.abs()
                        * r.iter()
                            .zip(&n)
                            .map(|(v, n)| v.x[k].1 * n.abs())
                            .sum::<f64>()
                })
                .sum();
            ok &=
                p.n.agrees(&format!("{label} balance n{i}"), Reading(n[i], radius));
        }
        Ok(ok)
    });
    balance
        .inspect_err(|e| eprintln!("triangle balance {e:?}"))
        .unwrap_or(false)
}

fn event_distance(p: &ContinuationResult, e: &PathEvent) -> Option<bool> {
    let [Record::Accepted(left), right] = e.bracket else {
        return None;
    };
    let project = |i: usize, end: &EquilibriumResult| {
        let start = p.states.get(i)?;
        let t = p.arc.tangents.get(i)?;
        let mut step = 0.;
        for (j, &col) in start.compiled.layout().columns().iter().enumerate() {
            let value = match end.compiled.layout().column(col) {
                Some(k) => end.coordinates()[k],
                None if col == Amount(e.ordinal)
                    && end.compiled.phases()[e.ordinal].amount == Pinned(0.) =>
                {
                    0.
                }
                None => return None,
            };
            step += t.direction[j] * t.metric[j] * (value - start.coordinates()[j]);
        }
        Some(step)
    };
    let mut sum = 0.;
    for i in 0..left {
        sum += project(i, &p.states[i + 1])?;
    }
    let increment = project(left, p.result(e.located))?;
    // Without a right trial, disappearance is predicted at zero amount.
    // On the fixed-TP LLV line this tangent prediction is exact.
    let upper = if right == e.located {
        eprintln!("locator without a separate right record");
        let at = &p.states[left];
        if e.transition == Transition::FluidDisappears {
            let j = at.compiled.layout().column(Amount(e.ordinal))?;
            -at.coordinates()[j] / p.arc.tangents[left].direction[j]
        } else {
            project(left, p.result(e.restart?))?
        }
    } else {
        project(left, p.result(right))?
    };
    eprintln!(
        "distance to left {sum} increment {increment} upper {upper} reported {}",
        e.distance
    );
    let inside = increment > 0.
        && (increment <= upper || Reading(increment, 0.).agrees("interval", Reading(upper, 0.)));
    Some(Reading(sum + increment, 0.).agrees("event distance", Reading(e.distance, 0.)) && inside)
}

fn fixture_matches(r: &[Vertex], reference: &[(f64, [f64; 3])]) -> bool {
    let mut ok = r.len() == reference.len() && r.iter().all(|v| v.n.0 > 0.);
    for (i, (v, (rho, x))) in r.iter().zip(reference).enumerate() {
        let dr = (v.rho.0 / rho - 1.).abs();
        let dx = std::array::from_fn::<_, 3, _>(|j| (v.x[j].0 - x[j]).abs());
        eprintln!("retained vertex {i} relative density error {dr} absolute x errors {dx:?}");
        ok &= dr <= 1e-8 && dx.iter().all(|d| *d <= 1e-8);
    }
    ok
}

fn feed_matches(label: &str, at: &PhasePoint, q: f64, temperature: f64) -> bool {
    let mut ok = at.temperature == temperature && at.pressure == 1e5;
    for (j, expected) in [0.8, 0.02 + 0.01 * q, 0.18 - 0.01 * q]
        .into_iter()
        .enumerate()
    {
        ok &= Reading(at.feed[j], 0.).agrees(&format!("{label} feed{j}"), Reading(expected, 0.));
    }
    ok
}

fn ternary_event(out: &SegmentResult, event: PhaseKind, disappears: bool) -> bool {
    let p = &out.path;
    let mut ok = p.stop == epcsaft_eq::characteristic::ContinuationStop::ReachedTarget
        && p.path_values
            .last()
            .is_some_and(|v| (*v - 1.).abs() <= 1e-10)
        && p.arc.exhausted.is_none()
        && !p.arc.unlocated
        && p.arc.bracket.is_none()
        && out.contacts.is_empty()
        && out.competing.is_empty()
        && out.competing_lineages.is_empty();
    for (id, m) in &out.monitor.minima {
        if matches!(id, Record::Accepted(_)) && p.result(*id).compiled.phases().len() == 2 {
            ok &= m.distance >= -m.error;
        }
    }
    let [e] = out.events.as_slice() else {
        return false;
    };
    let [left, right] = e.bracket;
    let pin = p.result(e.located);
    let signed = |id, positive: bool, lineage: Option<usize>| {
        out.monitor.minima.iter().any(|(record, m)| {
            *record == id
                && m.trial.phase.kind == event
                && lineage.is_none_or(|l| l == m.lineage)
                && (event == Vapor || organic_trial(&m.trial, p.result(id)))
                && if positive {
                    m.distance > m.error
                } else {
                    m.distance < -m.error
                }
        })
    };
    ok &= event_distance(p, e) == Some(true);
    ok &= e.status == EventStatus::Crossed
        && e.fixed_fluid
            .as_ref()
            .is_some_and(|a| a.status == BoundaryStatus::Transverse)
        && pin.compiled.phases()[e.ordinal].kind == event
        && pin.compiled.phases()[e.ordinal].amount == Pinned(0.)
        && pin
            .state
            .as_ref()
            .is_some_and(|s| s.phases[e.ordinal].amount == 0.)
        && pin.residual_norm <= 1e-10
        && !matches!(right, Record::Accepted(_));
    let Some(Record::Accepted(i)) = e.restart else {
        return false;
    };
    let restart = &p.states[i];
    ok &= i > 0 && left == Record::Accepted(i - 1);
    if disappears {
        ok &= e.transition == Transition::FluidDisappears
            && restart.compiled.phases().len() == 2
            && signed(Record::Accepted(i), true, None);
    } else {
        ok &= e.transition == Transition::FluidAppears
            && e.lineage.is_some()
            && signed(left, true, e.lineage)
            && (right == e.located || signed(right, false, e.lineage))
            && restart.compiled.phases().len() == 3
            && restart
                .state
                .as_ref()
                .is_some_and(|s| s.phases[e.ordinal].amount > 0.);
    }
    if event == Liquid && !disappears {
        // The returning organic minimum must stay distinct from the LV parent.
        for j in 0..i {
            ok &= out.monitor.minima.iter().any(|(id, m)| {
                *id == Record::Accepted(j)
                    && Some(m.lineage) == e.lineage
                    && organic_trial(&m.trial, &p.states[j])
            });
        }
    }
    eprintln!("signed bracket and handoff {ok}");
    ok
}

fn organic_trial(t: &StabilityTrial, lv: &EquilibriumResult) -> bool {
    let Some(at) = &lv.state else { return false };
    lv.compiled
        .phases()
        .iter()
        .zip(&at.phases)
        .any(|(spec, b)| {
            spec.kind == Liquid
                && t.phase.kind == Liquid
                && t.composition[0] < b.composition[0]
                && t.composition[2] > b.composition[2]
                && t.quantities
                    .get("molar_density_mol_m3")
                    .is_some_and(|rho| *rho < b.molar_density())
        })
}

// Refined 364.2 K liquid–vapor ties, ternary-ties.csv rows 112–113.
// Phase fractions equal amounts on the one-mole feed basis.
fn retained_lv(c1: &[Vertex]) -> bool {
    let mut ok = true;
    for (source, phases, amounts) in [
        (
            "Clapeyron",
            [
                (
                    47216.88963997752,
                    [0.9621824954441737, 0.009839951444691308, 0.0279775531111351],
                ),
                (
                    33.67400802214994,
                    [0.7136852200919405, 0.04072933394705499, 0.24558544596100454],
                ),
            ],
            [0.3473469871478969, 0.6526530128521031],
        ),
        (
            "FeOs",
            [
                (
                    47216.88962216445,
                    [0.962182495309467, 0.009839951466343658, 0.02797755322418946],
                ),
                (
                    33.674008021976654,
                    [0.7136852198190908, 0.04072933397835957, 0.2455854462025495],
                ),
            ],
            [0.3473469880528005, 0.6526530119471995],
        ),
    ] {
        eprintln!("C1 vs {source}");
        ok &= fixture_matches(c1, &phases);
        for (v, n) in c1.iter().zip(amounts) {
            let dn = (v.n.0 - n).abs();
            eprintln!("{} absolute fraction error {dn:e}", v.name);
            ok &= dn <= 1e-8;
        }
    }
    ok
}

#[test]
fn ternary_feed_crosses_vapor_onset_both_ways() {
    ternary_crossing(364., &VERTICES, Vapor);
}

#[test]
fn ternary_feed_crosses_organic_liquid_loss_both_ways() {
    // Packet 7, 100000 Pa, refined Clapeyron vertices from ternary-triangle.csv line 37.
    let triangle = [
        (
            22764.205505980353,
            [
                0.6669285362982248,
                0.025746339945202982,
                0.30732512375657217,
            ],
        ),
        (
            47230.87980957961,
            [
                0.9624386823175163,
                0.009484912042337399,
                0.028076405640146313,
            ],
        ),
        (
            33.67333776632454,
            [
                0.7138285191418513,
                0.039281585840565694,
                0.24688989501758307,
            ],
        ),
    ];
    ternary_crossing(364.2, &triangle, Liquid);
}

fn ternary_crossing(temperature: f64, triangle: &Triangle, event: PhaseKind) {
    use epcsaft_eq::stability::{StabilityOptions, StabilitySearchMode, stability_test};
    let m = diagrams::try_packet(true).expect("Packet 7 required for ternary handoff");
    let cell = |feed: &[f64], phases| ternary_cell(&m, temperature, triangle, feed, phases);
    let ternary_phases = |label: &str, r: &EquilibriumResult| {
        vertices(label, &MeasuredPoint::new(label, r, None)?, event)
    };
    let centroid: Vec<_> = (0..3)
        .map(|j| triangle.iter().map(|v| v.1[j]).sum::<f64>() / 3.)
        .collect();
    let reference = cold_solve("R", solve_compiled(&cell(&centroid, 0..3)));
    let vertices_r = reference.as_ref().and_then(|r| ternary_phases("R", r));
    if let Some(r) = &vertices_r {
        assert!(
            fixture_matches(r, triangle),
            "Packet 7 differs from retained triangle"
        );
    }
    let q_star = vertices_r.as_deref().map(|r| onset(r, event));
    let low = [0.8, 0.02, 0.18];
    let high = [0.8, 0.03, 0.17];
    // At 364 K LLV is at the high end, at 364.2 K it is at the low end.
    let (pair, triple_end, zero) = if event == Vapor {
        (0..2, 1, 2)
    } else {
        (1..3, 0, 0)
    };
    let feeds = [&low, &high];
    let subset = |end| {
        if end == triple_end {
            0..3
        } else {
            pair.clone()
        }
    };
    let left = cell(&low, subset(0));
    let right = cell(&high, subset(1));
    let c0 = cold_solve("C0", solve_compiled(&left));
    let c1 = cold_solve("C1", solve_compiled(&right));
    let cold = [
        c0.as_ref().and_then(|r| ternary_phases("C0", r)),
        c1.as_ref().and_then(|r| ternary_phases("C1", r)),
    ];
    if event == Liquid
        && let Some(c) = &cold[1]
    {
        assert!(retained_lv(c), "Packet 7 differs from retained LV ties");
    }
    let metastable = cold_solve("M", solve_compiled(&cell(feeds[triple_end], pair.clone())));
    let mut req = request(ArclengthRequest {
        initial_axis: Lever(0),
        target: Some((Lever(0), 1.)),
        ..options()
    });
    req.monitor = Some(MonitorOptions {
        cadence: 1,
        searches: 10000,
        trials: 100000,
        phases: None,
    });
    let forward = follow("forward", c0.as_ref(), &cell(&high, subset(0)), &req);
    let reverse = follow("reverse", c1.as_ref(), &cell(&low, subset(1)), &req);

    // At 364 K the Full part of explicit Global must also decide C0.
    // Extra unresolved Global restarts do not decide the checked flash.
    let low_search = endpoint_searches("C0", &m, left.inputs(), c0.as_ref());
    let high_search = endpoint_searches("C1", &m, right.inputs(), c1.as_ref());
    let descent = metastable.as_ref().map(|r| {
        let mut work = DriverLimits::default();
        let result = stability_test(
            &mut PounceBackend,
            &r.compiled,
            r,
            &StabilityOptions {
                mode: StabilitySearchMode::Full,
                ..Default::default()
            },
            &mut work,
        );
        eprintln!(
            "M Full work {:?} error {:?}",
            work.budget_spent(),
            result.as_ref().err()
        );
        result.is_ok_and(|report| {
            record_search("M", &report);
            report.descent() == StabilityDescent::ResolvedDescent
                && report.trials.iter().any(|t| {
                    t.resolved_descent
                        && match event {
                            Vapor => t.phase.kind == Vapor,
                            Liquid => organic_trial(t, r),
                        }
                })
        })
    });
    let mut controls = match descent {
        Some(resolved) => resolved,
        None => {
            eprintln!("M refused, descent undecided");
            event == Liquid
        }
    };
    for (i, search) in [&low_search, &high_search].into_iter().enumerate() {
        controls &= search.checked
            && !search.added_witness
            && match search.full {
                Some(StabilityDescent::NoWitness) => true,
                Some(StabilityDescent::Undecided) => event == Liquid || i == 1,
                _ => false,
            };
        let phases = search
            .candidate
            .as_ref()
            .and_then(|r| ternary_phases("flash candidate", r));
        controls &= phases
            .as_ref()
            .is_some_and(|p| p.len() == subset(i).len() && p.iter().all(|v| v.n.0 > 0.));
        if let (Some(a), Some(b)) = (&phases, &cold[i]) {
            controls &= compare_phases("Full candidate", a, b, true);
        }
    }
    let mut ok = q_star.is_some() && cold.iter().all(Option::is_some);
    if let (Some(r), Some(c)) = (&vertices_r, &cold[triple_end]) {
        ok &= compare_phases("cold LLV vs R", c, r, false);
        ok &= triangle_amounts("cold LLV", feeds[triple_end], c, r);
    }
    let survivors = |v: &[Vertex]| if v.len() == 3 { pair.clone() } else { 0..2 };
    let preserves_pair = |v: &[Vertex], seed: &[Vertex]| {
        v[survivors(v)]
            .iter()
            .zip(&seed[survivors(seed)])
            .all(|(a, b)| a.name == b.name)
    };
    let mut pair_solves = vec![];
    for (label, path, start) in [("forward", &forward, 0), ("reverse", &reverse, 1)] {
        let Some((out, _, status)) = path else {
            ok = false;
            continue;
        };
        let p = &out.path;
        let mut pass = status.is_ok();
        pass &= ternary_event(out, event, start == triple_end);
        for (i, state) in p.states.iter().enumerate() {
            let id = format!("{label} {i}");
            let Some(v) = ternary_phases(&id, state) else {
                pass = false;
                continue;
            };
            let at = state.state.as_ref().unwrap();
            let q = if start == 0 {
                p.path_values[i]
            } else {
                1. - p.path_values[i]
            };
            pass &= feed_matches(&id, at, q, temperature) && v.iter().all(|f| f.n.0 > 0.);
            if let Some(seed) = &cold[start] {
                pass &= preserves_pair(&v, seed);
            }
            if let Some(q0) = q_star {
                pass &= if v.len() == subset(0).len() {
                    q < q0.0
                } else {
                    q > q0.0
                };
            }
            if v.len() == 3
                && let Some(r) = &vertices_r
            {
                pass &= compare_phases(&id, &v, r, false);
                pass &= triangle_amounts(&id, &at.feed, &v, r);
            }
            if event == Liquid && v.len() == 2 {
                let t = cold_solve(
                    &format!("{id} T"),
                    solve_compiled(&cell(&at.feed, pair.clone())),
                );
                pass &= t
                    .as_ref()
                    .and_then(|t| ternary_phases("T", t))
                    .is_some_and(|t| compare_phases(&format!("{id} vs T"), &v, &t, true));
                pair_solves.extend(t);
            }
            if (i == 0 || i + 1 == p.states.len())
                && let Some(end) = &cold[if i == 0 { start } else { 1 - start }]
            {
                pass &= compare_phases(&format!("{id} endpoint"), &v, end, true);
            }
        }
        for e in &out.events {
            let pin = p.result(e.located);
            let Some(at) = &pin.state else {
                pass = false;
                continue;
            };
            let s = cold_solve("S", solve_compiled(&cell(&at.feed, pair.clone())));
            let local = s.as_ref().and_then(|r| ternary_phases("S", r));
            pair_solves.extend(s);
            let Some(point) = MeasuredPoint::new(label, pin, None) else {
                pass = false;
                continue;
            };
            let Some(v) = vertices(label, &point, event) else {
                pass = false;
                continue;
            };
            if v.len() != 3 {
                pass = false;
                continue;
            }
            pass &= v[zero].n.0 == 0. && v[zero].name == pin.compiled.phases()[e.ordinal].name;
            if let Some(seed) = &cold[start] {
                pass &= preserves_pair(&v, seed);
            }
            let lever = at.point[pin.compiled.layout().column(Lever(0)).unwrap()];
            let q = if start == 0 { lever } else { 1. - lever };
            pass &= feed_matches("pin", at, q, temperature);
            let located = Reading(q, point.error(Lever(0)));
            if let (Some(q0), Some(r)) = (q_star, &vertices_r) {
                pass &= located.agrees(&format!("{label} onset"), q0);
                pass &= compare_phases(&format!("{label} pin"), &v, r, false);
                pass &= triangle_amounts(&format!("{label} pin"), &at.feed, &v, r);
            }
            pass &=
                local.is_some_and(|s| compare_phases("pin pair vs S", &v[pair.clone()], &s, true));
        }
        eprintln!("{label} path comparisons {pass}");
        ok &= pass;
    }
    eprintln!("path checks {ok} independent stability controls {controls}");
    for r in [
        reference,
        c0,
        c1,
        metastable,
        low_search.candidate.filter(|r| r.success),
        high_search.candidate.filter(|r| r.success),
    ]
    .iter()
    .flatten()
    .chain(&pair_solves)
    {
        check_balances(r);
    }
    for (out, work, _) in [&forward, &reverse].into_iter().flatten() {
        check_trace(out, *work, &req);
    }
    assert!(ok, "ternary crossing or state comparison failed");
    assert!(controls, "ternary Full or Global control failed");
}

#[test]
fn sparse_critical_monitor_refines_after_withdrawing_a_negative_section() {
    use epcsaft_eq::{CriticalSeed, DiagramSeed, critical_line};
    // Gross–Sadowski 2001, methane/n-hexane with k_ij = 0. Start at
    // the heavy-component lift, so the sparse search overshoots the LCEP.
    let mut p = model(&[0, 0]).parameters().clone();
    p.segment_count[1] = 3.0576;
    p.sigma_constant[1] = 3.7983;
    p.dispersion_energy_over_k[1] = 236.77;
    p.k_ij.fill(0.);
    let m = HelmholtzModel::new(p, vec![]).unwrap();
    let seed = CriticalSeed {
        state: DiagramSeed {
            temperature: 519.3335312538861,
            pressure: 3542797.778411277,
            phases: vec![diagrams::phase(Liquid, 1e-5, 2654.162924859398)],
        },
        mode: vec![],
    };
    let mut o = diagrams::diagram_options(true).line;
    o.arc.temperature = [100., 1000.];
    o.arc.pressure = [1., 2e8];
    o.monitor.as_mut().unwrap().cadence = 10;
    for retries in [3, 10] {
        o.arc.options.max_retries_per_step = retries;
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
        let path = &line.path;
        let [left, right] = path.arc.bracket.unwrap();
        assert!(path.arc.unlocated);
        assert!(line.metastable.len() > 1 && line.metastable.contains(&right));
        assert!(
            line.monitor
                .minima
                .iter()
                .all(|(r, m)| !matches!(r, Record::Accepted(_)) || m.distance > m.error)
        );
        let neg = &line
            .monitor
            .minima
            .iter()
            .find(|(r, m)| *r == right && m.distance < -m.error)
            .unwrap()
            .1;
        if retries == 3 {
            assert_eq!(path.arc.exhausted, Some(ArcLimit::Retries));
            assert_eq!(line.status, Some(EventStatus::AmbiguousIdentity));
            assert!(
                matches!(&path.failure,Some(DeclaredError::InvalidInput(s)) if s.starts_with("ambiguous minimum identity: displacement"))
            );
        } else {
            assert_eq!(line.status, Some(EventStatus::CriticalCandidate));
            assert!(
                line.monitor
                    .minima
                    .iter()
                    .any(|(r, m)| *r == left && m.lineage == neg.lineage && m.distance > m.error)
            );
            assert!(
                path.arc
                    .log
                    .windows(2)
                    .any(|pair| pair[0].operation == Operation::Trial
                        && pair[0].failure.is_some()
                        && pair[1].operation == Operation::Step)
            );
            let temp = |r| path.result(r).state.as_ref().unwrap().temperature;
            assert!(temp(left) > 189.92948 && temp(right) < 189.92948);
        }
    }
}

#[test]
fn interrupted_fold_scans_cannot_admit_an_appearance() {
    use epcsaft_eq::{CriticalSeed, DiagramSeed, critical_line};
    // Methane/n-pentane C1, started from the methane-rich critical lift.
    let mut p = model(&[0, 0]).parameters().clone();
    p.segment_count[1] = 2.6896;
    p.sigma_constant[1] = 3.7729;
    p.dispersion_energy_over_k[1] = 231.2;
    let m = HelmholtzModel::new(p, vec![]).unwrap();
    let seed = CriticalSeed {
        state: DiagramSeed {
            temperature: 191.41520496312805,
            pressure: 4676465.24620068,
            phases: vec![epcsaft_eq::PhaseSeed {
                kind: Liquid,
                composition: vec![1. - 1e-5, 1e-5],
                density: 9232.394095411426,
            }],
        },
        mode: vec![],
    };
    let mut o = diagrams::diagram_options(true).line;
    o.arc.temperature = [100., 1000.];
    o.arc.pressure = [1., 2e8];
    o.arc.sign = -1.;
    o.monitor.as_mut().unwrap().cadence = 10;
    let run = |trials| {
        let mut request = o.clone();
        request.monitor.as_mut().unwrap().trials = trials;
        let mut line = SegmentResult::default();
        critical_line(
            &mut PounceBackend,
            &m,
            &seed,
            &request,
            &mut DriverLimits::default(),
            &mut line,
        )
        .unwrap();
        line
    };
    let complete = run(o.monitor.as_ref().unwrap().trials);
    assert_eq!(complete.status, Some(EventStatus::CriticalCandidate));
    let [Record::Accepted(left), right] = complete.path.arc.bracket.unwrap() else {
        panic!("missing positive section")
    };
    let retirement = complete.monitor.retired.last().unwrap().0;
    let scans = &complete.monitor.scans;
    let anchor = scans
        .iter()
        .skip_while(|s| s.state != retirement)
        .find_map(|s| match s.state {
            Record::Accepted(i) => Some(i),
            _ => None,
        })
        .unwrap();
    assert!(anchor < left);
    for id in [
        retirement,
        Record::Accepted(anchor),
        Record::Accepted(anchor + 1),
        right,
    ] {
        let index = scans
            .iter()
            .rposition(|s| s.state == id && s.lineage.is_none())
            .unwrap();
        // End the actual trial budget one invocation short of this Full scan.
        let trials = scans[..=index]
            .iter()
            .map(|s| s.report.trial_invocations)
            .sum::<usize>();
        let limited = run(trials - 1);
        assert_eq!(limited.path.arc.exhausted, Some(ArcLimit::Trials));
        assert_ne!(limited.status, Some(EventStatus::CriticalCandidate));
        assert!(limited.events.is_empty());
        let last = limited.monitor.scans.last().unwrap();
        assert!(last.lineage.is_none() && !last.report.completed);
        assert_eq!(
            last.report.parent_coordinates,
            scans[index].report.parent_coordinates
        );
    }
}

#[test]
fn sparse_scan_with_two_liquid_onsets() {
    let m = vlle::c4();
    let mut a = inputs(&m, vec![0.95, 0.05]);
    a.specification.temperature = Intensive::Fixed(650.);
    a.specification.pressure = Intensive::Fixed(3431.666);
    let c = compile(
        &m,
        DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
        a,
    );
    let path = release_intensive(&c, Temperature).unwrap();
    let seed = path_start(&path, &c, solved(&c).coordinates()).unwrap();
    let mut req = request(options());
    req.policy = EventPolicy::Stop;
    req.arc.temperature = [210., 700.];
    req.arc.pressure = [1000., 1e4];
    req.arc.sign = -1.;
    req.arc.target = Some((Temperature, 260.));
    req.arc.maximum_step = 0.01;
    req.arc.options.initial_step = 0.01;
    req.monitor = Some(MonitorOptions {
        cadence: 1000,
        searches: 1000,
        trials: 2000,
        phases: Some(vec![phase(Liquid, Free, &[0, 1])]),
    });
    let trace = run(&path, &seed, &req);
    let temperature = |id| trace.path.result(id).state.as_ref().unwrap().temperature;
    // At the cold target the pentanol-rich liquid descends more strongly.
    // Its first positive section still has a negative water-rich minimum.
    let minima = &trace.monitor.minima;
    let target = *trace
        .metastable
        .iter()
        .find(|&&id| (temperature(id) - 260.).abs() < 1e-8)
        .unwrap();
    let [pentanol, water] = [false, true].map(|rich| {
        minima
            .iter()
            .find(|(id, m)| *id == target && (m.trial.composition[0] > 0.5) == rich)
            .unwrap()
            .1
            .distance
    });
    assert!(pentanol < water && water < 0.);
    assert!(trace.metastable.iter().any(|&id| {
        let has = |rich| {
            minima.iter().any(|(q, m)| {
                *q == id
                    && if rich {
                        m.trial.composition[0] > 0.5 && m.distance < -m.error
                    } else {
                        m.trial.composition[0] < 0.5 && m.distance > m.error
                    }
            })
        };
        matches!(id, Record::Auxiliary(_)) && has(true) && has(false)
    }));
    assert!(
        minima
            .iter()
            .all(|(id, m)| !matches!(id, Record::Accepted(_)) || m.distance >= -m.error)
    );
    assert_eq!(trace.events[0].transition, Transition::FluidAppears);
    assert!((temperature(trace.events[0].located) - 297.885096).abs() < 1e-5);
}

struct CancelAfterCrossing(usize);

impl NlpBackend for CancelAfterCrossing {
    fn solve(
        &mut self,
        p: std::rc::Rc<std::cell::RefCell<dyn NlpProblem>>,
        s: &Start,
        o: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        self.0 += 1;
        if self.0 <= 2 {
            return PounceBackend.solve(p, s, o);
        }
        Ok(SolveOutcome {
            status: Status::UserRequestedStop,
            stop: Some(epcsaft_eq::nlp::Stop::Cancelled),
            evidence: Default::default(),
        })
    }
}

#[test]
fn a_failed_crossing_landing_does_not_leave_an_unlocated_bracket() {
    let (path, start) = binary();
    let outcomes = [0, 1].map(|max_retries| {
        let mut req = request(options());
        req.arc.initial_axis = Pressure;
        req.arc.temperature = [100., 350.];
        // The predictor reaches 1,008,282 Pa and the corrected step reaches 1,008,319 Pa.
        req.arc.target = Some((Pressure, 1_008_300.));
        req.arc.options.max_retries_per_step = max_retries;
        let result = trace_segments(
            &mut CancelAfterCrossing(0),
            &path,
            &start,
            &req,
            &mut DriverLimits::default(),
        )
        .unwrap();
        let arc = &result.path.arc;
        assert!(arc.log.windows(2).any(|pair| {
            pair[0].operation == Operation::Step
                && pair[0].result == Some(Record::Auxiliary(0))
                && pair[1].operation == Operation::Target
                && pair[1].result == Some(Record::Rejected(0))
        }));
        assert_eq!(result.path.rejected.len(), max_retries + 1);
        for rejected in &result.path.rejected {
            assert_eq!(
                rejected.optimizer_outcome.as_ref().unwrap().stop,
                Some(epcsaft_eq::nlp::Stop::Cancelled)
            );
        }
        assert_eq!(arc.exhausted, Some(ArcLimit::Retries));
        (max_retries, arc.bracket, arc.unlocated)
    });
    assert!(
        outcomes
            .iter()
            .all(|(_, bracket, unlocated)| bracket.is_none() && !unlocated),
        "(max_retries_per_step, bracket, unlocated) = {outcomes:?}"
    );
}

#[test]
fn predicted_liquid_loss_keeps_accepted_attempts_clean() {
    use epcsaft_eq::characteristic::ContinuationStop::{
        BudgetExhausted, ReachedTarget, StepTooSmall,
    };

    let Some(m) = held::try_chlorides(1) else {
        return;
    };
    let cell = |ions, t, p, vapor| {
        let mut a = inputs(&m, vec![0.98, ions, ions]);
        a.specification.temperature = Intensive::Fixed(t);
        a.specification.pressure = p;
        let l = phase(Liquid, Free, &[0, 1, 2]);
        let v = phase(Vapor, vapor, &[0]);
        compile(&m, DeclaredTopology::new(l, vec![v]).unwrap(), a)
    };
    // Heat at the seed pressure while removing equal amounts of Na+ and Cl-.
    // The predictor can exhaust the liquid, but vapor alone cannot hold either ion.
    let pin = cell(0.01, 298.15, Intensive::Free(Some(3000.)), Pinned(0.5));
    let seed = solved(&pin);
    let p = Intensive::Fixed(seed.state.as_ref().unwrap().pressure);
    let left = cell(0.01, 298.15, p, Free);
    let mut o = options();
    o.pressure = [1e3, 1e4];
    o.initial_axis = Lever(0);
    o.target = Some((Lever(0), 1.));
    let refusal = DeclaredError::InvalidInput(
        "infeasible_inventory: fed species has no phase support".into(),
    );
    for (ions, stop, retries) in [
        (1e-6, BudgetExhausted, 0),
        (1e-6, ReachedTarget, 1),
        (1e-16, StepTooSmall, 15),
    ] {
        let mut req = request(o.clone());
        if stop == BudgetExhausted {
            req.arc.options.max_retries_per_step = 0;
        }
        let right = cell(ions, 298.40, p, Free);
        let path = straight_cell(&left, &right, &[]).unwrap();
        let start = path_start(&path, &pin, seed.coordinates()).unwrap();
        let result = run(&path, &start, &req);
        let r = &result.path;
        assert_eq!(r.stop, stop);
        assert_eq!(r.retries, retries);
        assert_eq!(r.attempts, r.states.len());
        assert!(r.rejected.is_empty() && result.events.is_empty() && r.arc.bracket.is_none());
        assert_eq!(
            r.arc.exhausted,
            (stop == BudgetExhausted).then_some(ArcLimit::Retries)
        );
        let terminal = stop != ReachedTarget;
        assert_eq!(result.status, terminal.then_some(EventStatus::Unlocated));
        assert_eq!(r.failure.as_ref(), terminal.then_some(&refusal));

        let mut count = 0;
        for (i, a) in r.arc.log.iter().enumerate() {
            if a.operation == Operation::Tangent {
                assert!(a.failure.is_none(), "{a:?}");
            }
            if a.operation != Operation::Boundary {
                assert_ne!(a.failure.as_ref(), Some(&refusal), "{a:?}");
                continue;
            }
            count += 1;
            assert_eq!(a.failure.as_ref(), Some(&refusal));
            assert!(a.result.is_none() && a.status.is_none());
            assert_eq!(a.work, Work::default());
            assert_eq!(
                a.coordinate,
                a.seed[path.layout().column(Lever(0)).unwrap()]
            );
            assert!(
                a.seed[path.layout().column(Amount(0)).unwrap()].abs()
                    <= path.inputs().policy.tolerances.row
            );
            if let Some(next) = r.arc.log.get(i + 1) {
                assert_eq!(next.operation, Operation::Step);
            }
        }
        assert_eq!(count, retries + usize::from(terminal));
        if terminal {
            let last = r.arc.log.last().unwrap();
            assert_eq!(last.operation, Operation::Boundary);
            assert_eq!(last.failure, r.failure);
        }
    }
}
