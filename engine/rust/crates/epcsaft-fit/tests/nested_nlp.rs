//! Analytic constrained fits, including an exact equilibrium solve inside a fit callback.
use epcsaft_eq::nlp::{
    Cause, Curvature, DriverDefect, IterationObservation, Layout, Mode, NlpBackend, NlpProblem,
    Options, PounceBackend, Purpose, Start, Status, Stop, Trial,
    TrialOutcome::{Accept, RejectBacktrack},
};
use epcsaft_fit::{
    lm::LmControls,
    minimax::{self, Controls, FrozenCheck, Metric, Model, Observation, Rows},
    pareto::{self, Method, PointStatus, SweepStop},
};
use std::{
    cell::{Cell, RefCell},
    rc::Rc,
    time::Duration,
};

// The analytic guarded-fit witness uses the native reference's scaled tolerance.
// Coordinate and multiplier checks allow the same sensitivity to small row scales.
const TOL: f64 = 1e-10;
const COORD: f64 = 1e-7;
const DUAL: f64 = 1e-6;
const VALUE: f64 = 1e-9;
const LIMIT: Duration = Duration::from_secs(5);
fn close(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol,
        "{actual} vs {expected} (absolute tolerance {tol})"
    );
}
fn controls() -> Controls {
    Controls {
        start: vec![0.2],
        bounds: vec![(-1.0, 2.0)],
        tolerance: TOL,
        activity_distance: DUAL,
        max_iterations: 100,
        time_limit: LIMIT,
        curvature: Curvature::LimitedMemory,
    }
}
fn request() -> minimax::Request {
    minimax::Request {
        controls: controls(),
        observations: vec![Observation::Linear(1.0); 2],
        targets: vec![0, 1],
        checks: vec![],
        q: 1.0,
        margin: 0.1,
    }
}
fn accepted<T>(result: Trial<T>) -> T {
    match result.unwrap() {
        Accept(value) => value,
        RejectBacktrack(reason) => panic!("{reason}"),
    }
}
fn powers(errors: &[f64], slopes: &[f64], columns: bool) -> Rows {
    let values: Vec<_> = errors.iter().map(|e| 10.0_f64.powf(*e)).collect();
    let width = slopes.len() / errors.len();
    let actions = if columns {
        slopes
            .iter()
            .enumerate()
            .map(|(i, s)| s * std::f64::consts::LN_10 * values[i / width])
            .collect()
    } else {
        vec![]
    };
    Rows { values, actions }
}
struct Guarded;
impl Model for Guarded {
    fn evaluate(&mut self, x: &[f64], columns: bool) -> Trial<Rows> {
        let (x, z) = (x[0], x[1]);
        Ok(Accept(powers(
            &[
                0.01 * (x + z),
                0.01 * (3.0 - x - z),
                0.01 * x,
                0.01 * z,
                0.01 * (z + 0.5),
            ],
            &[0.01, 0.01, -0.01, -0.01, 0.01, 0.0, 0.0, 0.01, 0.0, 0.01],
            columns,
        )))
    }
}
#[test]
fn frozen_maximum_and_mean_determine_epigraph_and_physical_duals() {
    // x <= .75 and z + .25 <= .75 force the second target to bind.
    let mut req = request();
    req.q = 0.01;
    req.controls.start = vec![0.3, 0.4];
    req.controls.bounds = vec![(0.0, 2.0); 2];
    req.observations = vec![Observation::Linear(1.0); 5];
    req.targets = vec![1, 0];
    let max = FrozenCheck {
        rows: vec![2],
        metric: Metric::Decades,
        maximum: Some(0.0075),
        mean: None,
        scale: 0.04,
        report_only: false,
        available: true,
    };
    req.checks = vec![
        max.clone(),
        FrozenCheck {
            rows: vec![3, 4],
            maximum: None,
            mean: Some(0.0075),
            ..max.clone()
        },
        FrozenCheck {
            available: false,
            report_only: true,
            maximum: Some(0.0),
            ..max
        },
    ];
    let fit = accepted(minimax::solve(req, Guarded));
    let s = &fit.solution;
    assert!(fit.success(), "{:?}", s.outcome.status);
    assert_eq!(fit.rows[0].row, 1);
    assert_eq!(s.variable_scales, [1.0, 1.0, 0.01, 0.04, 0.04]);
    assert_eq!(s.bounds[2..], [(0.0, f64::INFINITY); 3]);
    for (a, b) in s.start.iter().zip([0.3, 0.4, 0.024, 0.008, 0.013]) {
        close(*a, b, TOL);
    }
    let end = s.outcome.evidence.endpoint.as_ref().unwrap();
    for (a, b) in end.x.iter().zip([0.75, 0.5, 0.0175, 0.005, 0.010]) {
        close(*a, b, COORD);
    }
    let v = s.evaluation.as_ref().unwrap();
    close(v.detail.t, 0.0175, VALUE);
    close(v.detail.gap, 0.0, VALUE);
    close(v.detail.target_maximum, 0.0175, VALUE);
    assert_eq!(&v.jacobian[50..], &[0.0, 0.0, 0.0, 12.5, 12.5]);
    for (a, b) in v.jacobian[..5].iter().zip([-1.0, -1.0, -100.0, 0.0, 0.0]) {
        close(*a, b, TOL);
    }
    let mu = &fit.physical_dual.as_ref().unwrap().lambda;
    assert_eq!(mu.len(), 11);
    for (a, b) in mu
        .iter()
        .zip([1., 0., 0., 0., 1., 0., 0.5, 0., 0.5, 0., 1.])
    {
        close(*a, b, DUAL);
    }
    let d = s.diagnostics.as_ref().unwrap();
    assert_eq!(d.active_rows, [0, 4, 6, 8, 10]);
    assert!(d.feasible && d.stationary, "{d:?}");
    for r in [d.primal, d.stationarity, d.dual_sign, d.complementarity] {
        close(r, 0., TOL);
    }
}

struct Balance(f64);
impl NlpProblem for Balance {
    fn layout(&self) -> Layout {
        Layout {
            purpose: Purpose::Equilibrium,
            curvature: Curvature::Exact,
            x_bounds: vec![(f64::NEG_INFINITY, f64::INFINITY); 2],
            g_bounds: vec![(self.0, self.0)],
            jac: vec![(0, 0), (0, 1)],
            hess: vec![(0, 0), (1, 1)],
            free_amounts: vec![],
        }
    }
    fn f(&mut self, x: &[f64]) -> Trial<f64> {
        Ok(Accept(0.5 * (x[0] * x[0] + x[1] * x[1])))
    }
    fn grad_f(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        out.copy_from_slice(x);
        Ok(Accept(()))
    }
    fn g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        out[0] = x[0] + x[1];
        Ok(Accept(()))
    }
    fn jac_g(&mut self, _: &[f64], out: &mut [f64]) -> Trial {
        out.fill(1.0);
        Ok(Accept(()))
    }
    fn h(&mut self, _: &[f64], factor: f64, _: &[f64], out: &mut [f64]) -> Trial {
        out.fill(factor);
        Ok(Accept(()))
    }
    fn check_work(&mut self) -> Result<Option<Stop>, DriverDefect> {
        Ok(None)
    }
    fn observe(&mut self, _: IterationObservation<'_>) -> Result<Option<Stop>, DriverDefect> {
        Ok(None)
    }
}
struct Nested {
    thread: std::thread::ThreadId,
    calls: Rc<Cell<usize>>,
    in_solver: bool,
}
impl Model for Nested {
    fn observe(&mut self, _: IterationObservation<'_>) -> Result<Option<Stop>, DriverDefect> {
        self.in_solver = true;
        Ok(None)
    }
    fn evaluate(&mut self, x: &[f64], columns: bool) -> Trial<Rows> {
        assert_eq!(std::thread::current().id(), self.thread);
        let inner = PounceBackend.solve(
            Rc::new(RefCell::new(Balance(4.0 * x[0]))),
            &Start {
                x: vec![0.0, 0.0],
                warm: None,
            },
            &Options {
                tol: TOL,
                max_iter: 50,
                seconds: Some(LIMIT.as_secs_f64()),
                objective_factor: 1.0,
                feasibility: false,
                free_pressure: false,
                nonreacting_multiphase: false,
                positive_liquid_restart: false,
                start_with_resto: false,
                bound_push: None,
            },
        )?;
        assert_eq!(inner.status, Status::SolveSucceeded);
        let end = inner.evidence.endpoint.unwrap();
        let y = end.x[0];
        close(y + end.dual.lambda[0], 0., TOL);
        close(y + end.x[1], 4.0 * x[0], TOL);
        // Differentiate y + lambda = z + lambda = 0, y + z = 4x.
        let dy = 4.0 / (1.0 + 1.0);
        if self.in_solver && columns {
            self.calls.set(self.calls.get() + 1);
        }
        Ok(Accept(powers(&[y, y - 2.0], &[dy, dy], columns)))
    }
}
#[test]
fn limited_memory_fit_reenters_exact_balance_on_the_same_thread() {
    let calls = Rc::new(Cell::new(0));
    let fit = accepted(minimax::solve(
        request(),
        Nested {
            thread: std::thread::current().id(),
            calls: calls.clone(),
            in_solver: false,
        },
    ));
    assert!(calls.get() > 1);
    assert!(fit.success());
    let s = fit.solution;
    let end = s.outcome.evidence.endpoint.unwrap();
    close(end.x[0], 0.5, VALUE);
    close(end.x[1], 1.0, VALUE);
    close(end.dual.lambda[0], 0.5, VALUE);
    close(end.dual.lambda[3], 0.5, VALUE);
    assert!(s.diagnostics.unwrap().stationary);
}

#[derive(Clone, Copy)]
enum Fault {
    Reject,
    Shape,
    Panic,
    Cancel,
    None,
}
struct Probe {
    calls: Rc<Cell<usize>>,
    fault: Fault,
}
impl Model for Probe {
    fn evaluate(&mut self, x: &[f64], columns: bool) -> Trial<Rows> {
        self.calls.set(self.calls.get() + 1);
        if self.calls.get() == 2 {
            match self.fault {
                Fault::Reject => return Ok(RejectBacktrack("outside trial domain".into())),
                Fault::Shape => {
                    return Ok(Accept(Rows {
                        values: vec![],
                        actions: vec![],
                    }));
                }
                Fault::Panic => panic!("first model panic"),
                _ => {}
            }
        }
        Ok(Accept(powers(&[x[0], x[0] - 1.0], &[1.0, 1.0], columns)))
    }
    fn observe(&mut self, _: IterationObservation<'_>) -> Result<Option<Stop>, DriverDefect> {
        Ok(matches!(self.fault, Fault::Cancel).then_some(Stop::Cancelled))
    }
}
fn probe(fault: Fault) -> Probe {
    Probe {
        fault,
        calls: Rc::new(Cell::new(0)),
    }
}
#[test]
fn rejected_trial_recovers_and_upper_bound_has_the_correct_multiplier() {
    let mut req = request();
    req.controls.bounds[0].1 = 0.4;
    let fit = accepted(minimax::solve(req, probe(Fault::Reject)));
    assert!(fit.success());
    let s = fit.solution;
    assert!(
        s.outcome
            .evidence
            .rejected
            .iter()
            .any(|r| r.reason == "outside trial domain")
    );
    let end = s.outcome.evidence.endpoint.unwrap();
    close(end.x[0], 0.4, VALUE);
    close(end.x[1], 0.6, VALUE);
    close(end.dual.z_u[0], 1.0, DUAL);
    let d = s.diagnostics.unwrap();
    assert_eq!(d.active_upper, [0]);
    assert!(d.feasible && d.stationary);
}
#[test]
fn defect_after_valid_point_is_terminal_and_cancellation_is_distinct() {
    for fault in [Fault::Shape, Fault::Panic] {
        let model = probe(fault);
        let calls = model.calls.clone();
        let err = minimax::solve(request(), model).unwrap_err();
        assert_eq!(calls.get(), 2);
        assert!(matches!(
            (fault, err.cause),
            (Fault::Shape, Cause::Callback(_)) | (Fault::Panic, Cause::Panic(_))
        ));
        assert!(!err.evidence.iterations.is_empty());
    }
    let fit = accepted(minimax::solve(request(), probe(Fault::Cancel)));
    assert_eq!(fit.solution.outcome.stop, Some(Stop::Cancelled));
    assert!(!fit.success());
}
#[test]
fn unsupported_curvature_and_invalid_declarations_refused_before_evaluation() {
    let mut req = request();
    req.controls.curvature = Curvature::Exact;
    let model = probe(Fault::None);
    let calls = model.calls.clone();
    assert_eq!(
        minimax::solve(req, model).unwrap_err().cause,
        Cause::UnsupportedCurvature
    );
    assert_eq!(calls.get(), 0);
    for change in [
        |r: &mut minimax::Request| r.targets.push(1),
        |r: &mut minimax::Request| r.q = f64::NAN,
        |r: &mut minimax::Request| {
            r.checks.push(FrozenCheck {
                rows: vec![0],
                metric: Metric::Difference,
                maximum: None,
                mean: None,
                scale: 1.,
                available: false,
                report_only: false,
            })
        },
    ] {
        let mut req = request();
        change(&mut req);
        let model = probe(Fault::None);
        let calls = model.calls.clone();
        assert!(matches!(
            minimax::solve(req, model).unwrap_err().cause,
            Cause::InvalidInput(_)
        ));
        assert_eq!(calls.get(), 0);
    }
}

struct Quadratics(f64);
impl Model for Quadratics {
    fn evaluate(&mut self, x: &[f64], columns: bool) -> Trial<Rows> {
        Ok(Accept(Rows {
            values: vec![x[0], x[0] - self.0],
            actions: if columns { vec![1., 1.] } else { vec![] },
        }))
    }
}
fn sweep(method: Method) -> pareto::Request {
    pareto::Request {
        controls: controls(),
        anchor_controls: LmControls::ceres(100),
        groups: vec![vec![0], vec![1]],
        weights: vec![4., 9.],
        shared_iterations: 300,
        shared_time: LIMIT,
        method,
    }
}
fn epsilon() -> Method {
    Method::EpsilonConstraint {
        primary: 0,
        levels: vec![0.25, 0.5625, 0.25],
    }
}
#[test]
fn both_scalarizations_trace_the_weighted_quadratic_front() {
    // Along the efficient arc, z0=x² and z1=(1-x)². The augmented optimum
    // equalizes w0 z0 and w1 z1 for these small positive augmentations.
    for (method, xs) in [
        (epsilon(), [0.5, 0.25, 0.5]),
        (
            Method::Augmented {
                weights: vec![vec![1., 4.], vec![9., 1.], vec![1., 4.]],
                augmentation: 0.1,
            },
            [2. / 3., 0.25, 2. / 3.],
        ),
    ] {
        let front = pareto::solve(sweep(method), Quadratics(1.)).unwrap();
        assert_eq!(front.stop, None);
        assert_eq!(front.anchors.len(), 2);
        for (k, expected) in [[0., 4.5], [2., 0.]].iter().enumerate() {
            close(front.anchors[k].as_ref().unwrap().x[0], k as f64, VALUE);
            for (a, b) in front.payoff[k].as_ref().unwrap().iter().zip(expected) {
                close(*a, *b, VALUE);
            }
            close(front.ideal[k], 0., VALUE);
            close(front.nadir[k], [2., 4.5][k], VALUE);
            close(front.scales[k], [2., 4.5][k], VALUE);
        }
        for (i, &x) in xs.iter().enumerate() {
            let p = &front.points[i];
            assert!(
                p.nondominated() && !p.ideal_improved,
                "{:?} {:?}",
                p.status,
                p.solution
                    .as_ref()
                    .map(|s| (&s.outcome.status, &s.diagnostics))
            );
            if i > 0 {
                assert_eq!(p.start, front.points[i - 1].optimizer);
            }
            close(p.optimizer[0], x, COORD);
            let costs = p.costs().unwrap();
            close(costs.f[0], 2. * x * x, COORD);
            close(costs.f[1], 4.5 * (1. - x).powi(2), COORD);
            close(
                costs.normalized[0].sqrt() + costs.normalized[1].sqrt(),
                1.,
                VALUE,
            );
            if p.solution.as_ref().unwrap().start.len() == 2 {
                let v = p.solution.as_ref().unwrap().evaluation.as_ref().unwrap();
                let w = if i == 1 { [9., 1.] } else { [1., 4.] };
                close(v.gradient[0], 0.2 * (w[0] * x + w[1] * (x - 1.)), COORD);
                close(v.jacobian[0], 2. * w[0] * x, COORD);
                close(v.jacobian[2], 2. * w[1] * (x - 1.), COORD);
            }
        }
        assert_eq!(front.points[2].duplicate_of, Some(0));
    }
}
#[test]
fn dominance_and_ties_are_independent_and_ignore_unusable_points() {
    let mut points = pareto::solve(sweep(epsilon()), Quadratics(1.))
        .unwrap()
        .points;
    // A difference below the tie tolerance still counts for raw dominance.
    let base = points[0].costs().unwrap().clone();
    let tied = &mut points[2]
        .solution
        .as_mut()
        .unwrap()
        .evaluation
        .as_mut()
        .unwrap()
        .detail;
    *tied = base;
    tied.f[0] += TOL;
    tied.normalized[0] += TOL / 2.;
    points[1].status = PointStatus::Stopped;
    let stopped = &mut points[1]
        .solution
        .as_mut()
        .unwrap()
        .evaluation
        .as_mut()
        .unwrap()
        .detail;
    stopped.f.fill(0.);
    stopped.normalized.fill(-1.);
    pareto::classify(&mut points, TOL);
    assert!(points[0].nondominated());
    assert!(points[2].dominated);
    assert_eq!(points[2].duplicate_of, Some(0));
    assert!(points[1].ideal_improved && !points[1].nondominated());
}
#[test]
fn unavailable_payoffs_zero_span_and_budget_exhaustion_retain_attempts() {
    let failed = pareto::solve(sweep(epsilon()), Quadratics(f64::INFINITY)).unwrap();
    assert_eq!(failed.stop, Some(SweepStop::AnchorFailure));
    assert!(failed.anchors[0].is_ok() && failed.anchors[1].is_err());
    assert_eq!(failed.payoff, [None, None]);
    let mut identical = sweep(epsilon());
    identical.weights.fill(1.0);
    let same = pareto::solve(identical, Quadratics(0.)).unwrap();
    assert_eq!(same.stop, Some(SweepStop::NoTradeoff));
    assert_eq!(same.no_tradeoff, [0, 1]);
    let mut limited = sweep(epsilon());
    limited.shared_iterations = 1;
    let front = pareto::solve(limited, Quadratics(1.)).unwrap();
    assert_eq!(front.stop, Some(SweepStop::Iterations));
    assert_eq!(front.points[0].iterations, 1);
    assert_eq!(front.points[0].status, PointStatus::Stopped);
    assert!(front.points[0].costs().is_some());
    assert_eq!(front.points[1].status, PointStatus::NotRun);
    let mut bad = sweep(epsilon());
    bad.groups[1].push(0);
    assert!(matches!(
        pareto::solve(bad, Quadratics(1.)).unwrap_err().cause,
        Cause::InvalidInput(_)
    ));
}

#[test]
fn incompatible_frozen_limits_retain_restoration_evidence() {
    let mut req = request();
    // |x| <= .2 and |x-1| <= .2 imply a worst violation of at least .3.
    req.checks.push(FrozenCheck {
        rows: vec![0, 1],
        metric: Metric::Decades,
        maximum: Some(0.2),
        mean: None,
        scale: 1.,
        available: true,
        report_only: false,
    });
    let fit = accepted(minimax::solve(req, probe(Fault::None)));
    assert!(!fit.success());
    let s = fit.solution;
    assert!(
        s.outcome
            .evidence
            .iterations
            .iter()
            .any(|it| it.mode == Mode::Restoration)
    );
    let d = s.diagnostics.unwrap();
    const MIN_VIOLATION: f64 = 0.3 - TOL;
    assert!(!d.feasible && d.primal >= MIN_VIOLATION, "{d:?}");
}

#[test]
fn infeasible_level_stays_in_frontier_and_supplies_next_start() {
    struct ThreeCosts;
    impl Model for ThreeCosts {
        fn evaluate(&mut self, x: &[f64], columns: bool) -> Trial<Rows> {
            Ok(Accept(Rows {
                values: vec![x[0] - 0.5, x[0], x[0] - 1.0],
                actions: if columns { vec![1.; 3] } else { vec![] },
            }))
        }
    }
    let mut req = sweep(Method::EpsilonConstraint {
        primary: 0,
        levels: vec![0.04, 0.64],
    });
    req.groups.push(vec![2]);
    req.weights.push(1.0);
    let front = pareto::solve(req, ThreeCosts).unwrap();
    let p = &front.points[0];
    assert_eq!(p.status, PointStatus::Stopped);
    let d = p.solution.as_ref().unwrap().diagnostics.as_ref().unwrap();
    // max(x², (1-x)²) >= .25, so at least one normalized row exceeds .04 by .21.
    const MIN_PRIMAL: f64 = 0.21 - TOL;
    assert!(!d.feasible && d.primal >= MIN_PRIMAL);
    assert!(p.costs().is_some() && !p.nondominated());
    assert_eq!(front.points[1].start, p.optimizer);
    assert!(front.points[1].nondominated());
    close(front.points[1].optimizer[0], 0.5, COORD);
}
