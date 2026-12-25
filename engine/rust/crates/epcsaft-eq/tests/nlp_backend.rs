//! Dimensionless, analytic acceptance problems for the public NLP boundary.
use epcsaft_eq::nlp::*;
use std::{cell::RefCell, rc::Rc};

const T: f64 = 1e-8;
const EXACT_COMPL: f64 = 1e-4; // Pounce's default unscaled compl_inf_tol.
const UNBOUNDED: (f64, f64) = (f64::NEG_INFINITY, f64::INFINITY);

fn options() -> Options {
    Options {
        tol: T,
        max_iter: 100,
        seconds: None,
        objective_factor: 1.,
        feasibility: false,
        free_pressure: false,
        nonreacting_multiphase: false,
        positive_liquid_restart: false,
        start_with_resto: false,
        bound_push: None,
    }
}

#[derive(Clone, Copy)]
enum Case {
    Parabola,
    Epigraph,
    Balance,
    Amount,
}
use Case::*;

#[derive(Clone, Copy)]
enum Fault {
    Error,
    Panic,
}

struct Base {
    mode: Mode,
    iter: i32,
    x: Vec<f64>,
    lower: Vec<f64>,
    calls: Vec<Vec<f64>>,
}

struct Model {
    layout: Layout,
    case: Case,
    counts: [usize; 5],
    bases: Vec<Base>,
    factors: Vec<f64>,
    nest: Option<Case>,
    inner: Option<SolveOutcome>,
    reject_once: bool,
    fault: Option<Fault>,
    failed: bool,
    after_failure: std::cell::Cell<usize>,
    stop: Option<Stop>,
}

impl Model {
    fn new(case: Case) -> Self {
        let mut layout = Layout {
            purpose: Purpose::Equilibrium,
            curvature: Curvature::Exact,
            x_bounds: vec![UNBOUNDED; 2],
            g_bounds: vec![(0., 0.)],
            jac: vec![(0, 0), (0, 1)],
            hess: vec![(0, 0), (1, 1)],
            free_amounts: vec![],
        };
        match case {
            Parabola => (),
            Epigraph => {
                layout.purpose = Purpose::Estimation;
                layout.curvature = Curvature::LimitedMemory;
                layout.hess.clear();
                layout.g_bounds = vec![(f64::NEG_INFINITY, 0.); 2];
                layout.jac.extend([(1, 0), (1, 1)]);
            }
            Balance => {
                layout.x_bounds = vec![(0., f64::INFINITY); 2];
                layout.free_amounts = vec![0, 1];
                layout.g_bounds = vec![(1., 1.)];
            }
            Amount => {
                layout.x_bounds = vec![(0., f64::INFINITY)];
                layout.free_amounts = vec![0];
                layout.g_bounds.clear();
                layout.jac.clear();
                layout.hess.truncate(1);
            }
        }
        Self {
            case,
            layout,
            counts: [0; 5],
            bases: vec![],
            factors: vec![],
            nest: None,
            inner: None,
            reject_once: false,
            fault: None,
            failed: false,
            after_failure: 0.into(),
            stop: None,
        }
    }

    fn check_latch(&self) {
        if self.failed {
            self.after_failure.set(self.after_failure.get() + 1);
        }
    }

    fn record(&mut self, op: Operation, x: &[f64]) {
        self.check_latch();
        self.counts[op as usize] += 1;
        if let Some(base) = self.bases.last_mut() {
            base.calls.push(x.to_vec());
        }
    }
}

impl NlpProblem for Model {
    fn layout(&self) -> Layout {
        self.check_latch();
        self.layout.clone()
    }
    fn f(&mut self, x: &[f64]) -> Trial<f64> {
        self.record(Operation::F, x);
        if let Some(case) = self.nest.take() {
            let inner = if matches!(case, Balance) {
                let (result, model) = run(Model::new(case), cold(&[0.9, 0.9]), restoration());
                let inner = result.unwrap();
                success(&inner, &model);
                assert!(model.bases.iter().any(|b| b.mode == Mode::Restoration));
                inner
            } else {
                let (result, model) = run(Model::new(case), cold(&[0.8, 0.8]), options());
                let inner = result.unwrap();
                check_parabola(&inner, &model);
                assert_eq!(model.bases[0].x, [0.8, 0.8]);
                inner
            };
            self.inner = Some(inner);
        }
        if self.bases.last().is_some_and(|b| b.x != x) {
            if std::mem::take(&mut self.reject_once) {
                return Ok(TrialOutcome::RejectBacktrack("trial domain".into()));
            }
            if let Some(fault) = self.fault.take() {
                self.failed = true;
                match fault {
                    Fault::Error => {
                        return Err(DriverDefect {
                            cause: Cause::Callback("first failure".into()),
                            evidence: Box::default(),
                        });
                    }
                    Fault::Panic => panic!("first failure"),
                }
            }
        }
        Ok(TrialOutcome::Accept(match self.case {
            Parabola => (x[0] - 2.).powi(2) + (x[1] - 0.5).powi(2),
            Epigraph => x[1],
            Balance | Amount => x.iter().map(|v| v * v).sum(),
        }))
    }
    fn grad_f(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.record(Operation::GradF, x);
        match self.case {
            Parabola => out.copy_from_slice(&[2. * x[0] - 4., 2. * x[1] - 1.]),
            Epigraph => out.copy_from_slice(&[0., 1.]),
            Balance | Amount => {
                for (d, v) in out.iter_mut().zip(x) {
                    *d = 2. * v
                }
            }
        }
        Ok(TrialOutcome::Accept(()))
    }
    fn g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.record(Operation::G, x);
        match self.case {
            Parabola => out[0] = x[0] * x[0] - x[1],
            Epigraph => {
                out.copy_from_slice(&[(x[0] + 1.).powi(2) - x[1], (x[0] - 1.).powi(2) - x[1]])
            }
            Balance => out[0] = x[0] + x[1],
            Amount => assert!(out.is_empty()),
        }
        Ok(TrialOutcome::Accept(()))
    }
    fn jac_g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
        self.record(Operation::JacG, x);
        match self.case {
            Parabola => out.copy_from_slice(&[2. * x[0], -1.]),
            Epigraph => out.copy_from_slice(&[2. * (x[0] + 1.), -1., 2. * (x[0] - 1.), -1.]),
            Balance => out.fill(1.),
            Amount => assert!(out.is_empty()),
        }
        Ok(TrialOutcome::Accept(()))
    }
    fn h(&mut self, x: &[f64], factor: f64, lambda: &[f64], out: &mut [f64]) -> Trial {
        self.record(Operation::H, x);
        self.factors.push(factor);
        out.fill(2. * factor);
        match self.case {
            Parabola => out[0] += 2. * lambda[0],
            Epigraph => panic!("limited memory requested exact curvature"),
            Balance | Amount => (),
        }
        Ok(TrialOutcome::Accept(()))
    }
    fn check_work(&mut self) -> Result<Option<Stop>, DriverDefect> {
        self.check_latch();
        Ok(self.stop)
    }
    fn observe(&mut self, it: IterationObservation<'_>) -> Result<Option<Stop>, DriverDefect> {
        self.check_latch();
        let n = self.layout.x_bounds.len();
        assert_eq!(
            [it.x.len(), it.x_l_alg.len(), it.z_l.len(), it.z_u.len()],
            [n; 4]
        );
        self.bases.push(Base {
            mode: it.mode,
            iter: it.iter,
            x: it.x.to_vec(),
            lower: it.x_l_alg.to_vec(),
            calls: vec![],
        });
        Ok(None)
    }
}

fn cold(x: &[f64]) -> Start {
    Start {
        x: x.to_vec(),
        warm: None,
    }
}

fn run(model: Model, start: Start, opt: Options) -> (Result<SolveOutcome, DriverDefect>, Model) {
    let model = Rc::new(RefCell::new(model));
    let result = PounceBackend.solve(model.clone(), &start, &opt);
    let model = Rc::into_inner(model)
        .expect("backend retained caller model")
        .into_inner();
    (result, model)
}

fn success<'a>(result: &'a SolveOutcome, model: &Model) -> &'a Endpoint {
    assert_eq!(result.status, Status::SolveSucceeded, "{result:?}");
    assert_eq!(result.stop, None);
    let e = &result.evidence;
    assert_eq!(e.application, Some(0));
    assert_eq!(e.evals, model.counts);
    assert!(!model.bases.is_empty());
    assert!(
        e.iterations
            .iter()
            .map(|i| (i.mode, i.iter))
            .eq(model.bases.iter().map(|b| (b.mode, b.iter)))
    );
    let p = e.endpoint.as_ref().unwrap();
    assert_eq!(p.x.len(), model.layout.x_bounds.len());
    assert_eq!(p.g.len(), model.layout.g_bounds.len());
    assert_eq!(p.dual.lambda.len(), p.g.len());
    assert_eq!(p.dual.z_u, vec![0.; p.x.len()]);
    if model.layout.free_amounts.is_empty() {
        assert_eq!(p.dual.z_l, vec![0.; p.x.len()]);
    }
    p
}

fn residuals(p: &Endpoint, tol: f64, r: &[f64]) {
    assert!(
        r.iter().all(|v| v.abs() <= tol),
        "residuals {r:?} exceed {tol}, endpoint {p:?}"
    );
}

fn check_parabola(result: &SolveOutcome, model: &Model) {
    let p = success(result, model);
    let (x, y, l) = (p.x[0], p.x[1], p.dual.lambda[0]);
    // Eliminating y gives f' = 4(x³ - 1). The endpoint is in unscaled user units.
    residuals(
        p,
        T,
        &[
            x * x - y,
            p.g[0],
            2. * (x - 2.) + 2. * x * l,
            2. * (y - 0.5) - l,
            x - 1.,
            y - 1.,
            p.f - 1.25,
            l - 1.,
        ],
    );
    assert!(result.evidence.evals[4] > 0);
}

#[test]
fn exact_nonlinear_scaling_and_warm_start() {
    let warm = Start {
        x: vec![1.01, 1.02],
        warm: Some(Dual {
            lambda: vec![1.],
            z_l: vec![0.; 2],
            z_u: vec![0.; 2],
        }),
    };
    for (start, factor) in [(cold(&[0.8, 0.8]), 1.), (cold(&[0.8, 0.8]), 2.), (warm, 1.)] {
        let (result, m) = run(
            Model::new(Parabola),
            start.clone(),
            Options {
                objective_factor: factor,
                ..options()
            },
        );
        check_parabola(&result.unwrap(), &m);
        assert_eq!(m.bases[0].x, start.x);
        assert!(m.factors.contains(&factor));
    }
}

#[test]
fn equilibrium_refuses_limited_memory_before_evaluation() {
    let mut m = Model::new(Parabola);
    m.layout.curvature = Curvature::LimitedMemory;
    m.layout.hess.clear();
    let (result, m) = run(m, cold(&[0.8, 0.8]), options());
    let defect = result.unwrap_err();
    assert_eq!(defect.cause, Cause::UnsupportedCurvature);
    assert_eq!(defect.evidence.evals, [0; 5]);
    assert_eq!(m.counts, [0; 5]);
}

fn epigraph(nest: bool) {
    let mut m = Model::new(Epigraph);
    m.nest = nest.then_some(Parabola);
    let (result, m) = run(m, cold(&[0.25, 2.]), options());
    let result = result.unwrap();
    let p = success(&result, &m);
    let (x, u, a, b) = (p.x[0], p.x[1], p.dual.lambda[0], p.dual.lambda[1]);
    let (g, h) = (x * x + 2. * x + 1. - u, x * x - 2. * x + 1. - u);
    assert!(a >= 0. && b >= 0. && g <= T && h <= T);
    residuals(
        p,
        T,
        &[
            p.g[0] - g,
            p.g[1] - h,
            a * g,
            b * h,
            2. * ((x + 1.) * a + (x - 1.) * b),
            1. - a - b,
            x,
            u - 1.,
            p.f - 1.,
            a - 0.5,
            b - 0.5,
        ],
    );
    assert_eq!(result.evidence.evals[4], 0);
    assert_eq!(m.bases[0].x, [0.25, 2.]);
    if nest {
        let inner = m.inner.unwrap();
        assert_ne!(inner.evidence.evals, result.evidence.evals);
        assert_ne!(inner.evidence.iterations, result.evidence.iterations);
        assert!(inner.evidence.rejected.is_empty() && result.evidence.rejected.is_empty());
    }
}

#[test]
fn limited_memory_epigraph() {
    epigraph(false)
}

#[test]
fn same_thread_nested_exact_solve() {
    let (tx, rx) = std::sync::mpsc::channel();
    let worker = std::thread::spawn(move || {
        epigraph(true);
        tx.send(()).unwrap();
    });
    rx.recv_timeout(std::time::Duration::from_secs(30))
        .expect("nested solve did not complete");
    worker.join().unwrap();
}

fn restoration() -> Options {
    Options {
        start_with_resto: true,
        feasibility: true,
        ..options()
    }
}

#[test]
fn parallel_nested_restoration_after_panics_matches_isolated_solves() {
    let outer = run(Model::new(Epigraph), cold(&[0.25, 2.]), options())
        .0
        .unwrap();
    let inner = run(Model::new(Balance), cold(&[0.9, 0.9]), restoration())
        .0
        .unwrap();
    let barrier = std::sync::Barrier::new(2);
    std::thread::scope(|scope| {
        for _ in 0..2 {
            scope.spawn(|| {
                barrier.wait();
                let mut broken = Model::new(Parabola);
                broken.fault = Some(Fault::Panic);
                let failed = run(broken, cold(&[0.8, 0.8]), options()).0.unwrap_err();
                assert!(matches!(failed.cause, Cause::Panic(_)));
                let mut model = Model::new(Epigraph);
                model.nest = Some(Balance);
                let (result, model) = run(model, cold(&[0.25, 2.]), options());
                assert_eq!(result.unwrap(), outer);
                assert_eq!(model.inner.as_ref(), Some(&inner));
            });
        }
    });
}

#[test]
fn restoration_reports_live_original_bases_and_returns_to_regular() {
    let (result, m) = run(Model::new(Balance), cold(&[0.9, 0.9]), restoration());
    let result = result.unwrap();
    let p = success(&result, &m);
    let l = p.dual.lambda[0];
    residuals(p, T, &[p.x[0] + p.x[1] - 1., p.g[0] - 1., p.f - 0.5]);
    for i in 0..2 {
        let (x, z) = (p.x[i], p.dual.z_l[i]);
        assert!(x >= -T && z >= 0.);
        residuals(p, T, &[x - 0.5, 2. * x + l - z]);
        residuals(p, EXACT_COMPL, &[(x + T) * z]);
    }
    let mut modes: Vec<_> = m.bases.iter().map(|b| b.mode).collect();
    modes.dedup();
    assert_eq!(modes, [Mode::Regular, Mode::Restoration, Mode::Regular]);
    let inner: Vec<_> = m
        .bases
        .iter()
        .filter(|b| b.mode == Mode::Restoration)
        .collect();
    assert!(inner.windows(2).any(|pair| pair[0].x != pair[1].x));
    for b in inner {
        assert_eq!(b.lower, [-T, -T]);
    }
}

#[test]
fn free_amount_backtracks_before_evaluating_the_trial() {
    let (result, m) = run(
        Model::new(Amount),
        cold(&[1.]),
        Options {
            objective_factor: 100.,
            nonreacting_multiphase: true,
            ..options()
        },
    );
    let result = result.unwrap();
    let p = success(&result, &m);
    let (x, z) = (p.x[0], p.dual.z_l[0]);
    assert!(x >= 0. && z >= 0.);
    residuals(p, T, &[2. * x - z, p.f - x * x]);
    residuals(p, EXACT_COMPL, &[x * z]);
    // At this degenerate bound z = 2x to within T, so x converges at sqrt(tol).
    assert!(2. * x * x <= T + x * T, "{p:?}");
    let rejected = &result.evidence.rejected;
    assert!(!rejected.is_empty());
    let mut shorter = false;
    for r in rejected {
        let index = m
            .bases
            .iter()
            .position(|b| Some(b.iter) == r.iter && Some(b.mode) == r.mode)
            .unwrap();
        let base = &m.bases[index];
        assert_eq!(base.lower, [0.]);
        assert!(r.x[0] < 0.1 * base.x[0]);
        assert!(!base.calls.contains(&r.x));
        if let Some(next) = m.bases.get(index + 1) {
            shorter |= next.x[0] >= 0.1 * base.x[0]
                && next.x[0] < base.x[0]
                && base.calls.contains(&next.x);
        }
    }
    assert!(shorter, "no shorter accepted trial after {rejected:?}");
}

#[test]
fn warm_restoration_is_a_classified_stop() {
    let start = Start {
        x: vec![0.9; 2],
        warm: Some(Dual {
            lambda: vec![-1.],
            z_l: vec![1.; 2],
            z_u: vec![0.; 2],
        }),
    };
    let (result, _) = run(Model::new(Balance), start, restoration());
    assert_eq!(result.unwrap().stop, Some(Stop::WarmRestoration));
}

fn check_refusal(e: &Evidence, m: &Model) {
    let [r] = e.rejected.as_slice() else {
        panic!("expected one model refusal: {e:?}")
    };
    assert_eq!(r.operation, Operation::F);
    assert!(r.reason.contains("trial domain"));
    let base = &m.bases[0];
    assert_eq!((r.mode, r.iter), (Some(base.mode), Some(base.iter)));
    assert_ne!(base.x, r.x);
    assert!(base.calls.contains(&r.x));
}

#[test]
fn recoverable_interior_trial_refusal_shortens_step() {
    let mut m = Model::new(Parabola);
    m.reject_once = true;
    let (result, m) = run(m, cold(&[0.8, 0.8]), options());
    let result = result.unwrap();
    check_parabola(&result, &m);
    check_refusal(&result.evidence, &m);
    let start = m.bases[0].x[0];
    let refused = result.evidence.rejected[0].x[0] - start;
    let accepted = m.bases[1].x[0] - start;
    assert!(accepted * refused > 0. && accepted.abs() < refused.abs());
}

#[test]
fn first_callback_defect_or_panic_latches_even_after_refusal() {
    for fault in [Fault::Error, Fault::Panic] {
        for reject in [false, true] {
            let mut m = Model::new(Parabola);
            m.reject_once = reject;
            m.fault = Some(fault);
            let (result, m) = run(m, cold(&[0.8, 0.8]), options());
            let defect = result.unwrap_err();
            assert!(m.failed);
            assert_eq!(m.after_failure.get(), 0);
            match fault {
                Fault::Error => assert_eq!(defect.cause, Cause::Callback("first failure".into())),
                Fault::Panic => assert!(matches!(defect.cause, Cause::Panic(_)), "{defect:?}"),
            }
            let e = defect.evidence;
            assert_eq!(e.evals, m.counts);
            assert!(!e.iterations.is_empty());
            if reject {
                check_refusal(&e, &m);
            } else {
                assert!(e.rejected.is_empty());
            }
        }
    }
}

#[test]
fn cancellation_and_work_limit_are_distinct_stops() {
    for stop in [Stop::Cancelled, Stop::WorkLimit] {
        let mut m = Model::new(Parabola);
        m.stop = Some(stop);
        let (result, m) = run(m, cold(&[0.8, 0.8]), options());
        let outcome = result.unwrap();
        assert_eq!(outcome.stop, Some(stop));
        assert_eq!(outcome.evidence.evals, [0; 5]);
        assert_eq!(m.counts, [0; 5]);
    }
}

#[test]
fn iteration_limit_retains_initial_endpoint() {
    let (result, m) = run(
        Model::new(Parabola),
        cold(&[0.8, 0.8]),
        Options {
            max_iter: 0,
            ..options()
        },
    );
    let outcome = result.unwrap();
    assert_eq!(outcome.status, Status::MaximumIterationsExceeded);
    assert_eq!(outcome.stop, None);
    let e = outcome.evidence;
    assert_eq!(e.application, Some(-1));
    assert!(e.solver_return.is_some());
    assert_eq!(e.evals, m.counts);
    assert!(e.evals[0] > 0);
    let p = e.endpoint.unwrap();
    assert_eq!(p.x, [0.8, 0.8]);
    residuals(&p, T, &[p.f - 1.53, p.g[0] + 0.16]);
}
