use super::{
    Cause, Curvature, DriverDefect, Dual, Endpoint, Evidence, Iteration, IterationObservation,
    Layout, Mode, NlpBackend, NlpProblem, Operation, Options, Rejection, SolveOutcome, Start, Stop,
    Trial, TrialOutcome, outcome::application_status, problem::step_admitted,
};
use pounce_rs::{
    AlgorithmMode, BoundsInfo, Index, IndexStyle, IpoptApplication, IpoptCq, IpoptData, IterStats,
    NlpInfo, Solution, SparsityRequest, StartingPoint, TNLP,
    pounce_algorithm::{
        application::{
            default_backend_factory, default_backend_factory_with_sink, feral_config_from_options,
            ma57_config_from_options,
        },
        debug::{Checkpoint, DebugAction, DebugCtx, DebugHook, DebugState},
    },
    pounce_nlp::{
        live_iterate::with_current_user_iterate,
        tnlp_adapter::{
            DEFAULT_NLP_LOWER_BOUND_INF as LOWER_INF, DEFAULT_NLP_UPPER_BOUND_INF as UPPER_INF,
        },
    },
    pounce_restoration::{
        resto_alg_builder::RestoAlgorithmBuilder,
        resto_inner_solver::{
            InnerBackendFactoryFactory, make_default_restoration_factory_provider,
        },
    },
};
use std::{
    cell::RefCell,
    panic::{AssertUnwindSafe, catch_unwind},
    rc::Rc,
};

pub struct PounceBackend;

fn guarded<T>(operation: &str, f: impl FnOnce() -> T) -> Result<T, Cause> {
    catch_unwind(AssertUnwindSafe(f)).map_err(|payload| {
        let message = payload
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| payload.downcast_ref::<&str>().copied())
            .unwrap_or("non-string panic");
        Cause::Panic(format!("{operation}: {message}"))
    })
}

impl NlpBackend for PounceBackend {
    fn is_default(&self) -> bool {
        true
    }
    fn solve(
        &mut self,
        problem: Rc<RefCell<dyn NlpProblem>>,
        start: &Start,
        options: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        let layout =
            guarded("layout", || problem.borrow().layout()).map_err(|cause| DriverDefect {
                cause,
                evidence: Box::default(),
            })?;
        let driver = Rc::new(RefCell::new(Adapter::new(problem, layout, start.clone())));
        let result = guarded("solve", || {
            let mut app = {
                let adapter = driver.borrow();
                adapter.layout.validate(start)?;
                let mut app = options.application(&adapter.layout, start.warm.is_some())?;
                install_restoration(&mut app, !adapter.layout.free_amounts.is_empty())?;
                app
            };
            app.set_debug_hook(Rc::new(RefCell::new(Observer(driver.clone()))));
            Ok(app.optimize_tnlp(driver.clone()))
        })
        .flatten();

        let mut adapter = driver.borrow_mut();
        adapter.check_pending();
        let mut evidence = std::mem::take(&mut adapter.evidence);
        let status = result.and_then(|code| {
            evidence.application = Some(code as i32);
            application_status(code)
        });
        match (adapter.defect.take(), status) {
            (Some(cause), _) | (_, Err(cause)) => Err(DriverDefect {
                cause,
                evidence: Box::new(evidence),
            }),
            (None, Ok(status)) => Ok(SolveOutcome {
                status,
                stop: adapter.stop,
                evidence,
            }),
        }
    }
}

// Freeze the same configured line search for the inner IPM. The factory
// supplies a fresh backend per restoration and shares only this solve's sink.
fn install_restoration(app: &mut IpoptApplication, amounts: bool) -> Result<(), Cause> {
    let builder = app.algorithm_builder_from_options();
    if amounts && builder.line_search.watchdog_shortened_iter_trigger != 0 {
        return Err(Cause::Initialization(
            "restoration watchdog remains enabled".into(),
        ));
    }
    // Small KKT systems run inside an outer solve. Keep both the main
    // and restoration factors serial without changing process-wide settings.
    let mut feral = feral_config_from_options(app.options());
    feral.parallel = Some(false);
    app.set_linear_backend_factory(default_backend_factory(
        feral.clone(),
        ma57_config_from_options(app.options(), ""),
    ));
    let ma57 = ma57_config_from_options(app.options(), "resto.");
    let sink = app.restoration_summary_sink();
    let mint = move || -> InnerBackendFactoryFactory {
        let (feral, ma57, sink) = (feral.clone(), ma57.clone(), sink.clone());
        Box::new(move || {
            default_backend_factory_with_sink(feral.clone(), ma57.clone(), sink.clone())
        })
    };
    app.set_restoration_factory_provider(make_default_restoration_factory_provider(
        RestoAlgorithmBuilder::new(),
        builder,
        mint,
    ));
    Ok(())
}

#[derive(Default)]
struct Point {
    x: Vec<f64>,
    lower: Vec<f64>,
    z_l: Vec<f64>,
    z_u: Vec<f64>,
}

struct Adapter {
    problem: Rc<RefCell<dyn NlpProblem>>,
    layout: Layout,
    start: Start,
    evidence: Evidence,
    defect: Option<Cause>,
    stop: Option<Stop>,
    base: Option<Point>,
    // Pounce reports the final projected point through the callbacks again.
    objective: Option<(Vec<f64>, f64)>,
    constraints: Option<(Vec<f64>, Vec<f64>)>,
    pending: Option<i32>,
    // Use Pounce's actual elimination map. It can retain fixed variables
    // when removing them would leave too few degrees of freedom.
    in_algorithm: Vec<bool>,
}

fn identical(a: &[f64], b: &[f64]) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}
impl Adapter {
    fn new(problem: Rc<RefCell<dyn NlpProblem>>, layout: Layout, start: Start) -> Self {
        Self {
            problem,
            layout,
            start,
            evidence: Evidence::default(),
            defect: None,
            stop: None,
            base: None,
            objective: None,
            constraints: None,
            pending: None,
            in_algorithm: Vec::new(),
        }
    }

    fn running(&self) -> bool {
        self.defect.is_none() && self.stop.is_none()
    }

    fn check_pending(&mut self) -> bool {
        if self.pending.is_some() {
            self.defect
                .get_or_insert(Cause::MissingIterate(Mode::Restoration));
        }
        self.running()
    }

    fn call<T>(
        &mut self,
        name: &str,
        f: impl FnOnce(&mut dyn NlpProblem) -> Result<T, DriverDefect>,
    ) -> Option<T> {
        let result = guarded(name, || f(&mut *self.problem.borrow_mut()));
        let cause = match result {
            Ok(Ok(value)) => return Some(value),
            Ok(Err(err)) => err.cause,
            Err(cause) => cause,
        };
        self.defect.get_or_insert(cause);
        None
    }

    fn evaluate<T>(
        &mut self,
        operation: Operation,
        x: &[f64],
        f: impl FnOnce(&mut dyn NlpProblem) -> Trial<T>,
    ) -> Option<T> {
        if !self.check_pending() {
            return None;
        }
        self.stop = self.call("check_work", |p| p.check_work())?;
        if self.stop.is_some() {
            return None;
        }
        if let Some(base) = &self.base {
            match step_admitted(&self.layout.free_amounts, &base.x, &base.lower, x) {
                Ok(true) => {}
                Ok(false) => {
                    self.reject(operation, x, "free amount step retention".into());
                    return None;
                }
                Err(cause) => {
                    self.defect = Some(cause);
                    return None;
                }
            }
        }
        let name = match operation {
            Operation::F => "f",
            Operation::GradF => "grad_f",
            Operation::G => "g",
            Operation::JacG => "jac_g",
            Operation::H => "h",
        };
        self.evidence.evals[operation as usize] += 1;
        match self.call(name, f)? {
            TrialOutcome::Accept(value) => Some(value),
            TrialOutcome::RejectBacktrack(reason) => {
                self.reject(operation, x, reason);
                None
            }
        }
    }

    fn reject(&mut self, operation: Operation, x: &[f64], reason: String) {
        let last = self.evidence.iterations.last();
        self.evidence.rejected.push(Rejection {
            operation,
            x: x.to_vec(),
            iter: last.map(|it| it.iter),
            mode: last.map(|it| it.mode),
            reason,
        });
    }

    fn observe(&mut self, point: Option<Point>) -> bool {
        let last = self.evidence.iterations.last().unwrap();
        let (mode, iter) = (last.mode, last.iter);
        let n = self.layout.x_bounds.len();
        let Some(point) = point.filter(|p| {
            p.x.len() == n
                && p.x.iter().all(|x| x.is_finite())
                && p.lower.len() == n
                && p.z_l.len() == n
                && p.z_u.len() == n
        }) else {
            self.defect = Some(Cause::MissingIterate(mode));
            return false;
        };
        let observation = IterationObservation {
            mode,
            iter,
            x: &point.x,
            x_l_alg: &point.lower,
            z_l: &point.z_l,
            z_u: &point.z_u,
        };
        self.stop = self.call("observe", |p| p.observe(observation)).flatten();
        self.base = Some(point);
        if mode == Mode::Restoration && self.start.warm.is_some() {
            self.stop.get_or_insert(Stop::WarmRestoration);
        }
        self.running()
    }
}

fn coordinates(coords: &[(usize, usize)], rows: &mut [Index], cols: &mut [Index]) -> bool {
    // Layout::validate checked both dimensions and every index.
    for (i, &(row, col)) in coords.iter().enumerate() {
        rows[i] = row as Index;
        cols[i] = col as Index;
    }
    true
}

impl TNLP for Adapter {
    fn get_nlp_info(&mut self) -> Option<NlpInfo> {
        Some(NlpInfo {
            n: self.layout.x_bounds.len() as Index,
            m: self.layout.g_bounds.len() as Index,
            nnz_jac_g: self.layout.jac.len() as Index,
            nnz_h_lag: self.layout.hess.len() as Index,
            index_style: IndexStyle::C,
        })
    }

    fn get_bounds_info(&mut self, b: BoundsInfo<'_>) -> bool {
        for (bounds, lower, upper) in [
            (&self.layout.x_bounds, b.x_l, b.x_u),
            (&self.layout.g_bounds, b.g_l, b.g_u),
        ] {
            for (i, &(l, u)) in bounds.iter().enumerate() {
                lower[i] = l.max(LOWER_INF);
                upper[i] = u.min(UPPER_INF);
            }
        }
        true
    }

    fn get_starting_point(&mut self, sp: StartingPoint<'_>) -> bool {
        if sp.init_x {
            sp.x.copy_from_slice(&self.start.x);
        }
        if sp.init_z || sp.init_lambda {
            let Some(dual) = &self.start.warm else {
                return false;
            };
            if sp.init_z {
                sp.z_l.copy_from_slice(&dual.z_l);
                sp.z_u.copy_from_slice(&dual.z_u);
            }
            if sp.init_lambda {
                sp.lambda.copy_from_slice(&dual.lambda);
            }
        }
        true
    }

    fn eval_f(&mut self, x: &[f64], _: bool) -> Option<f64> {
        if let Some((point, value)) = &self.objective
            && identical(point, x)
            && self.running()
            && self.pending.is_none()
        {
            return Some(*value);
        }
        // Take the entry before evaluation so a rejected trial invalidates it.
        let mut point = self.objective.take().map(|(x, _)| x).unwrap_or_default();
        let value = self.evaluate(Operation::F, x, |p| p.f(x))?;
        point.clear();
        point.extend_from_slice(x);
        self.objective = Some((point, value));
        Some(value)
    }

    fn eval_grad_f(&mut self, x: &[f64], _: bool, out: &mut [f64]) -> bool {
        self.evaluate(Operation::GradF, x, |p| p.grad_f(x, out))
            .is_some()
    }

    fn eval_g(&mut self, x: &[f64], _: bool, out: &mut [f64]) -> bool {
        if let Some((point, value)) = &self.constraints
            && identical(point, x)
            && self.running()
            && self.pending.is_none()
        {
            out.copy_from_slice(value);
            return true;
        }
        let (mut point, mut values) = self.constraints.take().unwrap_or_default();
        if self.evaluate(Operation::G, x, |p| p.g(x, out)).is_none() {
            return false;
        }
        point.clear();
        point.extend_from_slice(x);
        values.clear();
        values.extend_from_slice(out);
        self.constraints = Some((point, values));
        true
    }

    fn eval_jac_g(&mut self, x: Option<&[f64]>, _: bool, request: SparsityRequest<'_>) -> bool {
        match request {
            SparsityRequest::Structure { irow, jcol } => coordinates(&self.layout.jac, irow, jcol),
            SparsityRequest::Values { values } => x.is_some_and(|x| {
                self.evaluate(Operation::JacG, x, |p| p.jac_g(x, values))
                    .is_some()
            }),
        }
    }

    fn eval_h(
        &mut self,
        x: Option<&[f64]>,
        _: bool,
        obj_factor: f64,
        lambda: Option<&[f64]>,
        _: bool,
        request: SparsityRequest<'_>,
    ) -> bool {
        match request {
            SparsityRequest::Structure { irow, jcol } => coordinates(&self.layout.hess, irow, jcol),
            SparsityRequest::Values { values } => {
                let (Some(x), Some(lambda)) = (x, lambda) else {
                    return false;
                };
                self.layout.curvature == Curvature::Exact
                    && lambda.len() == self.layout.g_bounds.len()
                    && self
                        .evaluate(Operation::H, x, |p| p.h(x, obj_factor, lambda, values))
                        .is_some()
            }
        }
    }

    fn finalize_solution(&mut self, sol: Solution<'_>, _: &IpoptData, _: &IpoptCq) {
        self.evidence.solver_return = Some(format!("{:?}", sol.status));
        self.evidence.endpoint = Some(Endpoint {
            x: sol.x.to_vec(),
            g: sol.g.to_vec(),
            f: sol.obj_value,
            dual: Dual {
                lambda: sol.lambda.to_vec(),
                z_l: sol.z_l.to_vec(),
                z_u: sol.z_u.to_vec(),
            },
        });
    }

    fn wants_current_iterate(&self) -> bool {
        true
    }

    fn intermediate_callback(&mut self, stats: IterStats, _: &IpoptData, _: &IpoptCq) -> bool {
        if !self.check_pending() {
            return false;
        }
        if self.layout.purpose == super::Purpose::Equilibrium {
            epcsaft_props::workspace::trace_probe(
                "ipopt_iteration",
                stats.obj_value,
                stats.iter as u32,
            );
        }
        let mode = match stats.mode {
            AlgorithmMode::RegularMode => Mode::Regular,
            AlgorithmMode::RestorationPhaseMode => Mode::Restoration,
        };
        self.evidence.iterations.push(Iteration {
            mode,
            iter: stats.iter,
            obj_value: stats.obj_value,
            inf_pr: stats.inf_pr,
            inf_du: stats.inf_du,
            mu: stats.mu,
            d_norm: stats.d_norm,
            regularization_size: stats.regularization_size,
            alpha_du: stats.alpha_du,
            alpha_pr: stats.alpha_pr,
            ls_trials: stats.ls_trials,
        });
        if mode == Mode::Restoration {
            self.base = None;
            self.pending = Some(stats.iter);
            return true;
        }
        // Retain only the required fields and release the TLS borrow before user code.
        let previous = self.base.take();
        let point = with_current_user_iterate(|it| {
            if let Some(scaling) = &it.scaling {
                self.in_algorithm.clone_from(&scaling.x_in_alg);
            } else {
                self.in_algorithm.clear();
            }
            let mut point = previous.unwrap_or_default();
            point.x.clone_from(&it.x);
            point.lower.clone_from(&it.x_l_alg);
            point.z_l.clone_from(&it.z_l);
            point.z_u.clone_from(&it.z_u);
            point
        });
        self.observe(point)
    }
}

// The inner IPM sends stats but installs no thread-local iterate. Its next
// IterStart supplies [x_orig, n_c, p_c, n_d, p_d] and packed bound duals.
struct Observer(Rc<RefCell<Adapter>>);

impl DebugHook for Observer {
    fn wants_kkt_capture(&self) -> bool {
        false
    }

    fn at_checkpoint(&mut self, state: &mut dyn DebugState) -> DebugAction {
        self.checkpoint(state.checkpoint(), state.iter(), |adapter| {
            restoration_point(adapter, state)
        })
    }
}

impl Observer {
    fn checkpoint(
        &self,
        checkpoint: Checkpoint,
        iter: i32,
        read: impl FnOnce(&Adapter) -> Option<Point>,
    ) -> DebugAction {
        let mut adapter = self.0.borrow_mut();
        if !adapter.running() {
            return DebugAction::Stop;
        }
        if let Some(expected) = adapter.pending.take() {
            let point = (checkpoint == Checkpoint::IterStart && iter == expected)
                .then(|| read(&adapter))
                .flatten();
            if !adapter.observe(point) {
                return DebugAction::Stop;
            }
        }
        DebugAction::Resume
    }
}

fn restoration_point(adapter: &Adapter, state: &dyn DebugState) -> Option<Point> {
    let ctx = state.as_any()?.downcast_ref::<DebugCtx>()?;
    let (lower, upper) = ctx.var_bounds()?;
    let point = Point {
        x: state.block("x")?,
        lower,
        z_l: state.block("z_l")?,
        z_u: state.block("z_u")?,
    };
    expand_restoration(&adapter.layout, &adapter.in_algorithm, point, &upper)
}

fn expand_restoration(
    layout: &Layout,
    active: &[bool],
    packed: Point,
    upper: &[f64],
) -> Option<Point> {
    let bounds = &layout.x_bounds;
    let n = bounds.len();
    let aux = 2 * layout.g_bounds.len();
    if active.len() != n
        || active.iter().filter(|&&v| v).count() + aux != packed.x.len()
        || packed.lower.len() != packed.x.len()
        || upper.len() != packed.x.len()
        || packed.z_l.len() != packed.lower.iter().filter(|v| v.is_finite()).count()
        || packed.z_u.len() != upper.iter().filter(|v| v.is_finite()).count()
    {
        return None;
    }
    let mut result = Point {
        x: vec![0.; n],
        lower: vec![0.; n],
        z_l: vec![0.; n],
        z_u: vec![0.; n],
    };
    let mut z_l = packed.z_l.into_iter();
    let mut z_u = packed.z_u.into_iter();
    let mut j = 0;
    for (i, &(l, u)) in bounds.iter().enumerate() {
        if !active[i] {
            if l != u {
                return None;
            }
            result.x[i] = l;
            result.lower[i] = l;
            result.z_l[i] = f64::NAN;
            result.z_u[i] = f64::NAN;
            continue;
        }
        result.x[i] = packed.x[j];
        result.lower[i] = packed.lower[j];
        if packed.lower[j].is_finite() {
            result.z_l[i] = z_l.next()?;
        }
        if upper[j].is_finite() {
            result.z_u[i] = z_u.next()?;
        }
        j += 1;
    }
    Some(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nlp::Purpose;

    struct Quadratic;

    impl NlpProblem for Quadratic {
        fn layout(&self) -> Layout {
            Layout {
                purpose: Purpose::Equilibrium,
                curvature: Curvature::Exact,
                x_bounds: vec![(0., 2.); 2],
                g_bounds: vec![(0., 0.)],
                jac: vec![(0, 0), (0, 1)],
                hess: vec![(0, 0), (1, 1)],
                free_amounts: vec![],
            }
        }
        fn h(&mut self, _: &[f64], factor: f64, lambda: &[f64], out: &mut [f64]) -> Trial {
            // (x-2)^2 + (y-0.5)^2 with x^2-y = 0.
            out.copy_from_slice(&[2. * (factor + lambda[0]), 2. * factor]);
            Ok(TrialOutcome::Accept(()))
        }
        fn check_work(&mut self) -> Result<Option<Stop>, DriverDefect> {
            Ok(None)
        }
        fn f(&mut self, x: &[f64]) -> Trial<f64> {
            if !x[0].is_finite() {
                return Ok(TrialOutcome::RejectBacktrack("invalid objective".into()));
            }
            Ok(TrialOutcome::Accept(
                (x[0] - 2.).powi(2) + (x[1] - 0.5).powi(2),
            ))
        }
        fn grad_f(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
            out.copy_from_slice(&[2. * x[0] - 4., 2. * x[1] - 1.]);
            Ok(TrialOutcome::Accept(()))
        }
        fn g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
            out[0] = x[0].powi(2) - x[1];
            if !out[0].is_finite() {
                return Ok(TrialOutcome::RejectBacktrack("invalid constraint".into()));
            }
            Ok(TrialOutcome::Accept(()))
        }
        fn jac_g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
            out.copy_from_slice(&[2. * x[0], -1.]);
            Ok(TrialOutcome::Accept(()))
        }
        fn observe(&mut self, _: IterationObservation<'_>) -> Result<Option<Stop>, DriverDefect> {
            Ok(None)
        }
    }

    fn adapter() -> Adapter {
        Adapter::new(
            Rc::new(RefCell::new(Quadratic)),
            Quadratic.layout(),
            Start {
                x: vec![0.8; 2],
                warm: None,
            },
        )
    }

    #[test]
    fn final_reporting_reuses_only_bit_identical_values() {
        let mut a = adapter();
        let mut g = [0.];
        for x in [[0., 0.5], [0., 0.5], [-0., 0.5], [1., 0.5], [0., 0.5]] {
            g.fill(f64::NAN);
            assert_eq!(a.eval_f(&x, true), Some((x[0] - 2.).powi(2)));
            assert!(a.eval_g(&x, false, &mut g));
            assert_eq!(g[0], x[0] * x[0] - x[1]);
        }
        assert_eq!(a.evidence.evals, [4, 0, 4, 0, 0]);
        let bad = [f64::NAN, 0.5];
        let last = [0., 0.5];
        assert_eq!(a.eval_f(&bad, true), None);
        assert!(a.eval_g(&last, false, &mut g));
        assert_eq!(a.eval_f(&last, true), Some(4.));
        assert!(!a.eval_g(&bad, true, &mut g));
        assert_eq!(a.eval_f(&last, false), Some(4.));
        assert!(a.eval_g(&last, true, &mut g));
        assert_eq!(g, [-0.5]);
        assert_eq!(a.evidence.evals, [6, 0, 6, 0, 0]);
        assert_eq!(a.evidence.rejected.len(), 2);
    }
    #[test]
    fn hessian_reassembles_at_fixed_x() {
        let mut tnlp = adapter();
        let (mut rows, mut cols) = ([-1; 2], [-1; 2]);
        assert!(tnlp.eval_h(
            None,
            false,
            0.,
            None,
            false,
            SparsityRequest::Structure {
                irow: &mut rows,
                jcol: &mut cols
            }
        ));
        assert_eq!((rows, cols), ([0, 1], [0, 1]));
        assert_eq!(tnlp.evidence.evals, [0; 5]);
        for (factor, lambda, expected) in
            [(1., 1., [4., 2.]), (1., 3., [8., 2.]), (2., 3., [10., 4.])]
        {
            let mut values = [0.; 2];
            assert!(tnlp.eval_h(
                Some(&[1., 1.]),
                false,
                factor,
                Some(&[lambda]),
                false,
                SparsityRequest::Values {
                    values: &mut values
                }
            ));
            assert_eq!(values, expected);
        }
        assert_eq!(tnlp.evidence.evals, [0, 0, 0, 0, 3]);
    }

    #[test]
    fn warm_buffers_are_independently_requested() {
        let mut tnlp = adapter();
        tnlp.start.warm = Some(Dual {
            z_l: vec![1., 2.],
            z_u: vec![3., 4.],
            lambda: vec![-5.],
        });
        for (init_x, init_z, init_lambda) in [
            (true, false, false),
            (false, true, false),
            (false, false, true),
            (true, true, true),
        ] {
            let (mut x, mut z_l, mut z_u, mut lambda) = ([0.; 2], [0.; 2], [0.; 2], [0.]);
            assert!(tnlp.get_starting_point(StartingPoint {
                init_x,
                x: &mut x,
                init_z,
                z_l: &mut z_l,
                z_u: &mut z_u,
                init_lambda,
                lambda: &mut lambda
            }));
            assert_eq!(x, if init_x { [0.8; 2] } else { [0.; 2] });
            assert_eq!(z_l, if init_z { [1., 2.] } else { [0.; 2] });
            assert_eq!(z_u, if init_z { [3., 4.] } else { [0.; 2] });
            assert_eq!(lambda, if init_lambda { [-5.] } else { [0.] });
        }
    }

    #[test]
    fn pounce_requests_both_warm_dual_blocks_before_iteration_zero() {
        // Distinct entries above the configured push distinguish the caller's
        // seed from the initializer's floor and from a cold multiplier estimate.
        let start = Start {
            x: vec![1., 1.],
            warm: Some(Dual {
                lambda: vec![0.75],
                z_l: vec![2e-6, 3e-6],
                z_u: vec![3e-6, 2e-6],
            }),
        };
        let options = Options {
            tol: 1e-8,
            max_iter: 0,
            seconds: None,
            objective_factor: 1.,
            feasibility: false,
            free_pressure: false,
            nonreacting_multiphase: false,
            positive_liquid_restart: false,
            start_with_resto: false,
        };
        let outcome = PounceBackend
            .solve(Rc::new(RefCell::new(Quadratic)), &start, &options)
            .unwrap();
        assert_eq!(outcome.evidence.endpoint.unwrap().dual, start.warm.unwrap());
    }

    #[test]
    fn restoration_expands_fixed_columns_and_omits_auxiliary_duals() {
        let layout = Layout {
            x_bounds: vec![(f64::NEG_INFINITY, 10.), (7., 7.), (0., f64::INFINITY)],
            ..Quadratic.layout()
        };
        let point = expand_restoration(
            &layout,
            &[true, false, true],
            Point {
                x: vec![1., 2., 90., 91.],
                lower: vec![f64::NEG_INFINITY, -1e-8, 0., 0.],
                z_l: vec![3., 92., 93.],
                z_u: vec![4.],
            },
            &[10., f64::INFINITY, f64::INFINITY, f64::INFINITY],
        )
        .unwrap();
        assert_eq!(point.x, [1., 7., 2.]);
        assert_eq!(point.lower, [f64::NEG_INFINITY, 7., -1e-8]);
        assert!(point.z_l[1].is_nan() && point.z_u[1].is_nan());
        assert_eq!([point.z_l[0], point.z_l[2]], [0., 3.]);
        assert_eq!([point.z_u[0], point.z_u[2]], [4., 0.]);
    }

    fn stats(mode: AlgorithmMode) -> IterStats {
        IterStats {
            mode,
            iter: 3,
            obj_value: 0.,
            inf_pr: 0.,
            inf_du: 0.,
            mu: 0.,
            d_norm: 0.,
            regularization_size: 0.,
            alpha_du: 0.,
            alpha_pr: 0.,
            ls_trials: 0,
        }
    }

    #[test]
    fn regular_base_owns_each_snapshot_after_the_callback() {
        use pounce_rs::pounce_nlp::live_iterate::{UserIterate, UserIterateGuard};
        let mut a = adapter();
        for v in [0.5, 1.5] {
            let guard = UserIterateGuard::install(UserIterate {
                x: vec![v, 1.],
                x_l_alg: vec![-v, 0.],
                z_l: vec![2., v],
                z_u: vec![v, 3.],
                ..Default::default()
            });
            assert!(a.intermediate_callback(
                stats(AlgorithmMode::RegularMode),
                &IpoptData::default(),
                &IpoptCq::default()
            ));
            drop(guard);
            assert!(a.eval_f(&[1., 0.5], true).is_some());
            let base = a.base.as_ref().unwrap();
            assert_eq!(base.x, [v, 1.]);
            assert_eq!(base.lower, [-v, 0.]);
            assert_eq!(base.z_l, [2., v]);
            assert_eq!(base.z_u, [v, 3.]);
        }
    }

    #[test]
    fn missing_restoration_observation_never_reuses_regular_base() {
        let stats = stats(AlgorithmMode::RestorationPhaseMode);
        for missing_hook in [false, true] {
            let mut tnlp = adapter();
            tnlp.base = Some(Point {
                x: vec![1.; 2],
                lower: vec![0.; 2],
                z_l: vec![1.; 2],
                z_u: vec![0.; 2],
            });
            assert!(tnlp.intermediate_callback(stats, &IpoptData::default(), &IpoptCq::default()));
            assert!(tnlp.base.is_none());
            let driver = Rc::new(RefCell::new(tnlp));
            if !missing_hook {
                let hook = Observer(driver.clone());
                assert_eq!(
                    hook.checkpoint(Checkpoint::IterStart, 3, |_| None),
                    DebugAction::Stop
                );
            }
            let mut driver = driver.borrow_mut();
            assert_eq!(driver.eval_f(&[0.5; 2], true), None);
            assert_eq!(
                driver.defect,
                Some(Cause::MissingIterate(Mode::Restoration))
            );
            assert_eq!(driver.evidence.evals, [0; 5]);
        }
    }
}
