use super::{Cause, Curvature, Layout};
use pounce_feral::FeralConfig;
use pounce_rs::pounce_algorithm::{
    alg_builder::{
        AlgorithmBuilder, HessianApproxChoice, LinearSolverChoice, LinearSystemScalingChoice,
        MuStrategyChoice,
    },
    hess::lim_mem_quasi_newton::UpdateType,
};

#[derive(Debug, Clone, PartialEq)]
pub struct Options {
    pub tol: f64,
    pub max_iter: i32,
    pub seconds: Option<f64>,
    pub objective_factor: f64,
    pub feasibility: bool,
    pub free_pressure: bool,
    pub nonreacting_multiphase: bool,
    pub positive_liquid_restart: bool,
    pub start_with_resto: bool,
    pub bound_push: Option<f64>,
}

impl Options {
    pub(super) fn dual_tolerance(&self) -> Result<f64, Cause> {
        let dual = self.tol * (1.0 / self.objective_factor).max(1.);
        let positive = |v: f64| v.is_finite() && v > 0.;
        if !positive(self.tol)
            || !positive(self.objective_factor)
            || !positive(dual)
            || self.bound_push.is_some_and(|k| !positive(k))
            || self.max_iter < 0
            || self.seconds.is_some_and(|s| !positive(s))
        {
            return Err(Cause::InvalidInput(
                "invalid NLP tolerance, bound push, objective factor or budget".into(),
            ));
        }
        Ok(dual)
    }

    /// Pounce 0.20's effective options for the main and restoration IPMs.
    pub(super) fn setup(&self, layout: &Layout, warm: bool) -> Result<Setup, Cause> {
        let dual = self.dual_tolerance()?;
        let limited = layout.curvature == Curvature::LimitedMemory;
        let amounts = !layout.free_amounts.is_empty();
        let mut b = AlgorithmBuilder::new();
        // Pounce's counters and restoration summary belong to this solve alone.
        b.quality_escalation_counter = Some(Default::default());
        b.set_kkt_blocks_cell(Default::default());
        b.set_kkt_schur_summary_sink(Default::default());
        b.linear_solver = LinearSolverChoice::Feral;
        // The unscaled-pivot branch also applies to free pressure.
        b.linear_system_scaling = LinearSystemScalingChoice::None;
        b.recalc_y = limited || self.feasibility;
        b.resto.start_with_resto = self.start_with_resto;
        b.mu_strategy = if !warm && (limited || self.positive_liquid_restart) {
            MuStrategyChoice::Adaptive
        } else {
            MuStrategyChoice::Monotone
        };
        // Keep the monotone barrier floor below the scaled stopping error.
        b.mu.mu_min = (self.tol / 11.).min(1e-11);
        if b.mu.mu_min == 0. {
            return Err(Cause::Initialization("mu_min must be positive".into()));
        }
        let c = &mut b.conv_check;
        c.tol = self.tol;
        c.constr_viol_tol = self.tol;
        c.acceptable_tol = self.tol;
        c.acceptable_iter = 0;
        c.max_iter = self.max_iter;
        c.primal_noise_floor_kappa = 0.;
        // algorithm_builder_from_options keeps the scale floor only when
        // dual_inf_tol equals its registered default.
        if dual != c.dual_inf_tol {
            c.dual_inf_scale_kappa = 0.;
        }
        c.dual_inf_tol = dual;
        if let Some(seconds) = self.seconds {
            c.max_wall_time = seconds;
        }
        let mut feral = FeralConfig::from_env();
        feral.parallel = Some(false);
        if limited {
            b.hessian_approximation = HessianApproxChoice::LimitedMemory;
            b.limited_memory_update_type = UpdateType::Bfgs;
            c.compl_inf_tol = self.tol;
            // IPM already refines the unreduced system in limited-memory mode.
            if std::env::var_os("POUNCE_FERAL_REFINE").is_none() {
                feral.refine = false;
            }
        }
        if warm {
            b.warm_start_init_point = true;
            b.warm.bound_push = self.bound_push.unwrap_or(1e-6);
            b.warm.bound_frac = 1e-6;
            b.warm.mult_bound_push = 1e-6;
            b.warm.slack_bound_push = 1e-6;
            b.warm.slack_bound_frac = 1e-6;
            b.mu.mu_init = 1e-6;
        } else if let Some(k) = self.bound_push {
            b.init.bound_push = k;
        }
        if amounts {
            b.line_search.watchdog_shortened_iter_trigger = 0;
        }
        let relax = match (amounts, self.feasibility, self.nonreacting_multiphase) {
            (true, true, _) => 1e-8,
            (true, false, false) => 1e-12,
            _ => 0.,
        };
        Ok(Setup {
            builder: b,
            feral,
            relax,
            objective_factor: self.objective_factor,
        })
    }
}

pub(super) struct Setup {
    pub builder: AlgorithmBuilder,
    pub feral: FeralConfig,
    pub relax: f64,
    pub objective_factor: f64,
}

#[cfg(test)]
pub(super) mod tests {
    use super::*;
    use crate::nlp::{Purpose, pounce};
    use pounce_rs::{IpoptApplication, pounce_algorithm::application::feral_config_from_options};

    // Independent reference for the registry semantics replaced in production.
    impl Options {
        pub(in crate::nlp) fn application(
            &self,
            layout: &Layout,
            warm: bool,
        ) -> Result<IpoptApplication, Cause> {
            let dual = self.dual_tolerance()?;
            let limited = layout.curvature == Curvature::LimitedMemory;
            let amounts = !layout.free_amounts.is_empty();
            // FERAL follows the unscaled-pivot branch, including for free pressure.
            let relax = match (amounts, self.feasibility, self.nonreacting_multiphase) {
                (true, true, _) => 1e-8,
                (true, false, false) => 1e-12,
                _ => 0.,
            };
            let t = self.tol;
            let mut app = IpoptApplication::new();
            let opts = app.options_mut();
            // Match initialize_with_options_str's clobber and print policy while
            // avoiding a text round trip and a second registry lookup per option.
            let installed =
                |result: Result<bool, pounce_rs::pounce_common::exception::SolverException>| {
                    match result {
                        Ok(true) => Ok(()),
                        Ok(false) => Err(Cause::Initialization("solver option rejected".into())),
                        Err(e) => Err(Cause::Initialization(e.to_string())),
                    }
                };
            for (name, value) in [
                ("print_level", 0),
                ("acceptable_iter", 0),
                ("max_iter", self.max_iter),
            ] {
                installed(opts.set_integer_value(name, value, true, false))?;
            }
            if amounts {
                installed(opts.set_integer_value(
                    "watchdog_shortened_iter_trigger",
                    0,
                    true,
                    false,
                ))?;
            }
            // Keep the monotone barrier floor below the scaled stopping error.
            for (name, value) in [
                ("obj_scaling_factor", self.objective_factor),
                ("tol", t),
                ("acceptable_tol", t),
                ("constr_viol_tol", t),
                ("dual_inf_tol", dual),
                ("primal_noise_floor_kappa", 0.),
                ("bound_relax_factor", relax),
                ("mu_min", (t / 11.).min(1e-11)),
            ] {
                installed(opts.set_numeric_value(name, value, true, false))?;
            }
            if let Some(seconds) = self.seconds {
                installed(opts.set_numeric_value("max_wall_time", seconds, true, false))?;
            }
            for (name, value) in [
                ("sb", "yes"),
                ("nlp_scaling_method", "none"),
                ("mu_strategy_fallback", "no"),
                ("presolve", "no"),
                ("linear_solver", "feral"),
                ("linear_system_scaling", "none"),
                (
                    "hessian_approximation",
                    if limited { "limited-memory" } else { "exact" },
                ),
            ] {
                installed(opts.set_string_value(name, value, true, false))?;
            }
            if limited {
                installed(opts.set_string_value(
                    "limited_memory_update_type",
                    "bfgs",
                    true,
                    false,
                ))?;
                installed(opts.set_numeric_value("compl_inf_tol", t, true, false))?;
            }
            if limited || self.feasibility {
                installed(opts.set_string_value("recalc_y", "yes", true, false))?;
            }
            if self.start_with_resto {
                installed(opts.set_string_value("start_with_resto", "yes", true, false))?;
            }
            if warm {
                installed(opts.set_string_value("warm_start_init_point", "yes", true, false))?;
                installed(opts.set_string_value("mu_strategy", "monotone", true, false))?;
                for name in [
                    "warm_start_bound_push",
                    "warm_start_bound_frac",
                    "warm_start_mult_bound_push",
                    "warm_start_slack_bound_push",
                    "warm_start_slack_bound_frac",
                    "mu_init",
                ] {
                    installed(opts.set_numeric_value(name, 1e-6, true, false))?;
                }
            } else if self.positive_liquid_restart {
                installed(opts.set_string_value("mu_strategy", "adaptive", true, false))?;
            }
            if let Some(k) = self.bound_push {
                let name = if warm {
                    "warm_start_bound_push"
                } else {
                    "bound_push"
                };
                installed(opts.set_numeric_value(name, k, true, false))?;
            }
            app.initialize()
                .map_err(|e| Cause::Initialization(e.to_string()))?;
            Ok(app)
        }
    }

    pub(in crate::nlp) fn options() -> Options {
        Options {
            tol: 1e-8,
            max_iter: 0,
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
    fn layout(curvature: Curvature) -> Layout {
        Layout {
            purpose: Purpose::Estimation,
            curvature,
            x_bounds: vec![(0., 10.)],
            g_bounds: vec![],
            jac: vec![],
            hess: vec![],
            free_amounts: vec![],
        }
    }

    #[test]
    #[ignore = "manual setup microbenchmark"]
    fn measure_solver_setup() {
        let layout = layout(Curvature::Exact);
        let opts = options();
        let start = std::time::Instant::now();
        for _ in 0..200 {
            std::hint::black_box(opts.setup(&layout, false).unwrap());
        }
        eprintln!("typed setup and drop: {:?}/solve", start.elapsed() / 200);
    }

    #[test]
    fn invalid_targets_and_budgets() {
        let base = options();
        for bad in [0., -1., f64::NAN, f64::INFINITY] {
            for opt in [
                Options { tol: bad, ..base },
                Options {
                    bound_push: Some(bad),
                    ..base
                },
                Options {
                    objective_factor: bad,
                    ..base
                },
                Options {
                    seconds: Some(bad),
                    ..base
                },
            ] {
                assert!(matches!(opt.dual_tolerance(), Err(Cause::InvalidInput(_))));
            }
        }
        assert!(
            Options {
                max_iter: -1,
                ..base
            }
            .dual_tolerance()
            .is_err()
        );
        assert!(
            Options {
                tol: f64::MAX,
                objective_factor: 0.5,
                ..base
            }
            .dual_tolerance()
            .is_err()
        );
    }

    #[test]
    fn underflowed_barrier_floor_is_rejected_like_the_registry() {
        let o = Options {
            tol: f64::from_bits(1),
            ..options()
        };
        let l = layout(Curvature::Exact);
        assert!(matches!(
            o.application(&l, false),
            Err(Cause::Initialization(_))
        ));
        assert!(matches!(o.setup(&l, false), Err(Cause::Initialization(_))));
    }

    #[test]
    fn monotone_barrier_can_reach_the_inner_tolerance() {
        let opt = Options {
            tol: 1e-11,
            ..options()
        };
        for warm in [false, true] {
            let mu = opt
                .setup(&layout(Curvature::Exact), warm)
                .unwrap()
                .builder
                .mu;
            assert!(mu.mu_min > 0. && mu.barrier_tol_factor * mu.mu_min < opt.tol);
        }
    }

    #[test]
    fn typed_setup_matches_application_for_every_option_combination() {
        for flags in 0..1024 {
            let limited = flags & 1 != 0;
            let warm = flags & 2 != 0;
            let mut l = layout(if limited {
                Curvature::LimitedMemory
            } else {
                Curvature::Exact
            });
            if flags & 4 != 0 {
                l.free_amounts.push(0);
            }
            let opt = Options {
                // Include the registered dual tolerance and both barrier floor branches.
                tol: if flags == 1 {
                    1.
                } else if warm {
                    1e-8
                } else {
                    1e-11
                },
                max_iter: 71,
                seconds: (flags & 8 != 0).then_some(2.5),
                objective_factor: if limited { 1. } else { 0.25 },
                feasibility: flags & 16 != 0,
                free_pressure: flags & 32 != 0,
                nonreacting_multiphase: flags & 64 != 0,
                positive_liquid_restart: flags & 128 != 0,
                start_with_resto: flags & 256 != 0,
                bound_push: (flags & 512 != 0).then_some(5e-9),
            };
            let app = opt.application(&l, warm).unwrap();
            let b = app.algorithm_builder_from_options();
            let mut feral = feral_config_from_options(app.options());
            feral.parallel = Some(false);
            let setup = opt.setup(&l, warm).unwrap();
            // Both upstream structs derive Debug but lack PartialEq. Compare the
            // complete derived representations, including all nested defaults.
            assert_eq!(
                format!("{:?}", setup.builder),
                format!("{b:?}"),
                "flags {flags}"
            );
            assert_eq!(
                format!("{:?}", setup.feral),
                format!("{feral:?}"),
                "flags {flags}"
            );
            let numeric = |name| app.options().get_numeric_value(name, "").unwrap().0;
            assert_eq!(setup.relax, numeric("bound_relax_factor"));
            assert_eq!(setup.objective_factor, numeric("obj_scaling_factor"));
            assert_eq!(
                setup.builder.line_search.watchdog_shortened_iter_trigger == 0,
                !l.free_amounts.is_empty()
            );
            let alg = pounce::tests::configured_algorithm(setup);
            assert_eq!(alg.max_iter, b.conv_check.max_iter);
            assert_eq!(alg.kappa_sigma, b.kappa_sigma);
            assert_eq!(alg.ftb_centrality_floor, b.ftb_centrality_floor);
            assert_eq!(
                alg.slack_based_scaling,
                b.linear_system_scaling == LinearSystemScalingChoice::SlackBased
            );
            assert_eq!(alg.recalc_y, b.recalc_y);
            assert_eq!(alg.recalc_y_feas_tol, b.recalc_y_feas_tol);
            assert_eq!(alg.start_with_resto, b.resto.start_with_resto);
            assert_eq!(alg.tiny_step_tol, b.tiny_step_tol);
            assert_eq!(alg.tiny_step_y_tol, b.tiny_step_y_tol);
            assert_eq!(alg.diverging_iterates_tol, b.diverging_iterates_tol);
            assert_eq!(alg.dual_diverging_streak, b.dual_diverging_streak as usize);
            assert_eq!(
                alg.dual_divergence_retry_step_tol,
                b.dual_divergence_retry_step_tol
            );
            assert_eq!(
                alg.dual_divergence_retry_du_floor,
                b.dual_divergence_retry_du_floor
            );
            assert_eq!(
                alg.tiny_stall.max_iters,
                b.tiny_step_dual_stall_iters as usize
            );
            assert_eq!(
                alg.resto_decline_deferrals,
                b.resto_decline_deferrals as usize
            );
            assert_eq!(
                alg.resto_decline_progress_ratio,
                b.resto_decline_progress_ratio
            );
            assert_eq!(alg.neg_curv_escapes, b.neg_curv_escapes as usize);
            assert_eq!(
                alg.lbfgs_ls_failure_restarts,
                b.limited_memory_ls_failure_restarts as usize
            );
            assert_eq!(alg.kkt_fidelity_tol, b.kkt_fidelity_tol);
            assert_eq!(
                alg.live_iterate_fixed_var_duals,
                app.reports_fixed_var_duals()
            );
            assert_eq!(
                alg.print_iter_output,
                app.options()
                    .get_integer_value("print_level", "")
                    .unwrap()
                    .0
                    >= 1
            );
            assert!(
                alg.debug_hook().is_some() && alg.restoration.is_some() && alg.search_dir.is_some()
            );
            let data = alg.data.borrow();
            assert_eq!(data.tol, b.conv_check.tol);
            let deadline = data.deadline.as_ref().unwrap();
            assert_eq!(deadline.max_wall(), b.conv_check.max_wall_time);
            assert_eq!(deadline.max_cpu(), b.conv_check.max_cpu_time);
            let cq = alg.cq.borrow();
            assert_eq!(cq.kappa_d, b.kappa_d);
            assert_eq!(cq.s_max, b.s_max);
            assert_eq!(cq.obj_scaling_factor(), numeric("obj_scaling_factor"));
        }
    }

    #[test]
    fn interleaved_solves_keep_restoration_and_work_local() {
        use crate::nlp::*;
        use std::{cell::RefCell, rc::Rc};

        // Minimize x² + y² subject to x + y = 1, x,y >= 0.
        struct Balance(Curvature);
        impl NlpProblem for Balance {
            fn layout(&self) -> Layout {
                Layout {
                    purpose: Purpose::Estimation,
                    curvature: self.0,
                    x_bounds: vec![(0., f64::INFINITY); 2],
                    g_bounds: vec![(1., 1.)],
                    jac: vec![(0, 0), (0, 1)],
                    hess: if self.0 == Curvature::Exact {
                        vec![(0, 0), (1, 1)]
                    } else {
                        vec![]
                    },
                    free_amounts: vec![0, 1],
                }
            }
            fn f(&mut self, x: &[f64]) -> Trial<f64> {
                Ok(TrialOutcome::Accept(x[0] * x[0] + x[1] * x[1]))
            }
            fn grad_f(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
                out.copy_from_slice(&[2. * x[0], 2. * x[1]]);
                Ok(TrialOutcome::Accept(()))
            }
            fn g(&mut self, x: &[f64], out: &mut [f64]) -> Trial {
                out[0] = x[0] + x[1];
                Ok(TrialOutcome::Accept(()))
            }
            fn jac_g(&mut self, _: &[f64], out: &mut [f64]) -> Trial {
                out.fill(1.);
                Ok(TrialOutcome::Accept(()))
            }
            fn h(&mut self, _: &[f64], factor: f64, _: &[f64], out: &mut [f64]) -> Trial {
                out.fill(2. * factor);
                Ok(TrialOutcome::Accept(()))
            }
            fn check_work(&mut self) -> Result<Option<Stop>, DriverDefect> {
                Ok(None)
            }
            fn observe(
                &mut self,
                _: IterationObservation<'_>,
            ) -> Result<Option<Stop>, DriverDefect> {
                Ok(None)
            }
        }
        let run = |mode, warm, opts: &Options| {
            PounceBackend
                .solve(
                    Rc::new(RefCell::new(Balance(mode))),
                    &Start {
                        x: vec![0.9, 0.9],
                        warm,
                    },
                    opts,
                )
                .unwrap()
        };
        let cold = Options {
            max_iter: 100,
            feasibility: true,
            start_with_resto: true,
            ..options()
        };
        let first = run(Curvature::Exact, None, &cold);
        assert_eq!(first.status, Status::SolveSucceeded);
        assert!(
            first
                .evidence
                .iterations
                .iter()
                .any(|i| i.mode == Mode::Restoration)
        );
        assert!(first.evidence.evals[4] > 0);
        let dual = first.evidence.endpoint.as_ref().unwrap().dual.clone();
        let timed = Options {
            seconds: Some(10.),
            start_with_resto: false,
            ..cold
        };
        let warm = run(Curvature::LimitedMemory, Some(dual), &timed);
        assert_eq!(warm.status, Status::SolveSucceeded);
        assert_eq!(warm.evidence.evals[4], 0);
        let failed = run(Curvature::Exact, None, &options());
        assert_eq!(failed.status, Status::MaximumIterationsExceeded);
        assert_eq!(run(Curvature::Exact, None, &cold), first);
    }
}
