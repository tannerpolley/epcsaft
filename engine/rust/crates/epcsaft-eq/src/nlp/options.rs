use super::{Cause, Curvature, Layout};
use pounce_rs::IpoptApplication;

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
}

impl Options {
    pub(super) fn dual_tolerance(&self) -> Result<f64, Cause> {
        let dual = self.tol * (1.0 / self.objective_factor).max(1.);
        let positive = |v: f64| v.is_finite() && v > 0.;
        if !positive(self.tol)
            || !positive(self.objective_factor)
            || !positive(dual)
            || self.max_iter < 0
            || self.seconds.is_some_and(|s| !positive(s))
        {
            return Err(Cause::InvalidInput(
                "invalid NLP tolerance, objective factor or budget".into(),
            ));
        }
        Ok(dual)
    }

    /// Install all safeguards before the caller obtains the restoration builder.
    pub(super) fn application(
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
        let mut settings = format!(
            "print_level 0
sb yes
nlp_scaling_method none
obj_scaling_factor {}
tol {t}
acceptable_tol {t}
constr_viol_tol {t}
dual_inf_tol {dual}
acceptable_iter 0
primal_noise_floor_kappa 0
max_iter {}
mu_strategy_fallback no
presolve no
linear_solver feral
linear_system_scaling none
bound_relax_factor {relax}
",
            self.objective_factor, self.max_iter
        );
        // Pounce also imposes its absolute mu_min on the monotone path.
        // Keep it below the scaled stopping error, as in Ipopt's dynamic
        // floor min(tol, scaled_compl_inf_tol)/(barrier_tol_factor + 1).
        let mu_min = (t / 11.).min(1e-11);
        settings.push_str(&format!("mu_min {mu_min}\n"));
        if let Some(seconds) = self.seconds {
            settings.push_str(&format!("max_wall_time {seconds}\n"));
        }
        // Ipopt enables multiplier re-estimation by default for limited-memory BFGS.
        if limited {
            settings.push_str(&format!("hessian_approximation limited-memory\nlimited_memory_update_type bfgs\nrecalc_y yes\ncompl_inf_tol {t}\n"));
        } else {
            settings.push_str("hessian_approximation exact\n");
        }
        if amounts {
            settings.push_str("watchdog_shortened_iter_trigger 0\n");
        }
        if self.feasibility {
            settings.push_str("recalc_y yes\n");
        }
        if self.start_with_resto {
            settings.push_str("start_with_resto yes\n");
        }
        if warm {
            settings.push_str(
                "warm_start_init_point yes
warm_start_bound_push 1e-6
warm_start_bound_frac 1e-6
warm_start_mult_bound_push 1e-6
warm_start_slack_bound_push 1e-6
warm_start_slack_bound_frac 1e-6
mu_strategy monotone
mu_init 1e-6
",
            );
        } else if self.positive_liquid_restart {
            settings.push_str("mu_strategy adaptive\n");
        }
        let mut app = IpoptApplication::new();
        app.initialize_with_options_str(&settings)
            .map_err(|e| Cause::Initialization(e.to_string()))?;
        if amounts
            && app
                .algorithm_builder_from_options()
                .line_search
                .watchdog_shortened_iter_trigger
                != 0
        {
            return Err(Cause::Initialization(
                "amount watchdog remains enabled".into(),
            ));
        }
        Ok(app)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nlp::Purpose;
    use pounce_rs::pounce_algorithm::{
        alg_builder::{
            HessianApproxChoice, LinearSolverChoice, LinearSystemScalingChoice, MuStrategyChoice,
        },
        hess::lim_mem_quasi_newton::UpdateType,
    };

    fn options() -> Options {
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
    fn invalid_targets_and_budgets() {
        let base = options();
        for bad in [0., -1., f64::NAN, f64::INFINITY] {
            for opt in [
                Options { tol: bad, ..base },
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
    fn amount_relaxation_and_restoration_watchdog() {
        for flags in 0..16 {
            let amounts = flags & 1 != 0;
            let mut l = layout(Curvature::Exact);
            if amounts {
                l.free_amounts.push(0);
            }
            let opt = Options {
                feasibility: flags & 2 != 0,
                free_pressure: flags & 4 != 0,
                nonreacting_multiphase: flags & 8 != 0,
                ..options()
            };
            let app = opt.application(&l, false).unwrap();
            let expected = if !amounts {
                0.
            } else if opt.feasibility {
                1e-8
            } else if opt.nonreacting_multiphase {
                0.
            } else {
                1e-12
            };
            assert_eq!(
                app.options()
                    .get_numeric_value("bound_relax_factor", "")
                    .unwrap(),
                (expected, true)
            );
            let main = app.algorithm_builder_from_options();
            assert_eq!(main.recalc_y, opt.feasibility);
            assert_eq!(main.conv_check.max_iter, 0);
            assert!(!main.resto.start_with_resto);
            assert!(
                !app.options()
                    .get_numeric_value("max_wall_time", "")
                    .unwrap()
                    .1
            );
            assert_eq!(main.mu_strategy, MuStrategyChoice::Monotone);
            let provider = app.algorithm_builder_from_options();
            for b in [main, provider.clone()] {
                assert_eq!(b.line_search.watchdog_shortened_iter_trigger == 0, amounts);
            }
        }
    }

    #[test]
    fn monotone_barrier_can_reach_the_inner_tolerance() {
        let opt = Options {
            tol: 1e-11,
            ..options()
        };
        for warm in [false, true] {
            let app = opt.application(&layout(Curvature::Exact), warm).unwrap();
            let options = app.options();
            let floor = options.get_numeric_value("mu_min", "").unwrap().0;
            let factor = options
                .get_numeric_value("barrier_tol_factor", "")
                .unwrap()
                .0;
            assert!(floor > 0. && factor * floor < opt.tol);
        }
    }

    #[test]
    fn effective_solver_and_warm_start_settings() {
        for flags in 0..8 {
            let limited = flags & 1 != 0;
            let warm = flags & 2 != 0;
            let restart = flags & 4 != 0;
            let l = layout(if limited {
                Curvature::LimitedMemory
            } else {
                Curvature::Exact
            });
            let opt = Options {
                max_iter: 71,
                seconds: Some(2.5),
                objective_factor: if limited { 1. } else { 0.25 },
                positive_liquid_restart: restart,
                start_with_resto: true,
                ..options()
            };
            let app = opt.application(&l, warm).unwrap();
            let b = app.algorithm_builder_from_options();
            let opts = app.options();
            for (name, expected) in [
                ("mu_strategy_fallback", "no"),
                ("presolve", "no"),
                ("nlp_scaling_method", "none"),
                ("sb", "yes"),
            ] {
                assert_eq!(
                    opts.get_string_value(name, "").unwrap(),
                    (expected.into(), true)
                );
            }
            assert_eq!(
                opts.get_integer_value("print_level", "").unwrap(),
                (0, true)
            );
            assert_eq!(
                opts.get_numeric_value("obj_scaling_factor", "").unwrap(),
                (opt.objective_factor, true)
            );
            assert_eq!(b.linear_solver, LinearSolverChoice::Feral);
            assert_eq!(b.linear_system_scaling, LinearSystemScalingChoice::None);
            assert!(b.resto.start_with_resto);
            let c = &b.conv_check;
            assert_eq!([c.tol, c.acceptable_tol, c.constr_viol_tol], [opt.tol; 3]);
            assert_eq!(c.dual_inf_tol, if limited { 1e-8 } else { 4e-8 });
            assert_eq!(
                (c.acceptable_iter, c.max_iter, c.max_wall_time),
                (0, 71, 2.5)
            );
            if limited {
                assert!(b.recalc_y);
                assert_eq!(b.hessian_approximation, HessianApproxChoice::LimitedMemory);
                assert_eq!(b.limited_memory_update_type, UpdateType::Bfgs);
                assert_eq!(c.compl_inf_tol, opt.tol);
            } else {
                assert_eq!(b.hessian_approximation, HessianApproxChoice::Exact);
                assert_eq!(c.compl_inf_tol, 1e-4);
            }
            assert_eq!(
                b.mu_strategy,
                if !warm && (limited || restart) {
                    MuStrategyChoice::Adaptive
                } else {
                    MuStrategyChoice::Monotone
                }
            );
            assert_eq!(b.warm_start_init_point, warm);
            if warm {
                let w = b.warm;
                assert_eq!(
                    [
                        w.bound_push,
                        w.bound_frac,
                        w.mult_bound_push,
                        w.slack_bound_push,
                        w.slack_bound_frac,
                        b.mu.mu_init
                    ],
                    [1e-6; 6]
                );
            }
        }
    }
}
