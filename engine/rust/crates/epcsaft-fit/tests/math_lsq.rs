use epcsaft_fit::{
    bounds::BoxChart,
    covariance::inverse_information,
    linear::Matrix,
    lm::{
        Evaluation, EvaluationError, GaussianPrior, LeastSquaresProblem, LmControls, Objective,
        RowLoss, Termination, solve, solve_with_clock,
    },
    loss::Loss,
    spectral::SpectralControls,
};
use std::time::Duration;

fn matrix(rows: usize, cols: usize, values: &[f64]) -> Matrix {
    Matrix::new(rows, cols, values.to_vec()).unwrap()
}
fn unbounded(n: usize) -> BoxChart {
    BoxChart::new(vec![f64::NEG_INFINITY; n], vec![f64::INFINITY; n], 1e-4).unwrap()
}
fn quadratic(bounds: &BoxChart) -> Objective<'_> {
    Objective {
        bounds,
        rows: &[],
        priors: &[],
    }
}
struct Problem<F>(F);
impl<F: FnMut(&[f64]) -> Result<Evaluation, EvaluationError>> LeastSquaresProblem for Problem<F> {
    fn evaluate(&mut self, x: &[f64]) -> Result<Evaluation, EvaluationError> {
        (self.0)(x)
    }
}

#[test]
fn loss_derivatives_on_smooth_intervals_and_one_sided_limits() {
    // Fourth-order centered derivatives of value and score. At s=0 and
    // the Huber kink use fourth-order stencils within each admissible branch.
    let mut worst = 0.0_f64;
    for loss in [
        Loss::None,
        Loss::Huber(2.),
        Loss::SoftLOne(2.),
        Loss::Cauchy(2.),
        Loss::Arctan(2.),
    ] {
        for s in [
            0., 1e-20, 1e-8, 0.01, 0.5, 1., 3.9, 4., 4.1, 10., 100., 1000., 1e4_f64,
        ] {
            let rho = loss.evaluate(s).unwrap();
            let h = 0.0005 * s.max(1.);
            let derivative = |score: bool| {
                let f = |offset: f64| {
                    let r = loss.evaluate(s + h * offset).unwrap();
                    if score { r.first } else { r.value }
                };
                if s < 2. * h || (loss == Loss::Huber(2.) && s == 4.) {
                    let direction = if s == 4. { -1. } else { 1. };
                    (-25. * f(0.) + 48. * f(direction) - 36. * f(2. * direction)
                        + 16. * f(3. * direction)
                        - 3. * f(4. * direction))
                        / (12. * h * direction)
                } else {
                    (f(-2.) - 8. * f(-1.) + 8. * f(1.) - f(2.)) / (12. * h)
                }
            };
            for (actual, expected) in [
                (rho.first, derivative(false)),
                (rho.second, derivative(true)),
            ] {
                let error = (actual - expected).abs();
                worst = worst.max(error);
                assert!(error <= 1e-9, "{loss:?}, s={s}, {actual} vs {expected}");
            }
            assert!((rho.curvature - (rho.first + 2. * s * rho.second)).abs() < 1e-12);
            if s == 1e-20 {
                assert_eq!(rho.value, s)
            }
        }
    }
    let above = Loss::Huber(2.).evaluate(4_f64.next_up()).unwrap();
    assert_eq!(above.curvature, 0.);
    assert!((above.second + 0.125).abs() < 1e-12);
    assert_eq!(Loss::Huber(2.).evaluate(4.).unwrap().second, 0.);
    eprintln!("max loss derivative error {worst:e}");
}

#[test]
fn rosenbrock_rejects_then_converges() {
    let mut problem = Problem(|x: &[f64]| {
        Ok(Evaluation {
            residuals: vec![10. * (x[1] - x[0] * x[0]), 1. - x[0]],
            jacobian: matrix(2, 2, &[-20. * x[0], 10., -1., 0.]),
        })
    });
    let result = solve(
        &mut problem,
        &[-1.2, 1.],
        &quadratic(&unbounded(2)),
        LmControls::ceres(200),
    )
    .unwrap();
    eprintln!(
        "Rosenbrock {:?}, f={:e}, g={:e}, steps={}",
        result.x,
        result.cost,
        result.projected_gradient,
        result.iterations.len()
    );
    assert_eq!(result.termination, Termination::Settled);
    assert!(result.x.iter().all(|v| (v - 1.).abs() < 1e-8));
    assert!(result.cost < 1e-18);
    assert!(result.iterations.iter().any(|i| !i.accepted));
    assert!(result.iterations.windows(2).all(|w| w[1].cost <= w[0].cost));
}

#[test]
fn powell_singular_stationary_solution() {
    let mut problem = Problem(|x: &[f64]| {
        let (a, b) = (x[1] - 2. * x[2], x[0] - x[3]);
        let (p, q) = (5_f64.sqrt(), 10_f64.sqrt());
        Ok(Evaluation {
            residuals: vec![x[0] + 10. * x[1], p * (x[2] - x[3]), a * a, q * b * b],
            jacobian: matrix(
                4,
                4,
                &[
                    1.,
                    10.,
                    0.,
                    0.,
                    0.,
                    0.,
                    p,
                    -p,
                    0.,
                    2. * a,
                    -4. * a,
                    0.,
                    2. * q * b,
                    0.,
                    0.,
                    -2. * q * b,
                ],
            ),
        })
    });
    let result = solve(
        &mut problem,
        &[3., -1., 0., 1.],
        &quadratic(&unbounded(4)),
        LmControls::ceres(200),
    )
    .unwrap();
    eprintln!(
        "Powell {:?}, f={:e}, g={:e}, steps={}",
        result.x,
        result.cost,
        result.projected_gradient,
        result.iterations.len()
    );
    assert_eq!(result.termination, Termination::Settled);
    // In the two singular directions the gradient vanishes cubically.
    assert!(result.projected_gradient <= 1e-12);
    assert!(result.x.iter().all(|v| v.abs() < 1e-4));
}

#[test]
fn first_face_shortens_all_free_components_and_near_faces_only_clamp() {
    let bounds = BoxChart::new(vec![0.; 3], vec![1., 5., 3.], 1e-4).unwrap();
    assert_eq!(
        bounds.plus(&[0.25, 1., 0.], &[3., 4., -3.]).unwrap(),
        [1., 2., 0.]
    );
    assert_eq!(
        bounds.plus(&[1. - 1e-5, 2., 1.], &[2., -4., 2.]).unwrap(),
        [1., 0., 2.]
    );
    let mut problem = Problem(|x: &[f64]| {
        Ok(Evaluation {
            residuals: vec![x[0] - 2., x[1] - 3., x[2] + 1.],
            jacobian: Matrix::identity(3),
        })
    });
    let r = solve(
        &mut problem,
        &[0.5, 0., 1.],
        &quadratic(&bounds),
        LmControls::ceres(100),
    )
    .unwrap();
    assert_eq!(r.termination, Termination::Settled);
    assert_eq!((r.x[0], r.x[2]), (1., 0.));
    assert!((r.x[1] - 3.).abs() < 1e-7);
    assert!(r.iterations.last().unwrap().round >= 3);
}

#[test]
fn initial_outward_gradient_releases_only_after_free_subproblem_settles() {
    let bounds = BoxChart::new(vec![0., -10., 7.], vec![5., 10., 7.], 1e-4).unwrap();
    let mut points = Vec::new();
    let mut problem = Problem(|x: &[f64]| {
        points.push(x.to_vec());
        Ok(Evaluation {
            residuals: vec![x[0] - x[1] + 1., x[1] - 3., x[2]],
            jacobian: matrix(3, 3, &[1., -1., 0., 0., 1., 0., 0., 0., 1.]),
        })
    });
    let result = solve(
        &mut problem,
        &[0., 0., 7.],
        &quadratic(&bounds),
        LmControls::ceres(100),
    )
    .unwrap();
    assert_eq!(result.termination, Termination::Settled);
    let released = points.iter().position(|p| p[0] > 0.).unwrap();
    assert!(released > 2);
    assert!((points[released - 1][1] - 2.).abs() < 1e-6);
    assert!(points.iter().all(|p| p[2] == 7.));
    assert!((result.x[0] - 2.).abs() < 1e-6 && (result.x[1] - 3.).abs() < 1e-6);
    assert_eq!(points.last().unwrap(), &result.x);
}

#[test]
fn all_pinned_is_exact_and_does_not_consume_iterations() {
    let b = BoxChart::new(vec![0., -1.], vec![2., 1.], 1e-4).unwrap();
    let mut problem = Problem(|x: &[f64]| {
        Ok(Evaluation {
            residuals: vec![x[0] + 2., x[1] - 2.],
            jacobian: Matrix::identity(2),
        })
    });
    let result = solve(
        &mut problem,
        &[0., 1.],
        &quadratic(&b),
        LmControls::ceres(1),
    )
    .unwrap();
    assert_eq!(result.termination, Termination::AllPinned);
    assert!(result.iterations.is_empty());
    assert_eq!(result.projected_gradient, 0.);
}

#[test]
fn robust_multiplicity_and_gaussian_prior_are_separate() {
    let mut problem = Problem(|x: &[f64]| {
        Ok(Evaluation {
            residuals: vec![x[0] - 2., x[0] - 102.],
            jacobian: matrix(2, 1, &[1., 1.]),
        })
    });
    let prior = GaussianPrior::new(&Matrix::identity(1), &[1.], &matrix(1, 1, &[0.25])).unwrap();
    let bounds = unbounded(1);
    for loss in [
        Loss::None,
        Loss::Huber(1.),
        Loss::Cauchy(1.),
        Loss::SoftLOne(1.),
        Loss::Arctan(1.),
    ] {
        let rows = [
            RowLoss {
                loss,
                multiplicity: 8.,
            },
            RowLoss {
                loss,
                multiplicity: 1.,
            },
        ];
        let objective = Objective {
            bounds: &bounds,
            rows: &rows,
            priors: std::slice::from_ref(&prior),
        };
        let result = solve(&mut problem, &[2.], &objective, LmControls::ceres(100)).unwrap();
        let x = result.x[0];
        eprintln!(
            "{loss:?}: x={x}, g={:e}, steps={}",
            result.projected_gradient,
            result.iterations.len()
        );
        assert_eq!(result.termination, Termination::Settled);
        // Independent scalar stationarity, using signed residuals in base units.
        let score = |r: f64| match loss {
            Loss::None => r,
            Loss::Huber(_) => r.clamp(-1., 1.),
            Loss::SoftLOne(_) => r / r.hypot(1.),
            Loss::Cauchy(_) => r / (1. + r * r),
            Loss::Arctan(_) => r / (1. + r.powi(4)),
        };
        let g = 8. * score(x - 2.) + score(x - 102.) + 4. * (x - 1.);
        assert!((g - result.gradient[0]).abs() < 1e-12);
        assert!(g.abs() < 1e-5);
        if loss == Loss::None {
            assert!((x - 122. / 13.).abs() < 1e-6)
        } else {
            assert!(x > 1. && x < 2.)
        }
    }
}

#[test]
fn correlated_affine_prior_whitens_contrasts() {
    let prior = GaussianPrior::new(
        &matrix(2, 2, &[1., -1., 1., 1.]),
        &[1., 5.],
        &matrix(2, 2, &[4., 2., 2., 2.]),
    )
    .unwrap();
    assert_eq!(prior.jacobian(), &matrix(2, 2, &[0.5, -0.5, 0.5, 1.5]));
    let mut problem = Problem(|_: &[f64]| {
        Ok(Evaluation {
            residuals: vec![],
            jacobian: Matrix::zeros(0, 2),
        })
    });
    let b = unbounded(2);
    let r = solve(
        &mut problem,
        &[0., 0.],
        &Objective {
            bounds: &b,
            rows: &[],
            priors: &[prior],
        },
        LmControls::ceres(100),
    )
    .unwrap();
    assert_eq!(r.termination, Termination::Settled);
    assert!((r.x[0] - 3.).abs() < 1e-9 && (r.x[1] - 2.).abs() < 1e-9);
}

#[test]
fn rejected_domain_trials_shrink_radius_and_restore_accepted_state() {
    let mut visited = Vec::new();
    let mut problem = Problem(|x: &[f64]| {
        visited.push(x[0]);
        if x[0] > 0. {
            return Err(EvaluationError::Rejected("domain".into()));
        }
        Ok(Evaluation {
            residuals: vec![x[0] - 1.],
            jacobian: Matrix::identity(1),
        })
    });
    let r = solve(
        &mut problem,
        &[0.],
        &quadratic(&unbounded(1)),
        LmControls::ceres(3),
    )
    .unwrap();
    assert_eq!(r.termination, Termination::IterationLimit);
    assert_eq!(
        r.iterations.iter().map(|i| i.radius).collect::<Vec<_>>(),
        [1e4, 5e3, 1250.]
    );
    assert_eq!(r.failures.len(), 3);
    assert_eq!(r.evaluations, 5);
    assert_eq!(visited.last(), Some(&0.));
    assert_eq!(r.x, [0.]);
    assert_eq!(r.cost, 0.5);
}

#[test]
fn time_budget_and_fatal_trial_are_distinct() {
    let mut problem = Problem(|x: &[f64]| {
        if x[0] > 0. {
            Err(EvaluationError::Failure("callback".into()))
        } else {
            Ok(Evaluation {
                residuals: vec![x[0] - 1.],
                jacobian: Matrix::identity(1),
            })
        }
    });
    let bounds = unbounded(1);
    let objective = quadratic(&bounds);
    let c = LmControls {
        time_limit: Some(Duration::from_secs(2)),
        ..LmControls::ceres(20)
    };
    let r = solve_with_clock(&mut problem, &[0.], &objective, c, || {
        Duration::from_secs(2)
    })
    .unwrap();
    assert_eq!(r.termination, Termination::TimeLimit);
    assert!(r.iterations.is_empty());
    let r = solve(&mut problem, &[0.], &objective, c).unwrap();
    assert_eq!(r.termination, Termination::Failure);
    assert_eq!(r.failures, [EvaluationError::Failure("callback".into())]);
    assert_eq!(r.x, [0.]);
}

#[test]
fn prior_refinement_resolves_cost_roundoff_using_projected_gradient() {
    // The entire unit prior penalty is below one ulp of the constant cost.
    let mut problem = Problem(|_: &[f64]| {
        Ok(Evaluation {
            residuals: vec![1e9],
            jacobian: Matrix::zeros(1, 1),
        })
    });
    let prior = GaussianPrior::new(&Matrix::identity(1), &[1.], &Matrix::identity(1)).unwrap();
    let bounds = unbounded(1);
    let r = solve(
        &mut problem,
        &[0.],
        &Objective {
            bounds: &bounds,
            rows: &[],
            priors: &[prior],
        },
        LmControls::ceres(10),
    )
    .unwrap();
    assert_eq!(r.termination, Termination::Settled);
    assert_eq!(r.initial_cost, r.cost);
    assert_eq!(r.x, [1.]);
    assert_eq!(r.projected_gradient, 0.);
    assert!(r.iterations.last().unwrap().accepted);
}

#[test]
fn exact_linear_model_expands_radius_on_acceptance() {
    let mut problem = Problem(|x: &[f64]| {
        Ok(Evaluation {
            residuals: vec![x[0] - 2.],
            jacobian: Matrix::identity(1),
        })
    });
    let c = LmControls {
        initial_radius: 1.,
        ..LmControls::ceres(2)
    };
    let r = solve(&mut problem, &[0.], &quadratic(&unbounded(1)), c).unwrap();
    assert_eq!(r.termination, Termination::IterationLimit);
    assert!(r.iterations.iter().all(|i| i.accepted));
    assert_eq!(r.iterations[1].radius, 3.);
    assert!((r.x[0] - 1.75).abs() < 1e-12);
}

#[test]
fn nearly_equal_cost_overshoot_rejects_then_converges() {
    let target = 4.99940008;
    let mut problem = Problem(|x: &[f64]| {
        Ok(Evaluation {
            residuals: vec![x[0].powi(2) - target],
            jacobian: matrix(1, 1, &[2. * x[0]]),
        })
    });
    // First relative reduction is about 0.00090, below both thresholds.
    let controls = LmControls {
        function_tolerance: 1e-3,
        ..LmControls::ceres(50)
    };
    let r = solve(&mut problem, &[1.], &quadratic(&unbounded(1)), controls).unwrap();
    assert_eq!(r.termination, Termination::Settled);
    assert!(!r.iterations[0].accepted);
    assert_eq!(r.iterations[0].cost, r.initial_cost);
    assert!(r.iterations.len() > 1);
    assert!(r.iterations[1].radius < r.iterations[0].radius);
    let tolerance = 1e-12;
    assert!((r.x[0] - target.sqrt()).abs() <= tolerance);
    assert!(r.projected_gradient <= controls.gradient_tolerance);
}

#[test]
fn positive_information_needs_only_full_rank() {
    let roundoff = f64::EPSILON;
    let controls = SpectralControls {
        tolerance: roundoff,
        max_sweeps: 10,
        relative_cutoff: roundoff / 2.,
    };
    let j = matrix(2, 2, &[1., 0., 0., roundoff]);
    let inverse = inverse_information(&j, &[1., 1.], controls, roundoff).unwrap();
    assert_eq!(inverse.values(), &[1., 0., 0., roundoff.powi(-2)]);
}

#[test]
fn function_tolerance_keeps_the_accepted_point() {
    let mut problem = Problem(|x: &[f64]| {
        Ok(Evaluation {
            residuals: vec![x[0], 100.],
            jacobian: matrix(2, 1, &[1., 0.]),
        })
    });
    let controls = LmControls {
        initial_radius: 1.,
        function_tolerance: 1e-4,
        ..LmControls::ceres(10)
    };
    let r = solve(&mut problem, &[1.], &quadratic(&unbounded(1)), controls).unwrap();
    assert_eq!(r.termination, Termination::Settled);
    assert_eq!(r.iterations.len(), 1);
    assert!(r.iterations[0].accepted);
    let tolerance = 1e-12;
    assert!((r.x[0] - 0.5).abs() <= tolerance);
}

#[test]
fn parameter_stop_does_not_publish_a_trial_below_cost_resolution() {
    let mut problem = Problem(|x: &[f64]| {
        Ok(Evaluation {
            residuals: vec![x[0] - 1., 1.],
            jacobian: matrix(2, 1, &[1., 0.]),
        })
    });
    let initial = 1. + 1e-11;
    let r = solve(
        &mut problem,
        &[initial],
        &quadratic(&unbounded(1)),
        LmControls::ceres(10),
    )
    .unwrap();
    assert_eq!(r.termination, Termination::Settled);
    assert_eq!(r.x, [initial]);
    assert_eq!(r.gradient, [initial - 1.]);
    assert!(r.iterations.is_empty());
}

#[test]
fn rejected_lm_cost_never_requests_trial_columns() {
    // Linearizing x² - 5 at 0.5 sends the first LM trial beyond 5,
    // where the squared error is larger than at the accepted point.
    struct Overshoot(Vec<f64>);
    impl LeastSquaresProblem for Overshoot {
        fn trial_cost(&mut self, x: &[f64]) -> Option<Result<f64, EvaluationError>> {
            Some(Ok(0.5 * (x[0].powi(2) - 5.).powi(2)))
        }
        fn evaluate(&mut self, x: &[f64]) -> Result<Evaluation, EvaluationError> {
            self.0.push(x[0]);
            Ok(Evaluation {
                residuals: vec![x[0].powi(2) - 5.],
                jacobian: matrix(1, 1, &[2. * x[0]]),
            })
        }
    }
    let mut problem = Overshoot(vec![]);
    let result = solve(
        &mut problem,
        &[0.5],
        &quadratic(&unbounded(1)),
        LmControls::ceres(1),
    )
    .unwrap();
    assert_eq!(result.termination, Termination::IterationLimit);
    assert!(!result.iterations[0].accepted);
    assert_eq!(result.x, [0.5]);
    assert_eq!(problem.0, [0.5, 0.5]);
}
