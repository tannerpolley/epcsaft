use epcsaft_fit::{
    bootstrap::*, bounds::BoxChart, design::*, global_search::*, information::Columns,
    linear::Matrix, lm::*, loss::Loss, profile::*, spectral::SpectralControls, workers::*,
};
use std::{
    sync::atomic::{AtomicUsize, Ordering},
    thread,
    time::Instant,
};

const ZERO: f64 = 0.0;
const ACTIVE: f64 = 1e-10;
const PARITY: f64 = 1e-12;
const SOLVE_ERROR: f64 = 1e-8;
const SR: SpectralControls = SpectralControls {
    relative_cutoff: PARITY,
    tolerance: 1e-14,
    max_sweeps: 100,
};
fn near(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} versus {b} within {tol}")
}
fn pool(workers: usize) -> Execution<'static> {
    Execution {
        workers,
        ..Execution::default()
    }
}

#[test]
fn ordered_batches_and_inline_reentry() {
    assert!((1..=3).contains(&fit_workers(0, 3)));
    let run = |workers| {
        run_fit_candidates(
            FitBatch::Anchor,
            37,
            pool(workers),
            |id| (id, thread::current().id()),
            |state, task| {
                assert_eq!(state.0, task.worker);
                assert_eq!(state.1, thread::current().id());
                let index = task.index;
                let nested = run_fit_candidates(
                    FitBatch::Screen,
                    3,
                    pool(8),
                    |_| (),
                    |_, inner| {
                        assert_eq!(thread::current().id(), state.1);
                        Ok(index * 3 + inner.index)
                    },
                )?;
                Ok(nested.values)
            },
        )
        .unwrap()
    };
    let serial = run(1);
    for workers in [2, 4] {
        let parallel = run(workers);
        assert_eq!(parallel.values, serial.values);
        assert_eq!(
            parallel.values.into_iter().flatten().collect::<Vec<_>>(),
            (0..111).collect::<Vec<_>>()
        );
        for (i, t) in parallel.timings.iter().enumerate() {
            assert_eq!((t.index, t.batch), (i, FitBatch::Anchor))
        }
    }
}

#[test]
fn interrupt_and_defect_join_all_workers() {
    struct Guard<'a>(&'a AtomicUsize);
    impl Drop for Guard<'_> {
        fn drop(&mut self) {
            self.0.fetch_sub(1, Ordering::SeqCst);
        }
    }
    let live = AtomicUsize::new(0);
    let host = thread::current().id();
    for interrupt in [true, false] {
        let poll = || {
            assert_eq!(host, thread::current().id());
            interrupt && live.load(Ordering::SeqCst) == 3
        };
        let result = run_fit_candidates(
            FitBatch::Polish,
            10,
            Execution {
                interrupt: &poll,
                ..pool(3)
            },
            |_| {
                live.fetch_add(1, Ordering::SeqCst);
                Guard(&live)
            },
            |_, task| -> FitResult<()> {
                if !interrupt && task.index == 0 {
                    return Err(FitError::Defect("first".into()));
                }
                loop {
                    task.run.check()?;
                    thread::yield_now()
                }
            },
        );
        assert_eq!(
            result.unwrap_err(),
            if interrupt {
                FitError::Interrupted
            } else {
                FitError::Defect("first".into())
            }
        );
        assert_eq!(live.load(Ordering::SeqCst), 0);
    }
    let expired = Execution {
        deadline: Some(Instant::now()),
        ..pool(2)
    };
    assert!(
        run_fit_candidates(FitBatch::Anchor, 5, expired, |_| (), |_, _| Ok(()))
            .unwrap()
            .values
            .is_empty()
    );
}
fn controls() -> GlobalFitControls {
    GlobalFitControls {
        sampler: GlobalSampler::Sobol,
        sample_count: 256,
        seed: 42,
        de: Some(DifferentialEvolution {
            population: 48,
            generations: 35,
            differential_weight: 0.8,
            crossover: 0.9,
        }),
        polish_count: 4,
        cluster_distance: 1.0,
        screen_evaluation_budget: 1937,
        maximum_iterations: 100,
        maximum_elapsed_time_seconds: 30.0,
    }
}
fn flat(_: &[f64]) -> GlobalCost {
    GlobalCost::available(1.0)
}
#[test]
fn standard_twister_sobol_and_latin_prefixes() {
    // std::mt19937_64(42), including both subsequent twists.
    let mut rng = Mt19937_64::new(42);
    for i in 0..630 {
        let word = rng.next_u64();
        match i {
            0 => assert_eq!(word, 13930160852258120406),
            1 => assert_eq!(word, 11788048577503494824),
            312 => assert_eq!(word, 16623992230603958570),
            629 => assert_eq!(word, 12495006291990832595),
            _ => (),
        }
    }
    let mut c = GlobalFitControls {
        sample_count: 7,
        de: None,
        ..controls()
    };
    let screen = |c: &GlobalFitControls| {
        global_screen(&[0.0; 2], &(vec![0.0; 2], vec![1.0; 2]), c, pool(2), |_| {
            flat
        })
        .unwrap()
        .samples
        .into_iter()
        .map(|s| s.point)
        .collect::<Vec<_>>()
    };
    assert_eq!(
        screen(&c),
        [
            [0., 0.],
            [0.5, 0.5],
            [0.75, 0.25],
            [0.25, 0.75],
            [0.375, 0.375],
            [0.875, 0.875],
            [0.625, 0.125],
            [0.125, 0.625]
        ]
    );
    c.sampler = GlobalSampler::LatinHypercube;
    c.sample_count = 4;
    assert_eq!(
        screen(&c),
        [
            [0., 0.],
            [0.375, 0.375],
            [0.125, 0.125],
            [0.875, 0.875],
            [0.625, 0.625]
        ]
    );
    c.screen_evaluation_budget = 3;
    assert_eq!(screen(&c).len(), 3);
}
#[test]
fn partial_generation_and_failed_samples_are_charged() {
    let c = GlobalFitControls {
        sample_count: 3,
        screen_evaluation_budget: 9,
        de: Some(DifferentialEvolution {
            population: 4,
            generations: 2,
            differential_weight: 2.,
            crossover: 0.,
        }),
        ..controls()
    };
    let bounds = (vec![0.], vec![1.]);
    let out = global_screen(&[0.], &bounds, &c, pool(4), |_| flat).unwrap();
    assert_eq!(
        out.samples.iter().map(|s| s.point[0]).collect::<Vec<_>>(),
        [0., 0.5, 0.75, 0.25, 0.5, 0.25, 0., 0.5, 0.25]
    );
    assert_eq!(
        (
            out.de_status,
            out.budget_stop,
            out.generations.len(),
            out.screen_evaluations
        ),
        (GlobalDeStatus::Stopped, GlobalBudgetStop::Evaluations, 1, 9)
    );
    let refused = global_screen(&[0.], &bounds, &c, pool(3), |_| {
        |x: &[f64]| {
            if x[0] == ZERO {
                GlobalCost::refused("inadmissible_trial", "domain")
            } else {
                GlobalCost::available(f64::NAN)
            }
        }
    })
    .unwrap();
    assert_eq!(
        (
            refused.de_status,
            refused.screen_evaluations,
            refused.successful_screen_samples
        ),
        (GlobalDeStatus::InsufficientPopulation, 4, 0)
    );
    assert_eq!(refused.samples[0].evaluation.cause, "domain");
    assert_eq!(refused.samples[1].evaluation.status, "nonfinite");
    let calls = AtomicUsize::new(0);
    let run = Execution {
        interrupt: &|| calls.load(Ordering::SeqCst) == 5,
        ..pool(1)
    };
    assert_eq!(
        global_screen(&[0.], &bounds, &c, run, |_| |x: &[f64]| {
            calls.fetch_add(1, Ordering::SeqCst);
            flat(x)
        })
        .unwrap_err(),
        FitError::Interrupted
    );
}

struct Himmelblau;
impl LeastSquaresProblem for Himmelblau {
    fn evaluate(&mut self, x: &[f64]) -> Result<Evaluation, EvaluationError> {
        let (a, b) = (x[0], x[1]);
        Ok(Evaluation {
            residuals: vec![a * a + b - 11., a + b * b - 7.],
            jacobian: Matrix::new(2, 2, vec![2. * a, 1., 1., 2. * b])?,
        })
    }
}
impl GlobalEvaluator for Himmelblau {
    fn evaluate(&mut self, x: &[f64]) -> GlobalCost {
        let r = LeastSquaresProblem::evaluate(self, x).unwrap().residuals;
        GlobalCost::available(r.iter().map(|v| v * v).sum::<f64>() / 2.)
    }
}
impl GlobalOptimizer for Himmelblau {
    type Evidence = ();
    fn polish(
        &mut self,
        x: &[f64],
        iterations: usize,
        task: &Task<'_>,
    ) -> FitResult<(RefitStart, ())> {
        let bounds = BoxChart::new(vec![-5.; 2], vec![5.; 2], ACTIVE)?;
        let s = task
            .solve(
                self,
                x,
                &Objective {
                    bounds: &bounds,
                    rows: &[],
                    priors: &[],
                },
                LmControls::ceres(iterations),
            )?
            .unwrap();
        let physical = s.x.clone();
        Ok((RefitStart::from_solution(s, 2, physical), ()))
    }
}
#[test]
fn all_four_himmelblau_minima_and_identical_parallel_history() {
    let run = |workers| {
        global_fit(
            &[0.; 2],
            &(vec![-5.; 2], vec![5.; 2]),
            &controls(),
            pool(workers),
            |_| Himmelblau,
        )
        .unwrap()
    };
    let out = run(1);
    assert_eq!(out, run(4));
    assert_eq!(out.de_status, GlobalDeStatus::Completed);
    assert_eq!(out.screen_evaluations, 1937);
    assert!(out.generations.windows(2).all(|w| w[0] >= w[1]));
    assert!(out.declared_start_guarantee_established);
    assert_eq!((out.polished.len(), out.minima.len()), (5, 4));
    for m in &out.minima {
        near(m.cost, 0., PARITY)
    }
    for root in [
        [3., 2.],
        [-2.805118, 3.131312],
        [-3.779310, -3.283186],
        [3.584428, -1.848126],
    ] {
        const ROUNDING: f64 = 1e-6;
        assert!(out.minima.iter().any(|m| {
            out.polished[m.best]
                .fit
                .optimizer
                .iter()
                .zip(root)
                .all(|(a, b)| (a - b).abs() < ROUNDING)
        }))
    }
}

fn base(x: Vec<f64>) -> RefitStart {
    RefitStart {
        status: "converged".into(),
        usable: true,
        rank: x.len(),
        physical: x.clone(),
        optimizer: x,
        ..Default::default()
    }
}
struct Valley(bool);
impl LeastSquaresProblem for Valley {
    fn evaluate(&mut self, x: &[f64]) -> Result<Evaluation, EvaluationError> {
        let (v, d) = if self.0 {
            (x[0].powi(2), 2. * x[0])
        } else {
            (x[0], 1.)
        };
        Ok(Evaluation {
            residuals: vec![x[0], x[1] - v],
            jacobian: Matrix::new(2, 2, vec![1., 0., -d, 1.])?,
        })
    }
}
impl ProfileModel for Valley {}
#[test]
fn profile_crossings_nonlinear_refits_open_limits_and_gaps() {
    let base = base(vec![0., 0.]);
    let mut r = ProfileRequest {
        base: &base,
        coordinate: 0,
        coordinate_count: 2,
        lower: &[-3., -20.],
        upper: &[4., 20.],
        offset: 0.,
        scale: 1.,
        active_distance: ACTIVE,
        grid: &[3., -1., 0., 1., -3.],
        thresholds: &[
            Threshold::Critical(1.),
            Threshold::Delta(5.),
            Threshold::Delta(10.),
        ],
        noise: ProfileNoiseScale::Known,
        variance_factor: Some(2.),
        rows: &[],
        priors: &[],
        robust_score: false,
        controls: LmControls::ceres(50),
        point_iterations: &[],
    };
    for nonlinear in [false, true] {
        let out = profile_likelihood(&r, pool(2), |_| Valley(nonlinear)).unwrap();
        assert_eq!(
            out,
            profile_likelihood(&r, pool(1), |_| Valley(nonlinear)).unwrap()
        );
        assert!(out.chi_square_calibrated);
        for (p, &q) in out.points.iter().zip(r.grid) {
            assert_eq!(p.q_k, q);
            // At the nonzero valley floor q², a residual below |q|√ε
            // contributes at most one relative rounding unit to delta.
            near(
                p.fit.optimizer[1],
                if nonlinear { q * q } else { q },
                q.abs() * f64::EPSILON.sqrt(),
            );
            near(p.delta.unwrap(), q * q, PARITY);
        }
        let intervals = &out.intervals;
        for (i, expected) in [(0, 1.), (1, 2.)] {
            assert_eq!(intervals[i].lower.kind, ProfileLimitKind::Crossed);
            near(intervals[i].lower.interpolated.unwrap(), -expected, PARITY);
            near(intervals[i].upper.interpolated.unwrap(), expected, PARITY);
        }
        assert_eq!(intervals[2].lower.kind, ProfileLimitKind::OpenAtBound);
        assert_eq!(intervals[2].upper.kind, ProfileLimitKind::GridEnd);
    }
    r.noise = ProfileNoiseScale::Estimated;
    r.point_iterations = &[50, 1, 50, 50, 50];
    let out = profile_likelihood(&r, pool(2), |_| Valley(true)).unwrap();
    assert_eq!(out.kind, ProfileKind::Objective);
    assert_eq!(out.intervals[0].threshold, 2.);
    assert!(
        out.points[1].cost.is_some()
            && out.points[1].delta.is_none()
            && out.points[4].delta.is_some()
    );
    assert_eq!(out.intervals[0].lower.kind, ProfileLimitKind::Unavailable);
    near(out.points[0].delta_scaled.unwrap(), 4.5, PARITY);
    let priors =
        [GaussianPrior::new(&Matrix::identity(2), &[0., 0.], &Matrix::identity(2)).unwrap()];
    r.priors = &priors;
    assert_eq!(
        profile_likelihood(&r, pool(1), |_| Valley(false))
            .unwrap()
            .kind,
        ProfileKind::Penalized
    );
}

struct MeanModel(bool);
impl LeastSquaresProblem for MeanModel {
    fn evaluate(&mut self, x: &[f64]) -> Result<Evaluation, EvaluationError> {
        let (v, d) = if self.0 {
            (x[0] * x[0], 2. * x[0])
        } else {
            (x[0], 1.)
        };
        Ok(Evaluation {
            residuals: vec![v - 3., v - 5., v - 3.],
            jacobian: Matrix::new(3, 1, vec![d; 3])?,
        })
    }
}
impl BootstrapModel for MeanModel {
    fn refit(&mut self, draw: &Resample, start: &[f64], task: &Task<'_>) -> FitResult<RefitStart> {
        let Resample::Multiplicities(m) = draw else {
            unreachable!()
        };
        assert_eq!(m[0], m[2]);
        let rows: Vec<_> = m
            .iter()
            .zip([0.5, 1., 0.5])
            .map(|(&count, w)| RowLoss {
                loss: Loss::None,
                multiplicity: count as f64 * w,
            })
            .collect();
        let bounds = BoxChart::new(vec![0.], vec![8.], ACTIVE).unwrap();
        let s = task
            .solve(
                self,
                start,
                &Objective {
                    bounds: &bounds,
                    rows: &rows,
                    priors: &[],
                },
                LmControls::ceres(60),
            )?
            .unwrap();
        let physical = s.x.clone();
        Ok(RefitStart::from_solution(s, 1, physical))
    }
    fn predict(&mut self, x: &[f64]) -> Vec<Prediction> {
        let value = if self.0 { x[0] * x[0] } else { x[0] };
        const LOW: f64 = 3.5;
        vec![
            Ok(value),
            if value < LOW {
                Err("outside prediction domain".into())
            } else {
                Ok(value * 2.)
            },
        ]
    }
}
#[test]
fn grouped_resampling_recovers_linear_and_nonlinear_standard_errors() {
    assert_eq!(
        bootstrap_multiplicities(4, 3, 356).unwrap(),
        [[1, 0, 2, 1], [1, 1, 2, 0], [2, 0, 1, 1]]
    );
    // Exhaust all four ordered draws of two groups with replacement.
    let draws = [[2, 0], [1, 1], [1, 1], [0, 2]].map(|m| Resample::Multiplicities(m.to_vec()));
    for nonlinear in [false, true] {
        let base = base(vec![if nonlinear { 2. } else { 4. }]);
        let request = BootstrapRequest {
            base: &base,
            groups: &[Some(9), Some(2), Some(9)],
            draws: &draws,
            levels: &[0.5],
            starts: None,
        };
        let out = bootstrap_fit(&request, pool(3), |_| MeanModel(nonlinear)).unwrap();
        assert_eq!(out.group_labels, [2, 9]);
        assert_eq!(
            (out.records.len(), out.missing, out.complete_predictions),
            (4, 0, 3)
        );
        assert_eq!(out.predictions[1].missing, 1);
        assert!(out.records[3].predictions[1].is_err());
        let expected = if nonlinear {
            [5_f64.sqrt(), 2., 2., 3_f64.sqrt()]
        } else {
            [5., 4., 4., 3.]
        };
        let mean = expected.iter().sum::<f64>() / 4.;
        let variance = expected.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / 3.;
        near(
            out.physical[0].standard_deviation.unwrap(),
            variance.sqrt(),
            SOLVE_ERROR,
        );
        near(out.physical_covariance[0], variance, SOLVE_ERROR);
        near(out.prediction_covariance[0], 1. / 3., SOLVE_ERROR);
        for (record, x) in out.records.iter().zip(expected) {
            near(record.starts[0].optimizer[0], x, SOLVE_ERROR)
        }
    }
}
#[test]
fn all_refit_classes_multistart_and_outer_rank_boundary() {
    let mut record = BootstrapRecord::default();
    for class in [
        RefitClass::NoCandidate,
        RefitClass::RankDeficient,
        RefitClass::Unusable,
        RefitClass::NegativeCurvature,
        RefitClass::Limit,
        RefitClass::Estimate,
    ] {
        let mut fit = base(vec![1.]);
        fit.cost = 2.;
        match class {
            RefitClass::NoCandidate => fit.status = "failed".into(),
            RefitClass::RankDeficient => fit.rank = 0,
            RefitClass::Unusable => fit.usable = false,
            RefitClass::NegativeCurvature => fit.negative_curvature = true,
            RefitClass::Limit => fit.status = "limit_reached".into(),
            RefitClass::Estimate => (),
        }
        record.starts.push(fit);
        classify_refit(&mut record, 1);
        assert_eq!(record.outcome, class);
        assert_eq!(
            record.selected_start.is_some(),
            class == RefitClass::Estimate
        );
    }
    record.starts.push(base(vec![2.]));
    classify_refit(&mut record, 1);
    assert_eq!(record.selected_start, Some(6));
    let summary =
        refit_statistics((0..20).map(f64::from).collect(), 21, None, &[0.9, 0.95]).unwrap();
    assert_eq!(summary.missing, 1);
    assert_eq!(summary.ranges[0].outer, Some((0., 19.)));
    assert!(summary.ranges[1].outer.is_none() && summary.ranges[1].refit.is_some());
    let base = base(vec![4.]);
    let draws = [
        Resample::Multiplicities(vec![1, 1]),
        Resample::Multiplicities(vec![2, 0]),
    ];
    let request = BootstrapRequest {
        base: &base,
        groups: &[Some(9), Some(2), Some(9)],
        draws: &draws,
        levels: &[0.9],
        starts: None,
    };
    let out = bootstrap_fit(
        &request,
        Execution {
            deadline: Some(Instant::now()),
            ..pool(2)
        },
        |_| MeanModel(false),
    )
    .unwrap();
    assert_eq!(
        (out.records.len(), out.missing, out.physical[0].missing),
        (2, 2, 2)
    );
    assert!(
        out.records
            .iter()
            .all(|row| row.outcome == RefitClass::NoCandidate && !row.message.is_empty())
    );
}
#[test]
fn residual_and_normal_observation_draws() {
    let rows = bootstrap_observations(&[2., 10.], Noise::Residual(&[-1., 1.]), 2, 42).unwrap();
    assert_eq!(rows[0], Resample::Observations(vec![1., 9.]));
    let draws = bootstrap_observations(&[2., 10.], Noise::Gaussian(&[0., 2.]), 10000, 42).unwrap();
    let mut errors = Vec::new();
    for row in draws {
        let Resample::Observations(x) = row else {
            unreachable!()
        };
        assert_eq!(x[0], 2.);
        errors.push(x[1] - 10.)
    }
    let stats = refit_statistics(errors, 10000, None, &[]).unwrap();
    // Five standard errors for the mean and normal sample deviation.
    near(stats.mean.unwrap(), 0., 5. * 2. / 100.);
    near(
        stats.standard_deviation.unwrap(),
        2.,
        5. * 2. / 20000_f64.sqrt(),
    );
}

#[test]
fn conditional_design_all_criteria_greedy_and_shared_measurements() {
    // J'J = [[2,0,1],[0,4,0],[1,0,1]]. Profiling the last column gives diag(1,4).
    let j = Matrix::new(3, 3, vec![1., 0., 1., 1., 0., 0., 0., 2., 0.]).unwrap();
    let mut columns = Columns {
        column_scales: &[1.; 3],
        interest: &[0, 1],
        nuisance: &[2],
        scales: &[1.; 2],
        active_bounds: &[],
    };
    let mut candidates = [[0., 1.], [2., 0.], [8., 9.], [10., 0.]]
        .map(|row| DesignCandidate::independent(row.to_vec()));
    candidates[2].measurement_row = Some(0);
    candidates[3].measurement_row = Some(2);
    let covariance = Matrix::new(2, 2, vec![1., 0.3, 0.3, 1.]).unwrap();
    let measurements = Measurements {
        observations: 3,
        rows: &[0, 1],
        shared_inputs: &[2],
        covariance: Some(&covariance),
    };
    let out = score_design(&j, &columns, SR, Some(&measurements), &candidates, None, 2).unwrap();
    assert_eq!(out.rank, 2);
    near(out.log_determinant.unwrap(), 4_f64.ln(), PARITY);
    near(out.lambda_min, 1., PARITY);
    near(out.trace_inverse.unwrap(), 1.25, PARITY);
    near(out.g.unwrap(), 4., PARITY);
    for score in &out.candidates[2..] {
        assert_eq!(score.outcome, DesignStatus::CandidateNotIndependent)
    }
    near(out.candidates[1].delta_d.unwrap(), 5_f64.ln(), PARITY);
    assert_eq!((out.greedy[0].candidate, out.greedy[1].candidate), (1, 1));
    near(out.greedy[0].log_determinant, 20_f64.ln(), PARITY);
    near(out.greedy[0].lambda_min, 4., PARITY);
    near(out.greedy[0].trace_inverse, 0.45, PARITY);
    near(out.greedy[0].g.unwrap(), 0.8, PARITY);
    columns.active_bounds = &[1, 2];
    let constrained = score_design(&j, &columns, SR, None, &candidates[..2], None, 1).unwrap();
    near(constrained.lambda_min, 2., PARITY);
    near(constrained.g.unwrap(), 2., PARITY);
    let singular = score_design(
        &Matrix::zeros(0, 3),
        &columns,
        SR,
        None,
        &candidates[..2],
        None,
        1,
    )
    .unwrap();
    assert_eq!(singular.outcome, DesignStatus::SingularBaseInformation);
    assert!(singular.log_determinant.is_none() && singular.greedy.is_empty());
    near(singular.candidates[1].lambda_min.unwrap(), 4., PARITY);
}
#[test]
fn log_target_gradient_scales_and_refusal() {
    let mut evaluator = LogTargetEvaluator {
        coordinates: 1,
        scales: vec![2., 0.5],
        target_kind: "likelihood".into(),
        evaluate_point: |x: &[f64]| {
            if x[0] < ZERO {
                return Err(Refusal {
                    outcome: DesignStatus::OutsideBounds,
                    cause: "negative coordinate".into(),
                });
            }
            Ok(TargetPoint {
                data_cost: 2.,
                prior_cost: 3.,
                cost: 5.,
                gradient: vec![4., -1.],
            })
        },
    };
    let out = evaluator.evaluate(&[1., 1.]).unwrap();
    assert_eq!(
        (out.data_term, out.prior_term, out.log_target),
        (Some(-2.), Some(-3.), Some(-5.))
    );
    assert_eq!(out.gradient, [-4., 1.]);
    assert_eq!(out.base_gradient, [-2., 2.]);
    assert_eq!(
        out.column_roles,
        [
            TargetColumnRole::Coordinate,
            TargetColumnRole::MeasuredInput
        ]
    );
    let refusal = evaluator.evaluate(&[-1., 1.]).unwrap();
    assert_eq!(refusal.outcome, DesignStatus::OutsideBounds);
    assert!(refusal.gradient.is_empty());
}

#[test]
fn failed_draws_are_retained_across_multiple_starts() {
    struct Draw;
    impl BootstrapModel for Draw {
        fn refit(&mut self, _: &Resample, start: &[f64], task: &Task<'_>) -> FitResult<RefitStart> {
            let mut fit = base(start.to_vec());
            fit.cost = start[0];
            match task.index {
                0 => {
                    fit.status = "failed".into();
                    fit.message = "domain".into()
                }
                1 => fit.rank = 0,
                2 => fit.status = "limit_reached".into(),
                _ => fit.active_lower = vec![0],
            }
            Ok(fit)
        }
    }
    let fitted = base(vec![1.]);
    let starts = [vec![2.], vec![1.]];
    let draws = vec![Resample::Multiplicities(vec![1]); 4];
    let request = BootstrapRequest {
        base: &fitted,
        groups: &[Some(1)],
        draws: &draws,
        levels: &[0.95],
        starts: Some(&starts),
    };
    let result = bootstrap_fit(&request, pool(3), |_| Draw).unwrap();
    assert_eq!(
        result.records.iter().map(|d| d.outcome).collect::<Vec<_>>(),
        [
            RefitClass::NoCandidate,
            RefitClass::RankDeficient,
            RefitClass::Limit,
            RefitClass::Estimate
        ]
    );
    assert_eq!(result.records[0].starts[1].message, "domain");
    assert_eq!(result.selected_counts, [0, 1]);
    assert_eq!(result.lower_mass, [0.25]);
    assert_eq!(result.physical[0].missing, 3);
    assert!(result.physical[0].ranges[0].outer.is_none());
}
#[test]
fn malformed_inputs_and_expired_search() {
    let c = controls();
    let wide = (vec![0.; 33], vec![1.; 33]);
    assert!(global_screen(&[0.; 33], &wide, &c, pool(1), |_| flat).is_err());
    let bounds = (vec![0.], vec![1.]);
    let expired = Execution {
        deadline: Some(Instant::now()),
        ..pool(2)
    };
    let result = global_screen(&[0.], &bounds, &c, expired, |_| flat).unwrap();
    assert_eq!(result.budget_stop, GlobalBudgetStop::Time);
    assert!(result.samples.is_empty());
    assert!(global_screen(&[2.], &bounds, &c, pool(2), |_| flat).is_err());
    assert!(bootstrap_multiplicities(0, 2, 42).is_err());
    assert!(refit_statistics(vec![1.], 0, None, &[]).is_err());
    assert!(refit_statistics(vec![], 1, None, &[1.]).is_err());
}
