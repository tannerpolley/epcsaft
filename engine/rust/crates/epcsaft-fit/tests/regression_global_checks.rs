//! Native global-search registry, including generation-time cancellation.
use epcsaft_fit::{
    global_search::*,
    workers::{Execution, FitError},
};
use std::{
    cell::Cell,
    sync::atomic::{AtomicUsize, Ordering::SeqCst},
    time::{Duration, Instant},
};

fn controls(n: usize, budget: usize, polish_count: usize) -> GlobalFitControls {
    GlobalFitControls {
        sampler: GlobalSampler::Sobol,
        sample_count: n,
        seed: 42,
        de: None,
        polish_count,
        cluster_distance: 0.,
        screen_evaluation_budget: budget,
        maximum_iterations: 1,
        maximum_elapsed_time_seconds: 30.,
    }
}
fn evolution(
    population: usize,
    generations: usize,
    differential_weight: f64,
    crossover: f64,
) -> Option<DifferentialEvolution> {
    Some(DifferentialEvolution {
        population,
        generations,
        differential_weight,
        crossover,
    })
}
fn unit(d: usize) -> GlobalBox {
    (vec![0.; d], vec![1.; d])
}
fn constant(_: &[f64]) -> GlobalCost {
    GlobalCost::available(0.)
}
fn screen(d: usize, c: &GlobalFitControls, workers: usize) -> GlobalFitResult {
    global_screen(
        &vec![0.; d],
        &unit(d),
        c,
        Execution {
            workers,
            ..Default::default()
        },
        |_| constant,
    )
    .unwrap()
}
fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}
#[test]
fn samplers() {
    let s = screen(2, &controls(7, 8, 1), 1);
    let expected = [
        [0., 0.],
        [0.5, 0.5],
        [0.75, 0.25],
        [0.25, 0.75],
        [0.375, 0.375],
        [0.875, 0.875],
        [0.625, 0.125],
        [0.125, 0.625],
    ];
    assert_eq!(s.budget_stop, GlobalBudgetStop::None);
    assert_eq!(s.samples.len(), expected.len());
    for (p, x) in s.samples.iter().zip(expected) {
        assert_eq!(bits(&p.point), bits(&x))
    }
    assert_eq!(s.selected, [1]);
    let c = GlobalFitControls {
        seed: 8723,
        sampler: GlobalSampler::LatinHypercube,
        ..controls(19, 20, 0)
    };
    let a = screen(3, &c, 1);
    let b = screen(3, &c, 1);
    assert_eq!((a.samples.len(), b.samples.len()), (20, 20));
    assert_eq!(a.samples[0].point, [0.; 3]);
    for d in 0..3 {
        let mut used = [false; 19];
        for i in 1..20 {
            let x = a.samples[i].point[d];
            let j = (x * 19.) as usize;
            assert!(j < 19 && !used[j]);
            used[j] = true;
            assert_eq!(x, (j as f64 + 0.5) / 19.);
            assert_eq!(bits(&a.samples[i].point), bits(&b.samples[i].point));
        }
        assert!(used.iter().all(|v| *v));
    }
}
#[test]
fn sobol_prefix() {
    let mut c = GlobalFitControls {
        de: evolution(4, 2, 0.8, 0.9),
        ..controls(1025, 1034, 0)
    };
    let s = screen(2, &c, 1);
    assert_eq!(s.de_status, GlobalDeStatus::Completed);
    assert_eq!(s.samples.len(), 1034);
    for i in 1..=1025 {
        assert_eq!(
            s.samples[i].point[0],
            ((i ^ (i >> 1)) as u32).reverse_bits() as f64 / 4294967296.
        );
    }
    for (w, n, stop) in [
        (2, 777, GlobalBudgetStop::Evaluations),
        (4, 1034, GlobalBudgetStop::None),
    ] {
        c.screen_evaluation_budget = n;
        let a = screen(2, &c, w);
        assert_eq!(
            (a.screen_evaluations, a.samples.len(), a.budget_stop),
            (n, n, stop)
        );
        for (p, q) in a.samples.iter().zip(&s.samples) {
            assert_eq!(bits(&p.point), bits(&q.point));
        }
    }
}
#[test]
fn generation_deadline() {
    let count = AtomicUsize::new(0);
    let deadline = Instant::now() + Duration::from_secs(1);
    let s = global_screen(
        &[0.],
        &unit(1),
        &controls(100_000_000, 100_000_001, 0),
        Execution {
            deadline: Some(deadline),
            ..Default::default()
        },
        |_| {
            |p: &[f64]| {
                if count.fetch_add(1, SeqCst) == 2 {
                    std::thread::sleep(deadline.saturating_duration_since(Instant::now()))
                }
                constant(p)
            }
        },
    )
    .unwrap();
    assert_eq!(
        (
            s.budget_stop,
            count.load(SeqCst),
            s.screen_evaluations,
            s.samples.len()
        ),
        (GlobalBudgetStop::Time, 3, 3, 3)
    );
    assert_eq!(s.samples[1].point, [0.5]);
    assert_eq!(s.samples[2].point, [0.75]);
}
#[test]
fn generation_interrupt() {
    for sampler in [GlobalSampler::Sobol, GlobalSampler::LatinHypercube] {
        let c = GlobalFitControls {
            sampler,
            maximum_elapsed_time_seconds: 1.,
            ..controls(8192, 8193, 0)
        };
        let ticks = Cell::new(0);
        let count = AtomicUsize::new(0);
        let result = global_screen(
            &[0.],
            &unit(1),
            &c,
            Execution {
                interrupt: &|| {
                    ticks.set(ticks.get() + 1);
                    ticks.get() >= 16
                },
                ..Default::default()
            },
            |_| {
                |p: &[f64]| {
                    count.fetch_add(1, SeqCst);
                    constant(p)
                }
            },
        );
        assert_eq!(result.unwrap_err(), FitError::Interrupted);
        assert!(ticks.get() < 128);
        assert_eq!(count.load(SeqCst), 1);
        let next = screen(1, &c, 1);
        assert_eq!(
            (next.samples.len(), next.budget_stop),
            (8193, GlobalBudgetStop::None)
        );
    }
}
#[test]
fn synchronous_generation() {
    let c = GlobalFitControls {
        de: evolution(4, 2, 2., 0.),
        ..controls(3, 9, 0)
    };
    let s = screen(1, &c, 1);
    let expected = [0., 0.5, 0.75, 0.25, 0.5, 0.25, 0., 0.5, 0.25];
    assert_eq!(s.samples.len(), expected.len());
    for (p, x) in s.samples.iter().zip(expected) {
        assert_eq!(p.point, [x]);
    }
    assert_eq!(
        (s.generations.len(), s.budget_stop),
        (1, GlobalBudgetStop::Evaluations)
    );
}
#[test]
fn himmelblau() {
    let c = GlobalFitControls {
        de: evolution(48, 35, 0.8, 0.9),
        cluster_distance: 1.,
        ..controls(256, 1937, 4)
    };
    let s = global_screen(
        &[0.; 2],
        &(vec![-5.; 2], vec![5.; 2]),
        &c,
        Execution::default(),
        |_| {
            |p: &[f64]| {
                GlobalCost::available(
                    (p[0] * p[0] + p[1] - 11.).powi(2) + (p[0] + p[1] * p[1] - 7.).powi(2),
                )
            }
        },
    )
    .unwrap();
    assert_eq!(
        (
            s.de_status,
            s.generations.len(),
            s.budget_stop,
            s.screen_evaluations
        ),
        (GlobalDeStatus::Completed, 35, GlobalBudgetStop::None, 1937)
    );
    assert!(s.generations.windows(2).all(|w| w[0] >= w[1]));
    assert_eq!(s.selected.len(), 4);
    assert_eq!(s.samples[s.selected[0]].stage, GlobalSampleStage::Evolved);
    for [x, y] in [
        [3., 2.],
        [-2.805118, 3.131312],
        [-3.779310, -3.283186],
        [3.584428, -1.848126],
    ] {
        assert!(s.selected.iter().any(|&i| {
            let p = &s.samples[i].point;
            (p[0] - x).abs().max((p[1] - y).abs()) <= c.cluster_distance
        }));
    }
}
#[test]
fn budgets_and_refusals() {
    let mut c = GlobalFitControls {
        de: evolution(4, 2, 2., 0.),
        ..controls(7, 3, 3)
    };
    let refusal = |p: &[f64]| {
        if p[0] == 0.5 {
            GlobalCost {
                cost: Some(0.),
                status: "action_unavailable".into(),
                cause: "manufactured refusal".into(),
            }
        } else {
            constant(p)
        }
    };
    let s = global_screen(&[0.; 2], &unit(2), &c, Execution::default(), |_| refusal).unwrap();
    assert_eq!(
        (
            s.budget_stop,
            s.screen_evaluations,
            s.de_status,
            s.de_requested_population,
            s.successful_screen_samples
        ),
        (
            GlobalBudgetStop::Evaluations,
            3,
            GlobalDeStatus::InsufficientPopulation,
            4,
            2
        )
    );
    assert!(s.generations.is_empty());
    assert_eq!(s.samples[1].point, [0.5; 2]);
    let e = &s.samples[1].evaluation;
    assert_eq!(
        (e.cost, e.status.as_str(), e.cause.as_str()),
        (None, "action_unavailable", "manufactured refusal")
    );
    assert_eq!(s.selected, [2]);
    c.screen_evaluation_budget = 13;
    let count = AtomicUsize::new(0);
    let a = global_screen(
        &[0.; 2],
        &unit(2),
        &c,
        Execution {
            workers: 4,
            ..Default::default()
        },
        |_| {
            |p: &[f64]| {
                if count.fetch_add(1, SeqCst) >= 8 {
                    GlobalCost::refused("density_unavailable", "failed evolved trial")
                } else {
                    refusal(p)
                }
            }
        },
    )
    .unwrap();
    assert_eq!(
        (
            a.screen_evaluations,
            a.budget_stop,
            a.de_status,
            count.load(SeqCst),
            a.samples.len()
        ),
        (
            13,
            GlobalBudgetStop::Evaluations,
            GlobalDeStatus::Stopped,
            13,
            13
        )
    );
    assert_eq!(a.generations, [0.]);
    for p in &a.samples[8..] {
        assert_eq!(p.stage, GlobalSampleStage::Evolved);
        let e = &p.evaluation;
        assert_eq!(
            (e.cost, e.status.as_str(), e.cause.as_str()),
            (None, "density_unavailable", "failed evolved trial")
        );
    }
    assert!(*a.selected.last().unwrap() < 8);
    let mut invalid = unit(2);
    invalid.1[1] = f64::INFINITY;
    {
        let b = invalid;
        assert_eq!(
            global_screen(&[0.; 2], &b, &c, Execution::default(), |_| constant).unwrap_err(),
            FitError::InvalidCoordinate(1)
        );
    }
    let b = unit(33);
    let msg = "32-dimensional";
    {
        let err = global_screen(&vec![0.; b.0.len()], &b, &c, Execution::default(), |_| {
            constant
        })
        .unwrap_err();
        assert!(format!("{err:?}").contains(msg), "{err:?}");
    }
}
