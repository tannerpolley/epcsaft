use epcsaft_core::{convergence::*, numerical_policy::*, trace::*};
#[test]
fn stop_precedence() {
    let c = |r, f, k, a, b| classify(r, &ASSOCIATION_RESIDUAL, f, k, true, a, b);
    for (r, f, k, a) in [
        (f64::NAN, None, None, None),
        (0.0, Some(f64::INFINITY), None, None),
        (0.0, None, Some(f64::NAN), None),
        (0.0, None, None, Some(f64::NEG_INFINITY)),
    ] {
        assert_eq!(c(r, f, k, a, true), Stop::Nonfinite)
    }
    assert_eq!(c(1.0, Some(1.0), None, None, true), Stop::Converged);
    assert_eq!(
        c(ASSOCIATION_RESIDUAL.value, Some(1.0), None, None, false),
        Stop::Converged
    );
    assert_eq!(
        c(FLOOR_MARGIN.value, Some(1.0), None, None, false),
        Stop::ConvergedToFloor
    );
    assert_eq!(c(1.0, None, None, None, false), Stop::BudgetExhausted);
    assert_eq!(c(1.0, None, Some(1.0), None, false), Stop::Stalled);
    assert_eq!(
        classify(
            1.0,
            &ASSOCIATION_RESIDUAL,
            None,
            Some(0.0),
            false,
            None,
            false
        ),
        Stop::Stalled
    )
}
#[test]
fn history_slides_and_rejects_nonfinite() {
    let mut h = ResidualHistory::default();
    h.push(0.0).unwrap();
    for i in 0..STALL_WINDOW.value as i32 {
        h.push(2.0_f64.powi(-i)).unwrap()
    }
    assert_eq!(h.contraction(), None);
    assert!(h.push(f64::NAN).is_err());
    h.push(2.0_f64.powi(-(STALL_WINDOW.value as i32))).unwrap();
    assert_eq!(h.contraction(), Some(0.5));
    h.clear();
    assert_eq!(h.contraction(), None)
}
#[test]
fn first_warning_and_latest_observation() {
    let mut r = NumericalRank {
        basis: "site".into(),
        dimension: 2,
        rank: 1,
        ..Default::default()
    };
    observe_conditioning(
        &mut r,
        ConditioningObservation {
            error: f64::INFINITY,
            ..Default::default()
        },
        &[1.0],
    );
    let mut records = vec![];
    retain_rank(&mut records, &r, &[], Some(4));
    r.rank = 2;
    observe_conditioning(
        &mut r,
        ConditioningObservation {
            cause: "ok".into(),
            ..Default::default()
        },
        &[0.0],
    );
    retain_rank(&mut records, &r, &[], Some(5));
    assert_eq!(records.len(), 1);
    let first = records[0].first_conditioning_warning.as_ref().unwrap();
    assert_eq!(first.coordinates, [1.0]);
    assert_eq!(first.stage, Some(4));
    assert_eq!(first.rank, 1);
    assert_eq!(first.cause, "nonfinite_projection");
    assert_eq!(records[0].observation.rank, 2);
    assert_eq!(records[0].observation.cause, "ok");
    assert_eq!(r.first_conditioning_warning.unwrap().stage, None)
}
#[test]
fn trace_restores_parent_and_preserves_failure() {
    let mut trace = Trace::default();
    trace
        .with_span("outer", |t| {
            let result: Result<(), _> = t.with_span("inner", |t| {
                assert!(t.nested("outer"));
                Err(Failure::Convergence(Box::new(refusal(
                    "first".into(),
                    WorkLimit::Attempts,
                ))))
            });
            assert!(result.is_err());
            t.probe("after", &[1.0], 1, "recovered");
            Ok(())
        })
        .unwrap();
    assert_eq!(trace.current, None);
    assert_eq!(trace.events[0].span, 0);
    assert!(trace.spans[0].completed);
    assert!(!trace.spans[1].completed);
    let first = &mut trace.spans[1].convergence;
    retain_failure(first, &Failure::Arithmetic("later"), "inner");
    assert_eq!(first.as_ref().unwrap().cause, "first");
    assert!(describe(first.as_ref().unwrap()).contains("residual nan against absent 0"))
}
#[test]
fn shared_and_independent_work() {
    let mut work = CalculationWork {
        limit: Some(Limit {
            units: 3,
            boundary: None,
        }),
        ..Default::default()
    };
    work.equilibrium_entry();
    work.with_density(|w| {
        w.energy_evaluation();
        let (_, delta) = w.with_scope(None, |w| w.with_density(|w| w.energy_evaluation()));
        assert_eq!((delta.root_calls, delta.root_evaluations), (1, 1));
        assert!(w.stop_at("first"));
        assert!(w.stop_at("later"));
        w.with_scope(
            Some(Limit {
                units: 1,
                boundary: None,
            }),
            |inner| {
                assert!(!inner.stopped());
                inner.energy_evaluation();
                assert_eq!(inner.counts.root_evaluations, 0);
                assert!(inner.stop_at("inner"))
            },
        );
    });
    assert_eq!(work.units(), 3);
    assert_eq!(work.limit.unwrap().boundary, Some("first"));
    assert_eq!(work.counts.density_depth, 0);
    assert_eq!(work.counts.root_evaluations, 2);
    let mut independent = CalculationWork::default();
    independent.equilibrium_entry();
    assert_eq!(independent.units(), 0)
}
#[test]
fn derivative_allowance_and_nonfinite() {
    let check =
        |plus, floor, h| difference_check("d".into(), 0.0, plus, 0.0, floor, 0.0, h, 1.0, 1.0);
    assert_eq!(check(0.0, 0.0, 1.0).unwrap().ratio, 0.0);
    assert_eq!(check(1.0, 0.0, 1.0).unwrap().ratio, f64::INFINITY);
    assert_eq!(check(1.0, 1.0, 1.0).unwrap().status, "passed");
    assert_eq!(check(f64::NAN, 1.0, 1.0).unwrap().status, "nonfinite");
    assert!(check(1.0, 0.0, 0.0).is_err())
}
