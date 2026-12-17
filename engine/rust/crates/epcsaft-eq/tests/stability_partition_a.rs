//! Finite-search decisions at the coalescence and discovery publication seams.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::{DriverLimits, solve_compiled},
    nlp::PounceBackend,
    problem::*,
    stability::*,
};
use epcsaft_props::HelmholtzModel;

#[path = "common/gibbs.rs"]
#[allow(dead_code)]
mod gibbs;
use gibbs::*;

#[test]
fn coalesced_binary_tests_the_single_phase_before_recovery() {
    let model = model(&[0, 0]);
    let mut a = inputs(&model, vec![0.3, 0.7]);
    a.specification.temperature = Intensive::Fixed(250.);
    a.specification.pressure = Intensive::Fixed(1e5);
    let c = compile(&model, vle(2, Free), a);
    let mut work = DriverLimits::default();
    let recovery = recovery_stability(&mut PounceBackend, &c, &mut work).unwrap();
    assert!(
        recovery.completed && recovery.no_descent_in_trial_set,
        "{recovery:?}"
    );
    assert_eq!(recovery.parent_declarations, 2);
    assert_eq!(recovery.trial_invocations, 7);
    assert!(work.consumed.evaluations > recovery.parent_work.evaluations);
    let failed = solve_compiled(&c).unwrap();
    let (vanished, restart) =
        vanished_phase_stability(&mut PounceBackend, &failed, 0, &mut work).unwrap();
    assert!(restart.is_none() && vanished.completed && vanished.no_descent_in_trial_set);
    assert_eq!(vanished.parent_declarations, 1);
    assert_eq!(vanished.trial_invocations, 3);
    assert!(
        vanished
            .trials
            .iter()
            .all(|trial| trial.phase.kind == Liquid)
    );
}

#[test]
fn fast_endpoint_cannot_spend_more_than_the_shared_trial_budget() {
    let m = model(&[0]);
    let mut a = inputs(&m, vec![1.]);
    a.specification.temperature = Intensive::Fixed(300.);
    a.specification.pressure = Intensive::Fixed(1e5);
    for (budget, complete) in [(3, false), (4, true)] {
        let options = StabilityOptions {
            mode: StabilitySearchMode::FastTested,
            trial_budget: Some(budget),
            ..Default::default()
        };
        let d = discover_phases(
            &mut PounceBackend,
            &m,
            &a,
            &options,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert_eq!(d.completed(), complete);
        assert_eq!(d.trial_invocations, budget);
        assert_eq!(d.rounds.len(), 2);
        assert_eq!(d.rounds[1].completed, complete);
        assert!(d.candidate.unwrap().success);
        assert_eq!(d.unsearched.contains(&"post-flash stability"), !complete);
    }
}
