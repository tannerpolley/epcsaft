//! Extreme seed arithmetic must still reach physical endpoint admission.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::solve_compiled,
    problem::*,
};
use epcsaft_props::HelmholtzModel;
#[path = "common/gibbs.rs"]
#[allow(dead_code)]
mod gibbs;

#[test]
fn boundary_methane_ethane() {
    let m = gibbs::model(&[0, 0]);
    for t in [1., 1.5, 2., 2.5, 3., 4., 5.] {
        let mut a = gibbs::inputs(&m, vec![0.5, 0.5]);
        a.specification.temperature = Intensive::Fixed(t);
        a.specification.pressure = Intensive::Fixed(1e5);
        let r = solve_compiled(&gibbs::compile(&m, gibbs::vle(2, Free), a.clone())).unwrap();
        let state = r.state.as_ref().unwrap();
        let errors = state
            .phases
            .iter()
            .map(|p| (p.composition.iter().sum::<f64>() - 1.).abs())
            .collect::<Vec<_>>();
        eprintln!(
            "{t} K {:?} success={} state={} feed={:?} {:?}",
            errors,
            r.success,
            r.state.is_some(),
            state.feed,
            r.failure
        );
        assert!(
            !r.success
                && errors
                    .iter()
                    .all(|&e| e <= a.policy.tolerances.composition_sum)
        );
        assert!(
            matches!(r.failure, Some(DeclaredError::InvalidInput(ref detail)) if detail.contains("liquid branch not admitted"))
        );
        assert_eq!(state.feed, [0.5, 0.5]);
        if [1., 2.5, 5.].contains(&t) {
            a.specification.pressure = Intensive::Free(Some(1e5));
            let bubble = solve_compiled(&gibbs::compile(
                &m,
                gibbs::vle(2, AmountKind::Pinned(0.)),
                a,
            ))
            .unwrap();
            assert!(
                !matches!(bubble.failure,Some(DeclaredError::InvalidInput(ref detail)) if detail=="invalid split seed")
            );
            assert!(!bubble.success);
        }
    }
}
