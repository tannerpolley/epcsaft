//! Independent-ion molar limit with the simulated inputs of Zhang et al. (2023), Table 7.
mod common;
use epcsaft_props::{
    actions::{IonDiffusivities, PropertyObservable::IndependentIonConductivity},
    density::DensityBranch::Liquid,
};

#[test]
fn salt_molar_limit() {
    let m = common::model(&[0, 1, -1], |_| {});
    let molar = |fraction: f64| {
        let b = m
            .density_actions_with_ions(
                298.,
                25000.,
                &[1. - 2. * fraction, fraction, fraction],
                &[IndependentIonConductivity],
                &[],
                Liquid,
                Some(IonDiffusivities {
                    source_id: "10.1021/acs.jpcb.3c03863/table7",
                    values: &[None, Some(0.83012e-9), Some(1.23344e-9)],
                }),
            )
            .unwrap();
        b.results[0].value.unwrap() / (25000. * fraction)
    };
    let limit = molar(1e-8);
    assert!((limit / 0.007753347407643282 - 1.).abs() < 1e-12);
    assert!((limit / 0.0077537785 - 1.).abs() < 1e-4);
    assert_eq!(limit, molar(2e-8));
}
