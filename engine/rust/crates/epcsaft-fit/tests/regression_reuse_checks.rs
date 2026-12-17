#![forbid(unsafe_code)]
mod support_b;
use epcsaft_eq::declared::{AffineLoading, LoadingCandidate, LoadingReport, SaturationSearch};
use epcsaft_fit::{
    bootstrap::Resample,
    fit::{BootstrapOptions, bootstrap_fit},
    observations::{ObservationStatus::*, *},
};
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily,
    density::DensityBranch::{Liquid, Vapor},
};
use std::sync::Arc;
use support_b::*;
const PRESSURE: f64 = 217800.69494692178;
fn cached(m: &HelmholtzModel, r: &Observation, c: &mut ReferenceCache) -> Prediction {
    predict_with(m, r, Default::default(), Some(c), None)
}
fn thermal(mut p: epcsaft_core::Parameters, active: bool, factor: f64) -> HelmholtzModel {
    p.dispersion_energy_over_k[0] *= factor;
    let a = if active {
        vec![ActiveParameter {
            family: ParameterFamily::DispersionEnergyOverK,
            indices: vec![0],
        }]
    } else {
        vec![]
    };
    HelmholtzModel::with_options(p, a, Some(p3(2)), Default::default()).unwrap()
}
fn binary() -> HelmholtzModel {
    thermal(neutral(2), false, 1.)
}
/// native.regression.density-row-origin
#[test]
fn density_origin() {
    let m = model(&pure(false));
    let r = density(200., PRESSURE, &[1.], Liquid);
    let mut center = predict(&m, &r);
    let v = predict(
        &m,
        &Observation {
            branch: Vapor,
            ..r.clone()
        },
    );
    assert!(v.value.unwrap() < center.value.unwrap());
    let d = [ObservationInputDirection {
        pressure: 1.,
        feed: vec![0.],
        ..Default::default()
    }];
    let action = |p: &Prediction| {
        differentiate_group_with(&m, &[&r], p, None, &d, None, None, &Default::default()).remove(0)
    };
    let cold = differentiate(&m, &r, &d);
    assert_eq!(cold.value.len(), 1);
    assert_eq!(action(&v).value, cold.value);
    center.value = None;
    center.branch = None;
    assert_eq!(action(&center).value, cold.value);
}
/// native.regression.full-solute-refusal
#[test]
fn full_solute_refusal() {
    let m = model(&aqueous());
    let r = Observation {
        kind: K::MeanIonicActivityCoefficient,
        finite_solute_molalities: Some(vec![0., 0.1, 0.1]),
        ..Default::default()
    };
    let p = Prediction::default();
    let e = differentiate_with(&m, &r, &p, &Default::default());
    let a = differentiate_group_with(
        &m,
        &[&r],
        &p,
        None,
        &[Default::default()],
        None,
        None,
        &Default::default(),
    )
    .remove(0);
    assert_ne!(e.status, Available);
    assert_eq!((a.status, a.message), (e.status, e.message));
}
/// native.regression.unbound-reference
#[test]
fn unbound_reference_cache() {
    let m = model(&pure(false));
    let r = density(200., PRESSURE, &[1.], Liquid);
    let mut cache = ReferenceCache::new(&m);
    assert_eq!(cached(&m, &r, &mut cache).value, predict(&m, &r).value);
}
/// native.regression.transplanted-heat
#[test]
fn transplanted_heat_cache() {
    let a = thermal(neutral(2), true, 1.);
    let b = thermal(neutral(2), true, 1.1);
    let r = addition(&a);
    let mut ca = ReferenceCache::new(&a);
    let mut cb = ReferenceCache::new(&b);
    let first = cached(&a, &r, &mut ca);
    let fresh = predict(&b, &r);
    assert_ne!(first.value.unwrap(), fresh.value.unwrap());
    let grad = |m: &HelmholtzModel, p: &Prediction, c: Option<&mut ReferenceCache>| {
        differentiate_group_with(m, &[&r], p, None, &[], None, c, &Default::default()).remove(0)
    };
    let foreign = grad(&a, &first, Some(&mut ca));
    let cold = grad(&b, &fresh, None);
    assert_eq!(foreign.status, Available);
    assert_eq!(cold.status, Available);
    assert_ne!(foreign.value, cold.value);
    assert_ne!(grad(&b, &fresh, Some(&mut ca)).status, Available);
    assert_ne!(cached(&b, &r, &mut ca).status, Available);
    for _ in 0..2 {
        let reused = cached(&b, &r, &mut cb);
        assert_eq!(reused.value, fresh.value);
        assert_eq!(grad(&b, &reused, Some(&mut cb)).value, cold.value);
    }
}
/// native.regression.transplanted-solvent
#[test]
fn transplanted_solvent_cache() {
    let mut p = aqueous();
    let a = model(&p);
    p.k_ij[1] += 0.02;
    p.k_ij[3] += 0.02;
    let b = model(&p);
    let r = Observation {
        kind: K::SolvationGibbsEnergy,
        temperature: 298.15,
        pressure: 1e5,
        composition: vec![1., 0., 0.],
        ion_indices: [1, 2],
        stoichiometry: [1, 1],
        species: vec![1],
        branch: Liquid,
        ..Default::default()
    };
    let mut ca = ReferenceCache::new(&a);
    let mut cb = ReferenceCache::new(&b);
    let old = cached(&a, &r, &mut ca);
    let fresh = predict(&b, &r);
    assert_ne!(old.value.unwrap(), fresh.value.unwrap());
    assert_ne!(cached(&b, &r, &mut ca).status, Available);
    for _ in 0..2 {
        assert_eq!(cached(&b, &r, &mut cb).value, fresh.value);
    }
}
/// native.regression.transplanted-pressure
#[test]
fn transplanted_pressure_cache() {
    let mut p = pure(false);
    let a = model(&p);
    p.dispersion_energy_over_k[0] *= 1.02;
    let b = model(&p);
    let r = Observation {
        kind: K::Stability,
        problem: Some(vapor(&a, vec![1.], 200., 1e5)),
        pressure_reference: Some(saturation(&a, 200., PRESSURE)),
        pressure_ratio: 0.8,
        ..Default::default()
    };
    let q = pressure_reference_row(&r);
    let old = predict(&a, &q);
    let fresh = predict(&b, &q);
    assert_ne!(old.value.unwrap(), fresh.value.unwrap());
    let mut ca = ReferenceCache::new(&a);
    assert_eq!(
        cached(&a, &r, &mut ca).pressure_reference.unwrap().value,
        old.value
    );
    assert_ne!(cached(&b, &r, &mut ca).status, Available);
    assert_eq!(
        cached(&a, &r, &mut ca).pressure_reference.unwrap().value,
        old.value
    );
}
/// native.regression.external-capped-seed
#[test]
fn external_capped_seed() {
    let m = binary();
    let r = addition(&m);
    let mut p = predict(&m, &r);
    assert!(p.value.is_some() && p.final_solved.is_some(), "{p:?}");
    let state = epcsaft_eq::declared::try_solve_compiled(
        &mut epcsaft_eq::nlp::PounceBackend,
        p.compiled.as_ref().unwrap(),
        None,
        &mut Default::default(),
    )
    .unwrap();
    p.saturation = Some(Arc::new(LoadingReport {
        search: SaturationSearch {
            affine: AffineLoading {
                initial: r.problem.as_ref().unwrap().inputs().feed.values.clone(),
                direction: r.composition.clone(),
                lower: 0.,
                upper: r.feed_amount,
                seed: 0.,
                pressure_pa: r.pressure,
            },
            grid: vec![0., r.feed_amount],
            loading_cap: None,
        },
        work_at_entry: Default::default(),
        work: Default::default(),
        first_numerical_failure: None,
        refusal_convergence: None,
        refused_operation: None,
        rejected_loadings: vec![],
        nodes: vec![],
        candidates: vec![LoadingCandidate {
            loading_column: 0,
            state,
            loading: 0.,
            radius: vec![],
            admitted: true,
        }],
        groups: vec![],
        brackets: vec![],
        unresolved: vec![],
        rejected: vec![],
        complete: false,
        accepted: Some(0),
    }));
    p.cap_branch = "saturation_cap".into();
    let actual = predict_with(
        &m,
        &r,
        PredictOptions {
            previous: Some(&p),
            ..Default::default()
        },
        None,
        None,
    );
    assert_eq!(actual.value, p.value);
}
/// native.regression.required-addition-endpoint
#[test]
fn addition_endpoint() {
    let m = binary();
    let r = addition(&m);
    let mut p = predict(&m, &r);
    assert!(p.value.is_some() && p.enthalpy_difference.take().is_some());
    let eval = |p: &Prediction| differentiate_with(&m, &r, p, &Default::default());
    assert_eq!(eval(&p).status, ActionUnavailable);
    p.final_solved = None;
    p.final_compiled = None;
    let g = eval(&p);
    assert_eq!(g.status, ActionUnavailable);
    assert!(g.value.is_empty());
    p.status = ThermochemistryUnavailable;
    p.message = "unavailable initial enthalpy".into();
    let g = eval(&p);
    assert_eq!((g.status, g.message), (p.status, p.message));
    assert!(g.value.is_empty());
}
/// native.regression.actual-solve-declaration
#[test]
fn solve_declaration() {
    let m = binary();
    let mut r = addition(&m);
    r.kind = K::PhaseDensity;
    let p = predict(&m, &r);
    assert!(p.value.is_some());
    let mut other = r.clone();
    other.problem = Some(vapor(&m, vec![1., 1.], 320., 1e5));
    let q = predict(&m, &other);
    assert_eq!(
        q.solved.as_ref().unwrap().state().unwrap().temperature,
        320.
    );
    let reject = |r: &Observation, mut p: Prediction| {
        project_prediction_with(&m, r, &mut p, &Default::default());
        assert_eq!(p.status, CentralSolveUnavailable);
        assert!(p.value.is_none());
    };
    reject(&other, p.clone());
    let mut mixed = p;
    mixed.compiled = q.compiled.clone();
    reject(&r, mixed);
    reject(&r, q);
}
/// native.regression.changed-compiled-feed
#[test]
fn changed_compiled_feed() {
    let m = binary();
    let mut r = addition(&m);
    r.kind = K::PhaseMoleFraction;
    r.species = vec![0];
    let mut changed = r.clone();
    changed.problem = Some(vapor(&m, vec![1.5, 0.5], 300., 1e5));
    let q = predict(&m, &changed);
    let mut cold = predict(&m, &r);
    let warm = predict_with(
        &m,
        &r,
        PredictOptions {
            prepared: q.compiled.clone(),
            start: q.solved.as_deref(),
            ..Default::default()
        },
        None,
        None,
    );
    agree(q.value.unwrap(), 0.75, 1e-12, 0.);
    agree(cold.value.unwrap(), 0.5, 1e-12, 0.);
    assert_eq!(warm.value, cold.value);
    cold.compiled = q.compiled;
    cold.solved = q.solved;
    project_prediction_with(&m, &r, &mut cold, &Default::default());
    assert_eq!(cold.status, CentralSolveUnavailable);
    assert!(cold.value.is_none());
}
/// native.regression.bootstrap-base-coordinates
#[test]
fn bootstrap_coordinates() {
    let p = neutral(3);
    let mut r = intercept(&[300., 310.], &[1.35, 1.395], &[], 0.0045, 1e-12);
    r.groups = vec![0, 1];
    let mut base = fit(&p, &r, &[]).unwrap();
    assert!(base.usable && base.physical.len() == 1);
    base.physical[0] += 0.1;
    assert!(
        bootstrap_fit(
            &p,
            &r,
            &base,
            BootstrapOptions {
                draws: &[Resample::Multiplicities(vec![1, 1])],
                levels: &[0.5],
                starts: None,
                predictions: &[]
            },
            Default::default()
        )
        .is_err()
    );
}
