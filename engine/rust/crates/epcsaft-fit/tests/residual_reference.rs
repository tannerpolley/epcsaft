use epcsaft_core::{
    numerical_policy::{DENSITY_ANCHOR_LOG_WINDOW, DENSITY_LOWER_FRACTION, DENSITY_UPPER_FRACTION},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_fit::{
    api::{CheckMetric::*, ObservationStatus::*},
    observations::reference::{PressurePoint, ReferenceCache},
    residual::{ResidualForm::*, *},
};
use epcsaft_props::{
    HelmholtzModel, ReactionLogPolynomial, ThermochemistryRecord,
    actions::{PressureActionDirection, PropertyObservable::*},
    density::DensityBranch::*,
    reference::Formula,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
use std::{f64::consts::LN_10, rc::Rc};

#[test]
fn signed_errors_and_slopes() {
    for (form, logged, y, t, s, expected, slope) in [
        (Difference, false, -2., 2., 4., -1., 0.25),
        (Difference, true, -2., -4., 2., 1., 0.5),
        (LogRatio, true, -2., 1., 0., -2., 1.),
        (LogRatio, false, 2., 2., 0., 0., 0.5),
    ] {
        let eval = |v| residual(form, logged, v, t, s).unwrap();
        assert_eq!(eval(y), expected);
        let exact = residual_slope(form, logged, y, s).unwrap();
        assert_eq!(exact, slope);
        // Binary step keeps subtraction exact on linear rows and the
        // centered log truncation below the requested derivative tolerance.
        let h = 2f64.powi(-20);
        let tolerance = 1e-12;
        assert!(((eval(y + h) - eval(y - h)) / (2. * h) - exact).abs() <= tolerance);
    }
}

#[test]
fn log_accuracy_at_both_extremes() {
    let t: f64 = 1e100;
    let y = t * (1. + 1e-12);
    let near = residual(LogRatio, false, y, t, 1.).unwrap();
    assert_eq!(near, ((y - t) / t).ln_1p());
    assert_ne!(near, y.ln() - t.ln());
    assert_eq!(
        residual(LogRatio, false, t, 1e-300, 1.),
        Ok(t.ln() - 1e-300f64.ln())
    );
    assert_eq!(residual(LogRatio, true, -2., 4., 1.), Ok(-2. - 4f64.ln()));
}

#[test]
fn checks_use_native_units_or_decades() {
    for form in [Difference, LogRatio] {
        for logged in [false, true] {
            assert_eq!(
                check_error(AbsoluteDifference, form, logged, -3., -1.),
                Some((-2., 1.))
            );
            let (e, d) = if !logged {
                (2f64.ln() - 8f64.ln(), 0.5)
            } else if form == Difference {
                (-6., 1.)
            } else {
                (2. - 8f64.ln(), 1.)
            };
            assert_eq!(
                check_error(AbsoluteLog10Ratio, form, logged, 2., 8.),
                Some((e / LN_10, d / LN_10))
            );
            for metric in [AbsoluteDifference, AbsoluteLog10Ratio] {
                assert_eq!(check_error(metric, form, logged, f64::INFINITY, 2.), None);
                assert_eq!(check_error(metric, form, logged, 2., f64::NAN), None);
            }
        }
        for bad in [0., -1.] {
            assert_eq!(check_error(AbsoluteLog10Ratio, form, false, bad, 1.), None);
            assert_eq!(check_error(AbsoluteLog10Ratio, form, false, 1., bad), None);
        }
    }
    assert_eq!(
        check_error(AbsoluteLog10Ratio, Difference, true, -3., -1.),
        Some((-2. / LN_10, 1. / LN_10))
    );
    assert_eq!(
        check_error(AbsoluteLog10Ratio, LogRatio, true, -3., -1.),
        None
    );
}

#[test]
fn invalid_declarations_and_predictions() {
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(validate_residual_declaration(Difference, 1., bad).is_err());
        assert!(residual_slope(Difference, false, 1., bad).is_err());
        assert!(validate_residual_declaration(LogRatio, bad, 1.).is_err());
        assert!(residual(LogRatio, false, bad, 1., 1.).is_err());
    }
    assert_eq!(
        residual(LogRatio, false, 0., 1., 1.),
        Err(NonpositiveLogArgument)
    );
    assert_eq!(
        residual(LogRatio, true, -1., 0., 1.),
        Err(NonpositiveLogArgument)
    );
    assert_eq!(residual(Difference, true, f64::NAN, 0., 1.), Err(Nonfinite));
    assert_eq!(
        validate_residual_declaration(Difference, f64::INFINITY, 1.),
        Err(Nonfinite)
    );
}

// Same four-species solvent, salt and probe as the props reference tests.
const T: f64 = 280.;
const P: f64 = 5e6;
const PURE: [f64; 4] = [1., 0., 0., 0.];
const SALT: Formula = Formula {
    ions: [1, 2],
    stoichiometry: [1, 1],
};
fn mixture() -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: ["solvent", "cation", "anion", "probe"]
            .map(String::from)
            .to_vec(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "fully-dissociated-debye-huckel".into(),
        ionic_dispersion_choice: "all-ion-pairs".into(),
        permittivity_choice: "ion-specific-suppression".into(),
        ..Default::default()
    };
    for (i, q) in [0, 1, -1, 0].into_iter().enumerate() {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                index: vec![i],
                field: field.into(),
                identity: format!("{field}{i}"),
                magnitude,
                unit: unit.into(),
            })
        };
        add("charge_number", q as f64, "elementary-charge");
        add("segment_count", 1.5, "dimensionless");
        add("sigma_constant", 3.1, "angstrom");
        add(
            "dispersion_energy_over_k",
            if i == 3 { 320. } else { 340. },
            "kelvin",
        );
        if q == 0 {
            add("molar_mass", 18., "gram / mole");
            add("relative_permittivity", 78., "dimensionless")
        } else {
            add("packing_diameter", 2.6, "angstrom");
            add("debye_huckel_diameter", 2.7, "angstrom");
            add("ion_suppression_coefficient", 1.7, "dimensionless")
        }
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                index: vec![i, j],
                identity: format!("k{i},{j}"),
                magnitude: 0.,
                unit: "dimensionless".into(),
            })
        }
    }
    use epcsaft_props::ideal::{Anchor, Correlation, Form, Interval};
    let interval = Interval {
        lower: 200.,
        upper: 500.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![35.],
                Anchor {
                    t: T,
                    h: 1000.,
                    s: 40.,
                },
            ),
        },
    };
    let thermal = ThermochemistryRecord {
        standard_pressure: 1e5,
        component_intervals: vec![vec![interval]; 4],
        ..Default::default()
    };
    HelmholtzModel::with_options(
        build_parameters(&d).unwrap(),
        vec![],
        Some(thermal),
        Default::default(),
    )
    .unwrap()
}

const POINT: PressurePoint<'static> = PressurePoint {
    temperature: T,
    pressure: P,
    composition: &PURE,
    branch: Liquid,
};

#[test]
fn only_matching_regular_centers_seed_pressure_closure() {
    let model = mixture();
    let mut cache = ReferenceCache::new(&model);
    let center = cache.regular_density(POINT).unwrap();
    assert!(Rc::ptr_eq(&center, &cache.regular_density(POINT).unwrap()));
    let rho = center.root().molar_density;
    let inside = rho * (DENSITY_ANCHOR_LOG_WINDOW.value / 2.).exp();
    assert_eq!(cache.admit_anchor(POINT, &center, inside).unwrap(), inside);
    for sign in [-1., 1.] {
        let edge = rho * (sign * DENSITY_ANCHOR_LOG_WINDOW.value).exp();
        assert_eq!(cache.admit_anchor(POINT, &center, edge).unwrap(), edge);
    }
    let lower = P / (R * T) * DENSITY_LOWER_FRACTION.value;
    let upper = model.molar_density_upper_bound(T, &PURE).unwrap() * DENSITY_UPPER_FRACTION.value;
    for bad in [
        lower / 2.,
        upper * 2.,
        rho * (2. * DENSITY_ANCHOR_LOG_WINDOW.value).exp(),
        f64::NAN,
    ] {
        assert!(cache.admit_anchor(POINT, &center, bad).is_err());
    }
    let state = cache
        .close_density(POINT, false, false, Some(&center))
        .unwrap();
    assert!(state.closed_at(&model, T, P, &PURE));
    assert!(Rc::ptr_eq(
        &state,
        &cache.close_density(POINT, false, false, None).unwrap()
    ));
    for point in [
        PressurePoint {
            temperature: T.next_up(),
            ..POINT
        },
        PressurePoint {
            pressure: P.next_up(),
            ..POINT
        },
        PressurePoint {
            branch: Vapor,
            ..POINT
        },
        PressurePoint {
            branch: Unspecified,
            ..POINT
        },
        PressurePoint {
            composition: &[0.5, 0., 0., 0.5],
            ..POINT
        },
        PressurePoint {
            composition: &[1., -0., 0., 0.],
            ..POINT
        },
    ] {
        assert!(
            cache
                .close_density(point, false, false, Some(&center))
                .is_err()
        );
    }
    let mut changed = model.parameters().clone();
    changed.sigma_constant[0] += 0.1;
    for other in [mixture(), HelmholtzModel::new(changed, vec![]).unwrap()] {
        let mut foreign = ReferenceCache::new(&other);
        foreign.close_density(POINT, false, false, None).unwrap();
        assert!(
            foreign
                .close_density(POINT, false, false, Some(&center))
                .is_err()
        );
    }
}

#[test]
fn reference_keys_include_formula_state_and_law() {
    let model = mixture();
    let mut cache = ReferenceCache::new(&model);
    let solvent = cache.solvent_reference(T, P, &PURE, None).unwrap();
    let salt = cache.solvent_reference(T, P, &PURE, Some(SALT)).unwrap();
    assert!(solvent.formula.is_none() && salt.log_fugacity.is_some());
    assert!(Rc::ptr_eq(
        &salt,
        &cache.solvent_reference(T, P, &PURE, Some(SALT)).unwrap()
    ));
    for formula in [
        Formula {
            ions: [0, 2],
            ..SALT
        },
        Formula {
            stoichiometry: [1, 2],
            ..SALT
        },
    ] {
        assert!(cache.solvent_reference(T, P, &PURE, Some(formula)).is_err());
    }
    let ideal = cache.ideal_properties(T, 1., &PURE).unwrap();
    assert_eq!(ideal.value.unwrap()[3], 35.);
    assert!(Rc::ptr_eq(
        &ideal,
        &cache.ideal_properties(T, 1., &PURE).unwrap()
    ));
    assert!(!Rc::ptr_eq(
        &ideal,
        &cache.ideal_properties(T, 2., &PURE).unwrap()
    ));
    let mut law = ReactionLogPolynomial {
        a: 2.,
        b: T,
        reference_temperature: T,
        temperature_min: 250.,
        temperature_max: 350.,
        standard_state_id: "aqueous".into(),
        ..Default::default()
    };
    let result = cache.reaction_properties(&law, T).unwrap();
    assert_eq!(result.ln_k, 3.);
    assert!(Rc::ptr_eq(
        &result,
        &cache.reaction_properties(&law, T).unwrap()
    ));
    law.a = 3.;
    assert_eq!(cache.reaction_properties(&law, T).unwrap().ln_k, 4.);
    law.temperature_min = T.next_up();
    assert!(cache.reaction_properties(&law, T).is_err());
}

#[test]
fn pressure_columns_preserve_direction_and_observable_order() {
    let model = mixture();
    let mut cache = ReferenceCache::new(&model);
    let mut d = [PressureActionDirection {
        pressure: 1.,
        composition: vec![0.; 4],
        ..Default::default()
    }];
    let a = cache
        .pressure_columns(POINT, &[Pressure, CompressibilityFactor], &d)
        .unwrap();
    assert!(Rc::ptr_eq(
        &a,
        &cache
            .pressure_columns(POINT, &[Pressure, CompressibilityFactor], &d)
            .unwrap()
    ));
    let b = cache
        .pressure_columns(POINT, &[CompressibilityFactor, Pressure], &d)
        .unwrap();
    assert_eq!(b[0].results[0].observable, CompressibilityFactor);
    d[0].pressure = 2.;
    let c = cache
        .pressure_columns(POINT, &[Pressure, CompressibilityFactor], &d)
        .unwrap();
    assert_eq!(c[0].results[0].action, Some(2.));
}
