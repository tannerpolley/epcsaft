use epcsaft_eq::declared::{ReactionLaw, ReactionLogPolynomial, ReactionSpec};
use epcsaft_fit::{
    coordinates::{ReactionCoefficient, ReactionCoordinate},
    observations::{ObservationKind::*, ObservationStatus::*, *},
};
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily, ThermochemistryRecord,
    density::DensityBranch::Liquid,
    ideal::{Anchor, Correlation, Form, Interval},
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
type Input = ObservationInputDirection;
fn model(z: &[i32]) -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: (0..z.len()).map(|i| format!("c{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    if z.iter().any(|&v| v != 0) {
        d.electrolyte_choice = "fully-dissociated-debye-huckel".into();
        d.ionic_dispersion_choice = "all-ion-pairs".into();
        d.permittivity_choice = "ion-specific-suppression".into()
    }
    for (i, &q) in z.iter().enumerate() {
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
        add("segment_count", 2., "dimensionless");
        add("sigma_constant", 3.2 + i as f64 * 0.1, "angstrom");
        add("dispersion_energy_over_k", 340. - 20. * i as f64, "kelvin");
        if q == 0 {
            add("molar_mass", 18. + i as f64, "gram / mole");
            if z.iter().any(|&v| v != 0) {
                add("relative_permittivity", 78., "dimensionless")
            }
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
    let p = build_parameters(&d).unwrap();
    let thermal = ThermochemistryRecord {
        standard_pressure: 1e5,
        formation_references: vec![],
        component_intervals: vec![
            vec![Interval {
                lower: 250.,
                upper: 500.,
                lower_inclusive: true,
                upper_inclusive: true,
                correlation: Correlation {
                    source_pressure: 1e5,
                    form: Form::Polynomial(
                        vec![42.],
                        Anchor {
                            t: 300.,
                            h: 0.,
                            s: 0.
                        }
                    )
                }
            }];
            z.len()
        ],
    };
    HelmholtzModel::with_options(
        p,
        vec![ActiveParameter {
            family: ParameterFamily::DispersionEnergyOverK,
            indices: vec![0],
        }],
        Some(thermal),
        Default::default(),
    )
    .unwrap()
}
fn row(kind: ObservationKind, x: &[f64]) -> Observation {
    Observation {
        kind,
        temperature: 280.,
        pressure: 5e6,
        composition: x.to_vec(),
        branch: Liquid,
        ..Default::default()
    }
}
fn value(m: &HelmholtzModel, r: &Observation) -> f64 {
    let p = predict(m, r);
    assert_eq!(p.status, Available, "{p:?}");
    p.value.unwrap()
}
fn near(a: f64, b: f64, scale: f64, tol: f64) {
    assert!(
        a.is_finite() && b.is_finite() && (a - b).abs() <= tol * scale,
        "{a} vs {b}, scaled gap {}",
        (a - b).abs() / scale
    )
}
// Fourth-order centered difference on a dimensionless path. Compare changes
// in the units of the observable, using the larger center or action magnitude.
fn check(m: &HelmholtzModel, r: &Observation, inputs: &[Input]) {
    let g = differentiate(m, r, inputs);
    assert_eq!(g.status, Available, "{:?} {g:?}", r.kind);
    assert_eq!(g.value.len(), 1 + inputs.len());
    let center = g.central_value.unwrap();
    let theta = m.active_parameter_values()[0];
    for (j, &dy) in g.value.iter().enumerate() {
        let sample = |h: f64| {
            if j == 0 {
                return value(&m.with_active_values(&[theta * (1. + h)]).unwrap(), r);
            }
            let d = &inputs[j - 1];
            let mut a = r.clone();
            a.temperature += h * d.temperature;
            a.pressure += h * d.pressure;
            a.molality += h * d.molality;
            for (v, dv) in a.composition.iter_mut().zip(&d.composition) {
                *v += h * dv
            }
            value(m, &a)
        };
        let h = 0.0005;
        let diff = (8. * (sample(h) - sample(-h)) - (sample(2. * h) - sample(-2. * h))) / (12. * h);
        let action = if j == 0 { dy * theta } else { dy };
        let scale = center.abs().max(action.abs());
        assert!(
            (action - diff).abs()
                <= scale
                    * if spec(r.kind).pressure_closed || spec(r.kind).virial {
                        1e-10
                    } else {
                        1e-9
                    },
            "{:?} axis {j}, {action} vs {diff}, scaled gap {}",
            r.kind,
            (action - diff).abs() / scale
        );
    }
}
fn check_parameter_only(m: &HelmholtzModel, r: &Observation) {
    check(m, r, &[]);
    for input in [temp(), Input::default()] {
        let g = differentiate(m, r, &[input]);
        assert_eq!(g.status, ActionUnavailable, "{:?}", r.kind);
        assert_eq!(g.central_value, Some(value(m, r)));
    }
}
fn temp() -> Input {
    Input {
        temperature: 100.,
        ..Default::default()
    }
}
fn press() -> Input {
    Input {
        pressure: 5e6,
        ..Default::default()
    }
}
fn dx(v: &[f64]) -> Input {
    Input {
        composition: v.to_vec(),
        ..Default::default()
    }
}
#[test]
fn inventory_and_identity() {
    let m = model(&[0]);
    let mut count = 0;
    for (j, k) in ObservationKind::ALL.into_iter().enumerate() {
        assert_eq!(k as usize, j);
        let s = spec(k);
        assert!(!s.unit.is_empty());
        assert_eq!(
            s.direct,
            s.pressure_closed || s.virial || s.electrolyte || s.reference
        );
        assert_eq!(is_direct(k), s.direct);
        assert_eq!(s.mass_basis_allowed, matches!(k, Density | PhaseDensity));
        if s.direct {
            count += 1
        } else if k != LogEquilibriumConstant {
            let p = predict(&m, &row(k, &[1.]));
            assert_eq!(p.status, NotEvaluated);
            assert!(p.message.contains("Stage 3"));
        }
    }
    assert_eq!(count, 20);
    let a = row(SecondVirial, &[1., 0.]);
    let mut b = a.clone();
    b.kind = ThirdVirial;
    b.pressure = 0.;
    assert!(same_state(&a, &b));
    b.composition[1] = -0.;
    assert!(!same_state(&a, &b));
    let mut a = row(MeanIonicActivityCoefficient, &[1., 0., 0.]);
    let mut b = a.clone();
    b.molality = -0.;
    assert!(!same_state(&a, &b));
    a.molality = 1.;
    b.molality = 1.;
    b.kind = OsmoticCoefficient;
    assert!(same_state(&a, &b));
}
#[test]
fn fluid_responses_and_units() {
    let m = model(&[0, 0]);
    use epcsaft_props::PropertyObservable::{
        TotalEnthalpy, TotalIsobaricHeatCapacity, TotalIsochoricHeatCapacity,
    };
    let x = [0.7, 0.3];
    let state = m
        .state_at_pressure(280., 5e6, &x, Liquid, None, true, false, Default::default())
        .unwrap();
    let virials = m.virial_coefficients(280., &x, false, false).unwrap();
    for (kind, expected) in [
        (Density, state.molar_density),
        (
            IsobaricHeatCapacity,
            state.caloric(TotalIsobaricHeatCapacity).unwrap(),
        ),
        (
            IsochoricHeatCapacity,
            state.caloric(TotalIsochoricHeatCapacity).unwrap(),
        ),
        (SpeedOfSound, state.speed_of_sound.unwrap()),
        (
            IsothermalCompressibility,
            state.isothermal_compressibility.unwrap(),
        ),
        (ThermalExpansivity, state.isobaric_expansivity.unwrap()),
        (JouleThomson, state.joule_thomson_coefficient.unwrap()),
        (FeedEnthalpy, state.caloric(TotalEnthalpy).unwrap()),
        (SecondVirial, virials.second),
        (ThirdVirial, virials.third),
    ] {
        let mut r = row(kind, &x);
        near(value(&m, &r), expected, expected.abs(), 1e-12);
        if matches!(kind, SecondVirial | ThirdVirial) {
            check_parameter_only(&m, &r);
        } else {
            let directions = [temp(), dx(&[0.2, -0.2]), press()];
            check(&m, &r, &directions);
            r.mass_basis = true;
            if kind == Density {
                near(value(&m, &r), expected * 0.0183, expected * 0.0183, 1e-12);
                check(&m, &r, &directions)
            } else {
                assert_eq!(validate_declaration(&r, &m), Err(InadmissibleTrial));
            }
        }
    }
}
#[test]
fn excess_and_insertion() {
    let m = model(&[0, 0]);
    for kind in [ExcessEnthalpy, ExcessVolume] {
        let mut r = row(kind, &[0.7, 0.3]);
        r.pure_branches = vec![Liquid; 2];
        check_parameter_only(&m, &r);
    }
    for kind in [InfiniteDilutionActivityCoefficient, HenryConstant] {
        let mut r = row(kind, &[1., 0.]);
        r.species = vec![1];
        let h = m
            .henry_constants(r.temperature, r.pressure, &r.composition, &r.species)
            .unwrap()
            .pop()
            .unwrap();
        let expected = if kind == HenryConstant {
            h.henry_constant_px
        } else {
            h.log_gamma_infinity
        };
        assert_eq!(Some(value(&m, &r)), expected);
        check_parameter_only(&m, &r);
        r.composition = vec![0.8, 0.2];
        assert_eq!(validate(&r, &m), Err(InadmissibleTrial));
    }
}
#[test]
fn ionic_observations() {
    let m = model(&[0, 1, -1, 0]);
    let mut r = row(MeanIonicActivityCoefficient, &[1., 0., 0., 0.]);
    r.ion_indices = [1, 2];
    r.stoichiometry = [1, 1];
    assert_eq!(value(&m, &r), 1.);
    r.molality = 1.;
    let dm = Input {
        molality: 1.,
        ..Default::default()
    };
    for k in [MeanIonicActivityCoefficient, OsmoticCoefficient] {
        r.kind = k;
        check(&m, &r, &[temp(), press(), dm.clone()])
    }
    r.molality = 0.;
    assert_eq!(validate_declaration(&r, &m), Err(InadmissibleTrial));
    r.species = vec![1];
    r.kind = SolvationGibbsEnergy;
    check_parameter_only(&m, &r);
    r.kind = TransferGibbsEnergy;
    r.reference_composition = vec![0., 0., 0., 1.];
    check_parameter_only(&m, &r);
    r.composition = vec![0.96, 0.02, 0.02, 0.];
    for k in [MixtureOsmoticCoefficient, BulkRelativePermittivity] {
        r.kind = k;
        check_parameter_only(&m, &r)
    }
}
#[test]
fn named_reaction() {
    let m = model(&[0]);
    let mut r = row(LogEquilibriumConstant, &[]);
    r.reaction = "conversion".into();
    assert_eq!(predict(&m, &r).status, ThermochemistryUnavailable);
    r.reactions.push(ReactionSpec {
        name: r.reaction.clone(),
        stoichiometry: vec![-1.],
        law: ReactionLaw::Correlation(ReactionLogPolynomial {
            coefficients: [3., -420., 0., 0., 0., 0.],
            reference_temperature: 300.,
            temperature_min: 250.,
            temperature_max: 500.,
            standard_state_id: "source".into(),
        }),
        reference: None,
    });
    assert_eq!(value(&m, &r), 1.5);
    check(&m, &r, &[temp()]);
    let input = Input {
        reaction: Some(ReactionCoordinate {
            name: r.reaction.clone(),
            coefficient: ReactionCoefficient::B,
            ..Default::default()
        }),
        ..Default::default()
    };
    let g = differentiate(&m, &r, &[input]);
    near(g.value[1], 1. / r.temperature, 1. / r.temperature, 1e-12)
}
#[test]
fn refusal_retains_valid_center() {
    let salt = model(&[0, 1, -1]);
    let model = model(&[0]);
    let m = HelmholtzModel::new(model.parameters().clone(), vec![]).unwrap();
    let mut r = row(Density, &[1.]);
    assert_eq!(predict(&model, &r).requested_tolerance_met, None);
    let g = differentiate(
        &model,
        &r,
        &[Input {
            molality: 1.,
            ..Default::default()
        }],
    );
    assert_eq!(g.status, ActionUnavailable);
    assert_eq!(g.central_value, Some(value(&model, &r)));
    let mut brine = row(Density, &[0.96, 0.02, 0.02]);
    brine.mass_basis = true;
    assert_eq!(predict(&salt, &brine).status, MissingMolarMass);
    brine.mass_basis = false;
    brine.kind = SpeedOfSound;
    assert_eq!(predict(&salt, &brine).status, MissingMolarMass);
    r.kind = IsobaricHeatCapacity;
    assert_eq!(predict(&m, &r).status, ThermochemistryUnavailable);
    r.composition = vec![0.5];
    assert_eq!(validate(&r, &m), Err(InadmissibleTrial));
    r.scale = -1.;
    assert_eq!(project_prediction(&r, 2.).status, InadmissibleTrial);
    r.form = ResidualForm::LogRatio;
    r.observed = 1.;
    let p = project_prediction(&r, -1.);
    assert_eq!(p.status, NonpositiveLogArgument);
    assert_eq!(p.value, Some(-1.));
    assert_eq!(p.residual, None);
}

#[test]
fn exact_support_and_group_refusals() {
    let m = model(&[0, 0]);
    let x = [1., 0.];
    let mut h = row(HenryConstant, &x);
    h.species = vec![1];
    assert_eq!(
        differentiate(&m, &h, &[dx(&[-1., 1.])]).status,
        ActionUnavailable
    );
    let mut mix = row(ExcessVolume, &x);
    mix.pure_branches = vec![Liquid, Default::default()];
    assert_eq!(value(&m, &mix), 0.);
    mix.pure_branches.reverse();
    assert_eq!(validate(&mix, &m), Err(InadmissibleTrial));
    let group = differentiate_group(
        &m,
        &[row(SecondVirial, &x), row(ThirdVirial, &x)],
        &[press()],
    );
    for g in group {
        assert_eq!(g.status, ActionUnavailable);
        assert!(g.central_value.is_some());
        assert_eq!(g.virial_columns.len(), 1);
    }
    let mut bad = row(MeanIonicActivityCoefficient, &[1., 0., 0.]);
    let m = model(&[0, 1, -1]);
    bad.ion_indices = [1, 2];
    bad.stoichiometry = [1, 1];
    bad.molality = 1.;
    bad.finite_solute_molalities = Some(vec![0., 1., 1.]);
    assert_eq!(differentiate(&m, &bad, &[temp()]).status, ActionUnavailable);
    for values in [[0., 1., 2.], [0., 2., 2.]] {
        bad.finite_solute_molalities = Some(values.to_vec());
        assert_eq!(validate_declaration(&bad, &m), Err(InadmissibleTrial));
    }
    bad.finite_solute_molalities = Some(vec![0., 1., 1.]);
    bad.stoichiometry = [1, 2];
    assert_eq!(validate(&bad, &m), Err(InadmissibleTrial));
}

#[test]
fn mixed_salt_formula_tracks_the_cation_in_either_slot() {
    let m = model(&[0, 1, -1, 1]);
    let mut r = row(MeanIonicActivityCoefficient, &[1., 0., 0., 0.]);
    r.stoichiometry = [1, 1];
    r.molality = 1.;
    r.finite_solute_molalities = Some(vec![0., 1., 3., 2.]);
    for ions in [[1, 2], [2, 1]] {
        r.ion_indices = ions;
        assert_eq!(validate_declaration(&r, &m), Ok(()));
    }
    r.molality = 3.;
    assert_eq!(validate_declaration(&r, &m), Err(InadmissibleTrial));
}
