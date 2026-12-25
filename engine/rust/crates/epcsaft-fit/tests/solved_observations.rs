#![forbid(unsafe_code)]
use epcsaft_eq::declared::{
    AmountKind::{self, Free, Pinned},
    CompiledModel, DeclaredInputs, DeclaredProblem, DeclaredTopology, DriverLimits,
    EquilibriumPolicy, Feed, FeedKind, Intensive, ModelKind,
    PhaseKind::{self, Liquid, Vapor},
    PhaseSpec, Species, Specification, Tolerances, prepare_supplied_trials,
};
use epcsaft_fit::observations::{ObservationKind::*, ObservationStatus::*, *};
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily, ThermochemistryRecord,
    density::DensityBranch,
    ideal::{Anchor, Correlation, Form, Interval},
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
fn fluid(n: usize) -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: (0..n).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..n {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };

        add("charge_number", 0., "elementary-charge");
        add("segment_count", [1., 1.6069][i.min(1)], "dimensionless");
        add("sigma_constant", [3.7039, 3.5206][i.min(1)], "angstrom");
        add(
            "dispersion_energy_over_k",
            [150.03, 191.42][i.min(1)],
            "kelvin",
        );
        add("molar_mass", [16.04, 30.07][i.min(1)], "gram / mole");
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                index: vec![i, j],
                identity: format!("k{i},{j}"),
                magnitude: 0.,
                unit: "dimensionless".into(),
            });
        }
    }
    thermal(build_parameters(&d).unwrap(), n)
}
fn phase(kind: PhaseKind, amount: AmountKind, support: &[usize]) -> PhaseSpec {
    PhaseSpec {
        name: format!("{kind:?}"),
        kind,
        amount,
        support: support.to_vec(),
        composition_guess: vec![],
        packing_guess: None,
    }
}
fn vle(n: usize, amount: AmountKind) -> DeclaredTopology {
    let s = (0..n).collect::<Vec<_>>();
    DeclaredTopology::new(phase(Liquid, Free, &s), vec![phase(Vapor, amount, &s)]).unwrap()
}
fn inputs(m: &HelmholtzModel, values: Vec<f64>) -> DeclaredInputs {
    let f = &m.parameters().fixed;
    DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: f
            .charge_number
            .iter()
            .enumerate()
            .map(|(i, &charge)| Species {
                id: format!("s{i}"),
                charge,
                molar_mass_kg_per_mol: f.molar_mass_kg_per_mol.get(i).copied().filter(|v| *v > 0.),
            })
            .collect(),
        specification: Specification {
            temperature: Intensive::Fixed(280.),
            pressure: Intensive::Fixed(5e6),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values,
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        source_reference: None,
        solids: vec![],
        loading: None,
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: 1e-10,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
        limits: Default::default(),
    }
}
fn binary(m: &HelmholtzModel, pressure: f64) -> DeclaredProblem {
    let mut a = inputs(m, vec![2., 2.]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(pressure);
    DeclaredProblem::new(vle(2, Free), a).unwrap()
}
fn thermal(p: epcsaft_core::parameters::Parameters, n: usize) -> HelmholtzModel {
    let thermal = ThermochemistryRecord {
        standard_pressure: 1e5,
        formation_references: vec![],
        component_intervals: vec![
            vec![Interval {
                lower: 80.,
                upper: 600.,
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
            n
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
fn liquid(m: &HelmholtzModel, values: Vec<f64>, t: f64, p: f64) -> DeclaredProblem {
    let mut a = inputs(m, values);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(p);
    DeclaredProblem::new(
        DeclaredTopology::new(
            phase(Liquid, Free, &(0..a.species.len()).collect::<Vec<_>>()),
            vec![],
        )
        .unwrap(),
        a,
    )
    .unwrap()
}
fn row(p: &DeclaredProblem, kind: ObservationKind) -> Observation {
    Observation {
        kind,
        problem: Some(p.clone()),
        species: vec![0],
        denominator_phase: 1,
        denominator_species: vec![1],
        ..Default::default()
    }
}
fn value(p: &Prediction) -> f64 {
    assert_eq!(p.status, Available, "{p:?}");
    p.value.unwrap()
}
fn fd(m: &HelmholtzModel, r: &Observation, g: f64, h: f64) {
    let [a, b, c, d] = [-2., -1., 1., 2.].map(|k| {
        let model = m
            .with_active_values(&[m.active_parameter_values()[0] + h * k])
            .unwrap();
        value(&predict(&model, r))
    });
    let derivative = (a - 8. * b + 8. * c - d) / (12. * h);
    check_fd(r.kind, g, derivative);
}
fn check_fd(kind: ObservationKind, g: f64, derivative: f64) {
    let err = (g - derivative).abs() / g.abs().max(derivative.abs());
    eprintln!(
        "{:?} exact {g:e}, FD {derivative:e}, relative {err:e}",
        kind
    );
    assert!(err <= 1e-9);
}
#[test]
fn equilibrium_projection_and_batch() {
    let m = fluid(2);
    let problem = binary(&m, 1e6);
    let mut rows = [
        PhaseDensity,
        PhaseMoleFraction,
        PhaseFraction,
        PartialPressure,
        PhaseAmountRatio,
        PhaseConcentration,
    ]
    .map(|k| row(&problem, k))
    .to_vec();
    rows[0].mass_basis = true;
    let mut log = row(&problem, LogLinear);
    log.log_terms = vec![(1., rows[1].clone()), (-1., rows[2].clone())];
    rows.push(log);
    let p = predict(&m, &rows[0]);
    value(&p);
    let gradients = differentiate_group_with(
        &m,
        &rows.iter().collect::<Vec<_>>(),
        &p,
        None,
        &[ObservationInputDirection {
            pressure: 1.,
            ..Default::default()
        }],
        None,
        None,
        &Default::default(),
    );
    for (r, g) in rows.iter().zip(gradients) {
        assert_eq!(g.status, Available, "{:?} {g:?}", r.kind);
        assert_eq!(g.value.len(), 2);
        fd(&m, r, g.value[0], 0.015);
    }
}
#[test]
fn thermal_and_activity() {
    let m = fluid(2);
    let problem = liquid(&m, vec![3., 1.], 155., 5e6);
    for k in [
        SystemEnthalpy,
        EquilibriumIsobaricHeatCapacity,
        PhaseSolventActivity,
        PhaseSoluteActivity,
    ] {
        let mut r = row(&problem, k);
        if k == PhaseSoluteActivity {
            r.species = vec![1];
            r.solvent = Some(0);
            r.negative_log10 = true
        }
        let p = predict(&m, &r);
        value(&p);
        let g = differentiate_with(&m, &r, &p, &Default::default());
        assert_eq!(g.status, Available, "{k:?} {g:?}");
        fd(&m, &r, g.value[0], 0.025);
    }
}
#[test]
fn stability_evidence() {
    let m = nonthermal();
    let problem = liquid(&m, vec![1., 1.], 350., 5e6);
    let mut r = row(&problem, Stability);
    r.pressure_reference = Some(problem.clone());
    let mut trial = phase(Liquid, Free, &[0, 1]);
    trial.composition_guess = vec![0.3, 0.7];
    let bank =
        prepare_supplied_trials(&CompiledModel::Helmholtz(m.clone()), 350., &[trial]).unwrap();
    let p = predict_with(
        &m,
        &r,
        PredictOptions {
            supplied: Some(bank.into()),
            ..Default::default()
        },
        None,
        None,
    );
    assert_eq!(value(&p), 0.);
    assert!(p.supplied_available, "{:?}", p.supplied_stability);
    assert!(p.supplied_stability.as_ref().unwrap().trials[0].quantities["tpd_over_rt"] > 0.);
    let g = differentiate_with(&m, &r, &p, &Default::default());
    assert_eq!(g.value, vec![0.]);
    r.observed = 1.;
    assert_eq!(validate(&r, &m), Err(InadmissibleTrial));
}
fn bubble(m: &HelmholtzModel) -> DeclaredProblem {
    let mut a = inputs(m, vec![1., 0.37]);
    a.specification.temperature = Intensive::Fixed(180.);
    a.specification.pressure = Intensive::Free(None);
    DeclaredProblem::new(vle(2, Pinned(0.)), a).unwrap()
}
#[test]
fn addition_endpoints() {
    let m = fluid(2);
    let seed = bubble(&m);
    let bubble = row(&seed, EquilibriumPressure);
    let pressure = value(&predict(&m, &bubble));
    let problem = liquid(&m, vec![1., 0.], 180., pressure);
    let mut r = row(&problem, AdditionEnthalpy);
    r.temperature = 180.;
    r.pressure = pressure;
    r.composition = vec![0., 1.];
    r.feed_amount = 0.37;
    r.branch = DensityBranch::Liquid;
    r.final_problem = Some(liquid(&m, vec![1., 0.37], 180., pressure));
    let mut cache = ReferenceCache::new(&m);
    let p = predict_with(&m, &r, Default::default(), Some(&mut cache), None);
    value(&p);
    let second = predict_with(&m, &r, Default::default(), Some(&mut cache), None);
    assert!(std::sync::Arc::ptr_eq(
        p.solved.as_ref().unwrap(),
        second.solved.as_ref().unwrap()
    ));
    let g = differentiate_with(&m, &r, &p, &Default::default());
    assert_eq!(g.status, Available, "{g:?}");
    fd(&m, &r, g.value[0], 0.001);
    assert_eq!(
        differentiate(
            &m,
            &r,
            &[ObservationInputDirection {
                temperature: 1.,
                ..Default::default()
            }]
        )
        .status,
        ActionUnavailable
    );
    let mut bad = r.clone();
    bad.feed_amount = 0.38;
    assert_eq!(validate(&bad, &m), Err(InadmissibleTrial));
    r.kind = SaturationCappedAdditionEnthalpy;
    r.final_problem = Some(seed);
    r.loading_bounds = [0.25, 0.5];
    r.loading_grid = vec![0.25, 0.30, 0.35, 0.40, 0.45, 0.5];
    r.loading_cap = 0.45;
    r.basis_amount = 1.;
    let p = predict(&m, &r);
    value(&p);
    assert_eq!(p.cap_branch, "saturation_cap");
    let g = differentiate_with(&m, &r, &p, &Default::default());
    assert_eq!(g.status, Available, "{g:?}");
    fd(&m, &r, g.value[0], 0.001);
    r.loading_cap = 0.30;
    let source = predict(&m, &r);
    value(&source);
    assert_eq!(source.cap_branch, "source_cap");
    assert_eq!(source.added_amount, Some(0.30));
    let g = differentiate_with(&m, &r, &source, &Default::default());
    assert_eq!(g.status, Available, "{g:?}");
    fd(&m, &r, g.value[0], 0.001);
    r.loading_cap = p.saturation_loading.unwrap();
    let p = predict(&m, &r);
    value(&p);
    assert_eq!(
        differentiate_with(&m, &r, &p, &Default::default()).status,
        ActionUnavailable
    );
}
#[test]
fn denied_work_and_wrong_center() {
    let m = fluid(2);
    let r = row(&bubble(&m), EquilibriumPressure);
    let mut limits = DriverLimits::default();
    limits.remaining.evaluations = 1;
    let p = predict_with(&m, &r, Default::default(), None, Some(&mut limits));
    assert_eq!(p.status, CentralSolveUnavailable);
    assert_eq!(limits.consumed.evaluations, 1);
    assert!(p.refusal_convergence.is_some());
    let p = predict(&m, &r);
    value(&p);
    assert_eq!(
        differentiate_with(&fluid(2), &r, &p, &Default::default()).status,
        ActionUnavailable
    );
}
fn nonthermal() -> HelmholtzModel {
    let m = fluid(2);
    HelmholtzModel::new(m.parameters().clone(), m.active_parameters().to_vec()).unwrap()
}
#[test]
fn coupled_liquid_links() {
    let mut params = fluid(2).parameters().clone();
    params.k_ij = vec![0., 0.5, 0.5, 0.];
    let m = thermal(params, 2);
    let mut a = inputs(&m, vec![1., 1.]);
    a.specification.temperature = Intensive::Fixed(135.);
    let mut left = phase(Liquid, Free, &[0, 1]);
    left.composition_guess = vec![0.99, 0.01];
    let mut right = left.clone();
    right.name = "second".into();
    right.composition_guess.reverse();
    let p = DeclaredProblem::new(DeclaredTopology::new(left, vec![right]).unwrap(), a).unwrap();
    let c = Countercurrent {
        stages: vec![p; 2],
        fixed_feeds: vec![vec![1., 1.]; 2],
        aqueous_transfer: vec![vec![0.2, 0.], vec![0., 0.11]],
        organic_transfer: vec![vec![0.1, 0.], vec![0., 0.07]],
        link_tolerance: 1e-12,
        max_sweeps: 20,
        volume_m3: 0.005,
    };
    let mut r = Observation {
        kind: CountercurrentConcentration,
        countercurrent: Some(c),
        species: vec![1],
        ..Default::default()
    };
    let p = predict(&m, &r);
    value(&p);
    assert!(p.convergence.as_ref().unwrap().residual <= 1e-12);
    let warm = predict_with(
        &m,
        &r,
        PredictOptions {
            previous: Some(&p),
            ..Default::default()
        },
        None,
        None,
    );
    assert!((value(&warm) - value(&p)).abs() < 1e-10);
    for prediction in [&p, &warm] {
        assert_eq!(prediction.stages.len(), 2);
        for stage in &prediction.stages {
            let solved = stage.solved.as_ref().unwrap();
            let state = solved.state().unwrap();
            assert!(state.temperature.is_finite() && state.pressure.is_finite());
            assert_eq!(state.phases.len(), 2);
            for phase in &state.phases {
                assert!(phase.amount.is_finite() && phase.volume.recip().is_finite());
                assert_eq!(phase.composition.len(), 2);
                assert!(phase.composition.iter().all(|x| x.is_finite()));
            }
            let diagnostics = solved.diagnostics();
            for rows in [
                &diagnostics.raw_residuals,
                &diagnostics.classified_residuals,
            ] {
                assert!(!rows.is_empty() && rows.iter().all(|r| r.is_finite()));
            }
        }
    }
    assert_eq!(warm.convergence.unwrap().iterations, 1);
    let g = differentiate_with(&m, &r, &p, &Default::default());
    assert_eq!(g.status, Available, "{g:?}");
    fd(&m, &r, g.value[0], 0.025);
    r.countercurrent.as_mut().unwrap().max_sweeps = 1;
    let failed = predict(&m, &r);
    assert_eq!(failed.status, CentralSolveUnavailable);
    assert!(failed.refusal_convergence.unwrap().residual > 1e-12);
}
#[test]
fn pure_saturation() {
    let m = fluid(1);
    let mut a = inputs(&m, vec![1.]);
    a.specification.temperature = Intensive::Fixed(150.);
    a.specification.pressure = Intensive::Free(Some(1e6));
    let p = DeclaredProblem::new(vle(1, Pinned(0.)), a).unwrap();
    let mut r = row(&p, EnthalpyOfVaporization);
    r.phase = 1;
    r.denominator_phase = 0;
    let y = predict(&m, &r);
    assert!(value(&y) > 0.);
    let g = differentiate_with(&m, &r, &y, &Default::default());
    assert_eq!(g.status, Available, "{g:?}");
    fd(&m, &r, g.value[0], 0.02);
    let pressure = row(&p, EquilibriumPressure);
    let sat = predict(&m, &pressure);
    let mut a = p.inputs().clone();
    a.specification.temperature = Intensive::Free(Some(150.));
    a.specification.pressure = Intensive::Fixed(value(&sat));
    let t = row(
        &DeclaredProblem::new(p.topology().clone(), a).unwrap(),
        EquilibriumTemperature,
    );
    let y = predict(&m, &t);
    assert!((value(&y) - 150.).abs() < 1e-9);
    let g = differentiate_with(&m, &t, &y, &Default::default());
    assert_eq!(g.status, Available, "{g:?}");
    fd(&m, &t, g.value[0], 0.02);
}
#[test]
fn association_site() {
    let mut params = fluid(2).parameters().clone();
    let f = std::sync::Arc::make_mut(&mut params.fixed);
    f.site_component = vec![0, 0];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, 1, 1, 0];
    params.association_energy_over_k = vec![0., 1800., 1800., 0.];
    params.association_volume = vec![0., 0.03, 0.03, 0.];

    let m = thermal(params, 2);
    let p = liquid(&m, vec![3., 1.], 280., 5e6);
    let mut r = row(&p, AssociationSiteFraction);
    r.site = Some(0);
    let y = predict(&m, &r);
    assert!((0.0..1.0).contains(&value(&y)));
    let g = differentiate_with(&m, &r, &y, &Default::default());
    assert_eq!(g.status, Available, "{g:?}");
    fd(&m, &r, g.value[0], 0.02);
}
#[test]
fn permittivity_feed_action() {
    let m = salt();
    let p = liquid(&m, vec![2., 0.1, 0.1, 1.], 280., 5e6);
    let r = row(&p, PhaseBulkRelativePermittivity);
    let g = differentiate(
        &m,
        &r,
        &[ObservationInputDirection {
            feed: vec![1., 0., 0., 0.],
            ..Default::default()
        }],
    );
    assert_eq!(g.status, Available, "{g:?}");
    let [a, b, c, d] = [-2., -1., 1., 2.].map(|k| {
        value(&predict(
            &m,
            &row(
                &liquid(&m, vec![2. + k * 1e-3, 0.1, 0.1, 1.], 280., 5e6),
                r.kind,
            ),
        ))
    });
    let fd = (a - 8. * b + 8. * c - d) / 0.012;
    check_fd(r.kind, g.value[1], fd);
}
#[test]
fn calibrated_cell() {
    use epcsaft_fit::coordinates::{
        CalibrationLaws, Coordinate, CoordinateSet, ReactionCoordinate, ReactionLogPolynomial,
    };
    let m = fluid(2);
    let p = liquid(&m, vec![3., 1.], 155., 5e6);
    let mut r = row(&p, CellPotential);
    r.electron_count = 2.;
    r.reaction = "cell".into();
    let mut solute = row(&p, PhaseSoluteActivity);
    solute.solvent = Some(0);
    solute.species = vec![1];
    r.log_terms = vec![(1., solute), (-1., row(&p, PhaseSolventActivity))];
    let laws = CalibrationLaws::from([(
        "cell".into(),
        ReactionLogPolynomial {
            a: 1.,
            b: 20.,
            reference_temperature: 300.,
            temperature_min: 100.,
            temperature_max: 500.,
            standard_state_id: "cell".into(),
            ..Default::default()
        },
    )]);
    let eval = |m: &HelmholtzModel| {
        predict_with(
            m,
            &r,
            PredictOptions {
                calibration_laws: Some(&laws),
                ..Default::default()
            },
            None,
            None,
        )
    };
    let y = eval(&m);
    value(&y);
    let chart = CoordinateSet {
        coordinates: vec![Coordinate {
            reaction: Some(ReactionCoordinate {
                name: "cell".into(),
                ..Default::default()
            }),
            ..Default::default()
        }],
        ..Default::default()
    };
    let g = differentiate_group_with(&m, &[&r], &y, Some(&chart), &[], None, None, &laws).remove(0);
    assert_eq!(g.status, Available, "{g:?}");
    let [a, b, c, d] = [-2., -1., 1., 2.].map(|k| {
        value(&eval(
            &m.with_active_values(&[m.active_parameter_values()[0] + 0.02 * k])
                .unwrap(),
        ))
    });
    let fd = (a - 8. * b + 8. * c - d) / 0.24;
    check_fd(r.kind, g.value[0], fd);
    use epcsaft_core::physical_constants::{
        GAS_CONSTANT_J_PER_MOL_K as R, MOLAR_CHARGE_C_PER_MOL as F,
    };
    assert!((g.value[1] - 155. * R / (2. * F)).abs() < 1e-14);
}
fn salt() -> HelmholtzModel {
    let z = [0, 1, -1, 0];
    let mut d = ParameterDocument {
        component_ids: (0..z.len()).map(|i| format!("c{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "fully-dissociated-debye-huckel".into(),
        ionic_dispersion_choice: "all-ion-pairs".into(),
        permittivity_choice: "ion-specific-suppression".into(),
        ..Default::default()
    };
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
    let p = build_parameters(&d).unwrap();
    HelmholtzModel::new(
        p,
        vec![ActiveParameter {
            family: ParameterFamily::DispersionEnergyOverK,
            indices: vec![0],
        }],
    )
    .unwrap()
}
use epcsaft_eq::declared::{
    NeutralReference, ReactionLaw, ReactionReference, ReactionSpec, ReferenceSourceBasis, SolidSpec,
};
#[test]
fn solid_face() {
    let m = salt();
    let parent = liquid(&m, vec![2., 0.1, 0.1, 1.], 280., 5e6);
    for (kind, amount) in [(SolidAmount, Free), (SolidSaturationIndex, Pinned(0.))] {
        let mut a = parent.inputs().clone();
        a.source_reference = Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0., 1., 1., 1.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![],
        });
        a.solids.push(SolidSpec {
            cage: None,
            dissolution: ReactionSpec {
                name: "salt".into(),
                stoichiometry: vec![0., 1., 1., 0.],
                law: ReactionLaw::EquilibriumConstant(0.01),
                reference: Some(ReactionReference {
                    reference_pressure_pa: Some(5e6),
                    source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                }),
            },
            amount,
            molar_volume_m3_per_mol: 2.7e-5,
            pressure_min_pa: Some(1e5),
            pressure_max_pa: Some(6e6),
        });
        let p = DeclaredProblem::new(parent.topology().clone(), a).unwrap();
        let r = row(&p, kind);
        let y = predict(&m, &r);
        assert!(value(&y) > 0.);
        let g = differentiate_with(&m, &r, &y, &Default::default());
        assert_eq!(g.status, Available, "{g:?}");
        fd(&m, &r, g.value[0], 0.04);
        let opposite = if kind == SolidAmount {
            SolidSaturationIndex
        } else {
            SolidAmount
        };
        assert_eq!(validate(&row(&p, opposite), &m), Err(InadmissibleTrial));
    }
}
#[test]
fn reactive_directions() {
    let m = nonthermal();
    let parent = liquid(&m, vec![1., 1.], 350., 5e6);
    let make = |delta: f64| {
        let mut a = parent.inputs().clone();
        a.reactions.push(ReactionSpec {
            name: "iso".into(),
            stoichiometry: vec![-1., 1.],
            law: ReactionLaw::EquilibriumConstant(delta.exp()),
            reference: None,
        });
        row(
            &DeclaredProblem::new(parent.topology().clone(), a).unwrap(),
            PhaseMoleFraction,
        )
    };
    let r = make(0.);
    let g = differentiate(
        &m,
        &r,
        &[ObservationInputDirection {
            reaction: Some(epcsaft_fit::coordinates::ReactionCoordinate {
                name: "iso".into(),
                ..Default::default()
            }),
            ..Default::default()
        }],
    );
    assert_eq!(g.status, Available, "{g:?}");
    fd(&m, &r, g.value[0], 0.02);
    let [a, b, c, d] = [-2., -1., 1., 2.].map(|k| value(&predict(&m, &make(k * 1e-3))));
    check_fd(r.kind, g.value[1], (a - 8. * b + 8. * c - d) / 0.012);
}
#[test]
fn active_stability_pressure_chain() {
    let m = nonthermal();
    let mut r = row(&liquid(&m, vec![2., 2.], 200., 1e6), Stability);
    let reference = bubble(&m);
    r.pressure_ratio = 1e6 / value(&predict(&m, &row(&reference, EquilibriumPressure)));
    r.pressure_reference = Some(reference);
    let p = predict(&m, &r);
    assert!(value(&p) < -0.7);
    let g = differentiate_with(&m, &r, &p, &Default::default());
    assert_eq!(g.status, Available, "{g:?}");
    assert_eq!(g.value, g.raw_minimum);
    fd(&m, &r, g.value[0], 0.01);
}
#[test]
fn free_pressure_is_an_output_and_other_columns_survive() {
    let m = fluid(2);
    let r = row(&bubble(&m), EquilibriumPressure);
    let g = differentiate(
        &m,
        &r,
        &[
            ObservationInputDirection {
                pressure: 1.,
                ..Default::default()
            },
            ObservationInputDirection {
                temperature: 1.,
                ..Default::default()
            },
        ],
    );
    assert_eq!(g.status, ActionUnavailable);
    assert_eq!(g.value.len(), 3);
    assert!(g.value[1].is_nan() && g.value[2] > 0. && g.central_value.is_some());
    fd(&m, &r, g.value[0], 0.01);
}

#[test]
fn compiled_identity_and_reprojection() {
    let m = fluid(2);
    let r = row(&binary(&m, 1e6), PhaseMoleFraction);
    let mut cache = ReferenceCache::new(&m);
    let p = predict_with(&m, &r, Default::default(), Some(&mut cache), None);
    let mut q = predict_with(&m, &r, Default::default(), Some(&mut cache), None);
    assert!(std::sync::Arc::ptr_eq(
        p.compiled.as_ref().unwrap(),
        q.compiled.as_ref().unwrap()
    ));
    let pressure = row(r.problem.as_ref().unwrap(), PartialPressure);
    project_prediction_with(&m, &pressure, &mut q, &Default::default());
    assert!((value(&q) / value(&p) - 1e6).abs() < 1e-7);
    let next = row(&binary(&m, 1.01e6), PhaseMoleFraction);
    let other = predict_with(
        &m,
        &next,
        PredictOptions {
            previous: Some(&p),
            ..Default::default()
        },
        Some(&mut cache),
        None,
    );
    assert!((value(&other) - value(&predict(&m, &next))).abs() < 1e-12);
    q.solved = other.solved;
    project_prediction_with(&m, &r, &mut q, &Default::default());
    assert_eq!(q.status, CentralSolveUnavailable);
}
