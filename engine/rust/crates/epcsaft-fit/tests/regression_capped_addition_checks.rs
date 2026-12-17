mod support_a;
use epcsaft_eq::{
    declared::{
        self as eq, AffineLoading, CompiledModel, DriverLimits, NeutralReference,
        ReactionLogPolynomial as Law, ReactionReference, ReferenceSourceBasis as Basis,
        SaturationSearch, SolvedStateActionDirection as Direction, SolvedStateObservable as Item,
        SolvedStateObservableKind as Kind,
    },
    nlp::PounceBackend,
};
use epcsaft_fit::{
    fit::fit_start,
    observations::{
        PredictOptions, differentiate_group_with, predict_with, same_state, validate_declaration,
    },
};
use epcsaft_props::{
    ThermochemistryRecord,
    ideal::{Anchor, Correlation, Form, Interval},
};
use support_a::*;
fn thermal(mdea: bool) -> ThermochemistryRecord {
    let mut a = vec![vec![]; if mdea { 8 } else { 9 }];
    let mut put = |i: usize, lower, upper, form| {
        a[i].push(Interval {
            lower,
            upper,
            lower_inclusive: true,
            upper_inclusive: true,
            correlation: Correlation {
                source_pressure: 1e5,
                form,
            },
        })
    };
    put(
        0,
        298.,
        1200.,
        Form::ScaledTemperatureEight(
            [
                24.99735, 55.18696, -33.69137, 7.948387, -0.136638, -403.6075, 228.2431, -393.5224,
            ],
            -393510.,
        ),
    );
    let anchor = Anchor {
        t: 313.15,
        h: 0.,
        s: 0.,
    };
    if mdea {
        put(
            1,
            273.15,
            400.,
            Form::ScaledTemperatureEight(
                [
                    38.20344032987093,
                    -35.39032930235045,
                    88.5441906376632,
                    -58.385365975467586,
                    -0.034496604106251993,
                    -252.4259791152223,
                    242.00412252690168,
                    -241.826,
                ],
                -241826.,
            ),
        );
        put(
            6,
            293.,
            423.,
            Form::Polynomial(
                vec![
                    198.77937643331074,
                    0.6267026135868604,
                    -0.0007369604796696283,
                    1.4073022391475026e-6,
                ],
                anchor,
            ),
        );
    } else {
        put(
            1,
            283.,
            1000.,
            Form::Polynomial(
                vec![
                    87.50763066735702,
                    0.1960250939687725,
                    -0.00012190742784999999,
                    3.1287e-8,
                ],
                anchor,
            ),
        );
        put(
            2,
            273.15,
            1700.,
            Form::ScaledTemperatureEight(
                [
                    30.092, 6.832514, 6.793435, -2.53448, 0.082139, -250.881, 223.3967, -241.8264,
                ],
                -241826.,
            ),
        );
    }
    ThermochemistryRecord {
        standard_pressure: 1e5,
        component_intervals: a,
        formation_references: vec![],
    }
}
fn mdea_reactions() -> Vec<ReactionSpec> {
    [
        (
            "R1",
            [0., -2., 0., 0., 1., 1., 0., 0.],
            3.7290977365566675,
            -13445.9,
            -22.4773,
        ),
        (
            "R2",
            [-1., -2., 1., 0., 1., 0., 0., 0.],
            24.109329984336796,
            -12092.1,
            -36.7816,
        ),
        (
            "R3",
            [0., -1., -1., 1., 1., 0., 0., 0.],
            12.145792981306897,
            -12431.7,
            -35.4819,
        ),
        (
            "MDEA-dissociation",
            [0., -1., 0., 0., 1., 0., 1., -1.],
            -16.398914976729678,
            -819.7,
            10.976,
        ),
    ]
    .into_iter()
    .enumerate()
    .map(|(i, (name, stoich, a, b, c))| {
        let raw = i % 2 == 0;
        ReactionSpec {
            name: name.into(),
            stoichiometry: stoich.to_vec(),
            law: ReactionLaw::Correlation(Law {
                coefficients: [a, b, c, 0., 0., 0.],
                reference_temperature: 313.15,
                temperature_min: 288.71,
                temperature_max: 422.04,
                standard_state_id: if raw {
                    "aqueous-mole-fraction-infinite-dilution-water-v1"
                } else {
                    "aqueous-molality-infinite-dilution-water-v1"
                }
                .into(),
            }),
            reference: Some(ReactionReference {
                reference_pressure_pa: (i == 3).then_some(1e5),
                source_basis: if raw {
                    Basis::RawMoleFractionInfiniteDilution
                } else {
                    Basis::CommonMolalityInfiniteDilution
                },
            }),
        }
    })
    .collect()
}
fn fixture(mdea: bool) -> (Parameters, Request) {
    let (p, t, pr, feed, solvent, ratios, cap, grid, cols) = if mdea {
        (
            kim(),
            333.15,
            1121000.,
            vec![0., 9.9217608607804, 0., 0., 0., 0., 1., 0.],
            1,
            vec![0.125, 0., 0.125, 0.03125, 0.125, 0.0625, 0.125, 0.125],
            0.941,
            (1..=30).map(|i| i as f64 * 0.05).collect(),
            kim_coordinates(),
        )
    } else {
        (
            mea(),
            313.15,
            1734000.,
            vec![0., 1., 7.911062165006594, 0., 0., 0., 0., 0., 0.],
            2,
            vec![0.125, 0.125, 0., 0.625, 0.25, 0.125, 0.125, 0.125, 0.125],
            1.2,
            vec![
                0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1., 1.1, 1.2,
            ],
            vec![
                coordinate(F::Kij, &[22, 38], 0.13408074131722733, 0.01, -0.5, 0.5),
                coordinate(F::BornDiameter, &[4], 3.54107030822, 0.1, 2., 5.),
            ],
        )
    };
    let mut a = inputs(&model(&p), feed);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(pr);
    a.reactions = if mdea {
        mdea_reactions()
    } else {
        mea_reactions()
    };
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(solvent),
        solute_molality_ratios: ratios,
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    let mut l = phase(Liquid, Free, &(0..p.component_count()).collect::<Vec<_>>());
    l.name = "L".into();
    let initial =
        DeclaredProblem::new(DeclaredTopology::new(l.clone(), vec![]).unwrap(), a.clone()).unwrap();
    a.feed.values[0] = if mdea { 0.5 } else { 0.11 };
    a.specification.pressure = Intensive::Free(Some(pr));
    let mut v = phase(
        Vapor,
        Pinned(0.),
        if mdea { &[0, 1, 6] } else { &[0, 1, 2] },
    );
    if mdea {
        v.name = "V".into();
        v.composition_guess = [0.9, 0.1, 1e-5].map(|x| x / 1.00001).to_vec();
    } else {
        l.name = "mea-nine-species-liquid".into();
        v.name = "mea-neutral-incipient-vapor".into();
        l.composition_guess = vec![
            3.8375831729536946e-06,
            0.07841941911829836,
            0.8872339891687699,
            0.017177169756338484,
            0.01662184936338647,
            0.0005321487109934178,
            1.1585392864799337e-05,
            4.973258945471279e-12,
            9.012022545270151e-10,
        ];
        v.composition_guess = vec![
            0.06320024527196401,
            0.0015096666698379718,
            0.935290088058198,
        ];
    }
    let end = DeclaredProblem::new(DeclaredTopology::new(l, vec![v]).unwrap(), a).unwrap();
    let mut composition = vec![0.; p.component_count()];
    composition[0] = 1.;
    let row = Observation {
        kind: K::SaturationCappedAdditionEnthalpy,
        temperature: t,
        pressure: pr,
        composition,
        branch: DensityBranch::Vapor,
        problem: Some(initial),
        final_problem: Some(end),
        observed: if mdea { -55400. } else { -80000. },
        scale: 3000.,
        feed_amount: if mdea { 1. } else { 0.11 },
        basis_amount: 1.,
        loading_bounds: [0.05, if mdea { 1.5 } else { 1.2 }],
        loading_grid: grid,
        loading_cap: cap,
        ..Default::default()
    };
    let mut r = request(cols, vec![row]);
    r.thermochemistry = Some(thermal(mdea));
    r.weights = vec![1.];
    (p, r)
}
fn heated(p: &Parameters, r: &Request) -> HelmholtzModel {
    HelmholtzModel::with_options(
        p.clone(),
        r.coordinates
            .active_parameters()
            .into_iter()
            .map(|a| {
                active(
                    match a.family {
                        F::Kij => Family::Kij,
                        F::TemperatureLawCoefficient => Family::TemperatureLawCoefficient,
                        F::KijReciprocalTemperatureSlope => Family::KijReciprocalTemperatureSlope,
                        F::SigmaConstant => Family::SigmaConstant,
                        F::PackingDiameter => Family::PackingDiameter,
                        F::DebyeHuckelDiameter => Family::DebyeHuckelDiameter,
                        F::BornDiameter => Family::BornDiameter,
                        F::DispersionEnergyOverK => Family::DispersionEnergyOverK,
                        F::IonSuppressionCoefficient => Family::IonSuppressionCoefficient,
                        _ => unreachable!(),
                    },
                    &a.indices,
                )
            })
            .collect(),
        r.thermochemistry.clone(),
        Default::default(),
    )
    .unwrap()
}
fn capped(row: &Observation) -> Observation {
    let mut a = row.clone();
    a.loading_bounds[0] = 0.001;
    a.loading_grid.splice(0..0, [0.001, 0.01]);
    a.loading_cap = 0.035;
    a
}
#[track_caller]
fn available(y: &Prediction) -> f64 {
    assert_eq!(
        y.status,
        Status::Available,
        "{} {:?}",
        y.message,
        y.refusal_convergence
    );
    y.value.unwrap()
}
#[test]
fn check_addition_loading_cap_origin() {
    let (p, r) = fixture(false);
    let m = heated(&p, &r);
    let mut row = capped(&r.observations[0]);
    let old = predict(&m, &row);
    row.loading_cap = 0.045;
    let new = predict(&m, &row);
    for y in [&old, &new] {
        available(y);
        assert_eq!(y.cap_branch, "source_cap");
    }
    let g = |y| {
        differentiate_group_with(
            &m,
            &[&row],
            y,
            Some(&r.coordinates),
            &[],
            None,
            None,
            &Default::default(),
        )
        .remove(0)
    };
    let cold = g(&new);
    let stale = g(&old);
    assert!(
        cold.status == Status::Available && cold.central_value.is_some() && !cold.value.is_empty()
    );
    assert!(
        stale.status == Status::ActionUnavailable
            && stale.central_value.is_none()
            && stale.value.is_empty()
    );
}
fn observed(s: &eq::DeclaredResult, k: Kind, parameters: Vec<f64>) -> (f64, f64) {
    let d = Direction {
        active_parameters: parameters,
        ..Default::default()
    };
    let b = eq::solved_state_first_actions(
        &s.qualified().unwrap(),
        &[Item::new(k)],
        &[d],
        &mut Default::default(),
    )
    .unwrap();
    let y = &b.results[0];
    assert_eq!(y.status, eq::SolvedStateActionStatus::Available);
    (y.value.unwrap(), y.action.unwrap())
}
fn restart(
    m: &HelmholtzModel,
    row: &Observation,
    source: &HelmholtzModel,
    prior: &Prediction,
) -> Prediction {
    predict_with(
        m,
        row,
        PredictOptions {
            previous: Some(prior),
            previous_model: Some(source),
            ..Default::default()
        },
        None,
        None,
    )
}
#[test]
fn check_saturation_capped_addition() {
    let (p, r) = fixture(false);
    let m = heated(&p, &r);
    let row = &r.observations[0];
    assert!(
        validate_declaration(
            &Observation {
                loading_cap: 0.,
                ..row.clone()
            },
            &m
        )
        .is_err()
    );
    let initial = row.problem.as_ref().unwrap();
    let end = row.final_problem.as_ref().unwrap();
    let c = eq::compile_problem(&CompiledModel::Helmholtz(m.clone()), end).unwrap();
    let search = SaturationSearch {
        affine: AffineLoading {
            initial: initial.inputs().feed.values.clone(),
            direction: row.composition.clone(),
            lower: 0.001,
            upper: 0.01,
            seed: 0.001,
            pressure_pa: row.pressure,
        },
        grid: vec![0.001, 0.01],
        loading_cap: None,
    };
    let low = eq::search_loading(
        &mut PounceBackend,
        &c,
        &search,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(low.nodes.len(), 2, "{:?}", low.unresolved);
    for n in &low.nodes {
        assert!(
            n.state.success()
                && n.state.residual_norm() <= 1e-10
                && n.state.work_consumed().iterations < 200
        );
    }
    agree(
        low.nodes[1].state.state().unwrap().pressure,
        6467.867870101388,
        1e-6,
        0.,
    );
    assert!(low.complete && low.accepted.is_none());
    assert!(format!("{:?}", low.unresolved).contains("slope_reversal"));
    let mut work = DriverLimits::default();
    let y = predict_with(&m, row, Default::default(), None, Some(&mut work));
    let heat = available(&y);
    let root = y.saturation.as_ref().unwrap();
    assert!(root.accepted.is_some());
    assert_eq!(y.cap_branch, "saturation_cap");
    let alpha = y.endpoint_loading.unwrap();
    assert_eq!(Some(alpha), y.saturation_loading);
    agree(alpha, 1.0175305291914531, 1e-10, 0.);
    let leaf = &root.candidates[root.accepted.unwrap()].state;
    let start = y.solved.as_ref().unwrap();
    assert!(start.residual_norm() <= 1e-10 && leaf.residual_norm() <= 1e-10);
    for limit in 0..3 {
        let mut w = DriverLimits::default();
        match limit {
            0 => w.remaining.evaluations = work.consumed.evaluations / 2,
            1 => w.remaining.attempts = work.consumed.attempts - 1,
            _ => w.deadline = Some(std::time::Instant::now()),
        };
        let z = predict_with(&m, row, Default::default(), None, Some(&mut w));
        assert_ne!(z.status, Status::Available);
        assert!(z.value.is_none());
        assert!(z.refusal_convergence.is_some() && w.exhausted());
    }
    // Declared warm starts reject changed search geometry before any work.
    for change_kind in 0..4 {
        let mut changed = row.clone();
        match change_kind {
            0 => changed.loading_cap = 0.,
            1 => {
                let mut phases = end.topology().phases().to_vec();
                phases.reverse();
                changed.final_problem = Some(
                    DeclaredProblem::new(
                        DeclaredTopology::new(phases.remove(0), phases).unwrap(),
                        end.inputs().clone(),
                    )
                    .unwrap(),
                );
            }
            2 => changed.loading_grid[1] = (row.loading_grid[0] + row.loading_grid[1]) / 2.,
            _ => changed.loading_cap = (row.loading_cap + row.loading_bounds[0]) / 2.,
        }
        let mut limits = DriverLimits::default();
        limits.deadline = Some(std::time::Instant::now());
        let rejected = predict_with(
            &m,
            &changed,
            PredictOptions {
                earlier: Some(&y),
                ..Default::default()
            },
            None,
            Some(&mut limits),
        );
        assert_eq!(rejected.status, Status::InadmissibleTrial);
        assert_eq!(limits.consumed.attempts, 0);
    }
    let reaction = &initial.inputs().reactions[0];
    let ReactionLaw::Correlation(law) = &reaction.law else {
        unreachable!()
    };
    let [a, b, c, d, e, f] = law.coefficients;
    let mut calibration = request(
        vec![Coordinate {
            origin: a,
            lower: a - 1.,
            upper: a + 1.,
            reaction: Some(ReactionCoordinate {
                name: reaction.name.clone(),
                ..Default::default()
            }),
            ..Default::default()
        }],
        vec![row.clone()],
    );
    calibration.thermochemistry = r.thermochemistry.clone();
    calibration.calibration_laws.insert(
        reaction.name.clone(),
        ReactionLogPolynomial {
            a,
            b,
            c,
            d,
            e,
            f,
            reference_temperature: law.reference_temperature,
            temperature_min: law.temperature_min,
            temperature_max: law.temperature_max,
            standard_state_id: law.standard_state_id.clone(),
        },
    );
    calibration.uncertainty = Some(epcsaft_fit::fit_measurement::MeasurementUncertainty {
        output_sigma: vec![row.scale],
        ..Default::default()
    });
    let mut sequence = ObservationEvaluator::new(&p, &calibration).unwrap();
    sequence.evaluate(&[0.], false).unwrap();
    let next = sequence.evaluate(&[0.001], true).unwrap();
    let independent = evaluated(&p, &calibration, &[0.001]);
    assert_eq!(
        next.centers[0]
            .saturation
            .as_ref()
            .unwrap()
            .nodes
            .last()
            .unwrap()
            .loading,
        1.1
    );
    agree(
        next.predictions[0] / independent.predictions[0],
        1.,
        1e-12,
        0.,
    );
    agree(
        next.residual_optimizer_gradient[(0, 0)] / independent.residual_optimizer_gradient[(0, 0)],
        1.,
        1e-12,
        0.,
    );
    let mut short = capped(row);
    let source = predict(&m, &short);
    available(&source);
    assert_eq!(source.cap_branch, "source_cap");
    assert_eq!(source.saturation_loading, None);
    assert_eq!(source.endpoint_loading, Some(0.035));
    assert_eq!(
        source
            .saturation
            .as_ref()
            .unwrap()
            .nodes
            .last()
            .unwrap()
            .loading,
        0.05
    );
    let mut limits = DriverLimits::default();
    let replay = predict_with(&m, &short, Default::default(), None, Some(&mut limits));
    assert_eq!(replay.value, source.value);
    let used = limits.consumed.iterations;
    let last = replay
        .final_solved
        .as_ref()
        .unwrap()
        .work_consumed()
        .iterations;
    for n in [used - last, used - 1] {
        let mut limits = DriverLimits::default();
        limits.remaining.iterations = n;
        let limited = predict_with(&m, &short, Default::default(), None, Some(&mut limits));
        agree(available(&limited) / available(&source), 1., 1e-10, 0.);
    }
    let fixed = Observation {
        kind: K::AdditionEnthalpy,
        feed_amount: 0.035,
        final_problem: Some(change(initial, |a| a.feed.values[0] += 0.035)),
        ..row.clone()
    };
    let ref_cap = predict(&m, &fixed);
    assert_eq!(ref_cap.value, source.value);
    for prediction in [&ref_cap, &source] {
        assert_eq!(
            prediction.requested_tolerance_met,
            Some(
                prediction
                    .solved
                    .as_ref()
                    .unwrap()
                    .requested_tolerance_met()
            )
        );
    }
    let g = differentiate_with(&m, &short, &source, &Default::default());
    assert_eq!(g.status, Status::Available);
    assert_eq!(
        g.value,
        differentiate_with(&m, &fixed, &ref_cap, &Default::default()).value
    );
    short.loading_grid = vec![0.001, 0.6];
    short.loading_bounds = [0.001, 0.6];
    short.loading_cap = 0.6;
    let recovered = predict(&m, &short);
    available(&recovered);
    assert_eq!(recovered.endpoint_loading, Some(0.6));
    let sr = recovered.saturation.unwrap();
    assert_eq!(sr.rejected.len(), 1);
    assert!(!sr.rejected[0].success() && sr.nodes.last().unwrap().state.success());
    let cold = solve(&m, &change(end, |a| a.feed.values[0] = alpha));
    assert!(cold.success() && cold.residual_norm() <= 1e-10);
    agree(cold.state().unwrap().pressure, row.pressure, 0., 1e-9);
    let h = |z| observed(z, Kind::SystemEnthalpy, vec![0.; 2]).0;
    let mut feed = r.thermochemistry.clone().unwrap();
    feed.component_intervals.truncate(1);
    let gas = m
        .state_at_pressure(
            row.temperature,
            row.pressure,
            &row.composition,
            DensityBranch::Vapor,
            None,
            true,
            false,
            Default::default(),
        )
        .unwrap();
    let ideal =
        epcsaft_props::evaluate_ideal_properties(&feed, row.temperature, gas.molar_density, &[1.])
            .unwrap()
            .value
            .unwrap();
    let feed_h = ideal[0]
        + gas
            .caloric(epcsaft_props::PropertyObservable::ResidualEnthalpy)
            .unwrap();
    agree(heat, (h(&cold) - h(start)) / alpha - feed_h, 0., 1e-6);
    let exact = differentiate_with(&m, row, &y, &Default::default());
    assert_eq!(exact.status, Status::Available);
    assert_eq!(exact.value.len(), 2);
    let q = [
        4. * (-70.55671801790595 + 70.55671965354122) / 3.,
        4. * (32.06094237684738 - 32.06094024935737) / 3.,
    ];
    let l = [
        4. * (-0.004_285_146_657_301_286 + 0.004285146716931365) / 3.,
        4. * (0.0011072359793695696 - 0.0011072359179742364) / 3.,
    ];
    for i in 0..2 {
        let scale = r.coordinates.coordinates[i].scale;
        let mut axis = vec![0.; 2];
        axis[i] = 1.;
        let slope = observed(leaf, Kind::Loading, axis).1;
        let [lo, hi] = [-0.005, 0.005].map(|s| {
            let a = shifted(&m, i, s * scale);
            let z = predict(&a, row);
            let value = available(&z);
            assert_eq!(z.cap_branch, "saturation_cap");
            let sat = z.saturation_loading.unwrap();
            let sr = z.saturation.as_ref().unwrap();
            let root = &sr.candidates[sr.accepted.unwrap()];
            assert!(row.loading_cap - sat >= 0.15 && root.admitted);
            let uncertainty =
                eq::equilibrium_numerical_estimates(&root.state.qualified().unwrap()).unwrap();
            let k = z
                .final_compiled
                .as_ref()
                .unwrap()
                .coordinate_labels()
                .iter()
                .position(|v| v == "loading")
                .unwrap();
            assert!(row.loading_cap - sat > uncertainty.coordinates.radius[k]);
            assert!(
                root.state.residual_norm() <= 1e-10
                    && z.solved.as_ref().unwrap().residual_norm() <= 1e-10
            );
            if i == 0 && s < 0. {
                let cont = restart(&a, row, &m, &y);
                agree(available(&cont) / value, 1., 1e-12, 0.);
                assert_eq!(cont.cap_branch, z.cap_branch);
                assert_eq!(cont.saturation.unwrap().nodes.last().unwrap().loading, 1.1);
            }
            [value, sat, z.endpoint_loading.unwrap()]
        });
        for k in 0..3 {
            let fd = (hi[k] - lo[k]) / 0.01;
            let a = scale * if k == 0 { exact.value[i] } else { slope };
            agree(a, fd, if k == 0 { q[i] } else { l[i] }, 0.);
            assert!((a - fd).abs() / 1_f64.max(a.abs()).max(fd.abs()) <= 2e-5);
            if k != 0 {
                assert!(a.abs() > 10. * l[i]);
            }
        }
    }
}
#[test]
fn check_phase_bulk_relative_permittivity() {
    let (_, mut r) = fixture(false);
    let b = change(r.observations[0].problem.as_ref().unwrap(), |a| {
        a.specification.temperature = Intensive::Fixed(323.15);
        a.specification.pressure = Intensive::Fixed(101325.);
        a.feed.values[0] = 0.4;
    });
    let row = Observation {
        kind: K::PhaseBulkRelativePermittivity,
        problem: Some(b),
        observed: 60.,
        scale: 3.2,
        ..Default::default()
    };
    r.observations = vec![
        Observation {
            kind: K::PhaseDensity,
            observed: 55000.,
            scale: 1000.,
            ..row.clone()
        },
        row.clone(),
    ];
    r.weights.clear();
    let specs = [
        (F::Kij, vec![22, 38], 0.001),
        (F::KijReciprocalTemperatureSlope, vec![21, 29], 10.),
        (F::SigmaConstant, vec![1], 0.001),
        (F::PackingDiameter, vec![4], 0.001),
        (F::DebyeHuckelDiameter, vec![4], 0.001),
        (F::BornDiameter, vec![4], 0.001),
        (F::DispersionEnergyOverK, vec![1], 0.1),
        (F::IonSuppressionCoefficient, vec![3], 0.005),
        (F::IonSuppressionCoefficient, vec![4], 0.005),
    ];
    r.coordinates.coordinates = specs
        .iter()
        .map(|(f, i, s)| coordinate(*f, i, 0., *s, -1e6, 1e6))
        .collect();
    for form in [
        "solvent-density-temperature-ion-specific-suppression",
        "solvent-density-temperature-ion-specific-susceptibility-suppression",
    ] {
        let mut d = mea_document();
        d.permittivity_choice = form.into();
        for i in 3..9 {
            add(
                &mut d,
                "ion_suppression_coefficient",
                &[i],
                match i {
                    3 => 1.,
                    4 => 2.,
                    _ => 0.,
                },
                "dimensionless",
            );
        }
        let p = build_parameters(&d).unwrap();
        let m = heated(&p, &r);
        let y = predict(&m, &row);
        let v = available(&y);
        assert_eq!(y.unit, "1");
        assert!(y.compiled.is_some());
        let s = y.solved.as_ref().unwrap();
        assert!(s.residual_norm() <= 1e-10);
        let phase = &s.state().unwrap().phases[0];
        let direct = m
            .state(
                323.15,
                1. / phase.volume,
                &phase.composition,
                true,
                Default::default(),
            )
            .unwrap()
            .bulk_relative_permittivity;
        agree(v, direct, 32. * f64::EPSILON * direct.abs(), 0.);
        let g = differentiate_with(&m, &row, &y, &Default::default());
        assert_eq!(g.status, Status::Available);
        assert_eq!(g.value.len(), 9);
        for (i, (_, _, h)) in specs.iter().enumerate() {
            let f = |s, frozen| {
                let a = shifted(&m, i, s);
                let z = predict(&a, &row);
                let value = available(&z);
                let at = z.solved.as_ref().unwrap();
                assert!(at.residual_norm() <= 1e-10);
                if frozen {
                    a.state(
                        323.15,
                        1. / at.state().unwrap().phases[0].volume,
                        &phase.composition,
                        true,
                        Default::default(),
                    )
                    .unwrap()
                    .bulk_relative_permittivity
                } else {
                    value
                }
            };
            let fine = ladder(g.value[i], *h, true, |s| f(s, false));
            if i >= 7 {
                let frozen = (f(h / 2., true) - f(-h / 2., true)) / h;
                assert!((frozen - fine).abs() > 5e-6 * fine.abs());
            }
        }
        let a = evaluated(&p, &r, &fit_start(&p, &r).unwrap());
        assert_eq!(a.statuses, [Status::Available; 2]);
        for (i, c) in r.coordinates.coordinates.iter().enumerate() {
            let expected = g.value[i] * c.scale / row.scale;
            agree(
                a.residual_optimizer_gradient[(1, i)],
                expected,
                1e-13 * expected.abs(),
                0.,
            );
        }
        let cp = Observation {
            kind: K::EquilibriumIsobaricHeatCapacity,
            ..row.clone()
        };
        let z = predict(&m, &cp);
        available(&z);
        let cg = differentiate_with(&m, &cp, &z, &Default::default());
        assert_eq!(cg.status, Status::Available);
        assert_eq!(cg.value.len(), 9);
        assert!(cg.value[0] != 0. && g.value[0] != 0. && same_state(&row, &cp));
        let group = |rows: &[&Observation]| {
            differentiate_group_with(
                &m,
                rows,
                &y,
                Some(&r.coordinates),
                &[],
                None,
                None,
                &Default::default(),
            )
        };
        let fwd = group(&[&row, &cp]);
        let rev = group(&[&cp, &row]);
        assert_eq!((fwd.len(), rev.len()), (2, 2));
        assert_eq!(rev[0].status, Status::Available);
        for (a, b) in fwd.iter().zip([&g, &rev[0]]) {
            assert_eq!(a.status, Status::Available);
            assert_eq!((a.value.len(), b.value.len()), (9, 9));
            for (&v, &w) in a.value.iter().zip(&b.value) {
                agree(v, w, 1e-13 * w.abs(), 0.);
            }
        }
        let dirs = vec![Direction::default(); 2];
        let refusal = eq::solved_state_actions(
            &s.qualified().unwrap(),
            &[Item::new(Kind::PhaseBulkRelativePermittivity)],
            &dirs,
            2,
            &mut Default::default(),
        )
        .unwrap();
        assert_eq!(refusal.results.len(), 1);
        assert_eq!(
            refusal.results[0].status,
            epcsaft_eq::declared::SolvedStateActionStatus::EnergyOrderUnavailable
        );
        assert!(refusal.results[0].action.is_none());
    }
}
#[test]
fn check_merkley_saturation_loading() {
    let (p, r) = fixture(true);
    let row = &r.observations[0];
    let mut eval = ObservationEvaluator::new(&p, &r).unwrap();
    if let Err(e) = eval.evaluate(&[0.; 8], false) {
        panic!("{e:?} {:?}", eval.failures);
    }
    let a = eval.accepted.clone().unwrap();
    let trial = [
        0.,
        -0.013512156522612428,
        -20.453703287524615,
        -3.9026605768041516,
        0.15355058202903896,
        0.,
        -0.5013581788020577,
        -9.360489808605179,
    ];
    let b = eval.evaluate(&trial, false).unwrap();
    let y = &b.centers[0];
    let sr = y.saturation.as_ref().unwrap();
    assert!(sr.complete && sr.accepted.is_some());
    agree(y.endpoint_loading.unwrap(), 0.908550536030039, 0., 1e-10);
    agree(available(y), -58263.86274105281, 0., 1e-10);
    let base = heated(&a.chart.parameters, &r);
    let moved = heated(&b.chart.parameters, &r);
    let prior = predict(&base, row);
    available(&prior);
    let mut work = DriverLimits::default();
    let cold = predict_with(&moved, row, Default::default(), None, Some(&mut work));
    let heat = available(&cold);
    assert_eq!(cold.cap_branch, "saturation_cap");
    let search = cold.saturation.as_ref().unwrap();
    let candidate = &search.candidates[search.accepted.unwrap()].state;
    assert_eq!(
        candidate.coordinates(),
        sr.candidates[sr.accepted.unwrap()].state.coordinates()
    );
    let used = work.consumed.iterations;
    let start = cold.solved.as_ref().unwrap().work_consumed().iterations;
    for (amount, ok) in [(used - 1, true), (used - start, false)] {
        let mut limits = DriverLimits::default();
        limits.remaining.iterations = amount;
        let z = predict_with(&moved, row, Default::default(), None, Some(&mut limits));
        if ok {
            agree(available(&z) / heat, 1., 1e-10, 0.);
        } else {
            assert_ne!(z.status, Status::Available);
            assert!(z.refusal_convergence.is_some() && limits.exhausted());
        }
    }
    for (source, v) in [(&base, &prior), (&moved, &cold)] {
        let z = restart(&moved, row, source, v);
        agree(available(&z) / heat, 1., 1e-10, 0.);
    }
    let b = row.final_problem.as_ref().unwrap();
    let mut inputs = b.inputs().clone();
    inputs.feed.values = vec![1.368, 8.615384615384617, 0., 0., 0., 0., 1., 0.];
    inputs.specification.pressure = Intensive::Free(Some(1e5));
    let mut phases = b.topology().phases().to_vec();
    phases[1].composition_guess.clear();
    let bubble = DeclaredProblem::new(
        DeclaredTopology::new(phases.remove(0), phases).unwrap(),
        inputs,
    )
    .unwrap();
    let pressure = solved(K::EquilibriumPressure, bubble);
    let c = predict(&moved, &pressure);
    let before = available(&c);
    agree(
        available(&restart(&moved, &pressure, &moved, &c)) / before,
        1.,
        1e-10,
        0.,
    );
    for k in 0..3 {
        let mut limit = eq::EquilibriumWorkLimits::default();
        match k {
            0 => limit.iterations = Some(5),
            1 => limit.attempt_iterations = Some(5),
            _ => limit.seconds = Some(0.),
        };
        let mut w = DriverLimits::new(&limit);
        let z = predict_with(&base, &pressure, Default::default(), None, Some(&mut w));
        assert_ne!(z.status, Status::Available);
        assert_eq!(
            z.refused_operation,
            Some(eq::RefusedOperation::CentralSolve)
        );
        let f = z.refusal_convergence.unwrap();
        if k == 1 {
            assert_eq!(f.iterations, 5);
        }
    }
}
