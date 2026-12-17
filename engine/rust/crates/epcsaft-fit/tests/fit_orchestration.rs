//! Manufactured regression and analytic information witnesses.
use epcsaft_core::Parameters;
use epcsaft_eq::{
    declared::{ReactionLaw, ReactionSpec},
    nlp::Curvature,
};
use epcsaft_fit::{
    api::{
        CheckGroup, FitControls, FitCovarianceStatus as Cov, FitLoss, FitTermination,
        GaussianPrior, LossKind, MinimaxRequest, NativeFitRequest as Request, ObservationStatus,
    },
    bootstrap::Resample,
    coordinates::{
        Coordinate, CoordinateSet, CoordinateTarget, DenseAffineBlock, ParameterFamily,
        ReactionCoordinate, ReactionLogPolynomial,
    },
    design::{DesignStatus, TargetColumnRole},
    evaluator::{ObservationEvaluator, parameter_values},
    fit::*,
    fit_measurement::{MeasuredInput, MeasuredInputKind, MeasurementGroup, MeasurementUncertainty},
    global_search::{GlobalFitControls, GlobalSampler},
    linear::Matrix,
    lm::LmControls,
    minimax::Controls,
    observations::{Observation, ObservationKind as K},
    pareto::{self, Method},
    point::{FitPointEvaluator, NativeLogTargetEvaluator},
    profile::{ProfileNoiseScale, Threshold},
    workers::{Execution, FitError},
};
use epcsaft_props::{
    density::DensityBranch,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
use std::time::Duration;

fn seed() -> Parameters {
    let mut doc = ParameterDocument {
        component_ids: vec!["A".into()],
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for (field, magnitude, unit) in [
        ("charge_number", 0., "elementary-charge"),
        ("segment_count", 2., "dimensionless"),
        ("sigma_constant", 3.2, "angstrom"),
        ("dispersion_energy_over_k", 340., "kelvin"),
        ("molar_mass", 18., "gram / mole"),
    ] {
        doc.entries.push(ParameterEntry {
            index: vec![0],
            field: field.into(),
            identity: field.into(),
            magnitude,
            unit: unit.into(),
        });
    }
    build_parameters(&doc).unwrap()
}
fn controls() -> FitControls<epcsaft_core::numerical_policy::SolverOptions> {
    FitControls {
        maximum_iterations: 100,
        maximum_elapsed_time_seconds: 20.,
        workers: 1,
        ..Default::default()
    }
}
fn law(values: &[f64]) -> Request {
    let name = "conversion".to_string();
    let source = ReactionLogPolynomial {
        a: 1.5,
        reference_temperature: 300.,
        temperature_min: 250.,
        temperature_max: 500.,
        standard_state_id: "source".into(),
        ..Default::default()
    };
    let observations = values
        .iter()
        .map(|&observed| Observation {
            kind: K::LogEquilibriumConstant,
            temperature: 300.,
            reaction: name.clone(),
            observed,
            reactions: vec![ReactionSpec {
                name: name.clone(),
                stoichiometry: vec![-1.],
                law: ReactionLaw::EquilibriumConstant(1.),
                reference: None,
            }],
            ..Default::default()
        })
        .collect();
    Request {
        coordinates: CoordinateSet {
            coordinates: vec![Coordinate {
                origin: 1.,
                scale: 2.,
                lower: 0.25,
                upper: 5.,
                reaction: Some(ReactionCoordinate {
                    name: name.clone(),
                    ..Default::default()
                }),
                ..Default::default()
            }],
            dense: None,
        },
        calibration_laws: [(name, source)].into(),
        observations,
        controls: controls(),
        singular_vectors: true,
        ..Default::default()
    }
}
fn near(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 * b.abs().max(1.), "{a} vs {b}");
}
fn solve(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-7 * b.abs().max(1.), "{a} vs {b}");
}
#[test]
fn affine_recovery_rank_prediction_and_active_face() {
    let p = seed();
    let mut r = law(&[1., 3.]);
    r.groups = vec![0, 1];
    let result = fit(&p, &r, &r.observations[..1]).unwrap();
    assert!(result.settled(), "{result:?}");
    solve(result.physical[0], 2.);
    near(result.final_cost, 1.);
    let c = &result.covariance;
    assert_eq!(c.outcome, Cov::Available);
    near(c.optimizer[0], 0.125);
    near(c.base[0], 0.5);
    near(c.physical[0], 0.5);
    near(c.sandwich_physical[0], 0.5);
    near(c.variance_factor.unwrap(), 2.);
    let u = &result.prediction_uncertainty[0];
    near(u.variance.unwrap(), 1.);
    near(u.sandwich_variance.unwrap(), 0.5);
    let info = conditional_information_for_result(&result, &[0], &[], &[1.]).unwrap();
    near(info.data.information[(0, 0)], 2.);
    r.coordinates.coordinates[0].upper = 1.75;
    let bound = fit(&p, &r, &[]).unwrap();
    assert_eq!(bound.termination_kind, FitTermination::AllPinned);
    assert_eq!(bound.covariance.outcome, Cov::ActiveBound);
    near(bound.physical[0], 1.75);
    assert_eq!(
        conditional_information_for_result(&bound, &[0], &[], &[1.])
            .unwrap()
            .tangent
            .rank,
        0
    );
    let mut e = ObservationEvaluator::new(&p, &r).unwrap();
    e.evaluate(&[0.25], true).unwrap();
    assert!(e.evaluate(&[2.], true).is_err());
    near(e.accepted.as_ref().unwrap().predictions[0], 1.5);
    assert_eq!(e.failures.len(), 1);
    assert!(matches!(
        fit_with_interrupt(&p, &r, &[], &|| true),
        Err(FitError::Interrupted)
    ));
}
#[test]
fn robust_prior_score_and_joint_actions() {
    let p = seed();
    let mut r = law(&[1.5, 2.5]);
    r.priors.push(GaussianPrior {
        coordinates: vec![0],
        mean: vec![2.],
        covariance: vec![0.25],
        contrasts: vec![vec![3.]],
    });
    for kind in [
        LossKind::Huber,
        LossKind::SoftLOne,
        LossKind::Cauchy,
        LossKind::Arctan,
    ] {
        r.controls.loss = FitLoss { kind, scale: 1. };
        let result = fit(&p, &r, &r.observations[..1]).unwrap();
        assert!(result.settled(), "{result:?}");
        solve(result.physical[0], 2.);
        assert_eq!(result.covariance.outcome, Cov::Available);
        let c = &result.covariance;
        near(
            c.prior_variance_ratio[0][0],
            c.prior_contrast_variance_ratio[0][0],
        );
        assert!(c.sandwich_physical[0] > 0.);
        let mut log = NativeLogTargetEvaluator::new(&p, &r).unwrap();
        let v = log.evaluate(&[0.25]).unwrap();
        near(v.prior_term.unwrap(), -0.5);
        near(
            v.log_target.unwrap(),
            v.prior_term.unwrap() + v.data_term.unwrap(),
        );
        near(v.gradient[0], 2. * v.base_gradient[0]);
        assert_eq!(
            log.evaluate(&[3.]).unwrap().outcome,
            DesignStatus::OutsideBounds
        );
    }
}
#[test]
fn joint_temperature_reconciliation_and_whitening() {
    let p = seed();
    let mut r = law(&[1., 1.]);
    r.calibration_laws.get_mut("conversion").unwrap().b = -300.;
    r.uncertainty = Some(MeasurementUncertainty {
        groups: vec![MeasurementGroup {
            rows: vec![0, 1],
            inputs: vec![MeasuredInput {
                kind: MeasuredInputKind::Temperature,
                species: 0,
                sigma: 3.,
                lower: 290.,
                upper: 310.,
                unit: "K".into(),
            }],
            ..Default::default()
        }],
        output_sigma: vec![1., 1.],
        correlation: Some(Matrix::new(3, 3, vec![1., 0.5, 0., 0.5, 1., 0., 0., 0., 1.]).unwrap()),
        ..Default::default()
    });
    let mut point = FitPointEvaluator::new(&p, &r).unwrap();
    assert!(!point.independent_measurement(0).unwrap());
    let v = point.evaluate(&[0.25, 0.], true).unwrap();
    near(v.cost, 1. / 6.);
    near(v.gradient[0], -4. / 3.);
    near(v.gradient[1], -1. / 150.);
    let log = NativeLogTargetEvaluator::new(&p, &r)
        .unwrap()
        .evaluate(&[0.25, 0.])
        .unwrap();
    assert_eq!(
        log.column_roles,
        [
            TargetColumnRole::Coordinate,
            TargetColumnRole::MeasuredInput
        ]
    );
    near(log.base_gradient[1], 1. / 450.);
    let out = fit(&p, &r, &r.observations[..1]).unwrap();
    assert!(out.settled(), "{out:?}");
    solve(out.physical[0], 2.);
    solve(out.reconciliation.as_ref().unwrap().corrections[0], 0.);
    let info = conditional_information_for_result(&out, &[0], &[], &[1.]).unwrap();
    assert_eq!(info.data.nuisance_rank, 1);
    near(info.data.information[(0, 0)], 1. / (0.75 + 0.0001));
    near(out.covariance.physical[0], 0.7501);
    r.controls.loss = FitLoss {
        kind: LossKind::Huber,
        scale: 1.,
    };
    assert_eq!(
        fit(&p, &r, &[]).unwrap().termination_kind,
        FitTermination::NotRun
    );
}
fn density() -> Observation {
    Observation {
        kind: K::Density,
        composition: vec![1.],
        temperature: 280.,
        pressure: 5e6,
        branch: DensityBranch::Liquid,
        scale: 100.,
        ..Default::default()
    }
}
#[test]
fn density_charts_and_frozen_acceptance() {
    let p = seed();
    for dense in [false, true] {
        let targets = vec![
            CoordinateTarget::new(ParameterFamily::DispersionEnergyOverK, vec![0]),
            CoordinateTarget {
                family: ParameterFamily::SigmaConstant,
                indices: vec![0],
                coefficient: 3.2 / 340.,
            },
        ];
        let mut r = Request {
            controls: controls(),
            observations: vec![density()],
            ..Default::default()
        };
        let mut coordinate = Coordinate {
            origin: 340.,
            scale: 10.,
            lower: 300.,
            upper: 380.,
            ..Default::default()
        };
        if dense {
            r.coordinates.dense = Some(DenseAffineBlock {
                targets: targets
                    .into_iter()
                    .map(|mut t| {
                        t.coefficient = 1.;
                        t
                    })
                    .collect(),
                offset: vec![0., 0.],
                matrix: vec![1., 3.2 / 340.],
            });
        } else {
            coordinate.targets = targets;
        }
        r.coordinates.coordinates.push(coordinate);
        r.observations = observations_at(&p, &r, &[0.5], &[0.]).unwrap();
        r.baseline = Some(parameter_values(&p));
        r.checks = vec![CheckGroup {
            rows: vec![0],
            maximum: Some(0.),
            baseline: true,
            ..Default::default()
        }];
        let out = fit(&p, &r, &[]).unwrap();
        assert!(out.settled(), "{out:?}");
        solve(out.physical[0], 345.);
        solve(out.physical[1], 3.2 * 345. / 340.);
        assert_eq!(out.acceptance, "pass");
        assert!(out.checks[0].baseline_maximum.unwrap() > 1.);
        assert_eq!(out.statuses, [ObservationStatus::Available]);
    }
}

#[test]
fn minimax_endpoint_evaluation_propagates_interrupt() {
    use std::{cell::Cell, rc::Rc};

    let p = seed();
    let mut r = law(&[1., 4.]);
    r.minimax = Some(MinimaxRequest {
        targets: vec![0, 1],
        group_scales: vec![],
        q: 1.,
        tolerance: 1e-10,
        activity_distance: 1e-6,
        margin: 0.1,
    });
    let start = fit_start(&p, &r).unwrap();
    let run = |stop| {
        let calls = Rc::new(Cell::new(0));
        let count = calls.clone();
        let result = solve_minimax_with_interrupt(
            &p,
            &r,
            &start,
            &[],
            Rc::new(move || {
                count.set(count.get() + 1);
                count.get() == stop
            }),
        );
        (calls.get(), result)
    };
    let (total, baseline) = run(usize::MAX);
    assert!(baseline.unwrap().usable);
    // With all rows fitted and no checks or baseline, publication polls
    // once per row after the cached endpoint evaluation.
    let endpoint = total - r.observations.len();
    let (calls, result) = run(endpoint);
    assert_eq!(calls, endpoint);
    assert!(matches!(result, Err(FitError::Interrupted)));
}

#[test]
fn expired_start_does_not_charge_a_trial() {
    let mut r = law(&[1., 4.]);
    r.evaluation_deadline = Some(std::time::Instant::now());
    let out = fit(&seed(), &r, &[]).unwrap();
    assert_eq!(out.termination_kind, FitTermination::StartRejected);
    assert_eq!((out.residual_evaluations, out.jacobian_evaluations), (0, 0));
    assert_eq!(out.statuses, [ObservationStatus::NotEvaluated; 2]);
    let f = &out.failures[0];
    assert_eq!((f.trial, f.status), (0, ObservationStatus::NotEvaluated));
    assert_eq!(f.message, "fit evaluation time limit reached");
    assert_eq!(
        out.first_numerical_failure.unwrap().cause,
        "fit evaluation: fit evaluation time limit reached"
    );
}

#[test]
fn constrained_decades_and_frozen_density() {
    let p = seed();
    let mut r = law(&[1., 4.]);
    let mut d = density();
    d.observed = epcsaft_fit::observations::predict(
        &epcsaft_props::HelmholtzModel::new(p.clone(), vec![]).unwrap(),
        &d,
    )
    .value
    .unwrap();
    r.observations.push(d);
    r.checks.push(CheckGroup {
        rows: vec![2],
        maximum: Some(1.),
        baseline: true,
        ..Default::default()
    });
    r.baseline = Some(parameter_values(&p));
    r.minimax = Some(MinimaxRequest {
        targets: vec![0, 1],
        group_scales: vec![1.],
        q: 1.,
        tolerance: 1e-10,
        activity_distance: 1e-6,
        margin: 0.1,
    });
    let result = fit(&p, &r, &[]).unwrap();
    assert_eq!(
        result.termination_kind,
        FitTermination::IpoptSuccess,
        "{result:?}"
    );
    assert!(result.final_cost.is_nan() && result.weighted_residuals.is_empty());
    // The squared observation errors remain reportable at a minimax point.
    near(
        result.data_cost,
        0.5 * result.residuals.iter().map(|v| v * v).sum::<f64>(),
    );
    assert!(result.iteration_costs.is_empty());
    solve(result.physical[0], 2.);
    let replay = fit_minimax(&p, &r, Some(&result.optimizer)).unwrap();
    assert_eq!(replay.termination_kind, FitTermination::PointOnly);
    assert_eq!(replay.data_cost, result.data_cost);
    let point = replay.minimax.unwrap();
    assert_eq!(point.availability, "values_only");
    let m = result.minimax.unwrap();
    assert!(!m.ipopt_diagnostics.as_ref().unwrap().iterations.is_empty());
    near(point.target_maximum, m.target_maximum);
    near(point.gap, 0.1);
    assert_eq!(point.jacobian, m.jacobian);
    assert!(m.full_stationarity[0].abs() <= 1e-10);
    assert!(m.feasible && m.stationary);
    solve(m.t, 2_f64.log10());
    assert_eq!(m.frozen_checks[0].maximum_threshold, Some(1.));
    assert_eq!(m.rows.len(), 6);
    let mut stationarity = [0., 1.];
    for (i, row) in m.jacobian.chunks_exact(2).enumerate() {
        for j in 0..2 {
            stationarity[j] += row[j] * m.multipliers[i];
        }
        assert!(m.values[i] <= 1e-10);
    }
    for (j, v) in stationarity.iter().enumerate() {
        assert!((v - m.z_lower[j] + m.z_upper[j]).abs() <= 1e-10);
    }
}
#[test]
fn normalized_tradeoffs() {
    let p = seed();
    let r = law(&[1., 3.]);
    for method in [
        Method::EpsilonConstraint {
            primary: 0,
            levels: vec![0.25],
        },
        Method::Augmented {
            weights: vec![vec![1., 1.]],
            augmentation: 0.1,
        },
    ] {
        let sweep = pareto::Request {
            controls: Controls {
                start: vec![],
                bounds: vec![],
                tolerance: 1e-10,
                activity_distance: 1e-6,
                max_iterations: 100,
                time_limit: Duration::from_secs(10),
                curvature: Curvature::LimitedMemory,
            },
            anchor_controls: LmControls::ceres(100),
            groups: vec![vec![0], vec![1]],
            weights: vec![],
            method,
            shared_iterations: 300,
            shared_time: Duration::from_secs(10),
        };
        let result = pareto_fit(&p, &r, sweep).unwrap();
        assert!(result.points[0].nondominated(), "{result:?}");
        solve(result.points[0].optimizer[0], 0.5);
        for &v in &result.points[0].costs().unwrap().normalized {
            solve(v, 0.25);
        }
    }
}
#[test]
fn global_profile_bootstrap_sequence_and_design() {
    let p = seed();
    let r = law(&[1., 3.]);
    let run = Execution {
        workers: 2,
        ..Default::default()
    };
    let c = GlobalFitControls {
        sampler: GlobalSampler::Sobol,
        sample_count: 6,
        seed: 1,
        de: None,
        polish_count: 2,
        cluster_distance: 0.01,
        screen_evaluation_budget: 8,
        maximum_iterations: 100,
        maximum_elapsed_time_seconds: 20.,
    };
    let g = global_fit(&p, &r, &c, run).unwrap();
    assert!(g.declared_start_guarantee_established);
    near(g.minima[0].cost, 1.);
    assert_eq!(
        g.samples,
        global_screen(&p, &r, &c, Execution::default())
            .unwrap()
            .samples
    );
    let results = fit_sequence(&p, &r, &[vec![0.25], vec![1.]], 100, 20., &[]).unwrap();
    assert_eq!(results.len(), 2);
    for out in &results {
        solve(out.physical[0], 2.);
    }
    let base = &results[0];
    let profile = profile_likelihood(
        &p,
        &r,
        base,
        ProfileOptions {
            coordinate: 0,
            grid: &[1., 3.],
            thresholds: &[Threshold::Delta(1.)],
            noise: ProfileNoiseScale::Known,
            point_iterations: &[],
        },
        run,
    )
    .unwrap();
    for point in profile.points {
        near(point.delta.unwrap(), 2.);
    }
    let boot = bootstrap_fit(
        &p,
        &r,
        base,
        BootstrapOptions {
            draws: &[
                Resample::Multiplicities(vec![2, 0]),
                Resample::Multiplicities(vec![0, 2]),
            ],
            levels: &[0.95],
            starts: None,
            predictions: &r.observations[..1],
        },
        run,
    )
    .unwrap();
    assert_eq!(boot.missing, 0);
    solve(boot.physical[0].mean.unwrap(), 2.);
    solve(boot.prediction_covariance[0], 2.);
    let candidate = DesignCandidate {
        observation: r.observations[0].clone(),
        weight: 1.,
        measurement_row: None,
    };
    let design = score_design(&p, &r, &base.optimizer, &[candidate], None, 1).unwrap();
    near(design.candidates[0].delta_d.unwrap(), 1.5f64.ln());
    assert_eq!(design.greedy.len(), 1);
}

#[test]
fn signed_information_and_missing_variance_are_distinct() {
    let p = seed();
    let mut r = law(&[1.5]);
    let exact = fit(&p, &r, &r.observations).unwrap();
    assert_eq!(exact.covariance.outcome, Cov::Available);
    assert_eq!(
        exact.prediction_uncertainty[0].outcome,
        Cov::MissingVarianceFactor
    );
    assert!(exact.prediction_uncertainty[0].variance.is_none());
    r = law(&[-0.5, 3.5]);
    r.controls.loss = FitLoss {
        kind: LossKind::Cauchy,
        scale: 1.,
    };
    r.multiplicities = vec![1, 1];
    let saddle = fit(&p, &r, &[]).unwrap();
    assert_eq!(saddle.covariance.outcome, Cov::IndefiniteInformation);
    assert!(saddle.refit_negative_curvature);
    assert_eq!(saddle.covariance.rank, 1);
    assert!(saddle.covariance.optimizer.is_empty());
}

#[test]
fn independent_workers_preserve_order_and_joint_cost() {
    let p = seed();
    let mut r = law(&[1., 3., 1.5, 2.5]);
    let serial = fit(&p, &r, &[]).unwrap();
    r.controls.workers = 3;
    let parallel = fit(&p, &r, &[]).unwrap();
    assert_eq!(serial.optimizer, parallel.optimizer);
    assert_eq!(serial.iteration_costs, parallel.iteration_costs);
    assert_eq!(serial.predictions, parallel.predictions);
    assert_eq!(serial.residuals, parallel.residuals);
    assert_eq!(serial.optimizer_jacobian, parallel.optimizer_jacobian);
    r.controls.maximum_iterations = 1;
    let limited = fit(&p, &r, &[]).unwrap();
    assert_eq!(limited.termination_kind, FitTermination::CeresLimit);
    assert_eq!(limited.covariance.outcome, Cov::NotConverged);
    assert!(limited.usable);
    assert_eq!(limited.covariance.rank, 1);
    near(limited.final_cost, limited.iteration_costs[1]);
}

#[test]
fn native_hydration_hold_rebuilds_the_dependent_action() {
    let mut doc = ParameterDocument {
        component_ids: vec!["water".into(), "plus".into(), "minus".into()],
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "born".into(),
        ionic_dispersion_choice: "all-ion-pairs".into(),
        permittivity_choice: "ion-specific-suppression".into(),
        ..Default::default()
    };
    let mut add = |field: &str, index: &[usize], magnitude: f64, unit: &str| {
        doc.entries.push(ParameterEntry {
            field: field.into(),
            identity: format!("{field}/{index:?}"),
            index: index.to_vec(),
            magnitude,
            unit: unit.into(),
        });
    };
    for (i, z) in [0., 1., -1.].into_iter().enumerate() {
        add("charge_number", &[i], z, "elementary-charge");
        add("segment_count", &[i], 2., "dimensionless");
        add("sigma_constant", &[i], 3.2, "angstrom");
        add("dispersion_energy_over_k", &[i], 340., "kelvin");
        // With a unit factor the shell and ion diameters coincide, so
        // changing the dielectric coefficient has exactly zero action.
        add("solvation_factor", &[i], 2., "dimensionless");
        if i == 0 {
            add("molar_mass", &[i], 18., "gram / mole");
            add("relative_permittivity", &[i], 78., "dimensionless");
        } else {
            add("packing_diameter", &[i], 2.6, "angstrom");
            add("debye_huckel_diameter", &[i], 2.7, "angstrom");
            add("ion_suppression_coefficient", &[i], 1.7, "dimensionless");
            add("born_diameter", &[i], 3.1, "angstrom");
        }
        for j in 0..i {
            add("k_ij", &[i, j], 0., "dimensionless");
        }
    }
    add("born_c_dielectric", &[], 0.2, "dimensionless");
    add("born_c_shell", &[], 0.3, "dimensionless");
    add(
        "ionic_region_relative_permittivity",
        &[],
        2.,
        "dimensionless",
    );
    let p = build_parameters(&doc).unwrap();
    let model = epcsaft_props::HelmholtzModel::new(p.clone(), vec![]).unwrap();
    let mut row = Observation {
        kind: K::SolvationGibbsEnergy,
        composition: vec![1., 0., 0.],
        species: vec![1],
        ion_indices: [1, 2],
        stoichiometry: [1, 1],
        ..density()
    };
    row.observed = epcsaft_fit::observations::predict(&model, &row)
        .value
        .unwrap();
    let mut r = Request {
        controls: controls(),
        observations: vec![row.clone()],
        ..Default::default()
    };
    r.coordinates.coordinates.push(Coordinate {
        targets: vec![CoordinateTarget::new(
            ParameterFamily::BornCDielectric,
            vec![0],
        )],
        origin: 0.2,
        lower: 0.1,
        upper: 0.4,
        ..Default::default()
    });
    r.holds.push(epcsaft_fit::api::NativeHydrationHold {
        reference: row,
        lower: 2.,
        upper: p.charging_diameter_angstrom[1] + 0.04,
        energy_tolerance: 1e-7,
        diameter_tolerance: 1e-12,
        maximum_iterations: 50,
    });
    let mut e = ObservationEvaluator::new(&p, &r).unwrap();
    let a = e.evaluate(&[0.], true).unwrap();
    near(a.chart.physical[1], 3.1);
    let b = e.evaluate(&[0.02], true).unwrap();
    let radial = |c: f64| 1. - 1. / 78. + 0.3 * c * (1. - 1. / 2.);
    near(b.chart.physical[1], 3.1 * radial(0.22) / radial(0.2));
    assert!(b.chart.holds[0].energy_error.abs() <= 1e-7);
    assert!(b.optimizer_gradient[(0, 0)].abs() <= 1e-12 * b.gradient[(0, 0)].abs());
    let committed = b.chart.physical[1];
    assert!(e.evaluate(&[0.18], true).is_err());
    assert!(e.failures[0].message.contains("OutsideBracket"));
    let record = e.failures[0].convergence.as_ref().unwrap();
    assert_eq!(
        record.cause,
        "hydration ion 1: hydration root outside bracket"
    );
    assert_eq!((record.evaluations, record.iterations), (2, 0));
    assert!(record.residual.is_nan());
    near(e.accepted.as_ref().unwrap().chart.physical[1], committed);
    near(e.evaluate(&[0.], true).unwrap().chart.physical[1], 3.1);
}

#[test]
fn joint_direct_virial_and_reaction_coordinate_columns_stay_zero_and_converge() {
    use epcsaft_eq::declared::ReactionLogPolynomial as Law;
    use epcsaft_fit::{
        coordinates::ReactionCoefficient,
        observations::{ObservationInputDirection, ResidualForm},
    };
    use epcsaft_props::HelmholtzModel;
    let p = seed();
    let model = HelmholtzModel::new(p.clone(), vec![]).unwrap();
    let mut virial = Observation {
        kind: K::SecondVirial,
        temperature: 320.,
        composition: vec![1.],
        form: ResidualForm::Difference,
        scale: 1e-4,
        ..Default::default()
    };
    virial.observed = epcsaft_fit::observations::predict(&model, &virial)
        .value
        .unwrap();
    let reaction_law = Law {
        coefficients: [2.5, -100., 0., 0., 0., 0.],
        reference_temperature: 300.,
        temperature_min: 250.,
        temperature_max: 450.,
        standard_state_id: "eos".into(),
    };
    let mut lnk = Observation {
        kind: K::LogEquilibriumConstant,
        temperature: 320.,
        reaction: "rxn".into(),
        reactions: vec![ReactionSpec {
            name: "rxn".into(),
            stoichiometry: vec![1.],
            law: ReactionLaw::Correlation(reaction_law),
            reference: None,
        }],
        form: ResidualForm::Difference,
        scale: 1.,
        ..Default::default()
    };
    lnk.observed = 3.0 - 100. / 320.;
    let mut r = Request {
        controls: controls(),
        observations: vec![virial.clone(), lnk],
        calibration_laws: [(
            "rxn".into(),
            ReactionLogPolynomial {
                a: 2.5,
                b: -100.,
                reference_temperature: 300.,
                temperature_min: 250.,
                temperature_max: 450.,
                standard_state_id: "eos".into(),
                ..Default::default()
            },
        )]
        .into(),
        ..Default::default()
    };
    r.coordinates.coordinates.push(Coordinate {
        targets: vec![CoordinateTarget::new(
            ParameterFamily::DispersionEnergyOverK,
            vec![0],
        )],
        origin: 330.,
        scale: 10.,
        lower: 300.,
        upper: 380.,
        ..Default::default()
    });
    r.coordinates.coordinates.push(Coordinate {
        reaction: Some(ReactionCoordinate {
            name: "rxn".into(),
            coefficient: ReactionCoefficient::A,
            ..Default::default()
        }),
        origin: 2.5,
        scale: 1.,
        lower: 0.,
        upper: 5.,
        ..Default::default()
    });
    // Also verify standalone direct differentiate with a pure reaction input direction.
    let direct_grad = epcsaft_fit::observations::differentiate(
        &model,
        &virial,
        &[ObservationInputDirection {
            reaction: Some(ReactionCoordinate {
                name: "rxn".into(),
                coefficient: ReactionCoefficient::A,
                ..Default::default()
            }),
            ..Default::default()
        }],
    );
    assert_eq!(direct_grad.status, ObservationStatus::Available);
    assert_eq!(direct_grad.value, vec![0.]);
    let mut eval = ObservationEvaluator::new(&p, &r).unwrap();
    let pt = eval.evaluate(&[0., 0.], true).unwrap();
    assert_eq!(
        pt.statuses,
        [ObservationStatus::Available, ObservationStatus::Available]
    );
    assert_eq!(pt.optimizer_gradient[(0, 1)], 0.);
    let out = fit(&p, &r, &[]).unwrap();
    assert!(out.usable && out.settled());
    near(out.physical[0], 340.);
    near(out.physical[1], 3.0);
}

#[test]
fn bootstrap_predictions_clear_multiplicities_and_normalize_log_ratio_rows() {
    use epcsaft_fit::observations::ResidualForm;
    use epcsaft_props::HelmholtzModel;
    let p = seed();
    let model = HelmholtzModel::new(p.clone(), vec![]).unwrap();
    let mut obs = Vec::new();
    for t in [295., 305., 315., 325.] {
        let mut row = Observation {
            temperature: t,
            ..density()
        };
        row.observed = epcsaft_fit::observations::predict(&model, &row)
            .value
            .unwrap();
        obs.push(row);
    }
    let mut r = Request {
        controls: FitControls {
            loss: FitLoss {
                kind: LossKind::Huber,
                scale: 1.,
            },
            ..controls()
        },
        observations: obs,
        multiplicities: vec![1, 2, 1, 1],
        ..Default::default()
    };
    r.coordinates.coordinates.push(Coordinate {
        targets: vec![CoordinateTarget::new(
            ParameterFamily::DispersionEnergyOverK,
            vec![0],
        )],
        origin: 335.,
        scale: 10.,
        lower: 300.,
        upper: 380.,
        ..Default::default()
    });
    let base = fit(&p, &r, &[]).unwrap();
    assert!(base.usable && base.settled());
    let pred_row = Observation {
        temperature: 310.,
        form: ResidualForm::LogRatio,
        observed: 0.,
        ..density()
    };
    let expected = epcsaft_fit::observations::predict(
        &model,
        &Observation {
            observed: 1.,
            ..pred_row.clone()
        },
    )
    .value
    .unwrap();
    let boot = bootstrap_fit(
        &p,
        &r,
        &base,
        BootstrapOptions {
            draws: &[
                Resample::Multiplicities(vec![1, 1, 1, 1]),
                Resample::Multiplicities(vec![2, 0, 1, 1]),
            ],
            levels: &[0.9],
            starts: Some(std::slice::from_ref(&base.optimizer)),
            predictions: &[pred_row],
        },
        Execution::default(),
    )
    .unwrap();
    assert_eq!(boot.predictions.len(), 1);
    assert_eq!(boot.predictions[0].missing, 0);
    assert_eq!(boot.records.len(), 2);
    assert!(boot.records.iter().all(|rec| rec.predictions[0].is_ok()));
    near(boot.predictions[0].mean.unwrap(), expected);
}

#[test]
fn residual_only_function_stop_restores_the_last_accepted_fit() {
    let p = seed();
    // The residual sum of squares has a minimum at 2, with an irreducible
    // cost of 10000. Even a perfect step saves only 0.25 from the start.
    let mut r = law(&[-98., 102.]);
    r.controls
        .solver_options
        .set(epcsaft_core::numerical_policy::SolverOption::Function, 1e-4)
        .unwrap();
    let out = fit(&p, &r, &[]).unwrap();
    assert!(out.settled(), "{out:?}");
    assert_eq!(out.iterations, 0);
    assert_eq!(out.physical, [1.5]);
    assert_eq!(out.predictions, [1.5, 1.5]);
    assert_eq!(out.final_cost, 10000.25);
    // Initial columns, one residual trial, then columns at the returned point.
    assert_eq!((out.residual_evaluations, out.jacobian_evaluations), (1, 2));
}
