use epcsaft_fit::{
    Error,
    fit_measurement::{
        InputReconciliation, MeasuredInput,
        MeasuredInputKind::{self, *},
        MeasurementChart,
        MeasurementChartError::{self as Refusal, *},
        MeasurementGroup,
        MeasurementKind::{self, *},
        MeasurementObservationMeta as Row, MeasurementUncertainty, factor_measurement_errors,
    },
    hydration::{
        EvaluatedCoordinates, HoldError, HoldEvaluation, HoldFailure, HydrationHold,
        evaluate_coordinates,
    },
    linear::Matrix,
};

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} vs {expected} within {tolerance}"
    );
}

fn hold(ion: usize, target: f64) -> HydrationHold {
    HydrationHold {
        ion,
        ion_indices: [ion, ion + 1],
        target,
        initial: 3.5,
        lower: 1.0,
        upper: 8.0,
        energy_tolerance: 1e-13,
        diameter_tolerance: 1e-13,
        maximum_iterations: 50,
    }
}

fn hydrated(u: f64, v: f64) -> EvaluatedCoordinates {
    let map = Matrix::new(3, 2, vec![2., 1., -1., 2., 7., -6.]).unwrap();
    evaluate_coordinates(
        &[2. + 2. * u + v, 1. - u + 2. * v],
        &[7. * u - 6. * v],
        &map,
        &[],
        &[hold(1, 3.), hold(3, 11.)],
        |i, d, p| {
            Ok(if i == 0 {
                HoldEvaluation {
                    value: d * d + p[0] - 3. * p[1],
                    derivative: 2. * d,
                    independent_derivative: vec![1., -3.],
                }
            } else {
                HoldEvaluation {
                    value: 2. * d + 2. * p[0] + p[1],
                    derivative: 2.,
                    independent_derivative: vec![2., 1.],
                }
            })
        },
    )
    .unwrap()
}

#[test]
fn implicit_diameters_chain_through_dense_ties_before_reaction_rows() {
    let center = hydrated(0., 0.);
    assert_eq!(center.map.rows(), 5);
    assert_eq!(center.map.cols(), 2);
    for (i, expected) in [2., 1., 2., 3., 0.].into_iter().enumerate() {
        close(center.physical[i], expected, 1e-12);
    }
    // d1 = sqrt(4 - 5u + 5v), d2 = (6 - 3u - 4v)/2.
    let exact = [[2., 1.], [-1., 2.], [-1.25, 1.25], [-1.5, -2.], [7., -6.]];
    let h = 2f64.powi(-17);
    for (j, (du, dv)) in [(h, 0.), (0., h)].into_iter().enumerate() {
        let plus = hydrated(du, dv);
        let minus = hydrated(-du, -dv);
        for (i, row) in exact.iter().enumerate() {
            close(center.map[(i, j)], row[j], 1e-12);
            close(
                center.map[(i, j)],
                (plus.physical[i] - minus.physical[i]) / (2. * h),
                1e-10,
            );
        }
    }
    let first = &center.holds[0];
    close(first.derivative, 4., 1e-12);
    assert_eq!(first.parameter_derivative, [1., -3., first.derivative, 0.]);
    assert_eq!(center.holds[1].parameter_derivative, [2., 1., 0., 2.]);
    assert!(first.energy_error.abs() <= 1e-13 && first.uncertainty <= 1e-13);
}

#[test]
fn bracket_safeguard_and_both_stopping_tests_are_required() {
    // Starting at 1, Newton proposes 8.5 for d² = 16. Bisect [1,8] instead.
    let mut h = hold(1, 16.);
    h.initial = 1.;
    h.energy_tolerance = 20.;
    h.maximum_iterations = 2;
    let solve = |h| {
        evaluate_coordinates(&[], &[], &Matrix::zeros(0, 0), &[], &[h], |_, d, _| {
            Ok(HoldEvaluation {
                value: d * d,
                derivative: 2. * d,
                independent_derivative: vec![],
            })
        })
    };
    let HoldError::Refused {
        cause: HoldFailure::Exhausted(last),
        ..
    } = solve(h).unwrap_err()
    else {
        panic!()
    };
    assert_eq!(
        (last.diameter, last.energy_error, last.iterations),
        (4.5, 4.25, 2)
    );
    close(last.correction, 4.25 / 9., 1e-12);
    close(last.uncertainty, 4.25 / 9., 1e-12);
    h.diameter_tolerance = 10.;
    h.energy_tolerance = 1e-13;
    h.maximum_iterations = 1;
    let HoldError::Refused {
        cause: HoldFailure::Exhausted(last),
        ..
    } = solve(h).unwrap_err()
    else {
        panic!()
    };
    assert_eq!((last.correction, last.uncertainty), (7.5, 7.));
    h.maximum_iterations = 50;
    close(solve(h).unwrap().physical[0], 4., 1e-12);
}

#[test]
fn holds_restart_from_the_declared_bracket_and_retain_the_offending_ion() {
    let run = |target, fail: bool| {
        let mut visited = vec![];
        let trial = evaluate_coordinates(
            &[],
            &[],
            &Matrix::zeros(0, 1),
            &[],
            &[hold(1, 2.), hold(3, target)],
            |i, d, _| {
                if i == 1 {
                    visited.push(d);
                    if fail && d == 3.5 {
                        return Err("reference unavailable".into());
                    }
                }
                Ok(HoldEvaluation {
                    value: d,
                    derivative: 1.,
                    independent_derivative: vec![],
                })
            },
        );
        assert_eq!(&visited[..2], &[1., 8.]);
        trial
    };
    assert_eq!(run(3., false).unwrap().physical, [2., 3.]);
    assert!(matches!(
        run(10., false),
        Err(HoldError::Refused {
            index: 1,
            ion: 3,
            cause: HoldFailure::OutsideBracket {
                low_error: -9.,
                high_error: -2.
            }
        })
    ));
    assert!(matches!(run(3.,true),Err(HoldError::Refused {index:1,ion:3,
        cause:HoldFailure::Reference {diameter:3.5,cause}}) if cause=="reference unavailable"));
    assert_eq!(run(5., false).unwrap().physical, [2., 5.]);
}

#[test]
fn singular_duplicate_coupled_and_active_holds_are_refused() {
    let run = |holds: &[HydrationHold], active: &[usize]| {
        evaluate_coordinates(&[], &[], &Matrix::zeros(0, 0), active, holds, |_, d, _| {
            Ok(HoldEvaluation {
                value: (d - 3.5).powi(3),
                derivative: 3. * (d - 3.5).powi(2),
                independent_derivative: vec![],
            })
        })
    };
    let h = hold(1, 0.);
    assert!(matches!(
        run(&[h], &[]),
        Err(HoldError::Refused {
            cause: HoldFailure::Singular {
                derivative: 0.,
                iteration: 1,
                ..
            },
            ..
        })
    ));
    assert!(matches!(
        run(&[h, h], &[]),
        Err(HoldError::Refused {
            index: 1,
            cause: HoldFailure::Duplicate,
            ..
        })
    ));
    assert!(matches!(
        run(&[h], &[1]),
        Err(HoldError::Refused {
            cause: HoldFailure::IndependentlyActive,
            ..
        })
    ));
    assert!(matches!(
        run(&[hold(2, 0.), h], &[]),
        Err(HoldError::Refused {
            cause: HoldFailure::Coupled,
            ..
        })
    ));
}

fn row(kind: MeasurementKind) -> Row {
    Row {
        kind,
        difference: true,
        weight: 1.,
        state_key: "liquid".into(),
        temperature: Some(300.),
        pressure: Some(1e5),
        molality: None,
        composition: vec![0.3, 0.2, 0.5],
        charges: vec![0; 3],
        source_temperature_bounds: None,
    }
}

fn input(
    kind: MeasuredInputKind,
    species: usize,
    sigma: f64,
    lower: f64,
    upper: f64,
) -> MeasuredInput {
    let unit = match kind {
        Temperature => "K",
        Pressure => "Pa",
        Molality => "mol/kg",
        MoleFraction => "mol/mol",
    };
    MeasuredInput {
        kind,
        species,
        sigma,
        lower,
        upper,
        unit: unit.into(),
    }
}

fn uncertainty(inputs: Vec<MeasuredInput>) -> MeasurementUncertainty {
    MeasurementUncertainty {
        groups: vec![MeasurementGroup {
            rows: vec![0],
            inputs,
            ..Default::default()
        }],
        output_sigma: vec![1.],
        ..Default::default()
    }
}

#[test]
fn fraction_directions_preserve_charge_support_and_declared_total() {
    for (kind, feed, charges, dependent, independent, total, expected) in [
        (
            PressureClosed,
            vec![0.3, 0.2, 0.5],
            vec![0; 3],
            vec![2],
            0,
            1.,
            vec![1., 0., -1.],
        ),
        (
            Equilibrium,
            vec![7., 1., 2., 0.],
            vec![0, 2, -1, 0],
            vec![0, 2],
            1,
            10.,
            vec![-30., 10., 20., 0.],
        ),
        (
            PressureClosed,
            vec![0.8, 0.1, 0.1],
            vec![0, 1, -1],
            vec![1, 2],
            0,
            1.,
            vec![1., -0.5, -0.5],
        ),
    ] {
        let x = feed[independent] / total;
        let rows = [Row {
            composition: feed.clone(),
            charges: charges.clone(),
            ..row(kind)
        }];
        let mut m = uncertainty(vec![input(
            MoleFraction,
            independent,
            0.01,
            x - 0.05,
            x + 0.05,
        )]);
        m.groups[0].dependent_species = dependent;
        m.groups[0].feed_total_mol = total;
        let chart = MeasurementChart::new(1, &rows, &m, false).unwrap();
        let dx = &chart.columns()[0].feed_direction;
        assert_eq!(*dx, expected);
        let charge = |v: &[f64]| v.iter().zip(&charges).map(|(x, &q)| x * f64::from(q)).sum();
        close(dx.iter().sum(), 0., 1e-12);
        close(charge(dx), 0., 1e-12);
        let applied = chart.apply(&[9., 2.]).unwrap();
        let state = &applied[0].composition;
        close(state.iter().sum(), total, 1e-12);
        close(charge(state), 0., 1e-12);
        close(state[independent] / total, x + 0.02, 1e-12);
        assert_eq!(chart.apply(&[9., 0.]).unwrap()[0].composition, feed);
    }
}

fn rejected(rows: &[Row], m: &MeasurementUncertainty) -> Refusal {
    MeasurementChart::new(1, rows, m, false).unwrap_err()
}

#[test]
fn full_box_extrema_and_supported_independent_and_dependent_species() {
    let mut rows = [row(PressureClosed)];
    let mut m = uncertainty(vec![
        input(MoleFraction, 0, 0.01, 0., 0.65),
        input(MoleFraction, 1, 0.01, 0., 0.45),
    ]);
    m.groups[0].dependent_species = vec![2];
    assert_eq!(rejected(&rows, &m), FeedBox); // each column alone fits
    m.groups[0].inputs.pop();
    m.groups[0].inputs[0].upper = 0.8;
    rows[0].composition = vec![0.30000000000000004, 0.2, 0.49999999999999994];
    MeasurementChart::new(1, &rows, &m, false).unwrap(); // admitted roundoff at a face
    rows[0].composition = vec![0., 0.5, 0.5];
    assert_eq!(rejected(&rows, &m), Support);
    rows[0].composition = vec![0.5, 0.5, 0.];
    assert_eq!(rejected(&rows, &m), Support);
    rows[0].composition = vec![0.5, 0.25, 0.25];
    rows[0].charges = vec![-1, 1, 1];
    assert_eq!(rejected(&rows, &m), SingularClosure);
    m.groups[0].dependent_species = vec![1, 2];
    assert_eq!(rejected(&rows, &m), SingularClosure);
    rows[0].charges[0] = 0;
    assert_eq!(rejected(&rows, &m), ChargeBalance);
    rows[0].kind = Equilibrium;
    m.groups[0].feed_total_mol = 2.;
    assert_eq!(rejected(&rows, &m), FeedTotal);
}

#[test]
fn shared_ionic_inputs_use_one_correction_and_the_strictest_molality_domain() {
    let ionic = Row {
        molality: Some(0.5),
        composition: vec![1., 0., 0.],
        charges: vec![0, 1, -1],
        ..row(Electrolyte)
    };
    let mut rows = [
        ionic.clone(),
        Row {
            kind: OsmoticCoefficient,
            ..ionic
        },
    ];
    let mut m = uncertainty(vec![
        input(Temperature, 0, 0.5, 290., 310.),
        input(Pressure, 0, 2000., 5e4, 1.5e5),
        input(Molality, 0, 0.05, 0., 8.),
    ]);
    m.groups[0].rows.push(1);
    m.output_sigma.push(2.);
    assert_eq!(rejected(&rows, &m), MolalityDomain);
    m.groups[0].rows.reverse();
    assert_eq!(rejected(&rows, &m), MolalityDomain);
    m.groups[0].inputs[2].lower = 1e-8;
    let chart = MeasurementChart::new(1, &rows, &m, false).unwrap();
    let point = [5., 2., -1., 1.];
    let applied = chart.apply(&point).unwrap();
    for r in applied {
        assert_eq!(
            (r.temperature, r.pressure, r.molality),
            (Some(301.), Some(98000.), Some(0.55))
        );
    }
    let result = chart
        .reconcile(
            &point,
            &[2., -4.],
            Some(&Matrix::new(2, 4, vec![1.; 8]).unwrap()),
        )
        .unwrap();
    assert_eq!(result.residuals, [2., -2., 2., -1., 1.]);
    assert_eq!(
        result.jacobian.unwrap().values(),
        &[
            1., 0.5, 2000., 0.05, 0.5, 0.25, 1000., 0.025, 0., 1., 0., 0., 0., 0., 1., 0., 0., 0.,
            0., 1.
        ]
    );
    assert_eq!((result.output_cost, result.input_cost), (4., 3.));
    rows[0].pressure = Some(100001.);
    assert_eq!(rejected(&rows, &m), ConflictingState);
    rows[0].pressure = Some(1e5);
    rows[0].state_key = "other branch".into();
    assert_eq!(rejected(&rows, &m), ConflictingState);
}

#[test]
fn declarations_refuse_unsupported_uncertainty_and_ambiguous_membership() {
    let mut rows = [row(LogEquilibriumConstant)];
    rows[0].source_temperature_bounds = Some((280., 330.));
    let mut m = uncertainty(vec![input(Temperature, 0, 2., 250., 310.)]);
    assert_eq!(rejected(&rows, &m), SourceInterval);
    m.groups[0].inputs[0].lower = 280.;
    assert_eq!(
        MeasurementChart::new(0, &rows, &m, true).unwrap_err(),
        Minimax
    );
    for (weight, difference, sigma, error) in [
        (2., true, 1., RelativeWeight),
        (1., false, 1., ResidualForm),
        (1., true, 0., OutputSigma),
        (1., true, f64::NAN, OutputSigma),
    ] {
        let r = Row {
            weight,
            difference,
            ..rows[0].clone()
        };
        m.output_sigma[0] = sigma;
        assert_eq!(rejected(&[r], &m), error);
    }
    m.output_sigma[0] = 1.;
    m.groups[0].rows.push(0);
    assert_eq!(rejected(&rows, &m), OverlappingGroups);
    m.groups[0].rows.pop();
    m.groups[0]
        .inputs
        .push(input(Temperature, 1, 0., 290., 310.));
    assert_eq!(rejected(&rows, &m), DuplicateInput);
    m.groups[0].inputs.pop();
    m.groups[0].inputs[0].unit = "C".into();
    assert_eq!(rejected(&rows, &m), Unit);
    m.groups[0].inputs[0] = input(Pressure, 0, 1., 1., 2e5);
    assert_eq!(rejected(&rows, &m), UnsupportedInput);
    rows[0] = row(Equilibrium);
    rows[0].pressure = None;
    assert_eq!(rejected(&rows, &m), UnsupportedInput);
    for kind in [Stability, Addition, Unsupported] {
        assert_eq!(rejected(&[row(kind)], &m), UnsupportedObservation);
    }
    m.groups[0].inputs[0].sigma = -1.;
    assert_eq!(rejected(&rows, &m), InputSigma);
}

#[test]
fn joint_matrix_requires_standardized_symmetric_positive_definite_errors() {
    let check = |m: &Matrix| factor_measurement_errors(&[2., 3.], None, Some(m)).unwrap_err();
    let mut r = Matrix::identity(2);
    assert_eq!(
        factor_measurement_errors(&[2., 3.], Some(&r), Some(&r)).unwrap_err(),
        BothMatrices
    );
    assert_eq!(
        factor_measurement_errors(&[2., 3.], Some(&r), None).unwrap_err(),
        Diagonal
    );
    assert_eq!(check(&Matrix::zeros(1, 4)), Numerical(Error::Shape));
    r[(0, 1)] = f64::NAN;
    assert_eq!(check(&r), Numerical(Error::NonFinite));
    r[(0, 1)] = 0.5;
    assert_eq!(check(&r), Numerical(Error::NotSymmetric));
    r[(1, 0)] = 0.5 + f64::EPSILON;
    let l = factor_measurement_errors(&[2., 3.], None, Some(&r))
        .unwrap()
        .unwrap();
    assert_eq!(l[(1, 0)], r[(1, 0)]);
    r[(0, 1)] = 1.;
    r[(1, 0)] = 1.;
    assert_eq!(check(&r), Numerical(Error::NotPositiveDefinite));
}

fn linear_trial(chart: &MeasurementChart<'_>, p: &[f64], jacobian: bool) -> InputReconciliation {
    let states = chart.apply(p).unwrap();
    let t = |i: usize| states[i].temperature.unwrap() - 300.;
    // Physical temperature slopes 3 and -2. Unused input columns and
    // excluded rows are intentionally unavailable, even in a full evaluation.
    let differences = [p[0] + 3. * t(0), f64::NAN, 2. * p[0] - 2. * t(2), f64::NAN];
    let actions = jacobian.then(|| {
        Matrix::new(
            4,
            3,
            vec![
                1.,
                f64::NAN,
                3.,
                f64::NAN,
                f64::NAN,
                f64::NAN,
                2.,
                -2.,
                f64::NAN,
                f64::NAN,
                f64::NAN,
                f64::NAN,
            ],
        )
        .unwrap()
    });
    chart.reconcile(p, &differences, actions.as_ref()).unwrap()
}

#[test]
fn compact_joint_whitening_conditional_cost_and_complete_trial_jacobian() {
    let rows = [
        row(PressureClosed),
        Row {
            weight: 0.,
            ..row(PressureClosed)
        },
        row(PressureClosed),
        row(Stability),
    ];
    let group = |i, sigma| MeasurementGroup {
        rows: vec![i],
        inputs: vec![input(Temperature, 0, sigma, 290., 310.)],
        ..Default::default()
    };
    let mut m = MeasurementUncertainty {
        groups: vec![group(2, 2.), group(1, 1.), group(0, 0.5)],
        output_sigma: vec![2., 0., 4., 0.],
        ..Default::default()
    };
    m.groups[2]
        .inputs
        .insert(0, input(Pressure, 0, 0., 1e5, 1e5));
    // Kac-Murdock-Szegő correlation: successive standardized innovations
    // are (e_i - rho e_{i-1}) / sqrt(1-rho²), including the output/input boundary.
    let sd = [2., 4., 2., 0.5];
    let rho = 0.5_f64;
    let r = Matrix::from_fn(4, 4, |i, j| rho.powi(i.abs_diff(j) as i32));
    m.covariance = Some(Matrix::from_fn(4, 4, |i, j| r[(i, j)] * sd[i] * sd[j]));
    let chart = MeasurementChart::new(1, &rows, &m, false).unwrap();
    assert_eq!(chart.rows(), [0, 2, 4, 5]);
    let (mut lower, mut upper) = (vec![-2.], vec![2.]);
    chart.bounds(&mut lower, &mut upper).unwrap();
    assert_eq!(lower, [-2., -5., -20.]);
    assert_eq!(upper, [2., 5., 20.]);
    assert_eq!(chart.apply(&[0., 6., 0.]).unwrap_err(), Bounds);
    let p = [1., 0.25, -0.5];
    let result = linear_trial(&chart, &p, true);
    assert_eq!(result.values, [300.5, 299.75]);
    assert_eq!(result.corrections, [0.25, -0.5]);
    assert_eq!(result.row_groups, [2, 1, 0, 4, 0, 2]);
    assert_eq!(result.column_groups, [0, 2]);
    assert_eq!(result.column_inputs, [0, 1]);
    assert_eq!((result.residuals[1], result.residuals[3]), (0., 0.));
    let e = [0.125, 0.25, 0.25, -0.5];
    let z: Vec<_> = chart.rows().iter().map(|&i| result.residuals[i]).collect();
    let reconstructed = chart.factor().unwrap().apply(&z).unwrap();
    let defect: f64 = reconstructed
        .iter()
        .zip(e)
        .map(|(a, b)| (a - b).powi(2))
        .sum();
    assert!(defect.sqrt() <= 1e-12);
    let precision_form = |v: &[f64]| {
        v[0] * v[0]
            + v.windows(2)
                .map(|w| (w[1] - rho * w[0]).powi(2) / (1. - rho * rho))
                .sum::<f64>()
    };
    close(z.iter().map(|v| v * v).sum(), precision_form(&e), 1e-12);
    close(result.output_cost, 0.5 * precision_form(&e[..2]), 1e-12);
    close(
        result.input_cost,
        0.5 * (precision_form(&e) - precision_form(&e[..2])),
        1e-12,
    );
    for k in 0..2 {
        close(
            result.penalties[k],
            (e[k + 2] - rho * e[k + 1]).powi(2) / (1. - rho * rho),
            1e-12,
        );
    }
    let jacobian = result.jacobian.unwrap();
    let h = 2f64.powi(-10);
    for c in 0..3 {
        let mut plus = p;
        let mut minus = p;
        plus[c] += h;
        minus[c] -= h;
        let a = linear_trial(&chart, &plus, false);
        let b = linear_trial(&chart, &minus, false);
        for i in 0..6 {
            close(
                jacobian[(i, c)],
                (a.residuals[i] - b.residuals[i]) / (2. * h),
                1e-10,
            );
        }
    }
    m.covariance = None;
    m.correlation = Some(r);
    let correlation = MeasurementChart::new(1, &rows, &m, false).unwrap();
    let alternative = linear_trial(&correlation, &p, true);
    assert_eq!(alternative.residuals, result.residuals);
    assert_eq!(alternative.jacobian.unwrap(), jacobian);
}

#[test]
fn finite_whitened_operands_can_still_overflow_the_output_cost() {
    // Admitted nearly perfectly correlated outputs, with opposite-signed errors.
    let rows = [row(PressureClosed), row(PressureClosed)];
    let rho = 1. - 1e-12;
    let m = MeasurementUncertainty {
        output_sigma: vec![1., 1.],
        correlation: Some(Matrix::new(2, 2, vec![1., rho, rho, 1.]).unwrap()),
        ..Default::default()
    };
    let chart = MeasurementChart::new(1, &rows, &m, false).unwrap();
    let errors = [1e153, -1e153];
    let mut operands = errors;
    chart.whiten(&mut operands, None).unwrap();
    assert!(operands.iter().all(|v| v.is_finite()));
    assert!(operands[1].abs() > f64::MAX.sqrt());
    assert_eq!(
        chart.reconcile(&[0.], &errors, None).unwrap_err(),
        NonFiniteWhitenedCost
    );
    let actions = Matrix::new(2, 1, vec![1e305, -1e305]).unwrap();
    assert_eq!(
        chart
            .reconcile(&[0.], &[0., 0.], Some(&actions))
            .unwrap_err(),
        NonFiniteWhitenedOperands
    );
}
