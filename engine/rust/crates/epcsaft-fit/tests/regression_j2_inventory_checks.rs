mod support_a;
use DensityBranch::Liquid as L;
use epcsaft_core::{
    convergence::Stop,
    numerical_policy::FIT_RANK_RECIPROCAL_CONDITION,
    physical_constants::{
        ANGSTROM_M, ELEMENTARY_CHARGE_C as E, GAS_CONSTANT_J_PER_MOL_K as R,
        PARTICLE_THERMAL_ENERGY_J_PER_K as KB, PARTICLES_PER_MOL, PI,
        VACUUM_PERMITTIVITY_F_PER_M as EPSILON,
    },
};
use epcsaft_eq::declared::{CompiledModel, TargetKind, compile_problem};
use epcsaft_fit::{
    api::{CheckGroup, CheckMetric, FitCovarianceStatus as Cov, MinimaxRequest},
    fit::{evaluate_checks, fit_minimax, fit_start, observations_at},
};
use epcsaft_props::{
    PropertyObservable::{
        ResidualEnthalpy, ResidualIsobaricHeatCapacity as ResidualCp, TotalEnthalpy,
    },
    ThermochemistryRecord,
    actions::{
        DensityActionDirection, ParameterActionDirection as Par, PressureActionDirection as Dir,
        PropertyActionStatus,
        PropertyObservable::{
            ResidualIsobaricHeatCapacity as CpRes, TotalIsobaricHeatCapacity as Cp,
        },
    },
    ideal::{Anchor, Correlation, Form, Interval},
};
use support_a::*;
fn water(full: bool) -> Parameters {
    let mut d = document(&[if full {
        [1.204659, 2.7927, 353.9449, 18.01528]
    } else {
        [1.2047, 2.7927, 353.95, 18.0153]
    }]);
    water_terms(&mut d);
    d.association_choice = "general-site".into();
    d.site_component = vec![0, 0];
    d.site_multiplicity = vec![1, 1];
    let (e, v) = if full {
        (2425.6714, 0.0450989)
    } else {
        (2425.7, 0.04509)
    };
    edge(&mut d, 0, 1, e, v);
    build_parameters(&d).unwrap()
}
fn thermal(n: usize) -> ThermochemistryRecord {
    ThermochemistryRecord {
        standard_pressure: 1e5,
        formation_references: vec![],
        component_intervals: vec![
            vec![Interval {
                lower: 150.,
                upper: 500.,
                lower_inclusive: true,
                upper_inclusive: true,
                correlation: Correlation {
                    source_pressure: 1e5,
                    form: Form::Polynomial(
                        vec![4. * R],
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
    }
}
fn hot(p: Parameters, a: Vec<ActiveParameter>) -> HelmholtzModel {
    let n = p.component_count();
    HelmholtzModel::with_options(p, a, Some(thermal(n)), Default::default()).unwrap()
}
fn cp(t: f64, p: f64, x: &[f64]) -> Observation {
    Observation {
        kind: K::IsobaricHeatCapacity,
        ..density(t, p, x, L, false)
    }
}
#[test]
fn check_cp_derivatives() {
    let mut cols = vec![
        active(Family::SegmentCount, &[0]),
        active(Family::SigmaConstant, &[0]),
        active(Family::DispersionEnergyOverK, &[0]),
    ];
    let eth = cols.clone();
    cols.push(active(Family::AssociationEnergyOverK, &[1, 2]));
    cols.push(active(Family::AssociationVolume, &[1, 2]));
    let mixed = vec![
        active(Family::Kij, &[1, 2]),
        active(Family::SegmentCount, &[0]),
        active(Family::AssociationEnergyOverK, &[3, 12]),
        active(Family::AssociationVolume, &[11, 14]),
    ];
    for (i, (p, t, pr, x, active, steps)) in [
        (
            neutral(&NEUTRAL[1..2]),
            200.,
            217800.6949469248,
            vec![1.],
            eth,
            vec![5e-4, 5e-4, 0.05],
        ),
        (
            water(true),
            298.15,
            1e5,
            vec![1.],
            cols.clone(),
            vec![5e-4, 5e-4, 0.05, 1., 1e-5],
        ),
        (
            water(true),
            400.,
            1e6,
            vec![1.],
            cols,
            vec![5e-4, 5e-4, 0.05, 1., 1e-5],
        ),
        (
            associating(),
            313.15,
            1e5,
            vec![0.25, 0.75],
            mixed,
            vec![1e-4, 5e-4, 1., 1e-5],
        ),
    ]
    .into_iter()
    .enumerate()
    {
        let m = hot(p, active.clone());
        let row = cp(t, pr, &x);
        let v = predict(&m, &row);
        let g = differentiate_with(&m, &row, &v, &Default::default());
        assert_eq!(v.status, Status::Available, "{v:?}");
        assert_eq!(g.status, Status::Available, "{g:?}");
        let state = m
            .state_at_pressure(t, pr, &x, L, None, true, false, Default::default())
            .unwrap();
        let y = v.value.unwrap();
        agree(
            y - state.caloric(ResidualCp).unwrap(),
            4. * R,
            1e-12 * y.max(1.),
            0.,
        );
        let mut lift: f64 = 0.;
        for (k, (coordinate, h)) in active.into_iter().zip(steps).enumerate() {
            let exact = g.value[k];
            let f = |s| {
                let mut a = m.active_parameter_values();
                a[k] += s;
                value(&m.with_active_values(&a).unwrap(), &row)
            };
            let weak = k == 2 && matches!(i, 1 | 3);
            let fine = ladder(exact, h, weak, f);
            let coarse = (f(h) - f(-h)) / (2. * h);
            let rich = (4. * fine - coarse) / 3.;
            if weak {
                assert!(
                    fine != 0.
                        && (fine - coarse).abs() < 5e-6 * fine.abs()
                        && (rich - fine).abs() < 5e-6 * fine.abs()
                );
            } else {
                assert!(fine.abs() >= 1e-2);
            }
            agree(
                exact,
                rich,
                5e-6 * if weak { rich.abs() } else { rich.abs().max(1.) },
                0.,
            );
            let parameter = vec![Par {
                coordinate,
                value: 1.,
            }];
            let a = m
                .pressure_actions(
                    t,
                    pr,
                    &x,
                    L,
                    &[Cp, CpRes],
                    &[Dir {
                        composition: vec![0.; x.len()],
                        parameter: parameter.clone(),
                        ..Default::default()
                    }],
                )
                .unwrap();
            let b = m
                .density_actions(
                    t,
                    state.molar_density,
                    &x,
                    &[Cp],
                    &[DensityActionDirection {
                        composition: vec![0.; x.len()],
                        parameter,
                        ..Default::default()
                    }],
                )
                .unwrap();
            agree(
                a.results[0].action.unwrap(),
                a.results[1].action.unwrap(),
                0.,
                1e-12,
            );
            lift = lift
                .max((exact - b.results[0].action.unwrap()).abs() / (5e-6 * fine.abs().max(1.)));
        }
        assert!(lift > 1e3);
    }
    let p = neutral(&NEUTRAL[1..2]);
    let v = predict(&model(&p), &cp(200., 217800.6949469248, &[1.]));
    assert_eq!(
        (v.status, v.value),
        (Status::ThermochemistryUnavailable, None)
    );
    let a = predict(&hot(p, vec![]), &cp(200., 1e10, &[1.]));
    assert_eq!((a.status, a.value), (Status::DensityUnavailable, None));
    assert!(!a.message.is_empty());
}
#[test]
fn check_enthalpy_targets() {
    let p = neutral(&NEUTRAL[1..2]);
    let m = hot(p.clone(), vec![]);
    let mut r = request(
        vec![coordinate(
            F::DispersionEnergyOverK,
            &[0],
            0.,
            1.,
            f64::NEG_INFINITY,
            f64::INFINITY,
        )],
        vec![],
    );
    r.thermochemistry = Some(thermal(1));
    for t in [320., 340.] {
        let mut a = inputs(&m, vec![1.]);
        let h = m
            .state_at_pressure(t, 5e6, &[1.], L, None, true, false, Default::default())
            .unwrap()
            .caloric(TotalEnthalpy)
            .unwrap();
        a.specification.temperature = Intensive::Free(Some(330.));
        a.specification.targets = vec![(
            TargetKind::Enthalpy,
            epcsaft_eq::declared::TargetValue::Molar(h),
        )];
        let b = DeclaredProblem::new(
            DeclaredTopology::new(phase(Liquid, Free, &[0]), vec![]).unwrap(),
            a,
        )
        .unwrap();
        r.observations.push(Observation {
            observed: t,
            ..solved(K::EquilibriumTemperature, b)
        });
    }
    let single = r
        .observations
        .iter()
        .map(|o| {
            let mut s = r.clone();
            s.observations = vec![o.clone()];
            let v = evaluated(&p, &s, &[191.42]);
            (v.predictions[0], v.gradient[(0, 0)])
        })
        .collect::<Vec<_>>();
    assert_ne!(single[0].0, single[1].0);
    assert_ne!(single[0].1, single[1].1);
    for order in [[0, 1], [1, 0]] {
        let v = evaluated(&p, &r, &[191.42]);
        assert_eq!(v.predictions, order.map(|i| single[i].0));
        assert_eq!(v.gradient.values(), order.map(|i| single[i].1));
        r.observations.reverse();
    }
}
#[test]
fn check_cp_recovery() {
    let mut p = water(true);
    let mut r = request(
        vec![
            coordinate(F::SegmentCount, &[0], 1.204659, 0.1, 0.8, 2.),
            coordinate(F::SigmaConstant, &[0], 2.7927, 0.05, 2.4, 3.2),
            coordinate(F::DispersionEnergyOverK, &[0], 353.9449, 10., 200., 500.),
            coordinate(
                F::AssociationEnergyOverK,
                &[1, 2],
                2425.6714,
                100.,
                1500.,
                3500.,
            ),
            coordinate(F::AssociationVolume, &[1, 2], 0.0450989, 0.005, 0.005, 0.2),
        ],
        vec![],
    );
    r.thermochemistry = Some(thermal(1));
    let m = hot(p.clone(), vec![]);
    for t in [300., 340., 380., 420.] {
        for mut row in [
            density(t, 1e6, &[1.], L, false),
            cp(t, 1e6, &[1.]),
            solved(K::EquilibriumPressure, saturation(&p, t, 1e5)),
        ] {
            row.observed = value(&m, &row);
            r.observations.push(row);
        }
    }
    p.segment_count[0] *= 1.02;
    p.sigma_constant[0] *= 1.02;
    p.dispersion_energy_over_k[0] *= 1.02;
    for i in [1, 2] {
        p.association_energy_over_k[i] *= 1.02;
        p.association_volume[i] *= 1.05;
    }
    let a = fit(&p, &r, &[]).unwrap();
    assert!(
        a.usable && a.status == "converged",
        "{} {:?} {:?}",
        a.message,
        a.physical,
        a.failures.last()
    );
    for i in 0..5 {
        agree(a.physical[i], r.coordinates.coordinates[i].origin, 0., 1e-6);
    }
    agree(a.final_cost, 0., 1e-14, 0.);
    assert_eq!(
        (a.covariance.outcome, a.covariance.rank),
        (Cov::Available, 5)
    );
}
fn recovery(rows: &[Observation], epsilon: f64, k: f64, hi: f64) -> (Parameters, Request) {
    let mut p = neutral(&NEUTRAL[..2]);
    p.dispersion_energy_over_k[0] = epsilon;
    p.k_ij[1..3].fill(k);
    (
        p,
        request(
            vec![
                coordinate(F::DispersionEnergyOverK, &[0], 150., 10., 140., hi),
                coordinate(F::Kij, &[1, 2], 0., 0.1, -0.2, 0.2),
            ],
            rows.to_vec(),
        ),
    )
}
fn projected(r: &Request, a: &Output) -> f64 {
    let (lo, hi) = r.coordinates.optimizer_bounds();
    let n = a.optimizer.len();
    (0..n)
        .map(|i| {
            let g = a
                .weighted_residuals
                .iter()
                .zip(a.optimizer_jacobian.chunks_exact(n))
                .map(|(v, j)| v * j[i])
                .sum::<f64>();
            let x = a.optimizer[i];
            (x - (x - g).clamp(lo[i], hi[i])).abs()
        })
        .fold(0., f64::max)
}
#[test]
fn check_j2() {
    let (mut truth, mut rows) = truth();
    let (p, mut r) = recovery(&rows, 148., 0., 170.);
    let a = fit(&p, &r, &[]).unwrap();
    assert!(
        a.usable && a.status == "converged",
        "{} {:?} {:?} {:?}",
        a.status,
        a.physical,
        a.final_cost,
        a.failures.last()
    );
    agree(a.final_cost, 0., 1e-14, 0.);
    assert_eq!(
        (a.covariance.outcome, a.covariance.rank),
        (Cov::Available, 2)
    );
    let (q, s) = recovery(&rows, 156., 0.05, 170.);
    for v in [&a, &fit(&q, &s, &[]).unwrap()] {
        agree(v.physical[0], 152., 0., 1e-6);
        agree(v.physical[1], -0.02, 1e-6, 0.);
    }
    r.controls.maximum_iterations = 2;
    let b = fit(&p, &r, &[]).unwrap();
    let c = &b.covariance;
    assert!(
        b.status == "limit_reached"
            && b.usable
            && c.outcome == Cov::NotConverged
            && c.rank == 2
            && c.optimizer.is_empty()
            && c.physical.is_empty()
            && c.variance_factor.is_none()
            && b.final_cost > 1e-10
    );
    agree(c.projected_gradient_norm, projected(&r, &b), 0., 1e-10);
    assert_eq!(b.rank_records.len(), 1);
    assert_eq!(
        (b.rank_records[0].rank, b.rank_records[0].dimension),
        (2, 2)
    );
    let (p, r) = recovery(&rows, 148., 0., 151.);
    let a = fit(&p, &r, &[]).unwrap();
    assert!(a.usable && a.physical[0] == 151.);
    assert_eq!(a.covariance.outcome, Cov::ActiveBound);
    assert_eq!(a.covariance.active_bounds, [0]);
    let (p, mut r) = recovery(&rows, 151., -0.1, 151.);
    r.controls.maximum_iterations = 12;
    let gradient = |p: &Parameters, r: &Request| {
        evaluated(p, r, &fit_start(p, r).unwrap()).objective_gradient[0]
    };
    assert!(gradient(&p, &r) > 0.);
    let mut reduced = r.clone();
    reduced.coordinates.coordinates.remove(0);
    let reference = fit(&p, &reduced, &[]).unwrap();
    let a = fit(&p, &r, &[]).unwrap();
    assert!(reference.usable && a.usable && a.optimizer.len() == 2);
    agree(a.final_cost, reference.final_cost, 1e-12, 1e-8);
    agree(a.physical[1], reference.physical[0], 1e-7, 0.);
    assert!(r.coordinates.within_bounds(&a.optimizer) && a.physical[0] == 151.);
    agree(projected(&r, &a), 0., 1e-6, 0.);
    let (p, mut failing) = recovery(&rows, 148., 0., 170.);
    failing
        .observations
        .push(density(200., 1e10, &[0.5; 2], L, false));
    truth.dispersion_energy_over_k[0] = 150.;
    let m = model(&truth);
    for o in &mut rows {
        let y = predict(&m, o);
        o.observed = y.value.unwrap();
        if let Some(state) = y.solved {
            let at = state.state().unwrap();
            let b = o.problem.as_ref().unwrap();
            let mut ph = b.topology().phases().to_vec();
            for (q, v) in ph.iter_mut().zip(&at.phases) {
                q.composition_guess = v.composition.clone();
                q.packing_guess = Some(v.eta);
            }
            let mut inputs = b.inputs().clone();
            inputs.specification.pressure = Intensive::Free(Some(at.pressure));
            o.problem = Some(
                DeclaredProblem::new(DeclaredTopology::new(ph.remove(0), ph).unwrap(), inputs)
                    .unwrap(),
            );
        }
    }
    let (q, s) = recovery(&rows, 151., 0.1, 151.);
    assert!(gradient(&q, &s) < 0.);
    let a = fit(&q, &s, &[]).unwrap();
    assert!(a.usable);
    agree(a.physical[0], 150., 0., 1e-6);
    agree(a.final_cost, 0., 1e-14, 0.);
    let bad = fit(&p, &failing, &[]).unwrap();
    assert!(
        bad.status == "initial_evaluation_failed"
            && !bad.usable
            && bad.failures.len() == 1
            && bad.predictions.is_empty()
    );
    assert_eq!(
        (bad.failures[0].observation, bad.failures[0].status),
        (5, Status::DensityUnavailable)
    );
    let mut expected = vec![Status::Available; 5];
    expected.push(Status::DensityUnavailable);
    assert_eq!(bad.statuses, expected);
}
#[test]
fn check_r3() {
    let (t, rows) = truth();
    let (mut p, mut r) = recovery(&rows, 148., 0., 170.);
    let a = fit(&p, &r, &[]).unwrap();
    r.weights = vec![2.; 5];
    let b = fit(&p, &r, &[]).unwrap();
    for s in [&a, &b] {
        assert!(s.usable);
        assert_eq!(s.covariance.outcome, Cov::Available);
    }
    for i in 0..2 {
        agree(b.physical[i], a.physical[i], 0., 1e-9);
    }
    for i in 0..4 {
        agree(
            b.covariance.optimizer[i],
            0.5 * a.covariance.optimizer[i],
            0.,
            1e-6,
        );
    }
    agree(b.initial_cost, 2. * a.initial_cost, 0., 1e-12);
    let mut extra = solved(K::EquilibriumPressure, bubble(&p, 175.));
    extra.observed = 1.5 * value(&model(&t), &extra);
    r.observations.push(extra);
    r.weights = vec![1.; 6];
    r.weights[5] = 0.;
    let z = fit(&p, &r, &[]).unwrap();
    assert!(z.usable && z.residuals.len() == 6 && z.statuses.len() == 6);
    agree(z.physical[0], a.physical[0], 0., 1e-9);
    agree(z.residuals[5], (1_f64 / 1.5).ln(), 0., 1e-6);
    assert_eq!(z.weighted_residuals[5], 0.);
    let variance = |s: &Output| {
        agree(
            s.covariance.variance_factor.unwrap(),
            s.weighted_residuals.iter().map(|x| x * x).sum::<f64>() / 3.,
            0.,
            1e-12,
        )
    };
    variance(&z);
    assert_eq!(z.rank_records[0].rank, z.covariance.rank);
    r.observations.truncate(1);
    r.weights.clear();
    let d = fit(&p, &r, &[]).unwrap();
    let c = &d.covariance;
    assert!(
        d.usable
            && c.outcome == Cov::RankDeficient
            && c.rank == 1
            && c.optimizer.is_empty()
            && c.variance_factor.is_none()
    );
    assert_eq!(d.rank_records.len(), 1);
    let rank = &d.rank_records[0];
    assert_eq!((rank.rank, rank.dimension), (1, 2));
    assert!(!rank.observation.condition.is_finite() && !rank.observation.available);
    assert_eq!(
        rank.threshold,
        FIT_RANK_RECIPROCAL_CONDITION.value * c.singular_values[0]
    );
    let fail = d.first_numerical_failure.unwrap();
    assert_eq!(fail.stop, Stop::Singular, "{fail:?}");
    assert_eq!(fail.rank.unwrap().threshold, rank.threshold);
    p.sigma_constant.fill(3.6);
    let mut shared = coordinate(F::SigmaConstant, &[0], 3.6, 0.1, 3., 4.);
    shared
        .targets
        .push(CoordinateTarget::new(F::SigmaConstant, vec![1]));
    let r = request(
        vec![
            shared,
            coordinate(F::DispersionEnergyOverK, &[0], 150., 10., 130., 170.),
        ],
        rows.clone(),
    );
    let s = fit(&p, &r, &[]).unwrap();
    assert!(s.usable && s.covariance.outcome == Cov::Available && s.covariance.physical.len() == 9);
    let u = &s.covariance.optimizer;
    for (i, b) in [
        0.01 * u[0],
        0.01 * u[0],
        u[1],
        0.01 * u[0],
        0.01 * u[0],
        u[1],
        u[2],
        u[2],
        100. * u[3],
    ]
    .into_iter()
    .enumerate()
    {
        agree(s.covariance.physical[i], b, 0., 1e-12);
    }
    for i in 0..2 {
        for j in 0..2 {
            let product = s
                .optimizer_jacobian
                .chunks_exact(2)
                .map(|row| (u[2 * i] * row[0] + u[2 * i + 1] * row[1]) * row[j])
                .sum::<f64>();
            agree(product, f64::from(i == j), 1e-10, 0.);
        }
    }
    variance(&s);
    let (p, mut r) = recovery(&rows[..3], 148., 0., 170.);
    r.coordinates.coordinates[1] = coordinate(F::SegmentCount, &[0], 1., 2., 0., 5.);
    for o in &mut r.observations {
        o.observed *= 50.;
    }
    let s = fit(&p, &r, &[]).unwrap();
    assert!(
        s.failures
            .iter()
            .any(|f| f.status == Status::InadmissibleTrial
                && f.observation == 3
                && f.message.contains("segment_count"))
    );
    assert!(
        s.trial_failures > 0
            && s.status == "converged"
            && s.usable
            && s.covariance.outcome == Cov::ActiveBound
    );
}
fn hydrated() -> (Parameters, Request) {
    let p = aqueous();
    let mut h = hold();
    h.reference.observed = -381930.;
    let mut r = request(
        vec![coordinate(F::Kij, &[1, 3], 0., 0.2, -1., 1.)],
        vec![h.reference.clone()],
    );
    r.holds = vec![h];
    (p, r)
}
#[test]
fn check_hydration_failures() {
    let (p, r) = hydrated();
    let x = fit_start(&p, &r).unwrap();
    let mut good = ObservationEvaluator::new(&p, &r).unwrap();
    let a = good.evaluate(&x, true).unwrap();
    let saved = a.chart.physical.clone();
    let h = &a.chart.holds[0];
    assert!(h.derivative.abs() > h.rank_cutoff);
    let mut exhausted = r.clone();
    exhausted.holds[0].maximum_iterations = 1;
    let s = fit(&p, &exhausted, &[]).unwrap();
    assert_eq!(s.status, "initial_evaluation_failed");
    assert_eq!((s.trial_failures, s.jacobian_evaluations), (1, 1));
    let failure = s.first_numerical_failure.unwrap();
    assert_eq!(
        (failure.stop, failure.iterations),
        (Stop::BudgetExhausted, 1)
    );
    assert!(failure.residual.is_finite() && failure.criterion.is_none());
    assert_eq!(failure.rank.unwrap().rank, 1);
    for singular in [false, true] {
        let mut p = p.clone();
        let mut q = r.clone();
        let h = &mut q.holds[0];
        h.lower = saved[1] - 1e-6;
        h.upper = saved[1] + 1e-6;
        if singular {
            std::sync::Arc::make_mut(&mut p.fixed).electrolyte_form =
                epcsaft_core::parameters::ElectrolyteForm::Screening.into();
            h.reference.observed = value(&model(&p), &h.reference);
        }
        let mut e = ObservationEvaluator::new(&p, &q).unwrap();
        let mut bad = x.clone();
        let prior = if singular {
            saved.clone()
        } else {
            bad[0] += 1.;
            e.evaluate(&x, true).unwrap().chart.physical.clone()
        };
        assert!(e.evaluate(&bad, true).is_err());
        let f = e.failures.last().unwrap();
        let record = f.first_numerical_failure.as_ref().unwrap();
        assert_eq!(
            record.stop,
            if singular {
                Stop::Singular
            } else {
                Stop::LeftDomain
            }
        );
        if singular {
            let rank = record.rank.as_ref().unwrap();
            assert_eq!((rank.rank, rank.dimension), (0, 1));
            assert!(e.accepted.is_none());
        }
        assert!(f.message.contains(if singular {
            "singular"
        } else {
            "outside bracket"
        }));
        let retry = if singular { &mut good } else { &mut e };
        assert_eq!(retry.evaluate(&x, true).unwrap().chart.physical, prior);
        assert_eq!(good.evaluate(&x, true).unwrap().chart.physical, saved);
    }
}
fn check_closure(m: &HelmholtzModel, t: f64, p: f64, x: &[f64], branch: DensityBranch) {
    let state = |seed| {
        m.state_at_pressure(t, p, x, branch, seed, true, false, Default::default())
            .unwrap()
    };
    let cold = state(None);
    let warm = state(Some(cold.molar_density));
    for (a, b) in [
        (warm.molar_density, cold.molar_density),
        (
            warm.pressure_density_derivative,
            cold.pressure_density_derivative,
        ),
    ]
    .into_iter()
    .chain(warm.site_fractions.into_iter().zip(cold.site_fractions))
    {
        agree(a, b, 1e-12, 1e-10);
    }
    let h = 1e-5 * cold.molar_density;
    let f = |s| {
        m.state(t, cold.molar_density + s, x, true, Default::default())
            .unwrap()
            .pressure
    };
    let slope = (f(h) - f(-h)) / (2. * h);
    agree(
        cold.pressure_density_derivative,
        slope,
        1e-6 * slope.abs().max(1.),
        0.,
    );
}
fn density_sequence() {
    use epcsaft_fit::observations::{PredictOptions, predict_with};
    let mut p = neutral(&NEUTRAL[1..2]);
    let row = density(200., 217800.6949469248, &[1.], L, false);
    let r = request(
        vec![coordinate(
            F::DispersionEnergyOverK,
            &[0],
            0.,
            1.,
            100.,
            250.,
        )],
        vec![row.clone()],
    );
    let mut e = ObservationEvaluator::new(&p, &r).unwrap();
    let x = [191.43];
    e.evaluate(&[191.42], true).unwrap();
    e.evaluate(&x, false).unwrap();
    let a = e.evaluate(&x, true).unwrap().clone();
    let b = evaluated(&p, &r, &x);
    agree(a.gradient[(0, 0)], b.gradient[(0, 0)], 1e-12, 1e-10);
    assert!(e.evaluate(&[-1.], true).is_err());
    let z = e.evaluate(&x, true).unwrap();
    assert_eq!(a.predictions, z.predictions);
    assert_eq!(a.chart.physical, z.chart.physical);
    assert_eq!(a.gradient.values(), z.gradient.values());
    assert_eq!(a.optimizer_gradient.values(), z.optimizer_gradient.values());
    check_closure(&model(&a.chart.parameters), 200., row.pressure, &[1.], L);
    let before = model(&p);
    let prior = predict(&before, &row);
    let after = model(&a.chart.parameters);
    for (branch, pressure) in [
        (DensityBranch::Vapor, row.pressure),
        (L, row.pressure),
        (L, 1e18),
    ] {
        let q = Observation {
            branch,
            pressure,
            ..row.clone()
        };
        let cold = predict(&after, &q);
        let warm = predict_with(
            &after,
            &q,
            PredictOptions {
                previous: Some(&prior),
                previous_model: Some(&before),
                ..Default::default()
            },
            None,
            None,
        );
        assert_eq!(cold.status, warm.status);
        assert_eq!(cold.value, warm.value);
        if cold.value.is_none() {
            assert_eq!(cold.message, warm.message);
        }
    }
    p.dispersion_energy_over_k[0] = 130.;
    let low = model(&p);
    p.dispersion_energy_over_k[0] = 140.;
    let high = model(&p);
    let a = predict(&low, &row);
    let b = predict(&high, &row);
    assert_eq!(a.stable_root_count, Some(1));
    assert!(b.stable_root_count.unwrap() > 1);
    assert_eq!(
        predict_with(
            &high,
            &row,
            PredictOptions {
                previous: Some(&a),
                previous_model: Some(&low),
                ..Default::default()
            },
            None,
            None
        )
        .value,
        b.value
    );
    let mut d = document(&[
        [2.3827, 3.1771, 198.24, 46.06844],
        [2.3316, 3.7086, 222.88, 58.1222],
    ]);
    d.entries.last_mut().unwrap().magnitude = 0.028;
    d.association_choice = "general-site".into();
    d.site_component = vec![0, 0];
    d.site_multiplicity = vec![1, 1];
    edge(&mut d, 0, 1, 2653.4, 0.032384);
    check_closure(
        &model(&build_parameters(&d).unwrap()),
        45.,
        1e-4,
        &[0.5; 2],
        DensityBranch::Vapor,
    );
}
fn nine() -> Parameters {
    let mut d = document(&[
        [1.2047, 2.7927, 353.95, 18.01528],
        [3.0353, 3.0435, 277.174, 61.08],
        [2.079, 2.7852, 173.44025, 44.01],
        [1., 3.48508556586, 232.687201645, 62.09],
        [1., 3.53543525721, 453.265244384, 104.08],
        [1., 2.9296, 70., 61.0168],
        [1., 2.4422, 249.26, 60.01],
        [1., 3.4654, 500., 19.02],
        [1., 2.0177, 650., 17.01],
    ]);
    water_terms(&mut d);
    d.association_choice = "general-site".into();
    d.site_component = vec![1, 1, 0, 0, 2, 2];
    d.site_multiplicity = vec![1; 6];
    for (i, j, e, v) in [
        (0, 1, 2586.3, 0.03747),
        (2, 3, 2425.7, 0.04509),
        (4, 3, 1212.85, 0.04509),
        (5, 2, 1212.85, 0.04509),
        (0, 3, 2506., 0.0411037990944876),
        (1, 2, 2506., 0.0411037990944876),
    ] {
        edge(&mut d, i, j, e, v);
    }
    d.electrolyte_choice = "born".into();
    d.ionic_dispersion_choice = "exclude-same-sign-ion-pairs".into();
    d.permittivity_choice = "solvent-only".into();
    let z = [0, 0, 0, 1, -1, -1, -2, 1, -1];
    d.entries
        .retain(|a| a.field != "k_ij" || z[a.index[0]] * z[a.index[1]] <= 0);
    for x in &mut d.entries {
        if x.field == "charge_number" {
            x.magnitude = [0., 0., 0., 1., -1., -1., -2., 1., -1.][x.index[0]];
        }
        if x.field == "k_ij" {
            x.magnitude = match x.index.as_slice() {
                [1, 0] => -0.07352749874985018,
                [2, 0] => 0.013262879176919628,
                [6, 0] | [8, 0] => -0.25,
                [7, 0] => 0.25,
                [4, 3] => -0.00201813457644,
                _ => 0.,
            };
        }
    }
    for i in 0..9 {
        add(
            &mut d,
            "solvation_factor",
            &[i],
            if i == 0 { 1.5 } else { 1. },
            "dimensionless",
        );
        if i >= 3 {
            for name in ["packing_diameter", "debye_huckel_diameter"] {
                add(
                    &mut d,
                    name,
                    &[i],
                    [
                        3.0668752979568,
                        3.1111830263448,
                        2.578048,
                        2.149136,
                        3.049552,
                        1.775576,
                    ][i - 3],
                    "angstrom",
                );
            }
            add(
                &mut d,
                "born_diameter",
                &[i],
                [
                    3.53322927146,
                    3.54107030822,
                    3.,
                    3.,
                    1.218,
                    3.08107689400404,
                ][i - 3],
                "angstrom",
            );
        }
    }
    for (i, v) in [78.41043478578715, 32.].into_iter().enumerate() {
        add(&mut d, "relative_permittivity", &[i], v, "dimensionless");
    }
    add(
        &mut d,
        "permittivity_reference_temperature",
        &[0],
        298.15,
        "kelvin",
    );
    add(
        &mut d,
        "permittivity_term_coefficient",
        &[0, 0, 1],
        -0.36133766233691506,
        "1 / kelvin",
    );
    add(
        &mut d,
        "permittivity_term_coefficient",
        &[1, 0, 2],
        0.00076555618295,
        "1 / kelvin ** 2",
    );
    add(&mut d, "no_cross_association", &[1, 2], 0., "dimensionless");
    for (k, v) in [
        ("ionic_region_relative_permittivity", 8.),
        ("born_c_shell", 0.),
        ("born_c_dielectric", 0.),
    ] {
        add(&mut d, k, &[], v, "dimensionless");
    }
    build_parameters(&d).unwrap()
}
fn mixed_salts(gamma: &Observation) {
    use epcsaft_props::reference::Formula;
    let mut p = nine();
    let f = Formula {
        ions: [3, 4],
        stoichiometry: [1, 1],
    };
    assert!(
        model(&p)
            .infinite_dilution_reference(298.15, 1e5, &[0.7, 0., 0., 0., 0., 0., 0.1, 0.2, 0.], f)
            .is_err()
    );
    std::sync::Arc::make_mut(&mut p.fixed).charge_number[7] = 2;
    let mut o = Observation {
        composition: vec![1., 0., 0., 0., 0., 0., 0., 0., 0.],
        ion_indices: [3, 4],
        ..gamma.clone()
    };
    let mut r = request(
        vec![
            coordinate(F::Kij, &[3, 27], 0., 1., -5., 5.),
            coordinate(F::Kij, &[31, 39], 0., 1., -5., 5.),
        ],
        vec![],
    );
    for (acid, b) in [(0.2, 0.4), (0.7, 1.1), (0.2, 1.1), (0.2, 0.)] {
        o.molality = acid;
        o.finite_solute_molalities = Some(vec![0., 0., 0., acid, acid + 2. * b, 0., 0., b, 0.]);
        r.observations.push(o.clone());
    }
    let a = evaluated(&p, &r, &fit_start(&p, &r).unwrap());
    let m = HelmholtzModel::new(a.chart.parameters, a.chart.active).unwrap();
    let reference = m
        .infinite_dilution_reference(298.15, 1e5, &o.composition, f)
        .unwrap();
    for (i, q) in r.observations.iter().enumerate() {
        let direct = m
            .electrolyte_activity_with_molalities(
                298.15,
                1e5,
                &o.composition,
                q.molality,
                &reference,
                q.finite_solute_molalities.as_ref().unwrap(),
            )
            .unwrap();
        assert_eq!(a.statuses[i], Status::Available);
        agree(
            a.predictions[i].ln(),
            direct.mean_ionic_log_molality_scale,
            1e-10,
            0.,
        );
        for j in 0..2 {
            agree(
                a.gradient[(i, j)],
                direct.mean_ionic_parameter_derivative[j].unwrap(),
                1e-12,
                1e-10,
            );
        }
    }
    let binary = Observation {
        finite_solute_molalities: None,
        ..o.clone()
    };
    assert!((value(&m, &binary) / a.predictions[3]).ln().abs() < 1e-10);
    o.finite_solute_molalities.as_mut().unwrap()[4] += 0.1;
    assert!(validate(&o, &m).is_err());
    let m = model(&p);
    let reference = m
        .infinite_dilution_reference(298.15, 1e5, &o.composition, f)
        .unwrap();
    for acid in [1e-15, 1.0000005e-8 / 2.] {
        let z = m
            .electrolyte_activity_with_molalities(
                298.15,
                1e5,
                &o.composition,
                acid,
                &reference,
                &[0., 0., 0., acid, acid, 0., 0., 0., 0.],
            )
            .unwrap();
        assert!(z.state.log_phi[3].is_some());
        assert_eq!(
            z.solvent.and_then(|v| v.osmotic_coefficient).is_some(),
            acid > 1e-9
        );
    }
}
#[test]
fn check_minimax_consistency() {
    density_sequence();
    let (p, mut r) = hydrated();
    let energy = r.holds[0].reference.clone();
    let gamma = Observation {
        kind: K::MeanIonicActivityCoefficient,
        molality: 0.1,
        form: ResidualForm::LogRatio,
        observed: 1.,
        species: vec![],
        ..energy.clone()
    };
    let phi = Observation {
        kind: K::OsmoticCoefficient,
        ..gamma.clone()
    };
    let x = model(&p)
        .formula_composition(
            &gamma.composition,
            epcsaft_props::reference::Formula {
                ions: [1, 2],
                stoichiometry: [1, 1],
            },
            0.1,
        )
        .unwrap();
    let eps = Observation {
        kind: K::BulkRelativePermittivity,
        composition: x.clone(),
        form: ResidualForm::Difference,
        ..gamma.clone()
    };
    let columns = HelmholtzModel::new(
        p.clone(),
        vec![
            active(Family::DispersionEnergyOverK, &[0]),
            active(Family::Kij, &[1, 3]),
        ],
    )
    .unwrap();
    let ratio = Observation {
        reference_composition: gamma.composition.clone(),
        ..eps.clone()
    };
    let transfer = Observation {
        kind: K::TransferGibbsEnergy,
        reference_composition: energy.composition.clone(),
        ..energy.clone()
    };
    for o in [&ratio, &energy, &transfer, &gamma] {
        let y = predict(&columns, o);
        let g = differentiate_with(&columns, o, &y, &Default::default());
        assert_eq!(g.status, Status::Available);
        assert_eq!(g.value.len(), 2);
        assert_eq!(
            differentiate_with(&columns, o, &y, &Default::default()).value,
            g.value
        );
        if o.kind == K::BulkRelativePermittivity {
            let state = |x: &[f64]| {
                columns
                    .state_at_pressure(298.15, 1e5, x, L, None, true, false, Default::default())
                    .unwrap()
            };
            let a = state(&eps.composition);
            let b = state(&gamma.composition);
            for i in 0..2 {
                assert_eq!(
                    g.value[i],
                    (a.permittivity_parameter_derivative[i].unwrap()
                        - y.value.unwrap() * b.permittivity_parameter_derivative[i].unwrap())
                        / b.bulk_relative_permittivity
                );
            }
        }
    }
    mixed_salts(&gamma);
    let mut tied = coordinate(F::IonSuppressionCoefficient, &[1], 0., 0.5, 0., 20.);
    tied.targets
        .push(CoordinateTarget::new(F::IonSuppressionCoefficient, vec![2]));
    r.coordinates.coordinates.push(tied);
    r.observations = vec![gamma, phi, eps, energy];
    let u = fit_start(&p, &r).unwrap();
    r.observations = observations_at(&p, &r, &u, &[0., 0., 0.1, 0.]).unwrap();
    r.weights = vec![1., 1., 0., 0.];
    r.checks = [
        (
            "decades",
            vec![0, 1],
            CheckMetric::AbsoluteLog10Ratio,
            0.02,
            None,
        ),
        (
            "permittivity",
            vec![2],
            CheckMetric::AbsoluteDifference,
            0.2,
            Some(0.2),
        ),
        (
            "energy",
            vec![3],
            CheckMetric::AbsoluteDifference,
            10.,
            None,
        ),
    ]
    .into_iter()
    .map(|(name, rows, metric, v, mean)| CheckGroup {
        name: name.into(),
        rows,
        metric,
        maximum: Some(v),
        mean,
        ..Default::default()
    })
    .collect();
    r.minimax = Some(MinimaxRequest {
        targets: vec![0, 1],
        group_scales: vec![0.02, 1., 1000.],
        q: 0.02,
        tolerance: 1e-10,
        activity_distance: 1e-6,
        margin: 0.1,
    });
    let mut e = ObservationEvaluator::new(&p, &r).unwrap();
    let a = e.evaluate(&u, true).unwrap().clone();
    let mut shifted = u.clone();
    shifted[0] += 0.001;
    e.evaluate(&shifted, false).unwrap();
    let warm = e.evaluate(&shifted, true).unwrap();
    let cold = evaluated(&p, &r, &shifted);
    for (v, w) in [
        (warm.predictions.as_slice(), cold.predictions.as_slice()),
        (warm.gradient.values(), cold.gradient.values()),
        (
            warm.optimizer_gradient.values(),
            cold.optimizer_gradient.values(),
        ),
    ] {
        let n = w.len() / 4;
        for (i, (&b, &c)) in v.iter().zip(w).enumerate() {
            let scale = (0..3)
                .map(|j| cold.gradient[(i / n, j)].abs())
                .fold(0., f64::max);
            agree(
                b,
                c,
                if n == 1 {
                    1e-12
                } else {
                    1e-12_f64.max(4. * f64::EPSILON * scale)
                },
                1e-10,
            );
        }
    }
    for x in [&[1., 0., 0.][..], &x] {
        check_closure(&model(&warm.chart.parameters), 298.15, 1e5, x, L);
    }
    let b = fit_minimax(&p, &r, Some(&u)).unwrap();
    let mm = b.minimax.as_ref().expect(&b.message);
    let compare = |a: f64, b: f64| agree(a, b, if b == 0. { 1e-12 } else { 1e-12 * b.abs() }, 0.);
    for (v, w) in [
        (&b.predictions, a.predictions.as_slice()),
        (&b.physical_jacobian, a.gradient.values()),
        (&b.optimizer_jacobian, a.optimizer_gradient.values()),
    ] {
        assert_eq!(v.len(), w.len());
        for (&a, &b) in v.iter().zip(w) {
            compare(a, b);
        }
    }
    for (i, g) in evaluate_checks(&r, &b.chart.parameters)
        .unwrap()
        .iter()
        .enumerate()
    {
        compare(b.checks[i].maximum, g.maximum);
        compare(
            mm.frozen_checks[i].maximum_threshold.unwrap(),
            g.maximum_threshold.unwrap(),
        );
    }
}
fn reaction(name: &str, stoich: &[f64]) -> ReactionSpec {
    ReactionSpec {
        name: name.into(),
        stoichiometry: stoich.to_vec(),
        law: ReactionLaw::EquilibriumConstant(1.),
        reference: None,
    }
}
fn checked_boundary(
    m: &HelmholtzModel,
    b: &DeclaredProblem,
) -> epcsaft_eq::declared::DeclaredResult {
    let s = solve(m, b);
    assert!(
        s.success() && s.requested_tolerance_met() && s.residual_norm() <= 1e-10,
        "{:?}",
        s.failure()
    );
    let at = s.state().unwrap();
    assert!(at.pressure.is_finite() && at.pressure > 0.);
    let mut amounts = vec![0.; at.feed.len()];
    for q in &at.phases {
        let x = &q.composition;
        agree(x.iter().sum(), 1., 1e-12, 0.);
        agree(
            x.iter()
                .zip(&m.parameters().fixed.charge_number)
                .map(|(v, &z)| v * q.amount * f64::from(z))
                .sum(),
            0.,
            1e-10,
            0.,
        );
        for (n, &v) in amounts.iter_mut().zip(x) {
            *n += v * q.amount;
        }
        let slope = m
            .state(at.temperature, 1. / q.volume, x, true, Default::default())
            .unwrap()
            .pressure_density_derivative;
        assert!(slope > 0. && slope.is_finite());
    }
    for (&n, &f) in amounts.iter().zip(&b.inputs().feed.values) {
        agree(n, f, 1e-10, 0.);
    }
    assert!(at.phases[0].volume < at.phases[1].volume);
    s
}
fn refused(m: &HelmholtzModel, a: DeclaredInputs, ph: Vec<PhaseSpec>) -> String {
    let res = DeclaredTopology::new(ph[0].clone(), ph[1..].to_vec())
        .and_then(|top| DeclaredProblem::new(top, a))
        .and_then(|b| compile_problem(&CompiledModel::Helmholtz(m.clone()), &b));
    format!("{:?}", res.err().expect("accepted invalid inventory"))
}
#[test]
fn check_propane_inventory_boundary() {
    let p = neutral(&[[2.002, 3.6184, 208.11, 44.096]; 3]);
    let m = model(&p);
    let mut a = inputs(&m, vec![1., 0., 0.]);
    a.specification.temperature = Intensive::Fixed(300.);
    a.specification.pressure = Intensive::Free(Some(1e6));
    a.reactions = vec![reaction("D=E", &[0., -1., 1.])];
    for dew in [false, true] {
        let mut prior = None;
        for (xs, support) in [
            ([vec![0.8, 0.1, 0.1], vec![0.8, 0.1, 0.1]], vec![0, 1, 2]),
            ([vec![1.], vec![1.]], vec![0]),
            ([vec![0.7, 0.2, 0.1], vec![0.6, 0.1, 0.3]], vec![0, 1, 2]),
        ] {
            let mut l = phase(Liquid, if dew { Pinned(0.) } else { Free }, &support);
            let mut v = phase(Vapor, if dew { Free } else { Pinned(0.) }, &support);
            [l.composition_guess, v.composition_guess] = xs;
            let b = DeclaredProblem::new(DeclaredTopology::new(l, vec![v]).unwrap(), a.clone())
                .unwrap();
            let s = checked_boundary(&m, &b);
            let estimates =
                epcsaft_eq::declared::equilibrium_numerical_estimates(&s.qualified().unwrap())
                    .unwrap();
            let size = s.coordinates().len();
            assert_eq!(
                (estimates.jacobian.rows(), estimates.jacobian.cols()),
                (size, size)
            );
            assert!(estimates.residual.iter().all(|v| v.abs() <= 1e-10));
            assert_eq!(estimates.coordinates.factor.rank, size);
            assert!(
                estimates
                    .coordinates
                    .factor
                    .condition
                    .is_some_and(f64::is_finite)
            );

            let at = s.state().unwrap();
            agree(at.pressure, 998660.8957398997, 0.01, 0.);
            for (i, q) in at.phases.iter().enumerate() {
                assert_eq!(q.composition[1..], [0., 0.]);
                agree(
                    1. / q.volume,
                    [11100.25123320962, 482.5121268150332][i],
                    0.,
                    1e-7,
                );
            }
            let first = prior.get_or_insert_with(|| at.clone());
            agree(at.pressure, first.pressure, 1e-4, 1e-8);
            compare_phases(at, first);
        }
    }
    let mut ph = vle(3, Pinned(0.)).phases().to_vec();
    ph[0].amount = Pinned(0.);
    ph[1].amount = Free;
    ph[1].kind = Liquid;
    let cause = refused(&m, a.clone(), ph.clone());
    assert!(
        cause.contains("zero_inventory_incipient_support")
            && cause.contains("opposite liquid/vapor"),
        "{cause}"
    );
    ph[1].kind = Vapor;
    a.specification.temperature = Intensive::Free(Some(300.));
    a.specification.pressure = Intensive::Fixed(1e6);
    let cause = refused(&m, a, ph);
    assert!(
        cause.contains("zero_inventory_incipient_support")
            && cause.contains("fixed positive T and free P"),
        "{cause}"
    );
    let ion = model(&nine());
    let mut a = inputs(&ion, vec![1., 0., 0., 0.01, 0.01, 0., 0., 0., 0.]);
    a.specification.pressure = Intensive::Free(Some(1e5));
    let mut ph = vec![
        phase(Liquid, Pinned(0.), &(0..9).collect::<Vec<_>>()),
        phase(Vapor, Free, &[0, 1, 2]),
    ];
    let cause = refused(&ion, a.clone(), ph.clone());
    assert!(cause.contains("uncharged species"), "{cause}");
    ph[0].support = vec![0, 3];
    ph[1].kind = Liquid;
    let cause = refused(&ion, a, ph);
    assert!(cause.contains("support z sign"), "{cause}");
}
fn compare_phases(a: &epcsaft_eq::declared::PhasePoint, b: &epcsaft_eq::declared::PhasePoint) {
    assert_eq!(a.phases.len(), b.phases.len());
    for (q, r) in a.phases.iter().zip(&b.phases) {
        for (&x, &y) in q
            .composition
            .iter()
            .zip(&r.composition)
            .chain([(&q.amount, &r.amount)])
        {
            agree(x, y, 1e-12 + 1e-8 * x.abs().max(y.abs()), 0.);
        }
    }
}
#[test]
fn check_inventory_face() {
    let m = model(&neutral(&NEUTRAL));
    let mut a = inputs(&m, vec![1., 0., 0.]);
    a.specification.temperature = Intensive::Fixed(300.);
    a.specification.pressure = Intensive::Fixed(1e5);
    a.reactions = vec![reaction("A+B=C", &[-1., -1., 1.])];
    let one = |a: &DeclaredInputs, s: &[usize]| {
        DeclaredProblem::new(
            DeclaredTopology::new(phase(Liquid, Free, s), vec![]).unwrap(),
            a.clone(),
        )
        .unwrap()
    };
    let c = CompiledModel::Helmholtz(m.clone());
    let s = solve(&m, &one(&a, &[0, 1, 2]));
    assert!(s.success());
    let q = &s.state().unwrap().phases[0];
    assert_eq!(q.amount * q.composition[1], 0.);
    compile_problem(&c, &one(&a, &[0])).unwrap();
    let mut uncovered = a.clone();
    uncovered.reactions[0].stoichiometry = vec![-1., 1., 1.];
    let cause = refused(&m, uncovered, vec![phase(Liquid, Free, &[0])]);
    assert!(cause.contains("has no support"), "{cause}");
    a.reactions = vec![reaction("D=E", &[0., -1., 1.])];
    for n in [0., 1e-10, 1e-12, 1e-14] {
        a.feed.values[1] = n;
        let cc = compile_problem(&c, &one(&a, &[0, 1, 2])).unwrap();
        assert_eq!(
            cc.phases()[0].support,
            if n == 0. { vec![0] } else { vec![0, 1, 2] }
        );
    }
    let mut d = document(&[
        [2.4, 3.2, 200., 30.],
        [1.08, 3., 400., 31.],
        [2.8, 3.8, 280., 59.],
        NEUTRAL[1],
        NEUTRAL[1],
    ]);
    for e in &mut d.entries {
        if e.field == "k_ij" {
            e.magnitude = match e.index.as_slice() {
                [1, 0] => -0.045,
                [2, 0] => 0.045,
                [2, 1] => -0.025,
                _ => 0.,
            };
        }
    }
    d.association_choice = "general-site".into();
    d.site_component = vec![0, 0, 1, 1];
    d.site_multiplicity = vec![1; 4];
    edge(&mut d, 0, 1, 2500., 0.05);
    edge(&mut d, 2, 3, 2500., 0.05);
    add(&mut d, "no_cross_association", &[0, 1], 0., "dimensionless");
    let padded = model(&build_parameters(&d).unwrap());
    let mut inputs = inputs(&padded, vec![0.05, 0.475, 0.475, 0., 0.]);
    inputs.specification.temperature = Intensive::Fixed(298.15);
    inputs.specification.pressure = Intensive::Fixed(1e5);
    inputs.standard_gibbs_j_per_mol = vec![0.; 5];
    inputs.reactions = vec![
        reaction("A+B=C", &[-1., -1., 1., 0., 0.]),
        reaction("D=E", &[0., 0., 0., -1., 1.]),
    ];
    let [full, reduced] = [5, 3].map(|n| {
        let mut ph = [vec![0.05, 0.9, 0.05], vec![0.05, 0.05, 0.9]]
            .into_iter()
            .enumerate()
            .map(|(i, mut x)| {
                let mut q = phase(Liquid, Free, &(0..n).collect::<Vec<_>>());
                q.name = format!("L{i}");
                x.resize(n, 0.);
                q.composition_guess = x;
                q
            })
            .collect::<Vec<_>>();
        let b = DeclaredProblem::new(
            DeclaredTopology::new(ph.remove(0), ph).unwrap(),
            inputs.clone(),
        )
        .unwrap();
        let z = solve(&padded, &b);
        assert!(z.success(), "{:?}", z.failure());
        z
    });
    compare_phases(full.state().unwrap(), reduced.state().unwrap());
    a.feed.values[1] = 0.;
    a.specification.pressure = Intensive::Free(Some(1e5));
    let mut v = phase(Vapor, Pinned(0.), &[2]);
    v.name = "V".into();
    let cause = refused(&m, a, vec![phase(Liquid, Free, &[0, 1, 2]), v]);
    for reason in [
        "zero_inventory_incipient_support",
        "component 2",
        "phase V",
        "empty effective support",
    ] {
        assert!(cause.contains(reason), "{cause}");
    }
}
#[test]
fn check_neutral_electrostatics() {
    use epcsaft_props::actions::PropertyObservable::ResidualEnthalpy as H;
    let p = aqueous();
    let active = vec![active(Family::BornDiameter, &[1])];
    let m = HelmholtzModel::new(p.clone(), active.clone()).unwrap();
    let selected = water(false);
    let ctrl = model(&selected);
    let t = 298.15;
    let x = [1., 0., 0.];
    let closure = |m: &HelmholtzModel, x: &[f64]| {
        m.state_at_pressure(t, 1e5, x, L, None, true, false, Default::default())
            .unwrap()
    };
    let n = closure(&m, &x);
    let c = closure(&ctrl, &[1.]);
    agree(n.molar_density, c.molar_density, 0., 1e-9);
    agree(
        n.caloric(ResidualEnthalpy).unwrap(),
        c.caloric(ResidualEnthalpy).unwrap(),
        1e-6,
        1e-9,
    );
    let full = checked_boundary(&m, &pure_boundary(&p, t, 1e5, 0));
    let pure = checked_boundary(&ctrl, &pure_boundary(&selected, t, 1e5, 0));
    for (q, v) in full
        .state()
        .unwrap()
        .phases
        .iter()
        .zip(&pure.state().unwrap().phases)
    {
        agree(1. / q.volume, 1. / v.volume, 0., 1e-9);
        assert_eq!(q.amount, v.amount);
        assert_eq!(q.composition, [1., 0., 0.]);
        let h = |m: &HelmholtzModel, v: f64, x: &[f64]| {
            m.state(t, 1. / v, x, true, Default::default())
                .unwrap()
                .caloric(ResidualEnthalpy)
                .unwrap()
        };
        agree(h(&m, q.volume, &x), h(&ctrl, v.volume, &[1.]), 1e-6, 1e-9);
    }
    for temp in [true, false] {
        let action = |m: &HelmholtzModel, x: &[f64]| {
            m.pressure_actions(
                t,
                1e5,
                x,
                L,
                &[H],
                &[Dir {
                    temperature: f64::from(temp),
                    pressure: f64::from(!temp),
                    composition: vec![0.; x.len()],
                    parameter: vec![],
                }],
            )
            .unwrap()
        };
        let a = action(&m, &x);
        let b = action(&ctrl, &[1.]);
        for y in [&a, &b] {
            assert_eq!(y.density_status, PropertyActionStatus::Available);
        }
        agree(a.density_action[0], b.density_action[0], 0., 5e-6);
        agree(
            a.results[0].action.unwrap(),
            b.results[0].action.unwrap(),
            0.,
            5e-6,
        );
    }
    let no = m
        .pressure_actions(
            t,
            1e5,
            &[0., 0.5, 0.5],
            L,
            &[],
            &[Dir {
                composition: vec![0.; 3],
                ..Default::default()
            }],
        )
        .unwrap();
    assert_ne!(no.density_status, PropertyActionStatus::Available);
    assert!(!no.density_message.is_empty());
    let phi = n.log_fugacity_coefficient.as_ref().unwrap();
    assert!(
        n.residual_chemical_potential_over_rt[1].is_none()
            && phi[1].is_none()
            && n.log_fugacity_parameter_derivative[1].is_none()
            && n.component_property_status[1]
                == epcsaft_props::PropertyActionStatus::IonicInsertion
            && n.residual_chemical_potential_over_rt[0].is_some()
            && phi[0].is_some()
    );
    assert_eq!((n.born, n.debye_huckel), (0., 0.));
    let eps = n.bulk_relative_permittivity;
    let constant = E * E / (4. * PI * EPSILON * KB * t);
    let radial = [1, 2].map(|i| {
        let d = p.charging_diameter_angstrom[i] * ANGSTROM_M;
        let outer = d * (1. + p.fixed.charging_c_shell * (p.fixed.solvation_factor[0] - 1.));
        (1. - 1. / eps) / outer
            + p.charging_c_dielectric
                * (1. - 1. / p.ionic_region_relative_permittivity)
                * (1. / d - 1. / outer)
    });
    let mut previous = [1., 1.];
    for salt in [0., 1e-4, 1e-6, 1e-8] {
        let x = [1. - 2. * salt, salt, salt];
        let rho = n.molar_density;
        let a = m.state(t, rho, &x, true, Default::default()).unwrap();
        let d = &[0., 0., 0., 0., 0., 1.][..];
        let first = m.residual_contraction(t, 1. / rho, &x, &[d]).unwrap();
        let second = m.residual_contraction(t, 1. / rho, &x, &[d, d]).unwrap();
        if salt == 0. {
            assert_eq!((a.born, a.debye_huckel, first, second), (0., 0., 0., 0.));
            continue;
        }
        let born = -constant * salt * (radial[0] + radial[1]);
        let screening = (rho * PARTICLES_PER_MOL * E * E / (EPSILON * eps * KB * t)).sqrt();
        let dh = -E * E * screening * (2. * salt).powf(1.5) / (12. * PI * EPSILON * eps * KB * t);
        for (i, v) in [a.born / born, a.debye_huckel / dh].into_iter().enumerate() {
            let error = (v - 1.).abs();
            assert!(
                error < previous[i] && (salt != 1e-8 || error <= 1e-3),
                "{salt} {v}"
            );
            previous[i] = error;
        }
        if salt == 1e-8 {
            let ion = -constant * salt * radial[0];
            let d = p.charging_diameter_angstrom[1];
            agree(first, -ion / d, 0., 1e-3);
            agree(second, 2. * ion / (d * d), 0., 1e-3);
        }
        let fresh = HelmholtzModel::new(p.clone(), active.clone())
            .unwrap()
            .state(t, rho, &x, true, Default::default())
            .unwrap();
        agree(
            a.caloric(ResidualEnthalpy).unwrap(),
            fresh.caloric(ResidualEnthalpy).unwrap(),
            0.,
            1e-12,
        );
        agree(
            closure(&m, &[1., 0., 0.])
                .caloric(ResidualEnthalpy)
                .unwrap(),
            n.caloric(ResidualEnthalpy).unwrap(),
            0.,
            1e-12,
        );
    }
}
