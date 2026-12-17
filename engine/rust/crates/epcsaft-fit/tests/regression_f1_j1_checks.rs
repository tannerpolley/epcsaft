mod support_a;
use DensityBranch::Liquid as L;
use ResidualForm::{Difference, LogRatio};
use epcsaft_fit::{
    api::FitCovarianceStatus as Cov,
    bootstrap::Resample,
    fit::{BootstrapOptions, bootstrap_fit, observations_at},
    residual::residual,
    workers::Execution,
};
use epcsaft_props::actions::{
    ParameterActionDirection as Par, PressureActionDirection as Dir, PropertyActionStatus,
};
use std::sync::Arc;
use support_a::*;
const EPS: f64 = f64::EPSILON;
const P: f64 = 217800.6949469248;
fn ethane() -> Parameters {
    neutral(&NEUTRAL[1..2])
}
// NIST SRD 69 ethane packet, in K, Pa, kg/m³ and mol/m³.
const NIST: [[f64; 6]; 10] = [
    [
        100.0,
        11.080787,
        640.94852,
        11.123831887357404,
        645.7410638010867,
        21474.59473897861,
    ],
    [
        120.0,
        352.30167,
        618.94997,
        351.9423497001842,
        622.0818292190638,
        20687.78946521662,
    ],
    [
        140.0,
        3813.5564,
        596.58156,
        3814.3604750250333,
        598.8924184547142,
        19916.60852859043,
    ],
    [
        160.0,
        21405.224,
        573.55144,
        21443.595352485714,
        575.8127513131142,
        19149.077196977527,
    ],
    [
        180.0,
        78638.137,
        549.50874,
        78838.3060997493,
        552.2582967935026,
        18365.75646137355,
    ],
    [
        200.0,
        217232.94,
        523.97698,
        217800.6949469248,
        527.4654263154658,
        17541.25129083691,
    ],
    [
        220.0,
        492046.39,
        496.27145,
        493283.9144780184,
        500.41506993891124,
        16641.671763848062,
    ],
    [
        240.0,
        966787.79,
        465.30887,
        969152.4807171348,
        469.5944555701788,
        15616.70953010239,
    ],
    [
        260.0,
        1711835.4,
        429.07617,
        1715342.640248023,
        432.36903897862464,
        14378.750880566167,
    ],
    [
        280.0,
        2806735.8,
        382.72712,
        2807103.3101879596,
        382.94892442644885,
        12735.248567557328,
    ],
];
#[test]
fn check_f1() {
    let p = ethane();
    let m = model(&p);
    let d = density(200., P, &[1.], L, false);
    for observed in [0., -1.] {
        let row = Observation {
            observed,
            ..d.clone()
        };
        assert_eq!(validate(&row, &m), Err(Status::NonpositiveLogArgument));
        assert!(matches!(
            ObservationEvaluator::new(&p, &request(vec![], vec![row])),
            Err(epcsaft_fit::workers::FitError::Invalid(
                "observation positive LogRatio observation"
            ))
        ));
    }
    for [t, ps, rhos, pm, rhom, molar] in NIST {
        let a = saturation(&p, t, ps);
        let v = predict(
            &m,
            &Observation {
                observed: ps,
                ..solved(K::EquilibriumPressure, a.clone())
            },
        );
        assert_eq!(v.status, Status::Available, "{t} {v:?}");
        assert_eq!(v.unit, "Pa");
        assert!(v.residual.is_some());
        let pv = v.value.unwrap();
        agree(pv, pm, 0., 1e-9);
        agree((pv - ps) / ps, (pm - ps) / ps, 1e-9, 0.);
        let row = solved(K::PhaseDensity, a);
        let mol = predict(&m, &row);
        let kg = predict(
            &m,
            &Observation {
                mass_basis: true,
                observed: rhos,
                ..row
            },
        );
        assert_eq!(kg.status, Status::Available);
        assert_eq!((kg.unit, mol.unit), ("kg/m^3", "mol/m^3"));
        agree(kg.value.unwrap(), rhom, 0., 1e-9);
        agree(mol.value.unwrap(), molar, 0., 1e-9);
        agree(kg.value.unwrap(), 0.03007 * mol.value.unwrap(), 0., 1e-12);
    }
    agree(value(&m, &d), 17541.25129083691, 0., 1e-9);
    let r = request(vec![], vec![d]);
    let mut e = ObservationEvaluator::new(&p, &r).unwrap();
    for cols in [false, true] {
        let v = e.evaluate(&[], cols).unwrap();
        assert_eq!(v.predictions.len(), 1);
        assert_eq!(v.statuses, [Status::Available]);
        agree(v.predictions[0], 17541.251290836917, 0., 1e-9);
        for a in [
            &v.gradient,
            &v.optimizer_gradient,
            &v.residual_optimizer_gradient,
        ] {
            assert!(a.values().is_empty());
        }
        assert!(v.chart.map.is_empty());
    }
    let rows = observations_at(&p, &r, &[], &[0.]).unwrap();
    assert_eq!(rows.len(), 1);
    agree(rows[0].observed, 17541.251290836917, 0., 1e-9);
    let mut ions = aqueous();
    Arc::make_mut(&mut ions.fixed).molar_mass_kg_per_mol[1] = 0.;
    let v = predict(
        &model(&ions),
        &density(298.15, 1e5, &[0.96, 0.02, 0.02], L, true),
    );
    assert_eq!((v.status, v.value), (Status::MissingMolarMass, None));
}
fn coupled_coordinate() -> Coordinate {
    let mut c = coordinate(F::PackingDiameter, &[1], 3., 0.2, 2.4, 4.4);
    c.targets[0].coefficient = 0.88;
    c.targets
        .push(CoordinateTarget::new(F::SigmaConstant, vec![1]));
    c.targets.push(CoordinateTarget {
        family: F::DebyeHuckelDiameter,
        ..c.targets[0].clone()
    });
    c
}
fn affine(exact: f64, scale: f64, f: impl Fn(f64) -> f64) {
    let [a, b, c] = [1e-3, 5e-4, 2.5e-4].map(|h| (f(h) - f(-h)) / (2. * h));
    let tol = 1e-7 + 2e-5 * exact.abs();
    agree(
        scale * ((4. * c - b - 4. * b + a) / 3.).abs(),
        0.,
        tol / 4.,
        0.,
    );
    agree(exact, scale * (4. * c - b) / 3., tol, 0.);
}
#[test]
fn check_affine_start_signed() {
    let mut p = coupled(3.2);
    let set = CoordinateSet {
        coordinates: vec![coupled_coordinate()],
        dense: None,
    };
    let b = parameter_values(&p);
    let x = set.start(&b, &Default::default()).unwrap();
    let mapped = set.apply_parameters(&b, &x).unwrap();
    for t in &set.coordinates[0].targets {
        agree(
            mapped.values[&t.family][1],
            b.values[&t.family][1],
            0.,
            8. * EPS,
        );
    }
    p.screening_diameter_angstrom[1] += 1e-8;
    assert!(
        set.start(&parameter_values(&p), &Default::default())
            .is_err()
    );
    let mut p = neutral(&NEUTRAL[..2]);
    p.k_ij[1..3].fill(-0.088);
    let mut c = coordinate(F::Kij, &[1, 2], 0.1, 0.2, -1., 1.);
    c.targets[0].coefficient = -0.88;
    let d = Observation {
        form: Difference,
        ..density(200., 1e5, &[0.4, 0.6], L, false)
    };
    let mut r = request(vec![c], vec![d.clone()]);
    let exact = evaluated(&p, &r, &[0.]).optimizer_gradient[(0, 0)];
    for scale in [1., 3.] {
        r.observations[0].scale = scale;
        agree(
            evaluated(&p, &r, &[0.]).residual_optimizer_gradient[(0, 0)],
            exact / scale,
            0.,
            8. * EPS,
        );
    }
    affine(exact, 1., |x| {
        let mut q = p.clone();
        q.k_ij[1..3].fill(-0.88 * (0.1 + 0.2 * x));
        value(&model(&q), &d)
    });
    assert!(exact.abs() > 1e-7 + 2e-5 * exact.abs());
}
#[test]
fn check_f2() {
    let p = associating();
    let b = parameter_values(&p);
    let set = CoordinateSet {
        coordinates: vec![
            coordinate(F::DispersionEnergyOverK, &[0], 221., 10., 150., 260.),
            coordinate(F::SegmentCount, &[0], 1.9489, 0.1, 1.5, 6.),
            coordinate(F::SigmaConstant, &[0], 3.7209, 0.1, 2., 4.2),
            coordinate(F::Kij, &[1, 2], 0., 1., -1., 1.),
            coordinate(F::Lij, &[1, 2], 0., 1., -1., 1.),
            coordinate(F::AssociationEnergyOverK, &[1, 4], 0., 1., 0., 5000.),
            coordinate(F::AssociationVolume, &[1, 4], 0., 1., 0., 1.),
        ],
        dense: None,
    };
    let mut x = set.start(&b, &Default::default()).unwrap();
    let y = set.physical(&x).unwrap();
    let a = set.active_parameters();
    assert_eq!((a.len(), y.len()), (7, 7));
    let applied = set.apply_parameters(&b, &x).unwrap();
    for (i, t) in a.iter().enumerate() {
        let v = b.values[&t.family][t.indices[0]];
        agree(
            y[i],
            v,
            2. * EPS * v.abs().max(set.coordinates[i].origin.abs()),
            0.,
        );
        assert_eq!(applied.values[&t.family], b.values[&t.family]);
    }
    x[0] = (150. - 221.) / 10.;
    assert!(set.within_bounds(&x));
    x[0] -= 1e-9;
    assert!(!set.within_bounds(&x));
    x[0] = 0.9;
    for i in 0..8 {
        let mut s = set.clone();
        let c = &mut s.coordinates;
        match i {
            0 => {
                c[0].lower = 230.;
                assert_eq!(s.physical(&x).unwrap()[0], 230.);
            }
            1 => c[1].scale = 0.,
            2 => c[2].lower = 5.,
            3 => c[1].targets[0].indices = vec![99],
            4 => c[1].targets.clear(),
            5 => c.clear(),
            6 => c[3].targets[0].indices = vec![0],
            _ => c[3].targets[0].indices = vec![1],
        };
        assert!(s.start(&b, &Default::default()).is_err(), "case {i}");
    }
}
fn tied(origin: f64, lo: f64, hi: f64) -> Coordinate {
    let mut c = coordinate(F::SigmaConstant, &[0], origin, 0.1, lo, hi);
    c.targets
        .push(CoordinateTarget::new(F::SigmaConstant, vec![1]));
    c
}
fn direction(a: ActiveParameter, n: usize) -> Dir {
    Dir {
        composition: vec![0.; n],
        parameter: vec![Par {
            coordinate: a,
            value: 1.,
        }],
        ..Default::default()
    }
}
#[test]
fn check_f3_f4() {
    let mut p = associating();
    p.sigma_constant.fill(2.5);
    let mut s = CoordinateSet {
        coordinates: vec![
            tied(2.5, 2., 4.),
            coordinate(F::Kij, &[1, 2], 0., 1., -1., 1.),
        ],
        dense: None,
    };
    let b = parameter_values(&p);
    s.start(&b, &Default::default()).unwrap();
    assert_eq!(s.tie().unwrap(), [0, 0, 1]);
    let x = [0.3, -0.02];
    let v = s.apply_parameters(&b, &x).unwrap();
    let mut hand = p.clone();
    hand.sigma_constant.fill(2.5 + 0.1 * 0.3);
    hand.k_ij[1..3].fill(-0.02);
    assert_eq!(v.values[&F::SigmaConstant], hand.sigma_constant);
    assert_eq!(v.values[&F::Kij], hand.k_ij);
    let mut half = p.clone();
    half.k_ij[1] = -0.02;
    assert!(HelmholtzModel::new(half, vec![]).is_err());
    let mut broken = p.clone();
    broken.sigma_constant[1] = 2.6;
    assert!(
        s.start(&parameter_values(&broken), &Default::default())
            .is_err()
    );
    let r = Request {
        coordinates: s.clone(),
        controls: controls(),
        ..Default::default()
    };
    let chart = evaluated(&p, &r, &x).chart;
    let m = HelmholtzModel::new(chart.parameters, chart.active).unwrap();
    let state = |m: &HelmholtzModel| {
        m.state(300., 5000., &[0.4, 0.6], false, Default::default())
            .unwrap()
            .residual_helmholtz
    };
    assert_eq!(state(&m), state(&model(&hand)));
    assert_eq!(
        m.active_parameters(),
        [
            active(Family::SigmaConstant, &[0]),
            active(Family::SigmaConstant, &[1]),
            active(Family::Kij, &[1, 2])
        ]
    );
    let mut d = direction(active(Family::DispersionEnergyOverK, &[0]), 2);
    // Properties takes directions already projected onto its ordered active list.
    d.parameter
        .retain(|item| m.active_parameters().contains(&item.coordinate));
    let a = m
        .pressure_actions(300., 1e5, &[0.4, 0.6], L, &[], &[d])
        .unwrap();
    assert_eq!(a.density_status, PropertyActionStatus::Available);
    assert_eq!(a.density_action.len(), 1);
    agree(a.density_action[0], 0., 1e-12, 0.);
    s.coordinates[0].targets[1].indices = vec![5];
    assert!(s.start(&b, &Default::default()).is_err());
}
fn dew(p: &DeclaredProblem) -> DeclaredProblem {
    let s = &p.topology().phases()[0].support;
    DeclaredProblem::new(
        DeclaredTopology::new(phase(Liquid, Pinned(0.), s), vec![phase(Vapor, Free, s)]).unwrap(),
        p.inputs().clone(),
    )
    .unwrap()
}
#[test]
fn check_f5_f6() {
    let p = neutral(&NEUTRAL[..2]);
    let m = model(&p);
    let b = bubble(&p, 180.);
    let direct = solve(&m, &b);
    assert!(direct.success());
    let pressure = value(&m, &solved(K::EquilibriumPressure, b.clone()));
    assert_eq!(pressure, direct.state().unwrap().pressure);
    for t in [190., 170.] {
        agree(
            value(
                &m,
                &solved(K::EquilibriumTemperature, free_t(&b, t, pressure)),
            ),
            180.,
            1e-6,
            0.,
        );
    }
    assert!((value(&m, &solved(K::EquilibriumPressure, dew(&b))) / pressure - 1.).abs() > 1e-3);
    let p = ethane();
    let m = model(&p);
    let b = saturation(&p, 200., 2e5);
    agree(
        value(&m, &solved(K::EquilibriumPressure, b.clone())),
        value(&m, &solved(K::EquilibriumPressure, dew(&b))),
        0.,
        1e-8,
    );
    for q in 0..2 {
        assert_eq!(value(&m, &fraction(&b, q, &[0])), 1.);
    }
}
fn flash(
    p: &Parameters,
    t: f64,
    pressure: f64,
    x: &[f64],
    guesses: Option<[[f64; 2]; 2]>,
) -> DeclaredProblem {
    let mut a = inputs(&model(p), x.to_vec());
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(pressure);
    let mut ph = vle(2, Free).phases().to_vec();
    if let Some(g) = guesses {
        for (v, z) in ph.iter_mut().zip(g) {
            v.composition_guess = z.to_vec();
        }
    }
    DeclaredProblem::new(DeclaredTopology::new(ph.remove(0), ph).unwrap(), a).unwrap()
}
fn interior(p: &Parameters) -> DeclaredProblem {
    let m = model(p);
    let b = solve(&m, &bubble(p, 180.));
    let a = b.state().unwrap();
    let x = [0, 1].map(|i| 0.5 * (a.phases[0].composition[i] + a.phases[1].composition[i]));
    flash(p, 180., a.pressure / 2., &x, None)
}
#[test]
fn check_f7_f8() {
    let p = neutral(&NEUTRAL[..2]);
    let m = model(&p);
    let a = interior(&p);
    let beta = [0, 1].map(|phase| {
        value(
            &m,
            &Observation {
                phase,
                ..solved(K::PhaseFraction, a.clone())
            },
        )
    });
    agree(beta.iter().sum(), 1., 1e-14, 0.);
    for i in 0..2 {
        agree(
            (0..2)
                .map(|q| beta[q] * value(&m, &fraction(&a, q, &[i])))
                .sum(),
            a.inputs().feed.values[i],
            1e-12,
            0.,
        );
    }
    let scaled = change(&a, |v| v.feed.values.iter_mut().for_each(|x| *x *= 3.));
    let v = predict(&m, &solved(K::PhaseFraction, scaled));
    assert_eq!(v.status, Status::Available);
    agree(v.value.unwrap(), beta[0], 0., 1e-12);
    agree(
        v.solved.unwrap().state().unwrap().phases[0].amount,
        3. * solve(&m, &a).state().unwrap().phases[0].amount,
        0.,
        1e-12,
    );
    let retained = [
        0.3025223259394309,
        0.697477674060569,
        0.6703563353246006,
        0.3296436646753994,
    ];
    let may = flash(
        &p,
        243.58,
        3.949e6,
        &[0, 1].map(|i| (retained[i] + retained[i + 2]) / 2.),
        Some([[0.3099, 0.6901], [0.6664, 0.3336]]),
    );
    let both = predict(&m, &fraction(&may, 0, &[0, 1]));
    assert_eq!(both.status, Status::Available);
    agree(both.value.unwrap(), 1., 1e-15, 0.);
    let x = value(&m, &fraction(&may, 0, &[0]));
    agree(
        x,
        both.solved.unwrap().state().unwrap().phases[0].composition[0],
        0.,
        1e-13,
    );
    agree(x, retained[0], 1e-9, 0.);
    agree(value(&m, &fraction(&may, 1, &[0])), retained[2], 1e-9, 0.);
    let two = flash(&p, 180., 1e6, &[0.5; 2], None);
    let v = predict(&m, &solved(K::PhaseFraction, two.clone()));
    assert_eq!(v.status, Status::Available);
    let b = v.value.unwrap();
    let s = v.solved.unwrap();
    let mass = |q: usize| {
        let ph = &s.state().unwrap().phases[q];
        ph.amount
            * ph.composition
                .iter()
                .zip(&p.fixed.molar_mass_kg_per_mol)
                .map(|(x, m)| x * m)
                .sum::<f64>()
    };
    let w = mass(0) / (mass(0) + mass(1));
    agree(b, 0.6738453209601837, 0., 1e-9);
    agree(w, 0.7580747775119783, 0., 1e-9);
    assert!((w - b).abs() > 0.05);
    let supported = DeclaredProblem::new(
        DeclaredTopology::new(phase(Liquid, Free, &[0]), vec![phase(Vapor, Free, &[0, 1])])
            .unwrap(),
        may.inputs().clone(),
    )
    .unwrap();
    for r in [
        fraction(&may, 0, &[]),
        fraction(&may, 0, &[0, 0]),
        fraction(&supported, 0, &[1]),
        Observation {
            phase: 2,
            ..solved(K::PhaseFraction, may)
        },
        Observation {
            mass_basis: true,
            ..solved(K::PhaseFraction, two.clone())
        },
        Observation {
            mass_basis: true,
            ..fraction(&two, 0, &[0])
        },
    ] {
        assert_eq!(validate(&r, &m), Err(Status::InadmissibleTrial));
    }
}
#[test]
fn check_f9_f10() {
    use epcsaft_fit::fit_measurement::{
        MeasuredInput, MeasuredInputKind, MeasurementGroup, MeasurementUncertainty,
    };
    let p = ethane();
    let b = problem(&p, 200., Intensive::Fixed(1e6), &[1.], Some(Liquid));
    let act = Observation {
        form: Difference,
        species: vec![0],
        ..solved(K::PhaseSolventActivity, b)
    };
    let rho = Observation {
        form: Difference,
        ..density(200., 1e6, &[1.], L, false)
    };
    let mut shared = request(
        vec![coordinate(
            F::DispersionEnergyOverK,
            &[0],
            191.42,
            10.,
            150.,
            260.,
        )],
        vec![rho, act.clone(), act],
    );
    shared.uncertainty = Some(MeasurementUncertainty {
        output_sigma: vec![1.; 3],
        groups: vec![MeasurementGroup {
            rows: vec![1, 2],
            inputs: vec![MeasuredInput {
                kind: MeasuredInputKind::Temperature,
                species: 0,
                sigma: 1.,
                lower: 190.,
                upper: 210.,
                unit: "K".into(),
            }],
            ..Default::default()
        }],
        ..Default::default()
    });
    let mut warm = ObservationEvaluator::new(&p, &shared).unwrap();
    let mut cold = ObservationEvaluator::new(&p, &shared).unwrap();
    let point = [0., 0.];
    let saved = warm.evaluate(&point, false).unwrap().predictions.clone();
    assert!(warm.evaluate(&point, true).is_err());
    assert!(warm.evaluate(&point, true).is_err());
    assert!(cold.evaluate(&point, true).is_err());
    let a = warm.failures.last().unwrap();
    let b = cold.failures.last().unwrap();
    assert_eq!((a.observation, a.status), (1, Status::ActionUnavailable));
    assert_eq!((a.status, &a.message), (b.status, &b.message));
    assert_eq!(warm.accepted.unwrap().predictions, saved);
    let p = neutral(&NEUTRAL[..2]);
    let m = model(&p);
    let floor = predict(
        &m,
        &solved(
            K::EquilibriumPressure,
            change(&bubble(&p, 180.), |a| a.policy.tolerances.row = 1e-18),
        ),
    );
    assert_eq!(floor.status, Status::CentralSolveUnavailable, "{floor:?}");
    assert!(
        floor.value.is_none()
            && floor.residual.is_none()
            && floor.requested_tolerance_met == Some(false)
            && floor.convergence.unwrap().residual.is_finite()
    );
    let b = bubble(&p, 280.);
    let direct = solve(&m, &b);
    let a = predict(&m, &solved(K::EquilibriumPressure, b));
    assert_eq!(a.status, Status::TopologyEvent, "{a:?}");
    assert!(a.value.is_none() && a.message.contains("coalesced"));
    let c = a.convergence.unwrap();
    assert_eq!(
        (c.iterations, c.evaluations, c.residual),
        (
            direct.work_consumed().iterations,
            direct.work_consumed().evaluations,
            direct.residual_norm()
        )
    );
    let p = ethane();
    let m = model(&p);
    let v = predict(&m, &density(200., 1e8, &[1.], DensityBranch::Vapor, false));
    assert_eq!(
        (v.status, v.branch, v.stable_root_count),
        (Status::Available, Some(DensityBranch::Unspecified), Some(1))
    );
    let v = predict(&m, &density(200., 1e10, &[1.], L, false));
    assert_eq!(v.status, Status::DensityUnavailable);
    assert!(v.value.is_none() && !v.message.is_empty());
    assert_eq!(residual(Difference, false, 3., 1., 0.5), Ok(4.));
    let log = |a, b| residual(LogRatio, false, a, b, 0.5);
    let e = 1_f64.exp();
    agree(log(e, 1.).unwrap(), 1., 4. * EPS, 0.);
    agree(log(1., e).unwrap(), -1., 4. * EPS, 0.);
    assert_eq!(log(1., 0.), Err(Status::NonpositiveLogArgument));
    let d = Observation {
        form: Difference,
        ..density(200., 1e5, &[1.], L, false)
    };
    assert_eq!(
        validate(
            &Observation {
                scale: 0.,
                ..d.clone()
            },
            &m
        ),
        Err(Status::InadmissibleTrial)
    );
    agree(
        log(19936.48319859253, 1e-308).unwrap(),
        19936.48319859253_f64.ln() - 1e-308_f64.ln(),
        0.,
        1e-12,
    );
    let y = 17_541.251_290_836_93;
    let near = y * (1. + 1e-12);
    let reference = 1.0000617126413953e-12;
    agree(log(near, y).unwrap(), reference, 0., 1e-9);
    assert!(((near / y).ln() - reference).abs() > 1e-6 * reference);
    let overflow = Observation {
        observed: -1e308,
        scale: 1e-308,
        ..d.clone()
    };
    assert_eq!(
        residual(Difference, false, 1., overflow.observed, overflow.scale),
        Err(Status::Nonfinite)
    );
    let kept = predict(&m, &overflow);
    assert_eq!(kept.status, Status::Nonfinite);
    assert!(kept.residual.is_none() && !kept.message.is_empty());
    let y = kept.value.unwrap();
    let mut r = request(
        vec![coordinate(
            F::DispersionEnergyOverK,
            &[0],
            191.42,
            10.,
            150.,
            260.,
        )],
        vec![overflow; 3],
    );
    r.weights = vec![0., 1., 1.];
    let refused = |r: &Request, i| {
        let a = fit(&p, r, &[]).unwrap();
        assert_eq!(a.status, "initial_evaluation_failed", "{a:?}");
        assert!(!a.usable);
        assert_eq!(a.failures.len(), 1);
        assert_eq!(
            (a.failures[0].observation, a.failures[0].status),
            (i, Status::Nonfinite)
        );
        assert_eq!((a.initial_cost, a.final_cost), (0., 0.));
        assert_eq!(a.termination, "not_run");
        assert!(
            a.predictions.is_empty() && a.residuals.is_empty() && a.weighted_residuals.is_empty()
        );
        assert_eq!(a.covariance.outcome, Cov::NotEvaluated);
        assert_eq!(a.acceptance, "not_evaluated");
        a
    };
    let overflow = refused(&r, 1);
    let failure = &overflow.failures[0];
    let cause = format!("fit evaluation: {}", failure.message);
    assert_eq!(
        failure.first_numerical_failure.as_ref().unwrap().cause,
        cause
    );
    assert_eq!(overflow.first_numerical_failure.unwrap().cause, cause);
    assert_eq!(
        overflow.statuses,
        [
            Status::NotEvaluated,
            Status::Nonfinite,
            Status::NotEvaluated
        ]
    );
    r.observations = vec![Observation {
        observed: y - 1e4,
        scale: 1e-300,
        ..d.clone()
    }];
    r.weights = vec![1e40];
    refused(&r, 0);
    r.observations = vec![Observation {
        observed: y - 1.,
        scale: 1e-150,
        ..d.clone()
    }];
    r.weights.clear();
    r.coordinates.coordinates[0].scale = 1e200;
    assert!(refused(&r, 0).failures[0].jacobian);
    let mut ev = ObservationEvaluator::new(&p, &r).unwrap();
    let first = ev.evaluate(&[0.], false).unwrap().clone();
    for i in 0..=4 {
        if i == 2 {
            let a = ev.evaluate(&[0.], false).unwrap();
            assert_eq!(a.predictions, first.predictions);
            assert_eq!(a.residuals, first.residuals);
            assert_eq!(a.weighted, first.weighted);
            assert_eq!(a.statuses, first.statuses);
            assert_eq!(a.cost, first.cost);
            assert_eq!(a.optimizer_gradient, first.optimizer_gradient);
        }
        assert_eq!(
            (
                ev.residual_evaluations,
                ev.jacobian_evaluations,
                ev.failures.len()
            ),
            (1, i, i)
        );
        if i < 4 {
            assert!(
                ev.evaluate(&[if i % 2 == 0 { 0. } else { 1e-200 }], true)
                    .is_err()
            );
            assert!(ev.failures.last().unwrap().jacobian);
        }
    }
    r.observations = vec![
        Observation {
            observed: y - 1.,
            scale: 1. / 1.2e154,
            ..d
        };
        3
    ];
    r.coordinates.coordinates[0].scale = 10.;
    assert_eq!(refused(&r, 1).statuses.len(), 3);
}
fn coupled_request() -> Request {
    let h = hold();
    let mut rows = vec![];
    for kind in [K::MeanIonicActivityCoefficient, K::OsmoticCoefficient] {
        for molality in [0.1, 1., 4.5] {
            rows.push(Observation {
                kind,
                molality,
                species: vec![],
                form: LogRatio,
                observed: 1.,
                ..h.reference.clone()
            });
        }
    }
    let mut r = request(vec![coupled_coordinate()], rows);
    r.holds.push(h);
    r
}
#[test]
fn check_coupled_columns() {
    for fixed in [false, true] {
        let mut r = coupled_request();
        if !fixed {
            r.holds.clear();
        }
        let a = evaluated(&coupled(3.2), &r, &[1.]);
        for (i, v) in [0.176, 0.2, 0.176].into_iter().enumerate() {
            agree(a.chart.map[i], v, 1e-16, 0.);
        }
        let rebuild = |h| {
            let q = 3.2 + h;
            let p = coupled(q);
            if !fixed {
                return p;
            }
            let mut s = request(
                vec![coordinate(
                    F::SigmaConstant,
                    &[1],
                    0.,
                    1.,
                    f64::NEG_INFINITY,
                    f64::INFINITY,
                )],
                vec![],
            );
            s.holds = r.holds.clone();
            let chart = evaluated(&p, &s, &[q]).chart;
            agree(chart.holds[0].energy_error, 0., 1e-6, 0.);
            chart.parameters
        };
        for (i, row) in r.observations.iter().enumerate() {
            let exact = a.residual_optimizer_gradient[(i, 0)];
            affine(exact, 0.2, |h| value(&model(&rebuild(h)), row).ln());
            agree(
                exact,
                a.optimizer_gradient[(i, 0)] / a.predictions[i],
                0.,
                8. * EPS,
            );
        }
        if fixed {
            affine(a.chart.map[3], 0.2, |h| {
                rebuild(h).charging_diameter_angstrom[1]
            });
            agree(a.chart.holds[0].energy_error, 0., 1e-6, 0.);
        }
    }
}
#[test]
fn check_coupled_recovery() {
    let p = coupled(3.);
    let mut r = coupled_request();
    let truth = model(&coupled(3.2));
    for row in &mut r.observations {
        row.observed = value(&truth, row);
    }
    for (k, v) in [
        (SolverOption::Function, 1e-15),
        (SolverOption::Gradient, 1e-14),
        (SolverOption::Parameter, 1e-14),
    ] {
        r.controls.solver_options.set(k, v).unwrap();
    }
    let a = fit(&p, &r, &[]).unwrap();
    assert!(a.usable, "{a:?}");
    let v = &a.parameters.values;
    agree(v[&F::SigmaConstant][1], 3.2, 1e-6, 0.);
    for f in [F::PackingDiameter, F::DebyeHuckelDiameter] {
        agree(v[&f][1], 0.88 * 3.2, 0.88e-6, 0.);
    }
    let mut stored = p.clone();
    stored.sigma_constant.clone_from(&v[&F::SigmaConstant]);
    stored
        .packing_diameter_angstrom
        .clone_from(&v[&F::PackingDiameter]);
    stored
        .screening_diameter_angstrom
        .clone_from(&v[&F::DebyeHuckelDiameter]);
    stored
        .charging_diameter_angstrom
        .clone_from(&v[&F::BornDiameter]);
    let m = model(&stored);
    let h = &r.holds[0].reference;
    agree(value(&m, h) - h.observed, 0., 1e-6, 0.);
    for o in &r.observations {
        agree((value(&m, o) / o.observed).log10(), 0., 1e-8, 0.);
    }
    r.groups = vec![0; 6];
    let run = |b: &Output| {
        bootstrap_fit(
            &p,
            &r,
            b,
            BootstrapOptions {
                draws: &[Resample::Multiplicities(vec![1])],
                levels: &[0.5],
                starts: None,
                predictions: &[],
            },
            Execution::default(),
        )
    };
    let out = run(&a).unwrap();
    assert_eq!(out.records.len(), 1);
    assert!(out.records[0].selected_start.is_some());
    let mut edited = a;
    *edited.physical.last_mut().unwrap() += 0.02;
    assert_eq!(
        run(&edited).unwrap_err(),
        epcsaft_fit::workers::FitError::Invalid(
            "fit bootstrap base physical coordinates differ from the fitted chart"
        )
    );
}
#[test]
fn check_d86() {
    let active_set = [
        Family::DispersionEnergyOverK,
        Family::SegmentCount,
        Family::SigmaConstant,
    ]
    .map(|f| active(f, &[0]));
    let m = HelmholtzModel::new(ethane(), active_set.to_vec()).unwrap();
    let dirs = active_set.clone().map(|v| direction(v, 1));
    let batch = m
        .pressure_first_actions(200., P, &[1.], L, &[], &dirs)
        .unwrap();
    assert_eq!(batch.len(), 3);
    let rho = |m: &HelmholtzModel, t, p, x: &[f64]| {
        m.state_at_pressure(t, p, x, L, None, true, false, Default::default())
            .unwrap()
    };
    let state = rho(&m, 200., P, &[1.]);
    let d = density(200., P, &[1.], L, false);
    let pred = predict(&m, &d);
    assert_eq!(pred.status, Status::Available);
    assert!(pred.value.is_some());
    let g = differentiate_with(&m, &d, &pred, &Default::default());
    assert_eq!(g.status, Status::Available);
    assert_eq!(g.value.len(), 3);
    for (k, &h) in [0.05, 5e-4, 5e-4].iter().enumerate() {
        let a = &batch[k];
        assert_eq!(a.density_status, PropertyActionStatus::Available);
        assert!(
            a.results.is_empty()
                && a.density_message.is_empty()
                && a.root.as_ref().unwrap().pressure_residual.is_finite()
        );
        assert_eq!(a.molar_density, Some(state.molar_density));
        assert_eq!(a.density_action.len(), 1);
        let exact = a.density_action[0];
        agree(g.value[k], exact, 0., 5e-6);
        let rebuilt = |x| {
            let mut v = m.active_parameter_values();
            v[k] += x;
            m.with_active_values(&v).unwrap()
        };
        ladder(exact, h, false, |x| {
            rho(&rebuilt(x), 200., P, &[1.]).molar_density
        });
        let dp = |x| {
            rebuilt(x)
                .state(200., state.molar_density, &[1.], false, Default::default())
                .unwrap()
                .pressure
        };
        let tol = 5e-6 * exact.abs().max(1.);
        agree(
            exact,
            -(dp(h / 2.) - dp(-h / 2.)) / h / state.pressure_density_derivative,
            tol,
            0.,
        );
        assert!(exact.abs() > 1e3 * tol);
    }
    let thermal = m
        .pressure_first_actions(
            200.,
            P,
            &[1.],
            L,
            &[],
            &[
                Dir {
                    temperature: 1.,
                    composition: vec![0.],
                    ..Default::default()
                },
                Dir {
                    pressure: 1.,
                    composition: vec![0.],
                    ..Default::default()
                },
            ],
        )
        .unwrap();
    assert_eq!(thermal.len(), 2);
    for a in &thermal {
        assert_eq!(a.density_status, PropertyActionStatus::Available);
    }
    ladder(thermal[0].density_action[0], 0.05, false, |h| {
        rho(&m, 200. + h, P, &[1.]).molar_density
    });
    agree(
        thermal[1].density_action[0],
        state.pressure_density_derivative.recip(),
        0.,
        1e-12,
    );
    let p = neutral(&NEUTRAL[..2]);
    let b = model(&p);
    let pb = 2. * value(&b, &solved(K::EquilibriumPressure, bubble(&p, 180.)));
    let mixed = |x: &[f64], dx: f64| {
        let a = b
            .pressure_actions(
                180.,
                pb,
                x,
                L,
                &[],
                &[Dir {
                    composition: vec![dx, -dx],
                    ..Default::default()
                }],
            )
            .unwrap();
        assert_eq!(a.density_status, PropertyActionStatus::Available);
        assert_eq!(a.density_action.len(), 1);
        a.density_action[0]
    };
    ladder(mixed(&[0.5; 2], 0.01), 0.1, false, |h| {
        rho(&b, 180., pb, &[0.5 + 0.01 * h, 0.5 - 0.01 * h]).molar_density
    });
    let insert = |x| mixed(&[1. - x, x], -0.01);
    let limit = 2. * insert(1e-7) - insert(2e-7);
    agree(insert(0.), limit, 1e-9 * limit.abs(), 0.);
    let absent = m
        .pressure_actions(200., 1e10, &[1.], L, &[], &dirs)
        .unwrap();
    assert_eq!(
        absent.density_status,
        PropertyActionStatus::DensityUnavailable
    );
    assert!(
        absent.density_action.is_empty()
            && absent.molar_density.is_none()
            && !absent.density_message.is_empty()
    );
    let mut strict = SolverOptions::default();
    strict.set(SolverOption::Density, 1e-30).unwrap();
    let sm = HelmholtzModel::with_options(ethane(), active_set.into(), None, strict).unwrap();
    let s = rho(&sm, 200., P, &[1.]);
    let c = s.density_convergence.unwrap();
    assert_ne!(c.stop, epcsaft_core::convergence::Stop::Converged);
    assert_eq!(c.criterion.unwrap().value, 1e-30);
    assert!(
        !s.density_pressure_closure
            .as_ref()
            .unwrap()
            .requested_tolerance_met
    );
    let a = sm.pressure_actions(200., P, &[1.], L, &[], &dirs).unwrap();
    assert_eq!(a.density_status, PropertyActionStatus::DensityUnavailable);
    assert_eq!(a.molar_density, Some(s.molar_density));
    assert!(a.density_action.is_empty());
    assert_eq!(
        a.root.unwrap().pressure_closure.signed_residual_pa,
        s.density_pressure_closure.unwrap().signed_residual_pa
    );
    let gamma = Observation {
        kind: K::MeanIonicActivityCoefficient,
        molality: 5.,
        ion_indices: [1, 2],
        stoichiometry: [1, 1],
        ..density(325., 2e5, &[1., 0., 0.], L, false)
    };
    let mut opts = SolverOptions::default();
    opts.set(SolverOption::Density, 5e-15).unwrap();
    let electrolyte = HelmholtzModel::with_options(aqueous(), vec![], None, opts).unwrap();
    let control = model(&aqueous());
    let measure = |m: &HelmholtzModel| {
        use epcsaft_fit::observations::{ObservationInputDirection, differentiate_group_with};
        let y = predict(m, &gamma);
        assert_eq!(y.status, Status::Available);
        let inputs = [ObservationInputDirection {
            pressure: 1.,
            ..Default::default()
        }];
        let g = differentiate_group_with(
            m,
            &[&gamma],
            &y,
            None,
            &inputs,
            None,
            None,
            &Default::default(),
        )
        .remove(0);
        assert_eq!(g.status, Status::Available);
        assert_eq!(g.value.len(), 1);
        g.value[0]
    };
    let expected = measure(&control);
    assert_ne!(expected, 0.);
    agree(measure(&electrolyte), expected, 0., 5e-6);
    let site = active(Family::AssociationEnergyOverK, &[1, 4]);
    let ma = HelmholtzModel::new(associating(), vec![site.clone()]).unwrap();
    let a = ma
        .pressure_actions(300., 1e5, &[0.4, 0.6], L, &[], &[direction(site, 2)])
        .unwrap();
    assert_eq!(a.density_status, PropertyActionStatus::Available);
    ladder(a.density_action[0], 1., false, |h| {
        let mut p = associating();
        for i in [1, 4] {
            p.association_energy_over_k[i] += h;
        }
        rho(&model(&p), 300., 1e5, &[0.4, 0.6]).molar_density
    });
}
#[test]
fn check_j1() {
    let mut p = neutral(&NEUTRAL[..2]);
    Arc::make_mut(&mut p.fixed).k_ij_reference_temperature_k[1..3].fill(200.);
    let active_set = vec![
        active(Family::DispersionEnergyOverK, &[0]),
        active(Family::Kij, &[1, 2]),
        active(Family::SegmentCount, &[1]),
        active(Family::KijReciprocalTemperatureSlope, &[1, 2]),
    ];
    let m = HelmholtzModel::new(p.clone(), active_set).unwrap();
    let a = bubble(&p, 180.);
    let tie = interior(&p);
    let pb = value(&m, &solved(K::EquilibriumPressure, a.clone()));
    let pressure = solved(K::EquilibriumPressure, a.clone());
    let y = fraction(&a, 1, &[0]);
    for row in [
        pressure.clone(),
        solved(K::EquilibriumTemperature, free_t(&a, 180., pb)),
        y.clone(),
        Observation {
            kind: K::PartialPressure,
            ..y.clone()
        },
        solved(K::PhaseFraction, tie.clone()),
        Observation {
            mass_basis: true,
            ..solved(K::PhaseDensity, a.clone())
        },
        density(180., 2. * pb, &[0.5; 2], L, true),
    ] {
        let pred = predict(&m, &row);
        assert_eq!(pred.status, Status::Available, "{pred:?}");
        let g = differentiate_with(&m, &row, &pred, &Default::default());
        assert_eq!(g.status, Status::Available, "{g:?}");
        assert_eq!(g.value.len(), 4);
        if row.kind == K::PhaseMoleFraction {
            let expected = (1. / 180. - 1. / 200.) * g.value[1];
            let tol = 1e-12 + 1e-8 * expected.abs();
            agree(g.value[3], expected, tol, 0.);
            assert!(expected.abs() > tol);
            let r = fraction(&bubble(&p, 200.), 1, &[0]);
            let v = predict(&m, &r);
            assert_eq!(v.status, Status::Available);
            let grad = differentiate_with(&m, &r, &v, &Default::default());
            assert_eq!(grad.status, Status::Available);
            agree(grad.value[3], 0., 1e-12, 0.);
        }
        for (j, scale) in [10., 0.1, 0.1, 10.].into_iter().enumerate() {
            ladder(g.value[j], 0.005 * scale, j == 3, |h| {
                let mut x = m.active_parameter_values();
                x[j] += h;
                {
                    let moved = m.with_active_values(&x).unwrap();
                    let v = epcsaft_fit::observations::predict_with(
                        &moved,
                        &row,
                        epcsaft_fit::observations::PredictOptions {
                            previous: Some(&pred),
                            ..Default::default()
                        },
                        None,
                        None,
                    );
                    assert_eq!(v.status, Status::Available, "{:?} {j} {h} {v:?}", row.kind);
                    v.value.unwrap()
                }
            });
        }
    }
    let mut seed = p.clone();
    seed.sigma_constant.fill(3.6);
    let epsilon = coordinate(F::DispersionEnergyOverK, &[0], 150., 10., 130., 170.);
    let mut r = request(
        vec![tied(3.6, 3., 4.), epsilon.clone()],
        vec![
            Observation {
                observed: 1e6,
                ..pressure
            },
            Observation {
                form: Difference,
                observed: 0.9,
                scale: 0.01,
                ..y
            },
        ],
    );
    r.weights = vec![2., 0.5];
    r.controls.maximum_iterations = 1;
    let out = fit(&seed, &r, &[]).unwrap();
    assert!(out.usable, "{out:?}");
    assert_eq!(
        (out.optimizer_jacobian.len(), out.physical_jacobian.len()),
        (4, 6)
    );
    for i in 0..2 {
        let j = &out.physical_jacobian[3 * i..];
        let slope = r.weights[i].sqrt()
            * if i == 0 {
                out.predictions[i].recip()
            } else {
                100.
            };
        agree(
            out.optimizer_jacobian[2 * i],
            slope * (j[0] + j[1]) * 0.1,
            1e-13 * slope.abs() * (j[0].abs() + j[1].abs()) * 0.1,
            1e-13,
        );
        agree(
            out.optimizer_jacobian[2 * i + 1],
            slope * j[2] * 10.,
            1e-13 * (slope * j[2] * 10.).abs(),
            1e-13,
        );
    }
    let s = solve(&m, &tie);
    let mut phases = tie.topology().phases().to_vec();
    for (ph, x) in phases.iter_mut().zip(&s.state().unwrap().phases) {
        ph.composition_guess = x.composition.clone();
        ph.packing_guess = Some(x.eta);
    }
    let t = DeclaredProblem::new(
        DeclaredTopology::new(phases.remove(0), phases).unwrap(),
        tie.inputs().clone(),
    )
    .unwrap();
    let mut r = request(
        vec![epsilon],
        vec![
            solved(K::PhaseFraction, t.clone()),
            solved(K::EquilibriumPressure, bubble(&p, 190.)),
            fraction(&t, 0, &[0, 1]),
            Observation {
                kind: K::PartialPressure,
                ..fraction(&t, 1, &[0])
            },
            solved(K::PhaseDensity, t.clone()),
            Observation {
                mass_basis: true,
                ..solved(K::PhaseDensity, t.clone())
            },
            solved(K::EquilibriumPressure, t.clone()),
            Observation {
                phase: 1,
                ..solved(K::PhaseFraction, t)
            },
        ],
    );
    for (i, row) in r.observations.iter_mut().enumerate() {
        row.observed = value(&m, row);
        if i % 2 == 0 {
            row.form = Difference;
            row.scale = row.observed;
        }
        r.weights.push(1. + i as f64);
    }
    r.controls.maximum_iterations = 1;
    r.controls.maximum_elapsed_time_seconds = 1e-6;
    let out = fit(&p, &r, &[]).unwrap();
    assert!(out.usable, "{out:?}");
    assert_eq!(out.predictions.len(), 8);
    for (i, row) in r.observations.iter().enumerate() {
        agree(
            out.predictions[i],
            row.observed,
            1e-10 * row.observed,
            1e-10,
        );
        ladder(out.physical_jacobian[i], 0.05, false, |h| {
            let mut p = p.clone();
            p.dispersion_energy_over_k[0] += h;
            value(&model(&p), row)
        });
    }
}
