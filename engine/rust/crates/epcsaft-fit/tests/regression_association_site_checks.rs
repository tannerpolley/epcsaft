mod support_a;
use epcsaft_core::{convergence::Stop, physical_constants::NUMBER_DENSITY_PER_ANGSTROM3};
use epcsaft_eq::declared::{DeclaredResult, ReactionLogPolynomial as Law};
use epcsaft_props::DerivativeOrder::{Hessian, Value};
use support_a::*;
fn site(p: &DeclaredProblem, phase: usize, k: usize) -> Observation {
    Observation {
        phase,
        site: Some(k),
        ..solved(K::AssociationSiteFraction, p.clone())
    }
}
fn center(m: &HelmholtzModel, p: &DeclaredProblem) -> DeclaredResult {
    let s = solve(m, p);
    assert!(s.success(), "{}", s.residual_norm());
    assert_eq!(s.state().unwrap().phases.len(), p.topology().phases().len());
    assert!(s.residual_norm() <= 1e-10);
    s
}
fn direct(m: &HelmholtzModel, s: &DeclaredResult, r: &Observation) -> f64 {
    let a = s.state().unwrap();
    let q = &a.phases[r.phase];
    m.state(
        a.temperature,
        1. / q.volume,
        &q.composition,
        true,
        Default::default(),
    )
    .unwrap()
    .site_fractions[r.site.unwrap()]
}
fn project(m: &HelmholtzModel, r: &Observation) -> Prediction {
    let v = predict(m, r);
    assert_eq!(v.status, Status::Available, "{}", v.message);
    assert_eq!(v.unit, "1");
    let b = direct(m, v.solved.as_ref().unwrap(), r);
    agree(v.value.unwrap(), b, 32. * f64::EPSILON * b.abs(), 0.);
    v
}
fn action(m: &HelmholtzModel, r: &Observation, v: &Prediction) -> Vec<f64> {
    let g = differentiate_with(m, r, v, &Default::default());
    assert_eq!(g.status, Status::Available, "{}", g.message);
    assert_eq!(g.value.len(), m.active_parameters().len());
    g.value
}
#[test]
fn kim_pure_water() {
    let p = kim();
    let ts = [273.15 + 60.02, 273.15 + 59.98, 273.15 + 79.99];
    let r = request(
        kim_coordinates(),
        ts.into_iter()
            .zip([19880., 19580., 47190.])
            .map(|(t, observed)| Observation {
                observed,
                ..solved(K::EquilibriumPressure, pure_boundary(&p, t, observed, 1))
            })
            .collect(),
    );
    let a = evaluated(&p, &r, &[0.; 8]);
    assert_eq!(a.statuses, [Status::Available; 3]);
    assert_eq!(a.residual_optimizer_gradient.values(), &[0.; 24]);
    let m = HelmholtzModel::new(p, vec![active(Family::SigmaConstant, &[6])]).unwrap();
    let t = ts[1];
    let x = &r.observations[1]
        .problem
        .as_ref()
        .unwrap()
        .inputs()
        .feed
        .values;
    let v = 1.
        / m.state_at_pressure(
            t,
            a.predictions[1],
            x,
            DensityBranch::Liquid,
            None,
            true,
            false,
            Default::default(),
        )
        .unwrap()
        .molar_density;
    // The witness asks for neutral MDEA insertion and its diameter
    // derivative. Full amount Hessians also request singular ion insertion.
    let b = m.evaluate(t, v, x, Value).unwrap();
    let mut insertion = vec![0.; x.len() + 3];
    insertion[8] = 1.;
    let mut diameter = vec![0.; insertion.len()];
    diameter[x.len() + 2] = 1.;
    let mu = |model: &HelmholtzModel| model.residual_contraction(t, v, x, &[&insertion]).unwrap();
    let f = |h| {
        let mut a = x.clone();
        a[6] = h;
        m.evaluate(t, v, &a, Value).unwrap().value
    };
    let h = 1e-5;
    agree(
        mu(&m),
        (4. * (f(h) - b.value) - (f(2. * h) - b.value)) / (2. * h),
        0.,
        5e-6,
    );
    ladder(
        m.residual_contraction(t, v, x, &[&insertion, &diameter])
            .unwrap(),
        1e-3,
        true,
        |s| mu(&shifted(&m, 0, s)),
    );
}
#[test]
fn bubble_temperature() {
    let p = associating();
    let m = HelmholtzModel::new(
        p.clone(),
        vec![active(Family::AssociationEnergyOverK, &[1, 4])],
    )
    .unwrap();
    let b = bubble(&p, 330.);
    let prob = free_t(&b, 330., center(&m, &b).state().unwrap().pressure);
    let r = site(&prob, 1, 0);
    let low = project(&m, &site(&prob, 0, 0)).value.unwrap();
    let y = project(&m, &r);
    let high = y.value.unwrap();
    assert!((low - high).abs() > 32. * f64::EPSILON * (low + high));
    assert!(
        validate(
            &Observation {
                site: None,
                ..r.clone()
            },
            &m
        )
        .is_err()
    );
    let g = action(&m, &r, &y);
    let f = |s, hold| {
        let a = shifted(&m, 0, s);
        let z = center(&a, &prob);
        let at = z.state().unwrap();
        let q = &at.phases[1];
        let t = if hold {
            y.solved.as_ref().unwrap().state().unwrap().temperature
        } else {
            at.temperature
        };
        a.state(t, 1. / q.volume, &q.composition, true, Default::default())
            .unwrap()
            .site_fractions[0]
    };
    use epcsaft_eq::declared::{
        SolvedStateActionDirection as Direction, SolvedStateObservable as Item,
        SolvedStateObservableKind as Kind, solved_state_actions,
    };
    let item = Item {
        phase: 1,
        site: Some(0),
        ..Item::new(Kind::AssociationSiteFraction)
    };
    let direction = Direction {
        feed_amounts_mol: vec![0., 0.],
        active_parameters: vec![1.],
        ..Default::default()
    };
    let state = y.solved.as_ref().unwrap().qualified().unwrap();
    let refusal = solved_state_actions(
        &state,
        &[item],
        &[direction.clone(), direction],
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
    let fine = ladder(g[0], 0.1, true, |s| f(s, false));
    assert!(((f(0.05, true) - f(-0.05, true)) / 0.1 - fine).abs() > 5e-6 * fine.abs());
}
fn linear(
    d: &mut ParameterDocument,
    field: &str,
    idx: [usize; 3],
    slope: f64,
    intercept: f64,
    t: f64,
) {
    let energy = field == "association_energy_over_k";
    add(d, &format!("{field}_temperature_law"), &idx, t, "kelvin");
    for (i, (v, u)) in [
        (
            intercept + slope * t,
            if energy { "kelvin" } else { "dimensionless" },
        ),
        (
            slope,
            if energy {
                "dimensionless"
            } else {
                "1 / kelvin"
            },
        ),
    ]
    .into_iter()
    .enumerate()
    {
        add(d, "temperature_law_coefficient", &[idx[0], i], v, u);
    }
}
fn blend() -> HelmholtzModel {
    let mut d = document(&[
        [3.12, 3.0229, 287.94, 61.08352],
        [2.1945, 2.229, 141.66, 18.01528],
        [2.0729, 2.7852, 169.21, 44.0095],
    ]);
    d.entries.retain(|v| v.field != "k_ij");
    d.association_choice = "general-site".into();
    for (l, (a, b, s, c)) in [
        (0, 1, 9e-5, -0.0603),
        (1, 2, 2.46e-4, -0.0633),
        (0, 2, 3.675e-3, -2.3981),
        (0, 2, 5.939e-3, -1.9778),
    ]
    .into_iter()
    .enumerate()
    {
        linear(
            &mut d,
            if l == 3 { "k_ij_complement" } else { "k_ij" },
            [l, a, b],
            s,
            c,
            298.15,
        );
    }
    add(
        &mut d,
        "temperature_law_coefficient",
        &[4, 0],
        1.0374 * (2355.03_f64 * 1804.17).sqrt(),
        "kelvin",
    );
    let cross = ((0.0313_f64.cbrt() + 0.2039_f64.cbrt()) / 2.).powi(3);
    for (i, (nu, c, k, v)) in [(2, 4.116, 3546.55, 1.555e-3), (1, 12.5398, 1197.42, 6.5e-5)]
        .into_iter()
        .enumerate()
    {
        let s = i * 5;
        d.site_component.extend([0, 0, 1, 1, 2]);
        d.site_multiplicity.extend([1, 1, 2, 2, nu]);
        edge(&mut d, s, s + 1, 2355.03, 0.0313);
        edge(&mut d, s + 2, s + 3, 1804.17, 0.2039);
        for (a, b) in [(s, s + 3), (s + 1, s + 2)] {
            add(
                &mut d,
                "association_energy_over_k_temperature_law",
                &[4, a, b],
                298.15,
                "kelvin",
            );
            add(
                &mut d,
                "association_volume",
                &[a, b],
                cross,
                "dimensionless",
            );
        }
        linear(
            &mut d,
            "association_energy_over_k",
            [5 + i, s + 4, s + 1],
            c,
            k,
            298.15,
        );
        add(
            &mut d,
            "association_volume",
            &[s + 4, s + 1],
            v,
            "dimensionless",
        );
        for j in s..s + 5 {
            add(
                &mut d,
                "site_pathway",
                &[j],
                (i + 1) as f64,
                "dimensionless",
            );
        }
    }
    for (name, idx, val) in [
        ("site_correction", vec![4], 1.),
        ("no_cross_association", vec![1, 2], 0.),
        ("pathway_loading", vec![2, 0], 0.),
    ] {
        add(&mut d, name, &idx, val, "dimensionless");
    }
    for (i, b) in [1.7, -10., -1.5].into_iter().enumerate() {
        add(&mut d, "pathway_weight", &[i], b, "dimensionless");
    }
    let mut cols = [0, 1, 4, 5, 6, 7, 8, 9, 10, 11, 12]
        .map(|i| active(Family::TemperatureLawCoefficient, &[i]))
        .to_vec();
    cols.extend([[14, 41], [69, 96]].map(|a| active(Family::AssociationVolume, &a)));
    cols.extend((0..3).map(|i| active(Family::PathwayWeight, &[i])));
    HelmholtzModel::new(build_parameters(&d).unwrap(), cols).unwrap()
}
#[test]
fn pathway_mapping() {
    let m = blend();
    let p = m.parameters();
    let x = [0.10404183733215595, 0.8231288765353348, 0.07282928613250916];
    let mut rows = vec![];
    let mut slopes = vec![];
    for rho in [42424.79, 42450.] {
        let pr = m
            .state(333.15, rho, &x, true, Default::default())
            .unwrap()
            .pressure;
        let b = problem(p, 333.15, Intensive::Fixed(pr), &x, Some(Liquid));
        let at = center(&m, &b);
        let first = rows.len();
        for k in if first == 0 { [4, 9] } else { [9, 4] } {
            let mut r = site(&b, 0, k);
            if k == 4 {
                r.form = ResidualForm::Difference;
                r.scale = 0.4;
            }
            r.observed = direct(&m, &at, &r);
            let y = project(&m, &r);
            let g = action(&m, &r, &y);
            for (c, v) in m.active_parameter_values().into_iter().enumerate() {
                if first != 0 && c != 13 {
                    continue;
                }
                let h = if c == 13 { 0.001 } else { 0.001 * v.abs() };
                let fine = ladder(g[c], h, true, |s| {
                    let a = shifted(&m, c, s);
                    if c == 13 && first == 0 {
                        assert_eq!(direct(&a, &at, &r), r.observed);
                    }
                    direct(&a, &center(&a, &b), &r)
                });
                if c == 13 {
                    slopes.push(fine * 2. / if k == 4 { r.scale } else { r.observed });
                }
            }
            rows.push(r);
        }
        assert!(
            (slopes[first] - slopes[first + 1]).abs()
                > 5e-6 * (slopes[first].abs() + slopes[first + 1].abs())
        );
        rows.push(Observation {
            observed: 1. / at.state().unwrap().phases[0].volume,
            ..solved(K::PhaseDensity, b)
        });
        slopes.push(0.);
    }
    let mut r = request(
        vec![coordinate(F::PathwayWeight, &[0], 1.7, 2., 0., 3.)],
        rows,
    );
    let check = |j: &[f64]| {
        assert_eq!(j.len(), 6);
        for (&v, &s) in j.iter().zip(&slopes) {
            if s != 0. {
                agree(v, s, 0., 5e-6);
            }
        }
    };
    check(evaluated(p, &r, &[0.]).residual_optimizer_gradient.values());
    let a = fit(p, &r, &[]).unwrap();
    r.controls.workers = 2;
    let b = fit(p, &r, &[]).unwrap();
    for v in [&a, &b] {
        assert!(v.usable);
        assert_eq!(v.optimizer, [0.]);
        check(&v.optimizer_jacobian);
        assert_eq!(v.rank_records.last().unwrap().rank, 1);
    }
    assert_eq!(a.predictions, b.predictions);
    assert_eq!(a.optimizer_jacobian, b.optimizer_jacobian);
}
#[test]
fn reacting_actions() {
    let mut p = published_mea();
    std::sync::Arc::make_mut(&mut p.fixed).charging_c_shell = 0.;
    p.charging_c_dielectric = 0.;
    let m = HelmholtzModel::new(p, vec![active(Family::DispersionEnergyOverK, &[2])]).unwrap();
    let mut a = inputs(
        &m,
        vec![
            0.25557798094241313 * 9.7292821,
            9.7292821,
            76.9751925,
            0.,
            0.,
            0.,
            0.,
            0.,
            0.,
        ],
    );
    a.specification.temperature = Intensive::Fixed(318.15);
    a.specification.pressure = Intensive::Fixed(3_699.080_380_084_851);
    a.reactions = mea_reactions();
    assert_eq!(a.reactions.len(), 5);
    for (r, k) in a
        .reactions
        .iter_mut()
        .zip([-605.348, -587.8, -948.2312, -25.1014, -298.6415])
    {
        r.reference = None;
        r.law = ReactionLaw::Correlation(Law {
            coefficients: [k, 0., 0., 0., 0., 0.],
            reference_temperature: 318.15,
            temperature_min: 250.,
            temperature_max: 450.,
            standard_state_id: "eos-helmholtz-coordinate-basis".into(),
        });
    }
    let b = DeclaredProblem::new(
        DeclaredTopology::new(
            phase(Liquid, Free, &(0..9).collect::<Vec<_>>()),
            vec![phase(Vapor, Free, &[0, 1, 2])],
        )
        .unwrap(),
        a,
    )
    .unwrap();
    let r = site(&b, 0, 2);
    let y = project(&m, &r);
    let q = &y.solved.as_ref().unwrap().state().unwrap().phases[0];
    agree(1. / q.volume, 42120.183730573895, 0., 1e-10);
    let g = action(&m, &r, &y);
    let f = |s, fixed| {
        let a = shifted(&m, 0, s);
        let z = center(&a, &b);
        let w = &z.state().unwrap().phases[0];
        a.state(
            318.15,
            1. / if fixed == 1 { q.volume } else { w.volume },
            if fixed == 2 {
                &q.composition
            } else {
                &w.composition
            },
            true,
            Default::default(),
        )
        .unwrap()
        .site_fractions[2]
    };
    let fine = ladder(g[0], 0.1, true, |s| f(s, 0));
    for i in [1, 2] {
        assert!(((f(0.05, i) - f(-0.05, i)) / 0.1 - fine).abs() > 5e-6 * fine.abs());
    }
}
#[test]
fn declaration_refusals() {
    let mut d = document(&[NEUTRAL[1]; 2]);
    let bare = build_parameters(&d).unwrap();
    d.association_choice = "general-site".into();
    d.site_component = vec![0, 1];
    d.site_multiplicity = vec![1, 1];
    edge(&mut d, 0, 1, 1804.17, 0.2039);
    let p = build_parameters(&d).unwrap();
    let m =
        HelmholtzModel::new(p.clone(), vec![active(Family::DispersionEnergyOverK, &[0])]).unwrap();
    let mut a = inputs(&m, vec![1., 0.]);
    a.specification.temperature = Intensive::Fixed(180.);
    a.specification.pressure = Intensive::Fixed(1e6);
    let b = DeclaredProblem::new(
        DeclaredTopology::new(phase(Liquid, Free, &[0]), vec![]).unwrap(),
        a,
    )
    .unwrap();
    let mut row = site(&b, 0, 0);
    let y = project(&m, &row);
    assert_eq!(y.value, Some(1.));
    assert_eq!(action(&m, &row, &y), [0.]);
    for (k, reason) in [
        (None, "selector"),
        (Some(0), "ordinal"),
        (Some(1), "phase support"),
        (Some(2), "ordinal"),
    ] {
        row.site = k;
        let r = request(
            vec![coordinate(
                F::DispersionEnergyOverK,
                &[0],
                191.42,
                1.,
                150.,
                250.,
            )],
            vec![solved(K::PhaseDensity, b.clone()), row.clone()],
        );
        let s = fit(if k == Some(0) { &bare } else { &p }, &r, &[]).unwrap();
        assert_eq!(s.status, "invalid_setup");
        assert_eq!((s.residual_evaluations, s.jacobian_evaluations), (0, 0));
        assert!(
            s.message.starts_with("observation 1:") && s.message.contains(reason),
            "{}",
            s.message
        );
    }
}
#[test]
fn boundary_refusals() {
    for (n, q, why) in [(2, 1e26, "IllConditioned"), (128, 1e27, "Singular")] {
        let mut d = document(&NEUTRAL[1..2]);
        d.association_choice = "general-site".into();
        d.site_component = vec![0; n];
        d.site_multiplicity = vec![1; n];
        edge(&mut d, 0, 0, 300. * 2_f64.ln(), 0.1);
        let mut p = build_parameters(&d).unwrap();
        let diameter = 3.5206 * (1. - 0.12 * (-3_f64 * 191.42 / 300.).exp());
        let eta = std::f64::consts::PI / 6.
            * 1000.
            * NUMBER_DENSITY_PER_ANGSTROM3
            * 1.6069
            * diameter.powi(3);
        let delta = 0.1 * 3.5206_f64.powi(3) * (1. - 0.5 * eta) / (1. - eta).powi(3);
        p.association_energy_over_k[0] = 0.5;
        let self_site = request(
            vec![coordinate(F::AssociationEnergyOverK, &[0], 0.5, 1., 0., 1.)],
            vec![],
        );
        assert_eq!(
            self_site
                .coordinates
                .start(&parameter_values(&p), &Default::default())
                .unwrap(),
            [0.]
        );
        let regular = model(&p);
        let pr = regular
            .state(300., 1000., &[1.], true, Default::default())
            .unwrap()
            .pressure;
        let b = problem(&p, 300., Intensive::Fixed(pr), &[1.], Some(Vapor));
        let z = center(&regular, &b);
        let v = z.state().unwrap().phases[0].volume;
        p.association_energy_over_k[0] =
            300. * (q / (1000. * NUMBER_DENSITY_PER_ANGSTROM3 * delta)).ln_1p();
        let m = HelmholtzModel::new(p.clone(), vec![active(Family::DispersionEnergyOverK, &[0])])
            .unwrap();
        let x = m.evaluate(300., v, &[1.], Value).unwrap().site_fractions[0];
        agree(x, 2. / (1. + (1. + 4. * q).sqrt()), 0., 2e-12);
        let err = m.evaluate(300., v, &[1.], Hessian).unwrap_err();
        assert!(format!("{err:?}").contains(why), "{err:?}");
        let r = site(&b, 0, 0);
        let y = project(&regular, &r);
        let g = differentiate_with(&m, &r, &y, &Default::default());
        assert!(g.status == Status::ActionUnavailable && g.value.is_empty());
        if n == 2 {
            p.association_energy_over_k[0] = 3e5;
            let err = model(&p).evaluate(300., v, &[1.], Value).unwrap_err();
            assert!(format!("{err:?}").contains("Nonfinite"), "{err:?}");
        }
    }
}
#[test]
fn fit_failure_records() {
    let mut d = associating_document();
    d.entries
        .retain(|a| !(a.field == "association_energy_over_k" && a.index == [0, 1]));
    linear(
        &mut d,
        "association_energy_over_k",
        [0, 0, 1],
        0.,
        2383.4744,
        330.,
    );
    let p = build_parameters(&d).unwrap();
    let mut r = request(
        vec![coordinate(
            F::TemperatureLawCoefficient,
            &[1],
            0.,
            1000.,
            -1e6,
            0.,
        )],
        vec![],
    );
    r.controls.maximum_iterations = 3;
    r.controls
        .solver_options
        .set(SolverOption::Association, 2e-16)
        .unwrap();
    let m = HelmholtzModel::with_options(
        p.clone(),
        vec![active(Family::TemperatureLawCoefficient, &[1])],
        None,
        r.controls.solver_options.clone(),
    )
    .unwrap();
    let mut first = solved(K::EquilibriumPressure, bubble(&p, 330.));
    let reference = predict(&m, &first);
    agree(reference.value.unwrap(), 6_023.383_932_613_75, 0., 1e-10);
    assert_eq!(
        reference.first_numerical_failure.as_ref().unwrap().stop,
        Stop::ConvergedToFloor
    );
    first.observed = reference.value.unwrap();
    let state = m
        .state(330., 2918., &[0.5, 0.5], true, Default::default())
        .unwrap();
    let f = state.first_numerical_failure.unwrap();
    assert_eq!((f.stop, f.iterations), (Stop::ConvergedToFloor, 50));
    for (x, retry) in [(0.25, false), (0.2, true)] {
        let b = change(first.problem.as_ref().unwrap(), |a| {
            a.feed.values = vec![x, 1. - x];
            if retry {
                a.specification.pressure = Intensive::Free(Some(1e4));
            }
        });
        let y = predict(&m, &solved(K::EquilibriumPressure, b.clone()));
        assert!(y.value.is_some() && y.solved.as_ref().unwrap().residual_norm() <= 1e-10);
        if retry {
            // The Rust cold retry recovers the 10 kPa start. Limit this
            // replay to the refused Newton step to check both exit paths.
            let limited = change(&b, |a| a.limits.attempts = Some(1));
            let refused = predict(&m, &solved(K::EquilibriumPressure, limited));
            assert!(refused.value.is_none());
            for result in [y, refused] {
                let first = result.first_numerical_failure.unwrap();
                assert_eq!((first.stop, first.iterations), (Stop::ConvergedToFloor, 50));
                let criterion = first.criterion.unwrap();
                assert_eq!(
                    (criterion.name, criterion.value),
                    ("ASSOCIATION_RESIDUAL", 2e-16)
                );
            }
        }
    }
    let cell = problem(&p, 329., Intensive::Fixed(9900.), &[0.5, 0.5], Some(Liquid));
    let bad = bubble(&p, 700.);
    let z = solve(&m, &bad);
    assert!(!z.success() && z.state().is_none());
    let pressure = predict(&m, &solved(K::EquilibriumPressure, bad.clone()));
    assert!(
        pressure.value.is_none()
            && pressure
                .first_numerical_failure
                .as_ref()
                .unwrap()
                .criterion
                .is_some()
    );
    let stability = Observation {
        kind: K::Stability,
        problem: Some(cell.clone()),
        pressure_reference: Some(bad.clone()),
        ..Default::default()
    };
    let mut check = r.clone();
    check.observations = vec![stability];
    check.weights = vec![1.];
    let s = fit(&p, &check, &[]).unwrap();
    assert_eq!(s.failures.len(), 1);
    let f = &s.failures[0];
    assert_eq!(
        (f.observation, f.status),
        (0, Status::CentralSolveUnavailable)
    );
    assert_eq!(
        f.message,
        format!("pressure reference: {}", pressure.message)
    );
    assert_eq!(
        format!("{:?}", f.first_numerical_failure),
        format!("{:?}", pressure.first_numerical_failure)
    );
    assert_eq!(
        format!("{:?}", s.first_numerical_failure),
        format!("{:?}", pressure.first_numerical_failure)
    );
    let mut large = p.clone();
    std::sync::Arc::make_mut(&mut large.fixed).molar_mass_kg_per_mol[0] = 1e308;
    let mass_record = |a: &mut epcsaft_eq::declared::DeclaredInputs| {
        a.species[0].molar_mass_kg_per_mol = Some(1e308)
    };
    let mass = Observation {
        mass_basis: true,
        ..solved(K::PhaseDensity, change(&cell, mass_record))
    };
    let large_model = HelmholtzModel::with_options(
        large.clone(),
        m.active_parameters().to_vec(),
        None,
        r.controls.solver_options.clone(),
    )
    .unwrap();
    let y = predict(&large_model, &mass);
    assert!(y.solved.as_ref().unwrap().success() && y.value.is_none() && y.residual.is_none());
    for workers in [1, 2] {
        let mut check = r.clone();
        check.controls.workers = workers;
        let mut changed = first.clone();
        changed.problem = Some(change(first.problem.as_ref().unwrap(), mass_record));
        check.observations = vec![changed, mass.clone()];
        check.weights = vec![1., 1.];
        let s = fit(&large, &check, &[]).unwrap();
        let f = &s.failures[0];
        assert_eq!(
            (f.observation, f.status, f.central_value),
            (1, Status::Nonfinite, None)
        );
        assert_eq!(f.message, "the predicted value is not finite");
        assert!(f.jacobian && s.residuals.is_empty() && s.optimizer_jacobian.is_empty());
    }
    for row in [solved(K::PhaseDensity, cell.clone()), site(&cell, 0, 0)] {
        let y = predict(&m, &row);
        let v = y.value.unwrap();
        assert!(y.solved.as_ref().unwrap().success() && y.convergence.is_some());
        let slope = action(&m, &row, &y)[0];
        assert!(slope.is_finite() && slope != 0.);
        let driver = Observation {
            problem: Some(bad.clone()),
            ..row.clone()
        };
        let refused = predict(&m, &driver);
        assert_eq!(refused.status, Status::TopologyEvent);
        assert!(refused.value.is_none());
        let cost = Observation {
            scale: 1e-160,
            form: ResidualForm::Difference,
            observed: 1.,
            ..row.clone()
        };
        let large = predict(&m, &cost).residual.unwrap();
        assert!(
            large.is_finite()
                && !(large * large).is_finite()
                && !(f64::MAX.sqrt() * large).is_finite()
        );
        let residual = Observation {
            scale: f64::MIN_POSITIVE / 16.,
            ..cost.clone()
        };
        let z = predict(&m, &residual);
        assert_eq!(z.value, Some(v));
        assert!(z.residual.is_none());
        let jac = Observation {
            observed: v,
            ..residual.clone()
        };
        assert_eq!(predict(&m, &jac).residual, Some(0.));
        let terminal = Observation {
            observed: if row.site.is_some() { 1e-250 } else { 1e250 },
            ..row.clone()
        };
        let z = predict(&shifted(&m, 0, -1e6), &terminal);
        assert!(z.value.is_none());
        assert_eq!(z.convergence.as_ref().unwrap().stop, Stop::Nonfinite);
        for (test, w, index, status, msg, trial) in [
            (
                driver,
                1.,
                1,
                Status::TopologyEvent,
                refused.message.as_str(),
                false,
            ),
            (
                residual,
                1.,
                1,
                Status::Nonfinite,
                "the residual is not finite",
                false,
            ),
            (
                cost.clone(),
                f64::MAX,
                1,
                Status::Nonfinite,
                "weighted residual not finite",
                false,
            ),
            (
                cost.clone(),
                1.,
                1,
                Status::Nonfinite,
                "accumulated weighted cost not finite",
                false,
            ),
            (
                cost,
                1.,
                0,
                Status::Nonfinite,
                "accumulated weighted cost not finite",
                false,
            ),
            (
                jac,
                1.,
                1,
                Status::Nonfinite,
                "optimizer Jacobian not finite",
                false,
            ),
            (terminal, 1., 1, z.status, z.message.as_str(), true),
        ] {
            for workers in [1, 2] {
                r.controls.workers = workers;
                r.observations = vec![first.clone(), first.clone()];
                r.observations[index] = test.clone();
                r.weights = vec![1., 1.];
                r.weights[index] = w;
                let out = fit(&p, &r, &[]).unwrap();
                let f = &out.failures[0];
                assert_eq!(
                    (f.observation, f.status, f.message.as_str()),
                    (index, status, msg)
                );
                assert_eq!(
                    f.central_value,
                    if status == Status::Nonfinite && !trial {
                        Some(v)
                    } else {
                        None
                    }
                );
                assert_eq!(f.jacobian, !trial);
                if trial {
                    assert_eq!(f.optimizer, [-1000.]);
                    assert_eq!(out.optimizer, [0.]);
                    assert_eq!(out.predictions[1], v);
                } else {
                    assert_eq!(out.status, "initial_evaluation_failed");
                    assert!(out.residuals.is_empty() && out.optimizer_jacobian.is_empty());
                }
                if index == 1 {
                    assert_eq!(
                        f.first_numerical_failure.as_ref().unwrap().stop,
                        Stop::ConvergedToFloor
                    );
                    assert_eq!(
                        out.first_numerical_failure.as_ref().unwrap().stop,
                        Stop::ConvergedToFloor
                    );
                }
            }
        }
    }
}
