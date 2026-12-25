//! S10 inverse problems at closed, independently solved inventories.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::{
    compile::*,
    declared::*,
    driver::{EquilibriumResult, solve_compiled},
    nlp::PounceBackend,
    open::*,
    sensitivity::{
        SolvedStateActionDirection as D, SolvedStateObservable as O,
        SolvedStateObservableKind as K, solved_state_actions,
    },
    solved_state_difference,
    stability::*,
};
use epcsaft_props::{ActiveParameter, HelmholtzModel, ParameterFamily};
#[path = "common/gibbs.rs"]
#[allow(dead_code)]
mod gibbs;
use gibbs::*;
fn close(a: f64, b: f64) {
    assert!(
        a.is_finite()
            && b.is_finite()
            && (a - b).abs() <= 1e-12_f64.max(1e-10 * a.abs().max(b.abs())),
        "{a} != {b}"
    );
}
fn redox(target: RedoxTarget, sign: f64, k: f64) -> OpenCondition {
    let standard = RedoxStandard {
        standard_state_id: "test-molal".into(),
        solvent: 0,
        reference: ReactionReference {
            reference_pressure_pa: None,
            source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
        },
        electrode_reference: "SHE".into(),
    };
    OpenCondition::Redox {
        standard: standard.clone(),
        target,
        reaction: Box::new(HalfReaction {
            stoichiometry: vec![0., -sign, 0., sign],
            nu_e: -sign,
            law: ReactionLaw::EquilibriumConstant(k),
            standard,
        }),
    }
}
fn set_target(condition: &mut OpenCondition, v: f64) {
    use OpenCondition::*;
    match condition {
        Fugacity { target_pa, .. } | PartialPressure { target_pa, .. } => *target_pa = v,
        WaterActivity { target, .. }
        | PH { target, .. }
        | LoadingRatio { target, .. }
        | Redox {
            target: RedoxTarget::EhV(target) | RedoxTarget::Pe(target),
            ..
        } => *target = v,
    }
}
fn dose(condition: OpenCondition, direction: Vec<f64>) -> Titrant {
    Titrant {
        name: "dose".into(),
        direction,
        lower: 0.,
        upper: 0.2,
        seed: 0.03,
        phase: 0,
        condition,
    }
}
fn open(
    m: &HelmholtzModel,
    top: DeclaredTopology,
    a: DeclaredInputs,
    t: Vec<Titrant>,
) -> CompiledSystem {
    compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::with_titrants(top, a, t).unwrap(),
    )
    .unwrap()
}
fn solve(c: &CompiledSystem) -> EquilibriumResult {
    let r = solve_compiled(c).unwrap();
    assert!(
        r.success,
        "failure {:?}, residual {} {:?}, point {:?}, {:?}",
        r.failure.as_ref().map(|e| match e {
            DeclaredError::NumericalStop(s) => format!("{:?}", s.status),
            _ => format!("{e:?}"),
        }),
        r.residual_norm,
        r.raw_residuals,
        r.coordinates(),
        r.response_failure
    );
    r
}
fn extent(i: usize) -> O {
    O {
        phase: i,
        ..O::new(K::TitrantAmount)
    }
}
fn action(r: &EquilibriumResult, i: usize, ds: &[D]) -> f64 {
    let b = solved_state_actions(&r.action_state(), &[extent(i)], ds).unwrap();
    b.results[0]
        .action
        .unwrap_or_else(|| panic!("{:?}", b.results))
}
fn diff(r: &EquilibriumResult, d: &D) {
    for h in [1e-5, 5e-6] {
        let outputs = (0..r.conditions.len()).map(extent).collect::<Vec<_>>();
        for check in solved_state_difference(r, &outputs, d, h, 1e-6, 10.).unwrap() {
            assert_eq!(check.status, "passed", "{check:?} {d:?}");
        }
    }
}
fn target(v: Vec<f64>) -> D {
    D {
        condition_targets: v,
        ..Default::default()
    }
}
fn inverse(
    m: &HelmholtzModel,
    top: DeclaredTopology,
    a: DeclaredInputs,
    mut t: Vec<Titrant>,
    xi: &[f64],
) -> EquilibriumResult {
    let mut at = a.clone();
    at.feed.values = affine_feed(&a.feed.values, &t, xi).unwrap();
    let closed = solve(&compile(m, top.clone(), at));
    let actual = t
        .iter()
        .map(|k| closed.condition(k.phase, &k.condition).unwrap().actual)
        .collect::<Vec<_>>();
    for (k, &v) in t.iter_mut().zip(&actual) {
        set_target(&mut k.condition, v);
    }
    let c = open(m, top.clone(), a.clone(), t.clone());
    let response = closed.condition_response(&c, xi).unwrap();
    // Compare the Schur response to differences of independently solved
    // closed states along each neutral direction, with no target equations.
    for (j, dose) in t.iter().enumerate() {
        let h = 1e-5 * (dose.upper - dose.lower);
        let displaced = |step| {
            let mut x = xi.to_vec();
            x[j] += step;
            let mut inputs = a.clone();
            inputs.feed.values = affine_feed(&a.feed.values, &t, &x).unwrap();
            let r = solve(&compile(m, top.clone(), inputs));
            assert_eq!(r.active_solids, closed.active_solids);
            t.iter()
                .map(|k| r.condition(k.phase, &k.condition).unwrap().actual)
                .collect::<Vec<_>>()
        };
        let (up, down) = (displaced(h), displaced(-h));
        for (i, (&p, &m)) in up.iter().zip(&down).enumerate() {
            let check = epcsaft_core::convergence::difference_check(
                dose.name.clone(),
                response.matrix[(i, j)],
                p,
                m,
                f64::EPSILON * p.abs(),
                f64::EPSILON * m.abs(),
                h,
                1e-6,
                10.,
            )
            .unwrap();
            assert_eq!(check.status, "passed", "{check:?}");
        }
    }
    let r = solve(&c);
    assert_eq!(r.active_solids, closed.active_solids);
    let state = r.state.as_ref().unwrap();
    let reference = closed.state.as_ref().unwrap();
    for (&x, &y) in state.feed.iter().zip(&reference.feed) {
        close(x, y)
    }
    for (x, y) in state.phases.iter().zip(&reference.phases) {
        close(x.amount, y.amount);
        close(x.volume, y.volume);
        for (&u, &v) in x.composition.iter().zip(&y.composition) {
            close(u, v)
        }
    }
    let k = xi.len();
    assert_eq!(response.rank, k);
    assert_eq!(r.conditions.len(), k);
    for (i, (_, v)) in r.titrant_amounts().enumerate() {
        close(v, xi[i]);
        close(r.conditions[i].actual, actual[i]);
        close(r.conditions[i].residual, 0.);
        for j in 0..k {
            let mut product = 0.;
            for l in 0..k {
                let mut unit = vec![0.; k];
                unit[l] = 1.;
                product += action(&r, i, &[target(unit)]) * response.matrix[(l, j)];
            }
            close(product, f64::from(i == j));
        }
    }
    r
}
fn ph(target: f64) -> OpenCondition {
    OpenCondition::PH {
        solvent: 0,
        hydrogen: 1,
        target,
    }
}
fn loading(v: f64) -> OpenCondition {
    OpenCondition::LoadingRatio {
        numerator: vec![0., 1., 0., 0.],
        denominator: vec![1., 0., 0., 0.],
        target: v,
    }
}
#[test]
fn closed_to_open() {
    use OpenCondition::*;
    let m = model(&[0, 1, -1, 0]);
    let m = HelmholtzModel::new(
        m.parameters().clone(),
        vec![ActiveParameter {
            family: ParameterFamily::Kij,
            // Water–H+ affects the infinite-dilution pH reference.
            indices: vec![1, 4],
        }],
    )
    .unwrap()
    .with_active_values(&[0.03])
    .unwrap();
    let a = inputs(&m, vec![1., 0.02, 0.02, 0.1]);
    let mut pe = None;
    for condition in [
        Fugacity {
            species: 1,
            target_pa: 1e5,
        },
        WaterActivity {
            solvent: 0,
            target: 1.,
        },
        ph(5.),
        redox(RedoxTarget::Pe(1.), 1., 10.),
        redox(RedoxTarget::EhV(0.1), 1., 10.),
        loading(0.1),
    ] {
        let r = inverse(
            &m,
            one(4),
            a.clone(),
            vec![dose(condition.clone(), vec![0., 1., 1., 0.])],
            &[0.04],
        );
        // Scale the target direction to one known interior dose.
        let dc = target(vec![0.04 * r.response.as_ref().unwrap().matrix[(0, 0)]]);
        diff(&r, &dc);
        if matches!(condition, PH { .. }) {
            let theta = D {
                active_parameters: vec![0.1],
                ..Default::default()
            };
            for d in [
                D {
                    temperature_k: 10.,
                    ..Default::default()
                },
                D {
                    pressure_pa: 5e7,
                    ..Default::default()
                },
                D {
                    feed_amounts_mol: vec![0., 0.01, 0.01, 0.],
                    ..Default::default()
                },
                theta.clone(),
            ] {
                diff(&r, &d);
            }
            let mixed = action(&r, 0, &[theta.clone(), dc.clone()]);
            close(mixed, action(&r, 0, &[dc.clone(), theta]));
            let first = |h| {
                let varied = m.with_active_values(&[0.03 + h * 0.1]).unwrap();
                let neighbor = solve(&open(
                    &varied,
                    one(4),
                    a.clone(),
                    r.compiled.topology().titrants().to_vec(),
                ));
                action(&neighbor, 0, std::slice::from_ref(&dc))
            };
            for h in [1e-5, 5e-6] {
                let (p, m) = (first(h), first(-h));
                let check = epcsaft_core::convergence::difference_check(
                    "parameter-target".into(),
                    mixed,
                    p,
                    m,
                    f64::EPSILON * p.abs(),
                    f64::EPSILON * m.abs(),
                    h,
                    1e-6,
                    10.,
                )
                .unwrap();
                assert_eq!(check.status, "passed", "{check:?}");
            }
        }
        if matches!(
            condition,
            Redox {
                target: RedoxTarget::Pe(_),
                ..
            }
        ) {
            pe = Some(r);
        }
    }
    let pe = pe.unwrap();
    let v = pe.conditions[0].actual;
    let rev = redox(RedoxTarget::Pe(v), -1., 0.1);
    let r = solve(&open(&m, one(4), a, vec![dose(rev, vec![0., 1., 1., 0.])]));
    close(r.titrant_amounts().next().unwrap().1, 0.04);
    close(
        pe.condition(0, &redox(RedoxTarget::Pe(v), -1., 10.))
            .unwrap()
            .actual
            - v,
        -2.,
    );
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 0.2]);
    a.specification.pressure = Intensive::Fixed(1e5);
    let top = DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap();
    let r = inverse(
        &m,
        top,
        a,
        vec![dose(
            PartialPressure {
                species: 1,
                target_pa: 1e4,
            },
            vec![0., 1.],
        )],
        &[0.04],
    );
    diff(&r, &target(vec![1e4]));
}
#[test]
fn box_and_rank() {
    let m = model(&[0, 1, -1, 0]);
    let a = inputs(&m, vec![1., 0., 0., 0.1]);
    let mut k = dose(loading(0.1), vec![0., 1., 1., 0.]);
    k.seed = 0.;
    let r = solve(&open(&m, one(4), a.clone(), vec![k.clone()]));
    close(r.titrant_amounts().next().unwrap().1, 0.1);
    assert!(epcsaft_eq::boundary::boundary_start(&r.compiled).is_err());
    let mut w = DriverLimits::new(&Default::default());
    assert!(
        discover_from(
            &mut PounceBackend,
            &r.compiled,
            Some(&r),
            &Default::default(),
            &mut w
        )
        .is_err()
    );
    let mut trial = phase(Liquid, Free, &[0, 1, 2, 3]);
    trial.composition_guess = vec![0.7, 0.1, 0.1, 0.1];
    let options = StabilityOptions {
        mode: StabilitySearchMode::Supplied,
        trials: Some(vec![trial]),
        ..Default::default()
    };
    let s = stability_test(&mut PounceBackend, &r.compiled, &r, &options, &mut w).unwrap();
    assert!(s.completed);
    let closed = r.closed_inventory().unwrap();
    close(closed.compiled.n_feed()[1], 0.1);
    let explicit = solve(&compile(&m, one(4), inputs(&m, vec![1., 0.1, 0.1, 0.1])));
    let other = stability_test(
        &mut PounceBackend,
        &explicit.compiled,
        &explicit,
        &options,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(other.trials.len(), s.trials.len());
    assert_eq!(other.trials[0].disposition, s.trials[0].disposition);
    for (&u, &v) in other.plane_over_rt.iter().zip(&s.plane_over_rt) {
        close(u, v);
    }
    k.condition = loading(0.2);
    let r = solve(&open(&m, one(4), a.clone(), vec![k.clone()]));
    close(r.titrant_amounts().next().unwrap().1, 0.2);
    assert_eq!(
        r.active_titrant_bounds().collect::<Vec<_>>(),
        [("dose", 0.2)]
    );
    assert!(
        solved_state_actions(&r.action_state(), &[extent(0)], &[target(vec![1.])])
            .unwrap()
            .results[0]
            .action
            .is_none()
    );
    k.condition = loading(0.3);
    let r = solve_compiled(&open(&m, one(4), a.clone(), vec![k.clone()])).unwrap();
    assert!(!r.success && r.residual_norm > 1e-10);
    // With one mole of solvent and no reaction, loading equals dose.
    // Even the upper corner misses the requested ratio by 0.1.
    close(k.condition.target() - k.upper, 0.1);
    assert_eq!(r.row_scales().unwrap().len(), r.raw_residuals.len());
    // A proportional addition leaves every intensive quantity unchanged.
    let feed = vec![1., 0.1, 0.1, 0.1];
    let inert = dose(loading(0.1), feed.clone());
    let result = solve_compiled(&open(&m, one(4), inputs(&m, feed), vec![inert])).unwrap();
    assert!(
        !result.success && result.requested_tolerance_met,
        "{:?} {:?}",
        result.response_failure,
        result.raw_residuals
    );
    assert_eq!(result.response.as_ref().unwrap().rank, 0);
    assert_eq!(
        solved_state_actions(&result.action_state(), &[extent(0)], &[target(vec![1.])])
            .unwrap()
            .results[0]
            .status,
        SolvedStateActionStatus::RankDeficient
    );
    k.condition = loading(0.1);
    let mut second = dose(loading(0.1), vec![0., 0., 0., 1.]);
    second.name = "inert".into();
    let r = solve_compiled(&open(&m, one(4), a, vec![k, second])).unwrap();
    assert!(!r.success);
    assert_eq!(
        r.response_failure,
        Some(SolvedStateActionStatus::RankDeficient),
        "{:?} {:?}",
        r.residual_norm,
        r.raw_residuals
    );
}
fn reference(ratios: Vec<f64>) -> NeutralReference {
    NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: ratios,
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    }
}
fn law(name: &str, nu: &[f64], k: f64, p: f64) -> ReactionSpec {
    ReactionSpec {
        name: name.into(),
        reference: Some(ReactionReference {
            reference_pressure_pa: Some(p),
            source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
        }),
        ..reaction(nu, k)
    }
}
#[test]
fn buffer_capacity() {
    use epcsaft_eq::activities::reaction_activities;
    let m = model(&[0, 1, -1, 1, 0]);
    let (c, ka) = (0.01, 1e-5);
    // Species are solvent, H+, A-, inert cation and HA.
    let mut a = inputs(&m, vec![1. / 0.018, 0., 0., 0., c]);
    a.source_reference = Some(reference(vec![0., 1., 2., 1., 1.]));
    a.reactions.push(law("HA", &[0., 1., 1., 0., -1.], ka, 5e6));
    a.specification.temperature = Intensive::Fixed(298.15);
    let mut previous = 0.;
    for value in [4., 5., 6.] {
        let h = 10_f64.powf(-value);
        let ideal = c * ka / (ka + h) - h;
        let beta = std::f64::consts::LN_10 * (h + c * ka * h / (ka + h).powi(2));
        if value == 5. {
            close(ideal, c / 2. - ka)
        }
        let mut k = dose(ph(value), vec![0., 0., 1., 1., -1.]);
        k.upper = c;
        k.seed = c / 2.;
        let r = solve(&open(&m, one(5), a.clone(), vec![k]));
        let b = r.titrant_amounts().next().unwrap().1;
        let at = r.state.as_ref().unwrap();
        let f = &at.phases[0];
        let rows = reaction_activities(&r.compiled, &r.phase_snapshot(0).unwrap()).unwrap();
        let gamma =
            |i: usize| rows[0].species.activities[i].unwrap() / (f.amount * f.composition[i]);
        close(b, c * ka / (ka + h * gamma(2) / gamma(4)) - h / gamma(1));
        let closed = r.closed_inventory().unwrap();
        let capacity = action(&r, 0, &[target(vec![1.])]);
        close(
            capacity * closed.condition_response(&r.compiled, &[b]).unwrap().matrix[(0, 0)],
            1.,
        );
        assert!(b > previous && capacity > 0.);
        previous = b;
        println!(
            "pH {value} ideal B {ideal:.12} capacity {beta:.12} EOS B {b:.12} capacity {capacity:.12}"
        );
        diff(&r, &target(vec![1.]));
    }
}

#[path = "common/packet.rs"]
mod packet;

// #369 calcite family (Held strategy 2 and MEA v5 ion coefficients).
// Add molecular CO2 from that MEA packet. The common solvent permittivity,
// water-only association and missing unlike-pair zeros are manufactured
// test choices, not a fitted CO2/calcium parameter set.
fn try_carbonate_model() -> Option<HelmholtzModel> {
    use epcsaft_props::surface::{ParameterDocument, ParameterEntry, build_parameters};
    let mut d = ParameterDocument {
        component_ids: [
            "water", "Ca++", "HCO3-", "CO3--", "H3O+", "OH-", "CO2", "Na+",
        ]
        .map(String::from)
        .to_vec(),
        site_component: vec![0, 0],
        site_multiplicity: vec![1, 1],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "fully-dissociated-debye-huckel".into(),
        ionic_dispersion_choice: "exclude-same-sign-ion-pairs".into(),
        permittivity_choice: "solvent-only".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    let mut add = |field: &str, index: Vec<usize>, magnitude: f64, unit: &str| {
        d.entries.push(ParameterEntry {
            identity: format!("{field}/{index:?}"),
            field: field.into(),
            index,
            magnitude,
            unit: unit.into(),
        })
    };
    let held = packet::load(
        "held-2014-strategy2/2",
        2,
        ["water", "calcium-cation", "sodium-cation"],
    )?;
    let value = |field: &str, index: &[usize], unit: &str| {
        let e = held
            .entries
            .iter()
            .find(|e| e.field == field && e.index == index)
            .unwrap();
        assert_eq!(e.unit, unit);
        e.magnitude
    };
    let permittivity = value("relative_permittivity", &[0], "dimensionless");
    let z = [0, 2, -1, -2, 1, -1, 0, 1];
    for (i, &charge) in z.iter().enumerate() {
        // Water and the two Held cations occupy packet slots 0, 1 and 2.
        let slot = match i {
            0 | 1 => Some(i),
            7 => Some(2),
            _ => None,
        };
        let (segments, sigma, energy, water_k) = if let Some(k) = slot {
            assert_eq!(
                value("charge_number", &[k], "elementary-charge"),
                charge as f64
            );
            (
                value("segment_count", &[k], "dimensionless"),
                value("sigma_constant", &[k], "angstrom"),
                value("dispersion_energy_over_k", &[k], "kelvin"),
                if k == 0 {
                    0.
                } else {
                    value("k_ij", &[k, 0], "dimensionless")
                },
            )
        } else {
            // MEA species in order from bicarbonate through molecular CO2.
            [
                (1., 2.9296, 70., 0.5),
                (1., 2.4422, 249.26, -0.25),
                (1., 3.4654, 500., 0.25),
                (1., 2.0177, 650., -0.25),
                (2.0729, 2.7852, 173.44025, -0.02424240226792941),
            ][i - 2]
        };
        add("charge_number", vec![i], charge as f64, "elementary-charge");
        add("segment_count", vec![i], segments, "dimensionless");
        add("sigma_constant", vec![i], sigma, "angstrom");
        add("dispersion_energy_over_k", vec![i], energy, "kelvin");
        if charge == 0 {
            let mass = if i == 0 {
                value("molar_mass", &[0], "gram / mole") / 1000.
            } else {
                0.04401
            };
            add("molar_mass", vec![i], mass, "kilogram / mole");
            add(
                "relative_permittivity",
                vec![i],
                permittivity,
                "dimensionless",
            );
        } else {
            for field in ["packing_diameter", "debye_huckel_diameter"] {
                let diameter =
                    slot.map_or_else(|| 0.88 * sigma, |k| value(field, &[k], "angstrom"));
                add(field, vec![i], diameter, "angstrom");
            }
        }
        for (j, &q) in z[..i].iter().enumerate() {
            if charge * q <= 0 {
                add(
                    "k_ij",
                    vec![i, j],
                    if j == 0 { water_k } else { 0. },
                    "dimensionless",
                );
            }
        }
    }
    for e in &held.entries {
        if e.field.starts_with("sigma_term_") || e.field.starts_with("association_") {
            add(&e.field, e.index.clone(), e.magnitude, &e.unit);
        }
    }
    Some(HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap())
}
#[test]
fn carbonate_and_calcite() {
    let Some(m) = try_carbonate_model() else {
        return;
    };
    let (t, p) = (298.15_f64, 101325.);
    // pitzer.dat at 298.15 K, as in test_calcite.py. CO2 hydration is
    // li-bicarbonate R2 on the same common molal basis.
    let eq = |[a, b, c, d, e, f]: [f64; 6]| {
        10f64.powf(a + b * t + c / t + d * t.log10() + e / t.powi(2) + f * t.powi(2))
    };
    let kw = eq([
        293.29227,
        0.1360833,
        -10576.913,
        -123.73158,
        0.,
        -6.996455e-5,
    ]);
    let kh = kw * eq([107.8975, 0.03252849, -5151.79, -38.92561, 563713.9, 0.]);
    let ksp = eq([-237.04, -0.1077, 0., 102.25, 6.79e5, 0.]);
    let k1 = (24.109329984336796 - 12092.1 / t - 36.7816 * (t / 313.15).ln()).exp();
    for (feed, present) in [(1e-4, false), (1e-3, true)] {
        let mut a = inputs(&m, vec![1. / 0.01801528, feed, 0., feed, 0., 0., 0., 0.]);
        a.specification.temperature = Intensive::Fixed(t);
        a.specification.pressure = Intensive::Fixed(p);
        a.source_reference = Some(reference(vec![0., 1., 1., 1., 2., 2., 1., 1.]));
        a.reactions = vec![
            law("water", &[-2., 0., 0., 0., 1., 1., 0., 0.], kw, p),
            law("hydrolysis", &[-1., 0., 1., -1., 0., 1., 0., 0.], kh, p),
            law("hydration", &[-2., 0., 1., 0., 1., 0., -1., 0.], k1, p),
        ];
        a.solids.push(SolidSpec {
            cage: None,
            dissolution: law("calcite", &[0., 1., 0., 1., 0., 0., 0., 0.], ksp, p),
            amount: Free,
            molar_volume_m3_per_mol: 36.9e-6,
            pressure_min_pa: None,
            pressure_max_pa: None,
        });
        let base = Titrant {
            name: "NaOH".into(),
            direction: vec![0., 0., 0., 0., 0., 1., 0., 1.],
            lower: 0.,
            upper: 1e-4,
            seed: 3e-5,
            phase: 0,
            condition: OpenCondition::PH {
                solvent: 0,
                hydrogen: 4,
                target: 7.,
            },
        };
        let gas = Titrant {
            name: "CO2".into(),
            direction: vec![0., 0., 0., 0., 0., 0., 1., 0.],
            condition: OpenCondition::Fugacity {
                species: 6,
                target_pa: 1e4,
            },
            ..base.clone()
        };
        let r = inverse(&m, one(8), a, vec![base, gas], &[2e-5, 4e-5]);
        assert_eq!(r.active_solids, [present]);
        let state = r.state.as_ref().unwrap();
        let fluid = &state.phases[0];
        let solid = state.point[r.compiled.solids()[0].column.unwrap()];
        let n = |i: usize| fluid.amount * fluid.composition[i];
        close(n(1) + solid, feed);
        close(n(2) + n(3) + n(6) + solid, feed + 4e-5);
        close(n(7), 2e-5);
        close(2. * n(1) + n(4) + n(7), n(2) + 2. * n(3) + n(5));
        let f = r.conditions[1].actual;
        println!(
            "calcite {present} pH {} CO2 {f} Pa doses {:?}",
            r.conditions[0].actual,
            r.titrant_amounts().collect::<Vec<_>>()
        );
        for d in [target(vec![1., 0.]), target(vec![0., f])] {
            diff(&r, &d);
        }
    }
}

#[test]
fn no_lossy_conversion_to_a_path_or_a_flash() {
    let m = model(&[0, 1, -1, 0]);
    let a = inputs(&m, vec![1., 0.01, 0.01, 0.1]);
    let k = dose(loading(0.1), vec![0., 1., 1., 0.]);
    for (temperature, pressure, targets) in [
        (Intensive::Free(Some(280.)), Intensive::Fixed(5e6), vec![]),
        (Intensive::Fixed(280.), Intensive::Free(Some(5e6)), vec![]),
        (
            Intensive::Free(Some(280.)),
            Intensive::Fixed(5e6),
            vec![(TargetKind::Enthalpy, TargetValue::Extensive(0.))],
        ),
    ] {
        let mut other = a.clone();
        other.specification = Specification {
            temperature,
            pressure,
            targets,
        };
        assert!(DeclaredProblem::with_titrants(one(4), other, vec![k.clone()]).is_err());
    }
    assert!(
        DeclaredProblem::with_titrants(vle(4, AmountKind::Pinned(0.)), a.clone(), vec![k.clone()])
            .is_err()
    );
    let c = open(&m, one(4), a, vec![k]);
    let options = epcsaft_eq::characteristic::ContinuationOptions {
        initial_step: 0.1,
        minimum_step: 1e-5,
        max_steps: 10,
        ..Default::default()
    };
    assert!(
        epcsaft_eq::continuation::continue_equilibrium(
            &mut PounceBackend,
            &c,
            &c,
            &[],
            options,
            &mut DriverLimits::default()
        )
        .is_err()
    );
}
