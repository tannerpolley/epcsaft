//! Result-level checks for the pure solid cells. No fluid thermochemistry.
use AmountKind::{Free, Saturated};
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_eq::{
    characteristic::ContinuationStop,
    compile::*,
    continuation::*,
    declared::*,
    driver::*,
    layout::{Coordinate::*, RowKind},
    nlp::PounceBackend,
    pure_saturation::pure_saturation_pressure,
    pure_solid_loci::*,
    rows::*,
    sensitivity::{
        QualifiedState, classified_solid_actions, solved_state_actions, solved_state_difference,
    },
};
use epcsaft_props::{
    HelmholtzModel,
    PropertyObservable::ResidualEnthalpy,
    density::DensityBranch,
    reference::MixingStatus,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
#[allow(dead_code)]
#[path = "common/diagrams.rs"]
mod diagrams;
#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;
use SolvedStateActionDirection as D;
use SolvedStateActionStatus as Status;
use SolvedStateObservable as O;
use SolvedStateObservableKind as Kind;
use gibbs::{compile, inputs, model, one};
#[path = "common/thermal.rs"]
mod thermal;

// test_solid_liquid_equilibrium.py and its retained binary reference row.
// Nonzero heat capacity difference is manufactured to exercise its sign.
const DATA: FusionData = FusionData {
    t_m: 342.098,
    p_m: 101325.,
    delta_h_m: 18576.,
    delta_cp: 40.,
    molar_volume: 1.3e-4,
    temperature_range: [250., 600.],
};
const COMPONENT: [f64; 4] = [3.8877, 3.8151, 327.42, 154.211];
fn fluid(components: &[[f64; 4]]) -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: (0..components.len()).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    for (i, &[m, sigma, epsilon, mass]) in components.iter().enumerate() {
        for (field, magnitude, unit) in [
            ("charge_number", 0., "elementary-charge"),
            ("segment_count", m, "dimensionless"),
            ("sigma_constant", sigma, "angstrom"),
            ("dispersion_energy_over_k", epsilon, "kelvin"),
            ("molar_mass", mass, "gram / mole"),
        ] {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            });
        }
    }
    if components.len() == 2 {
        d.entries.push(ParameterEntry {
            field: "k_ij".into(),
            index: vec![1, 0],
            identity: "k10".into(),
            magnitude: 0.,
            unit: "dimensionless".into(),
        });
    }
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
fn solid(d: FusionData) -> SolidSpec {
    SolidSpec {
        cage: None,
        dissolution: ReactionSpec {
            name: "s".into(),
            stoichiometry: vec![1.],
            law: ReactionLaw::Correlation(fusion_log_k_law(&d).unwrap()),
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(d.p_m),
                source_basis: ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
            }),
        },
        amount: Free,
        molar_volume_m3_per_mol: d.molar_volume,
        pressure_min_pa: None,
        pressure_max_pa: None,
    }
}
fn arc(axis: epcsaft_eq::layout::Coordinate, target: f64) -> ArclengthRequest {
    let mut o = diagrams::opts(axis, target).arc;
    o.pressure = [1e-6, 1e8];
    o.temperature = [50., 650.];
    o
}
fn check_path(out: &PureSolidPath) {
    assert!(
        matches!(out.end, LocusEnd::Stop(ContinuationStop::ReachedTarget)),
        "{:?} {:?} {:?} {:?}",
        out.end,
        out.path.failure,
        out.path.arc.exhausted,
        out.path.path_values
    );
    assert_eq!(out.points.len(), out.path.states.len());
}
#[test]
fn fusion_identity_and_admission() {
    let law = fusion_log_k_law(&DATA).unwrap();
    let [a, b, c, d, e, f] = law.coefficients;
    let tm = law.reference_temperature;
    assert_eq!(tm, DATA.t_m);
    assert!((a + b / tm + d * tm + e / tm.powi(2) + f * tm * tm).abs() < 1e-14);
    for t in [280., 350.] {
        let h = R * (-b + c * t + d * t * t - 2. * e / t + 2. * f * t * t * t);
        assert!((h / (DATA.delta_h_m + DATA.delta_cp * (t - tm)) - 1.).abs() < 1e-14);
    }
    for d in [
        FusionData { t_m: 0., ..DATA },
        FusionData {
            p_m: f64::INFINITY,
            ..DATA
        },
        FusionData {
            delta_h_m: 0.,
            ..DATA
        },
        FusionData {
            molar_volume: -1.,
            ..DATA
        },
        FusionData {
            delta_cp: f64::NAN,
            ..DATA
        },
        FusionData {
            temperature_range: [350., 360.],
            ..DATA
        },
        FusionData {
            delta_cp: 300.,
            ..DATA
        },
        FusionData {
            delta_cp: -100.,
            ..DATA
        },
    ] {
        assert!(fusion_log_k_law(&d).is_err());
    }
    let mut s = solid(DATA);
    let m = fluid(&[COMPONENT]);
    let mut w = DriverLimits::default();
    let mut phase = gibbs::phase(Liquid, Free, &[0]);
    phase.amount = Saturated;
    assert!(DeclaredTopology::new(phase, vec![]).is_err());
    assert!(triple_point(&mut PounceBackend, &gibbs::model(&[0, 0]), &s, None, &mut w).is_err());
    let thermal = thermal::thermal();
    let record = LocusSolid {
        spec: &s,
        calorics: &thermal.thermochemistry().unwrap().component_intervals[0],
    };
    assert!(triple_point(&mut PounceBackend, &m, record, None, &mut w).is_err());
    s.dissolution.law = ReactionLaw::EquilibriumConstant(1.);
    assert!(triple_point(&mut PounceBackend, &m, &s, None, &mut w).is_err());
    assert_eq!(w.consumed.attempts, 0);
}

// Richardson ladder from path_events::solid_boundary_temperature_pressure_ladders.
// Shift T off solution so second derivatives cannot rely on zero affinity.
fn derivatives(r: &EquilibriumResult) {
    let c = &r.compiled;
    let mut y = r.coordinates().to_vec();
    let n = y.len();
    let jt = c.layout().column(Temperature).unwrap();
    y[jt] += 0.5;
    let row = c.layout().row_index(RowKind::SolidAffinity, 0).unwrap();
    let checks = c.jacobian_difference(&y, 1e-5, 1e-8, 10.).unwrap();
    let mut worst = 0_f64;
    for check in checks {
        let error = (check.exact - check.difference).abs() / check.exact.abs().max(1.);
        assert!(error <= 1e-8, "{check:?}");
        worst = worst.max(error);
    }
    let at = prepare_point(c, &y, Default::default()).unwrap();
    let mut lambda = vec![0.; n];
    lambda[row] = 1.;
    let h = constraint_hessian_at(c, &at, &lambda).unwrap();
    let mut worst_h = 0_f64;
    for j in [Some(jt), c.layout().column(Pressure)]
        .into_iter()
        .flatten()
    {
        let diff = |d: f64| {
            let sample = |delta: f64| {
                let mut z = y.clone();
                z[j] += delta;
                let p = prepare_point(c, &z, Default::default()).unwrap();
                jacobian_at(c, &p, false).unwrap()[row * n..(row + 1) * n].to_vec()
            };
            sample(d)
                .iter()
                .zip(sample(-d))
                .map(|(a, b)| (a - b) / (2. * d))
                .collect::<Vec<_>>()
        };
        let step = 0.0003 * y[j];
        for (k, (a, b)) in diff(step).into_iter().zip(diff(step / 2.)).enumerate() {
            let fd = (4. * b - a) / 3.;
            let exact = h[k * n + j];
            let error = (fd - exact).abs() / fd.abs().max(1.);
            assert!(error <= 1e-8, "{k} {j} {fd} {exact}");
            worst_h = worst_h.max(error);
        }
        if j != jt {
            assert!(
                (h[jt * n + j] * R * y[jt].powi(2) / c.inputs().solids[0].molar_volume_m3_per_mol
                    + 1.)
                    .abs()
                    < 1e-12
            );
        }
    }
    eprintln!("width {n} Jacobian {worst:e} Hessian {worst_h:e}");
}

fn clapeyron(m: &HelmholtzModel, at: &PhasePoint) -> f64 {
    let (t, pressure) = (at.temperature, at.pressure);
    let v = at.phases[0].volume / at.phases[0].composition[0];
    let fluid = m.state(t, 1. / v, &[1.], true, Default::default()).unwrap();
    let liquid = m
        .close_reference(t, DATA.p_m, &[1.], DensityBranch::Liquid)
        .unwrap()
        .state
        .unwrap();
    let dh = fluid.caloric(ResidualEnthalpy).unwrap() - liquid.residual_enthalpy.unwrap()
        + DATA.delta_h_m
        + DATA.delta_cp * (t - DATA.t_m)
        - DATA.molar_volume * (pressure - DATA.p_m);
    dh / (t * (v - DATA.molar_volume))
}

fn slopes(m: &HelmholtzModel, out: &PureSolidPath) {
    check_path(out);
    let mut count = 0;
    let mut worst = 0_f64;
    for (i, p) in out.points.iter().enumerate().skip(1) {
        let r = &out.path.states[i];
        let at = r.state.as_ref().unwrap();
        let (t, pressure) = (at.temperature, at.pressure);
        let oracle = clapeyron(m, at);
        let q = &out.path.arc.tangents[i].direction;
        let tangent = q[r.compiled.layout().column(Pressure).unwrap()]
            / q[r.compiled.layout().column(Temperature).unwrap()];
        for actual in [tangent, p.transition.dp_dt] {
            let error = (actual / oracle - 1.).abs();
            assert!(error < 1e-8, "{t} {pressure} {actual} {oracle} {error}");
            worst = worst.max(error);
        }
        if (t - DATA.t_m).abs() > 0.1 {
            count += 1;
        }
    }
    assert!(count >= 2, "{:?}", out.path.path_values);
    eprintln!("off-reference {count} slope max {worst:e}");
    derivatives(out.path.states.last().unwrap());
}
#[test]
fn triple_and_both_branches() {
    let m = fluid(&[COMPONENT]);
    let s = solid(DATA);
    let w = &mut DriverLimits::default();
    let b = &mut PounceBackend;
    let tp = triple_point(b, &m, &s, None, w).unwrap();
    eprintln!(
        "tp T={} P={} {:?}",
        tp.temperature, tp.pressure, tp.closures
    );
    assert_eq!(tp.central.coordinates().len(), 8);
    derivatives(&tp.central);
    refused(&tp.central.action_state(), pressure());
    let sat = pure_saturation_pressure(b, &m, tp.temperature, w).unwrap();
    assert!((sat.pressure / tp.pressure - 1.).abs() < 1e-10);
    let mut out = PureSolidPath::default();
    for melt in [true, false] {
        if melt {
            melting_line(
                b,
                &m,
                &s,
                LocusStart::Triple(&tp),
                &arc(Pressure, 3e7),
                w,
                &mut out,
            )
            .unwrap();
        } else {
            sublimation_line(
                b,
                &m,
                &s,
                LocusStart::Triple(&tp),
                &arc(Temperature, 330.),
                w,
                &mut out,
            )
            .unwrap();
        }
        slopes(&m, &out);
        if melt {
            melting_actions(&m, out.path.states.last().unwrap());
        }
        let state = out.path.states[0].state.as_ref().unwrap();
        assert!(
            (state.temperature / tp.temperature - 1.).abs() < 1e-10
                && (state.pressure / tp.pressure - 1.).abs() < 1e-10
        );
        let transition = if melt { tp.melting } else { tp.sublimation };
        assert!((out.points[0].transition.delta_h / transition.delta_h - 1.).abs() < 1e-10);
        if melt {
            let at = out.path.states.last().unwrap().state.as_ref().unwrap();
            let other = m
                .state_at_pressure(
                    at.temperature,
                    at.pressure,
                    &[1.],
                    DensityBranch::Vapor,
                    None,
                    true,
                    false,
                    Default::default(),
                )
                .unwrap();
            assert_eq!(other.stable_root_count, Some(1));
            assert_eq!(out.points.last().unwrap().stability, Stability::Stable);
        }
    }
    melting_line(
        b,
        &m,
        &s,
        LocusStart::Guess {
            t: DATA.t_m,
            p: tp.pressure / 2.,
        },
        &arc(Pressure, DATA.p_m),
        w,
        &mut out,
    )
    .unwrap();
    check_path(&out);
    assert_eq!(out.points[0].stability, Stability::Metastable);
    let r = out.path.states.last().unwrap();
    let t = r.state.as_ref().unwrap().temperature;
    let err = r.compiled.inputs().policy.tolerances.row * R * t * t / DATA.delta_h_m;
    assert!((t - DATA.t_m).abs() <= err);
}

#[test]
fn mixture_solubility_inverts_fixed_tp() {
    let m = fluid(&[COMPONENT, [2.8149, 3.7169, 285.69, 92.141]]);
    let mut a = inputs(&m, vec![1., 1.]);
    a.specification.temperature = Intensive::Fixed(298.15);
    a.specification.pressure = Intensive::Fixed(DATA.p_m);
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(1),
        solute_molality_ratios: vec![1., 0.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![
            SpeciesReference::PureLiquid,
            SpeciesReference::InfiniteDilution,
        ],
    });
    let mut s = solid(FusionData {
        delta_cp: 0.,
        ..DATA
    });
    s.dissolution.stoichiometry.push(0.);
    a.solids.push(s);
    let equilibrium = solve_compiled(&compile(&m, one(2), a.clone())).unwrap();
    assert!(equilibrium.success, "{:?}", equilibrium.failure);
    let x = &equilibrium.state.unwrap().phases[0].composition;
    // Retained external SLE row, engine/tests/cases/solid-liquid-equilibrium.
    assert!((x[0] / 0.3692935260905098 - 1.).abs() < 1e-8);
    a.feed.values = x.clone();
    a.solids[0].amount = Saturated;
    assert!(
        matches!(DeclaredProblem::new(one(2),a.clone()),Err(DeclaredError::InvalidInput(e)) if e.contains("pinned phase s"))
    );
    a.specification.temperature = Intensive::Free(Some(300.));
    for i in 0..3 {
        let mut bad = a.clone();
        match i {
            0 => bad.solids[0].dissolution.stoichiometry[1] = 1.,
            1 => {
                bad.solids[0]
                    .dissolution
                    .reference
                    .as_mut()
                    .unwrap()
                    .source_basis = ReferenceSourceBasis::CommonMolalityInfiniteDilution
            }
            _ => {
                bad.source_reference.as_mut().unwrap().species_reference[0] =
                    SpeciesReference::InfiniteDilution
            }
        }
        assert!(DeclaredProblem::new(one(2), bad).is_err());
    }
    let c = compile(&m, one(2), a);
    let r = solve_compiled(&c).unwrap();
    assert!(r.success, "{:?}", r.failure);
    let t = r.state.as_ref().unwrap().temperature;
    eprintln!("x_sat={} T={t}", x[0]);
    assert!((t / 298.15 - 1.).abs() < 1e-10);
    derivatives(&r);
    mixture_actions(&m, &r);
    let n = c.layout().unknown_count() + 1;
    let mut section = Section {
        normal: vec![0.; n],
        origin: vec![0.; n],
    };
    section.normal[c.layout().primal_size()] = 1.;
    let path = c
        .path_cell(
            vec![AffineLever {
                direction: vec![1., -1.],
                bounds: [-0.1, 0.1],
                composition: false,
            }],
            &[],
            vec![],
            section,
        )
        .unwrap();
    let seed = path_start(&path, &c, r.coordinates()).unwrap();
    refused(&QualifiedState::new(&path, &seed.coordinates), pressure());
    let out = trace_arclength(
        &mut PounceBackend,
        &path,
        &seed,
        &arc(Lever(0), 0.01),
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(out.success(), "{:?} {:?}", out.stop, out.failure);
    let last = out.states.last().unwrap();
    assert!(last.state.as_ref().unwrap().temperature > t);
    derivatives(last);

    let i = out.states.len() - 1;
    let q = &out.arc.tangents[i];
    let layout = last.compiled.layout();
    let lever = layout.column(Lever(0)).unwrap();
    let xi = last.coordinates()[lever];
    let rate = q.direction[lever];
    let log = out
        .arc
        .log
        .iter()
        .find(|entry| {
            entry.operation == Operation::Tangent && entry.result == Some(Record::Accepted(i))
        })
        .unwrap();
    eprintln!(
        "xi={xi} rate={rate:e} uncertainty={:e} condition={:?} error={:e}",
        q.uncertainty[lever], log.condition, q.backward_error
    );
    assert!(rate.abs() > q.uncertainty[lever]);
    let slope = q.direction[layout.column(Temperature).unwrap()] / rate;

    let mut fixed = c.inputs().clone();
    fixed.feed.values[0] += xi;
    fixed.feed.values[1] -= xi;
    let direct = solve_compiled(&compile(&m, one(2), fixed.clone())).unwrap();
    assert!(direct.success, "{:?}", direct.failure);
    let traced = last.state.as_ref().unwrap();
    fixed.specification.temperature = Intensive::Fixed(traced.temperature);
    fixed.solids[0].amount = AmountKind::Pinned(0.);
    let pinned = solve_compiled(&compile(&m, one(2), fixed)).unwrap();
    assert!(pinned.success, "{:?}", pinned.failure);
    for result in [&direct, &pinned] {
        let at = result.state.as_ref().unwrap();
        let rho = at.phases[0].molar_density();
        eprintln!(
            "T={} rho={rho} traced T={} rho={}",
            at.temperature,
            traced.temperature,
            traced.phases[0].molar_density()
        );
        assert!((at.temperature / traced.temperature - 1.).abs() <= 1e-10);
        assert!((rho / traced.phases[0].molar_density() - 1.).abs() <= 1e-10);
    }

    let feed = |second| D {
        feed_amounts_mol: vec![1., second],
        ..D::default()
    };
    let [dt] = actions(&direct, [Kind::Temperature], &feed(-1.));
    let [wrong] = actions(&direct, [Kind::Temperature], &feed(0.));
    let si = |d: D| {
        let b = action_batch(&pinned, [Kind::SolidSaturationIndex], &d);
        let product = 2. * b.condition.unwrap() * b.maximum_backward_error;
        eprintln!(
            "pinned SI={:?} 2*kappa*eta={product:e}",
            b.results[0].action
        );
        (b.results[0].action.unwrap(), product)
    };
    let (si_d, bound_d) = si(feed(-1.));
    let (si_t, bound_t) = si(D {
        temperature_k: 1.,
        ..D::default()
    });
    assert!(si_t.is_finite() && si_t.abs() > 1e-12);
    let implicit = -si_d / si_t;
    eprintln!("K/mol traced={slope} saturated={dt} pinned={implicit} wrong={wrong}");
    assert!(bound_d <= 1e-6 && bound_t <= 1e-6);
    let agrees = |reference: f64| {
        reference.is_finite() && (slope - reference).abs() <= 1e-12_f64.max(1e-10 * reference.abs())
    };
    assert!(agrees(dt) && agrees(implicit));
    assert!(wrong.is_finite() && !agrees(wrong));
}

fn pressure() -> D {
    D {
        pressure_pa: 1.,
        ..D::default()
    }
}

fn refused(state: &QualifiedState<'_>, d: D) {
    assert!(
        matches!(solved_state_actions(state, &[O::new(Kind::Temperature)], &[d]),
        Err(DeclaredError::InvalidInput(e)) if e.contains("saturated solid cells"))
    );
}

fn actions<const N: usize>(r: &EquilibriumResult, kinds: [Kind; N], d: &D) -> [f64; N] {
    let b = action_batch(r, kinds, d);
    std::array::from_fn(|i| b.results[i].action.unwrap_or_else(|| panic!("{b:?}")))
}

fn action_batch<const N: usize>(
    r: &EquilibriumResult,
    kinds: [Kind; N],
    d: &D,
) -> SolvedStateActionBatch {
    let ds = std::slice::from_ref(d);
    let os = kinds.map(O::new);
    // A classified pin at SI = 0 is weak only when released. Keep the pin fixed,
    // as the public first-action entry point does.
    let b = if r.solid_candidate.is_some() {
        classified_solid_actions(r, &os, ds, true)
            .unwrap()
            .remove(0)
    } else {
        solved_state_actions(&r.action_state(), &os, ds).unwrap()
    };
    eprintln!(
        "actions {kinds:?} rank={:?} condition={:?} error={:e}",
        b.rank, b.condition, b.maximum_backward_error
    );
    assert_eq!(b.rank, Some(r.coordinates().len()), "{b:?}");
    b
}

fn melting_actions(m: &HelmholtzModel, traced: &EquilibriumResult) {
    let mut a = traced.compiled.inputs().clone();
    a.specification.temperature = Intensive::Free(Some(traced.state.as_ref().unwrap().temperature));
    a.specification.pressure = Intensive::Fixed(3e7);
    let direct = solve_compiled(&compile(m, one(1), a.clone())).unwrap();
    assert!(direct.success, "{:?}", direct.failure);
    let at = direct.state.as_ref().unwrap();
    assert!((at.temperature - DATA.t_m).abs() > 0.1);
    let dp_dt = clapeyron(m, at);
    let [dt_dp] = actions(&direct, [Kind::Temperature], &pressure());
    assert!((dt_dp * dp_dt - 1.).abs() < 1e-8, "{dt_dp} {dp_dt}");
    let [dt_dn] = actions(
        &direct,
        [Kind::Temperature],
        &D {
            feed_amounts_mol: vec![1.],
            ..D::default()
        },
    );
    assert!(dt_dn.abs() <= 1e-12, "{dt_dn}");
    a.specification.temperature = Intensive::Fixed(at.temperature);
    a.specification.pressure = Intensive::Free(Some(3e7));
    let inverse = solve_compiled(&compile(m, one(1), a)).unwrap();
    assert!(inverse.success, "{:?}", inverse.failure);
    let [actual] = actions(
        &inverse,
        [Kind::Pressure],
        &D {
            temperature_k: 1.,
            ..D::default()
        },
    );
    eprintln!(
        "melting T={} dT/dP={dt_dp:e} dP/dT={actual:e} Clapeyron={dp_dt:e}",
        at.temperature
    );
    assert!((actual / dp_dt - 1.).abs() < 1e-8);
}

fn mixture_actions(m: &HelmholtzModel, r: &EquilibriumResult) {
    let mut a = r.compiled.inputs().clone();
    a.specification.temperature = Intensive::Fixed(r.state.as_ref().unwrap().temperature);
    a.solids[0].amount = AmountKind::Pinned(0.);
    let pinned = solve_compiled(&compile(m, one(2), a.clone())).unwrap();
    assert!(pinned.success, "{:?}", pinned.failure);
    let outputs = [
        Kind::SolidSaturationIndex,
        Kind::PhaseMoleFraction,
        Kind::PhaseMolarDensity,
    ];
    let [si_t, x_t, rho_t] = actions(
        &pinned,
        outputs,
        &D {
            temperature_k: 1.,
            ..D::default()
        },
    );
    let mut scale = 0.;
    for (i, d) in [
        D {
            feed_amounts_mol: vec![1., 0.],
            ..D::default()
        },
        D {
            feed_amounts_mol: vec![0., 1.],
            ..D::default()
        },
        pressure(),
    ]
    .iter()
    .enumerate()
    {
        let [si, x, rho] = actions(&pinned, outputs, d);
        let [dt, dx, drho, ds] = actions(
            r,
            [
                Kind::Temperature,
                Kind::PhaseMoleFraction,
                Kind::PhaseMolarDensity,
                Kind::SolidAmount,
            ],
            d,
        );
        let expected = -si / si_t;
        for (value, reference) in [
            (dt, expected),
            (dx, x + x_t * expected),
            (drho, rho + rho_t * expected),
        ] {
            assert!(
                (value - reference).abs() <= 1e-12_f64.max(1e-10 * reference.abs()),
                "{i}: {value} {reference}"
            );
        }
        assert_eq!(ds, 0.);
        if i < 2 {
            scale += a.feed.values[i] * dt;
        }
        if i != 1 {
            let step = if i == 0 { 1e-4 } else { 1e4 };
            let check =
                solved_state_difference(r, &[O::new(Kind::Temperature)], d, step, 1e-6, 10.)
                    .unwrap();
            eprintln!("direction {i}: {:?}", check[0]);
            assert_eq!(check[0].status, "passed", "{check:?}");
        }
    }
    assert!(scale.abs() <= 1e-12, "{scale}");
    fold(m, &pinned, si_t);
    let mut two = r.compiled.inputs().clone();
    two.solids.push(a.solids.remove(0));
    two.solids[1].dissolution.name = "monitor".into();
    let extra = compile(m, one(2), two);
    refused(&QualifiedState::new(&extra, r.coordinates()), pressure());
    let vle = compile(m, gibbs::vle(2, Free), r.compiled.inputs().clone());
    refused(
        &QualifiedState::new(&vle, &vec![0.; vle.layout().unknown_count()]),
        pressure(),
    );

    // Give the EOS a genuine parameter slot, even for the zero direction.
    let active = HelmholtzModel::new(
        m.parameters().clone(),
        vec![epcsaft_props::ActiveParameter {
            family: epcsaft_props::ParameterFamily::Kij,
            indices: vec![1, 2],
        }],
    )
    .unwrap();
    let c = compile(&active, one(2), r.compiled.inputs().clone());
    let state = QualifiedState::new(&c, r.coordinates());
    let direction = |k, l| D {
        active_parameters: vec![k],
        solid_log_k: vec![l],
        ..pressure()
    };
    refused(&state, direction(1., 0.));
    refused(&state, direction(0., 1.));
    let b =
        solved_state_actions(&state, &[O::new(Kind::Temperature)], &[direction(0., 0.)]).unwrap();
    assert_eq!(b.results[0].status, Status::Available, "{b:?}");
}

fn fold(m: &HelmholtzModel, pinned: &EquilibriumResult, si_t: f64) {
    use std::f64::consts::LN_10;
    let t = pinned.state.as_ref().unwrap().temperature;
    let s0 = si_t * LN_10;
    let d = D {
        feed_amounts_mol: vec![1., 0.],
        ..D::default()
    };
    let si = O::new(Kind::SolidSaturationIndex);
    let center = classified_solid_actions(pinned, &[si], std::slice::from_ref(&d), true)
        .unwrap()
        .remove(0);
    let affinity = center.results[0].value.unwrap() * LN_10;
    let aq = center.results[0].action.unwrap() * LN_10;
    let mut guarded = false;
    for ratio in [1e-3, -1e-3, 1e-6, -1e-6, 1e-9, -1e-9, 1e-12, 0.] {
        let mut a = pinned.compiled.inputs().clone();
        // Shift ln K by da + db/T, preserving the root and setting dA/dT = s.
        let s = ratio * s0;
        let db = (s - s0) * t * t;
        let ReactionLaw::Correlation(law) = &mut a.solids[0].dissolution.law else {
            unreachable!()
        };
        law.coefficients[0] += affinity - db / t;
        law.coefficients[1] += db;
        let c = compile(m, one(2), a.clone());
        let check = solved_state_actions(
            &QualifiedState::new(&c, pinned.coordinates()),
            &[si],
            &[D {
                temperature_k: 1.,
                ..D::default()
            }],
        )
        .unwrap();
        let slope = check.results[0].action.unwrap() * LN_10;
        assert!((slope - s).abs() <= 1e-12, "{slope} {s}");

        a.specification.temperature = Intensive::Free(Some(t));
        a.solids[0].amount = Saturated;
        let sat = compile(m, one(2), a);
        let point: Vec<_> = sat
            .layout()
            .columns()
            .iter()
            .map(|&col| {
                if col == Temperature {
                    t
                } else {
                    pinned.coordinates()[c.layout().column(col).unwrap()]
                }
            })
            .collect();
        let batch = solved_state_actions(
            &QualifiedState::new(&sat, &point),
            &[O::new(Kind::Temperature)],
            std::slice::from_ref(&d),
        )
        .unwrap();
        let item = &batch.results[0];
        eprintln!("fold ratio={ratio:e} slope={slope:e} {batch:?}");
        if ratio.abs() >= 1e-3 || item.status == Status::Available {
            assert!(ratio.abs() > 1e-12, "{batch:?}");
            let tolerance = if ratio.abs() >= 1e-3 { 1e-10 } else { 1e-6 };
            assert!(
                (item.action.unwrap() / (-aq / s) - 1.).abs() <= tolerance,
                "{batch:?}"
            );
        } else {
            assert!(
                matches!(item.status, Status::RankDeficient | Status::IllConditioned),
                "{batch:?}"
            );
            if item.status == Status::IllConditioned {
                guarded = true;
                assert_eq!(item.value, Some(t));
                assert_eq!(batch.rank, Some(point.len()));
            }
        }
    }
    assert!(guarded, "the ladder must exercise a full-rank refusal");
}

#[test]
fn negative_slope_and_packet_pressure_domain() {
    // iapws-2009-ice-ih/1, coupled to the 2002 pure water EOS.
    let d = FusionData {
        t_m: 273.152519,
        p_m: 101325.,
        delta_h_m: 333400. * 0.01801528,
        delta_cp: 0.,
        molar_volume: 1.96518579730391e-5,
        temperature_range: [272.15, 273.16],
    };
    let m = diagrams::gross(&[1]);
    let mut s = solid(d);
    let mut out = PureSolidPath::default();
    let run = |s: &SolidSpec, out: &mut PureSolidPath| {
        melting_line(
            &mut PounceBackend,
            &m,
            s,
            LocusStart::Guess { t: d.t_m, p: d.p_m },
            &arc(Pressure, 1e6),
            &mut DriverLimits::default(),
            out,
        )
    };
    s.pressure_min_pa = Some(1e5);
    s.pressure_max_pa = Some(101325.);
    assert!(run(&s, &mut out).is_err());
    s.pressure_min_pa = None;
    s.pressure_max_pa = None;
    run(&s, &mut out).unwrap();
    check_path(&out);
    assert!(out.points[0].transition.dp_dt < 0.);
    assert!(
        out.path
            .states
            .last()
            .unwrap()
            .state
            .as_ref()
            .unwrap()
            .temperature
            < d.t_m
    );
}

#[test]
fn superheated_reference_and_budget() {
    let m = gibbs::model(&[0]);
    let d = FusionData {
        t_m: 130.,
        p_m: 101325.,
        delta_h_m: 1000.,
        delta_cp: 0.,
        molar_volume: 2e-5,
        temperature_range: [95., 200.],
    };
    let s = solid(d);
    let mut out = PureSolidPath::default();
    let mut w = DriverLimits::default();
    w.remaining.attempts = 2;
    let seed = || LocusStart::Guess { t: d.t_m, p: d.p_m };
    let o = arc(Pressure, 6e7);
    melting_line(&mut PounceBackend, &m, &s, seed(), &o, &mut w, &mut out).unwrap();
    assert!(
        matches!(out.end, LocusEnd::Stop(ContinuationStop::BudgetExhausted)),
        "{:?} {:?}",
        out.end,
        out.path.failure
    );
    assert_eq!(w.remaining.attempts, 0);
    let t = out
        .path
        .states
        .last()
        .unwrap()
        .state
        .as_ref()
        .unwrap()
        .temperature;
    let closed = m
        .close_reference(t, d.p_m, &[1.], DensityBranch::Liquid)
        .unwrap();
    let pure = m
        .pure_reference(t, d.p_m, 0, DensityBranch::Liquid)
        .unwrap();
    eprintln!(
        "prefix={} T={t} close={:?} pure={:?}",
        out.path.states.len(),
        closed.status,
        pure.status
    );
    assert_eq!(closed.status, MixingStatus::Available);
    assert_eq!(pure.status, MixingStatus::UnstableReference);
    let mut o = o;
    o.options.max_retries_per_step = 32;
    melting_line(
        &mut PounceBackend,
        &m,
        &s,
        seed(),
        &o,
        &mut DriverLimits::default(),
        &mut out,
    )
    .unwrap();
    eprintln!("loss {:?}", out.end);
    let LocusEnd::ReferenceUnavailable {
        bracket,
        status,
        cause,
    } = out.end
    else {
        panic!("{:?} {:?}", out.end, out.path.path_values)
    };
    assert_eq!(cause, out.path.stop);
    assert_ne!(cause, ContinuationStop::BudgetExhausted);
    assert_eq!(
        bracket[0],
        out.path
            .states
            .last()
            .unwrap()
            .state
            .as_ref()
            .unwrap()
            .temperature
    );
    assert_ne!(status, MixingStatus::Available);
    for (t, expected) in bracket.into_iter().zip([MixingStatus::Available, status]) {
        assert_eq!(
            m.close_reference(t, d.p_m, &[1.], DensityBranch::Liquid)
                .unwrap()
                .status,
            expected
        );
    }
}
#[test]
fn pressure_witness_belongs_to_solved_density() {
    // Same pressure chart as epcsaft-props/tests/states.rs.
    let m = fluid(&[[1.9597, 3.5356, 207.19, 18.]]);
    let t = 87.48019017432647;
    let p = 0.0007837213701088095;
    let d = FusionData {
        t_m: t,
        // At 1 atm this isotherm has a negative-slope sample above the sole
        // root. Use an admitted liquid standard for this manufactured law.
        p_m: 10000.,
        delta_h_m: 1000.,
        delta_cp: 0.,
        molar_volume: 4e-5,
        temperature_range: [80., 100.],
    };
    let mut s = solid(d);
    let liquid = m
        .state_at_pressure(
            t,
            p,
            &[1.],
            DensityBranch::Liquid,
            None,
            true,
            false,
            Default::default(),
        )
        .unwrap();
    let reference = m
        .close_reference(t, d.p_m, &[1.], DensityBranch::Liquid)
        .unwrap();
    assert_eq!(reference.status, MixingStatus::Available);
    let reference = reference.state.unwrap();
    // Set the synthetic law intercept to place the test state on the locus.
    let ReactionLaw::Correlation(law) = &mut s.dissolution.law else {
        unreachable!()
    };
    law.coefficients[0] += liquid.log_fugacity_coefficient.unwrap()[0].unwrap()
        - reference.log_phi[0].unwrap()
        + (p / d.p_m).ln()
        - d.molar_volume * (p - d.p_m) / (R * t);
    let mut out = PureSolidPath::default();
    let mut o = arc(Pressure, 1.);
    o.pressure = [1e-5, 10.];
    let w = &mut DriverLimits::default();
    melting_line(
        &mut PounceBackend,
        &m,
        &s,
        LocusStart::Guess { t, p },
        &o,
        w,
        &mut out,
    )
    .unwrap();
    let r = out
        .path
        .states
        .first_mut()
        .unwrap_or_else(|| panic!("{:?}", out.end));
    let edge = liquid.density_pressure_closure.unwrap().witness.unwrap();
    let at = r.state.as_mut().unwrap();
    // The diagnostic must apply to the manufactured solution before
    // independently exercising the two representable-density cases.
    assert!((at.temperature / t - 1.).abs() < 1e-8 && (at.pressure / p - 1.).abs() < 1e-8);
    let solved = &out.points[0].closure;
    assert_eq!(
        solved.density,
        at.phases[0].composition[0] / at.phases[0].volume
    );
    assert!(!solved.closure.requested_tolerance_met);
    at.temperature = t;
    at.pressure = p;
    at.phases[0].pressure = p;
    at.phases[0].composition = vec![1.];
    // Place the published volume on the round-trippable edge and then move it away.
    let rho = [edge.lower_density, edge.upper_density]
        .into_iter()
        .find(|v| v.recip().recip() == *v)
        .unwrap();
    for (density, status) in [
        (rho, ClosureStatus::PressurePrecisionLimited),
        (
            f64::from_bits(rho.to_bits() + 12),
            ClosureStatus::Unresolved,
        ),
    ] {
        r.state.as_mut().unwrap().phases[0].volume = density.recip();
        let q = pressure_closures(r, w).unwrap().remove(0);
        eprintln!("rho={} {:?} {:?}", q.density, q.status(), q.closure);
        assert_eq!(q.status(), status);
        let actual = epcsaft_props::density::wider_pressure(
            m.parameters(),
            t,
            q.density,
            &[1.],
            &mut Default::default(),
        )
        .unwrap();
        assert_eq!(q.closure.achieved_pressure_pa, actual.pressure);
        assert_eq!(q.closure.signed_residual_pa, actual.pressure - p);
        match status {
            ClosureStatus::PressurePrecisionLimited => {
                let edge = q.closure.witness.unwrap();
                assert!(q.density == edge.lower_density || q.density == edge.upper_density);
            }
            _ => assert!(q.closure.witness.is_none()),
        }
    }
}
