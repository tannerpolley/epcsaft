//! Synthetic discrete mixtures. Unless specified, comparisons use the same-engine relative
//! error of 1e-10 (absolute 1e-12 near zero) or the located bracket and correction.
use epcsaft_eq::{
    cloud_shadow::*, driver::*, layout::Coordinate::*, nlp::PounceBackend,
    problem::PhaseKind::Liquid, *,
};
#[allow(dead_code)]
#[path = "common/diagrams.rs"]
mod diagrams;
use diagrams::*;
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
fn document(chains: &[f64], k: f64) -> ParameterDocument {
    let mut d = ParameterDocument {
        component_ids: (0..=chains.len()).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    let mut add = |field: &str, index: &[usize], magnitude, unit: &str| {
        d.entries.push(ParameterEntry {
            identity: format!("{field}{index:?}"),
            field: field.into(),
            index: index.to_vec(),
            magnitude,
            unit: unit.into(),
        })
    };
    for (i, m) in std::iter::once(1.)
        .chain(chains.iter().copied())
        .enumerate()
    {
        add("charge_number", &[i], 0., "elementary-charge");
        add("molar_mass", &[i], 0.02 * m, "kilogram / mole");
        add("segment_count", &[i], m, "dimensionless");
        add("sigma_constant", &[i], 3.6, "angstrom");
        add("dispersion_energy_over_k", &[i], 200., "kelvin");
        for j in 0..i {
            add(
                "k_ij",
                &[j, i],
                if j == 0 { k } else { 0. },
                "dimensionless",
            );
        }
    }
    d
}
fn mixture(chains: &[f64], k: f64) -> HelmholtzModel {
    let d = document(chains, k);
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
fn lever(m: &HelmholtzModel, weights: &[f64]) -> MassLever {
    let mut v = vec![0.; weights.len() + 1];
    v[0] = 1.;
    let mut w = vec![0.];
    w.extend_from_slice(weights);
    MassLever::new(m, &v, &w).unwrap()
}
fn options(lo: f64, hi: f64) -> CloudOptions {
    let mut arc = opts(Lever(0), 0.).arc;
    arc.target = None;
    arc.temperature = [50., 800.];
    arc.options.initial_step = 0.15;
    arc.maximum_step = 0.3;
    arc.options.minimum_step = 0.001;
    arc.options.max_steps = 80;
    CloudOptions {
        arc,
        xi: [lo, hi],
        monitor: None,
        max_branches: 5,
    }
}
fn curve(
    m: &HelmholtzModel,
    l: &MassLever,
    seed: &CloudSeed,
    fixed: FixedSection,
    o: &CloudOptions,
    w: &mut DriverLimits,
) -> CloudCurve {
    let mut out = CloudCurve::default();
    cloud_shadow_curve(
        &mut PounceBackend,
        m,
        l,
        fixed,
        std::slice::from_ref(seed),
        o,
        w,
        &mut out,
    )
    .unwrap();
    out
}

#[test]
fn mass_basis_and_log_moments() {
    let m = mixture(&[16., 32., 64.], 0.08);
    let l = lever(&m, &[0.3, 0.4, 0.3]);
    let (n, d) = l.amounts(0.19).unwrap();
    let mass = &m.parameters().fixed.molar_mass_kg_per_mol;
    let total = |x: &[f64]| x.iter().zip(mass).map(|(a, b)| a * b).sum::<f64>();
    same(total(&d), 0.);
    same(n.iter().sum(), 1.);
    for xi in [0.02, 0.19, 0.72] {
        let y: Vec<_> = n
            .iter()
            .zip(&d)
            .map(|(x, dx)| x + (xi - 0.19) * dx)
            .collect();
        same(total(&y), total(&n));
        let nsum = y.iter().sum::<f64>();
        same(nsum, 1. + (xi - 0.19) * d.iter().sum::<f64>());
        let state = l
            .moments(&y.iter().map(|x| (x / nsum).ln()).collect::<Vec<_>>())
            .unwrap();
        same(state.xi, xi);
        same(state.mn, xi * total(&n) / y[1..].iter().sum::<f64>());
        same(
            state.mw,
            (1..=3).map(|j| mass[j].powi(2) * y[j]).sum::<f64>() / (xi * total(&n)),
        );
        same(state.dispersity, state.mw / state.mn);
        for (w, expected) in state.polymer_mass_fractions.iter().zip([0.3, 0.4, 0.3]) {
            same(*w, expected);
        }
    }
    let dilute = l.moments(&[0., -700., -701., -702.]).unwrap();
    let shifted = l.moments(&[0., -1., -2., -3.]).unwrap();
    assert!(dilute.xi > 0.);
    same(dilute.mn, shifted.mn);
    same(dilute.mw, shifted.mw);
    same(dilute.dispersity, shifted.dispersity);
    for (w, v) in dilute
        .polymer_mass_fractions
        .iter()
        .zip(shifted.polymer_mass_fractions)
    {
        same(*w, v);
    }
}

#[test]
fn invalid_distributions_and_sections() {
    let m = mixture(&[16.], 0.08);
    for (v, w) in [
        ([1., 0.], [0.1, 0.9]),
        ([0., 0.], [0., 1.]),
        ([1., 0.], [0., 0.8]),
        ([1., 0.], [0., f64::NAN]),
    ] {
        assert!(MassLever::new(&m, &v, &w).is_err());
    }
    let ions = gibbs::model(&[0, 1, -1]);
    assert!(MassLever::new(&ions, &[1., 0., 0.], &[0., 0.5, 0.5]).is_err());
    let l = lever(&m, &[1.]);
    assert!(l.amounts(1.).is_err());
    let s = CloudSeed {
        xi: 0.2,
        state: DiagramSeed {
            temperature: 210.,
            pressure: 5e6,
            phases: vec![phase(Liquid, 0.8, 20000.), phase(Liquid, 0.9, 25000.)],
        },
    };
    let mut o = options(0.01, 0.99);
    let invalid = |s: &CloudSeed, fixed, o: &CloudOptions| {
        cloud_shadow_curve(
            &mut PounceBackend,
            &m,
            &l,
            fixed,
            std::slice::from_ref(s),
            o,
            &mut DriverLimits::default(),
            &mut CloudCurve::default(),
        )
        .is_err()
    };
    let fixed = FixedSection::Pressure(5e6);
    assert!(invalid(&s, fixed, &o));
    let mut s = s;
    s.state.phases[0].composition = l.amounts(s.xi).unwrap().0;
    for section in [FixedSection::Neither, FixedSection::Both(210., 5e6)] {
        assert!(invalid(&s, section, &o));
    }
    o.arc.straddle = true;
    assert!(invalid(&s, fixed, &o));
    o.arc.straddle = false;
    o.xi = [0., 1.];
    assert!(invalid(&s, fixed, &o));
}

#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;
use epcsaft_eq::{
    compile::*,
    declared::*,
    problem::{AmountKind::Free, PhaseKind::Vapor},
};
fn flash(m: &HelmholtzModel, r: &EquilibriumResult) {
    let at = DiagramSeed::from_result(r).unwrap();
    let [a, b] = at.phases.as_slice() else {
        panic!()
    };
    let z = a
        .composition
        .iter()
        .zip(&b.composition)
        .map(|(x, y)| (x + y) / 2.)
        .collect();
    let mut inputs = gibbs::inputs(m, z);
    inputs.specification.temperature = Intensive::Fixed(at.temperature);
    inputs.specification.pressure = Intensive::Fixed(at.pressure);
    let phase = |i: usize| {
        let mut f = gibbs::phase(Liquid, Free, &[0, 1]);
        f.name = format!("L{i}");
        f.composition_guess = at.phases[i].composition.clone();
        f.composition_guess[0] += 1e-5;
        f.composition_guess[1] -= 1e-5;
        f
    };
    let c = gibbs::compile(
        m,
        DeclaredTopology::new(phase(0), vec![phase(1)]).unwrap(),
        inputs,
    );
    let solved = solve_compiled(&c).unwrap();
    assert!(solved.success, "{:?}", solved.failure);
    let check = DiagramSeed::from_result(&solved).unwrap();
    for (p, q) in at.phases.iter().zip(check.phases) {
        same(p.composition[1], q.composition[1]);
        same(p.density, q.density);
    }
}
fn extrapolate(r: &EquilibriumResult) -> f64 {
    let mass = &r
        .compiled
        .model()
        .helmholtz()
        .unwrap()
        .parameters()
        .fixed
        .molar_mass_kg_per_mol;
    let phases = &r.state.as_ref().unwrap().phases;
    let f = &phases[0].composition;
    let y = &phases[1].composition;
    let gap = |i: usize| y[i].ln() - f[i].ln();
    f[3].ln() + gap(1) + (mass[3] - mass[1]) * (gap(2) - gap(1)) / (mass[2] - mass[1])
}
fn seed(
    m: &HelmholtzModel,
    l: &MassLever,
    xi: f64,
    t: f64,
    p: f64,
    eta: [f64; 2],
    beta: f64,
) -> CloudSeed {
    let x = l.amounts(xi).unwrap().0;
    let mut y = x.clone();
    for (i, v) in y.iter_mut().enumerate().skip(1) {
        *v = (v.ln() + beta * (m.parameters().fixed.molar_mass_kg_per_mol[i] / 0.02)).exp();
    }
    y[0] = 1. - y[1..].iter().sum::<f64>();
    let phases = [x, y]
        .into_iter()
        .zip(eta)
        .map(|(composition, packing)| PhaseSeed {
            kind: Liquid,
            density: packing / m.packing_fraction_coefficient(t, &composition).unwrap(),
            composition,
        })
        .collect();
    CloudSeed {
        xi,
        state: DiagramSeed {
            temperature: t,
            pressure: p,
            phases,
        },
    }
}

fn check_critical(m: &HelmholtzModel, l: &MassLever, pass: &CriticalPassage) -> f64 {
    assert!(
        pass.critical.success
            && matches!(&pass.critical.null_mode,Some(NullMode::Critical(r)) if r.accepted())
    );
    let mut state = DiagramSeed::from_result(&pass.critical).unwrap();
    for (x, z) in state.phases[0]
        .composition
        .iter()
        .zip(l.amounts(pass.xi).unwrap().0)
    {
        same(*x, z);
    }
    let pressure = state.pressure;
    state.pressure *= 1.001;
    state.phases[0].density *= 1.001;
    let repeated = mixture_critical_point(
        &mut PounceBackend,
        m,
        &CriticalSeed {
            state,
            mode: vec![],
        },
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(repeated.success, "{:?}", repeated.failure);
    let pc = repeated.state.unwrap().pressure;
    same(pc, pressure);
    pc
}

fn binary() -> (HelmholtzModel, MassLever, CloudSeed, CloudOptions) {
    let m = mixture(&[16.], 0.08);
    let l = lever(&m, &[1.]);
    let s = seed(&m, &l, 0.24, 423., 5e7, [0.21, 0.29], 0.08);
    let mut o = options(0.185, 0.56);
    o.arc.options.initial_step = 0.2;
    o.arc.maximum_step = 0.2;
    o.arc.options.minimum_step = 0.02;
    (m, l, s, o)
}

#[test]
fn binary_passage_both_ways_and_intersection() {
    let (m, l, s, o) = binary();
    let fixed = FixedSection::Temperature(423.);
    let mut xi = None;
    for seed in [
        s.clone(),
        seed(&m, &l, 0.55, 423., 4.5e7, [0.28, 0.22], -0.08),
    ] {
        let out = curve(&m, &l, &seed, fixed, &o, &mut DriverLimits::default());
        assert!(out.arms.iter().all(|a| a.thresholds.is_empty()));
        let [pass] = out.critical.as_slice() else {
            panic!()
        };
        let pc = check_critical(&m, &l, pass);
        if let Some(x) = xi {
            same(x, pass.xi);
        }
        xi = Some(pass.xi);
        eprintln!(
            "binary critical xi {}, P {}",
            pass.xi,
            pass.critical.state.as_ref().unwrap().pressure
        );
        let before = &out.arms[pass.from];
        let after = &out.arms[pass.to.unwrap()];
        let slope = |a: &CloudArm, i: usize| {
            let r = &a.trace.path.states[i];
            let d = &a.trace.path.arc.tangents[i].direction;
            d[r.compiled.layout().column(Pressure).unwrap()]
                / d[r.compiled.layout().column(Lever(0)).unwrap()]
        };
        assert!(slope(before, before.points.len() - 1) * slope(after, 0) < 0.);
        assert!(after.points.len() > 1);
        let a = before.points.last().unwrap();
        let b = after.points.first().unwrap();
        assert!((a.feed.xi - pass.xi) * (b.feed.xi - pass.xi) < 0.);
        assert!((a.shadow.xi - a.feed.xi) * (b.shadow.xi - b.feed.xi) < 0.);
        // Bound the extrapolation error by the change from constant to
        // linear extrapolation over the nearest two points on each arm.
        for (near, far) in [
            (a, &before.points[before.points.len() - 2]),
            (b, &after.points[1]),
        ] {
            let delta = (near.pressure - far.pressure) * (pass.xi - near.feed.xi)
                / (near.feed.xi - far.feed.xi);
            let estimate = near.pressure + delta;
            eprintln!(
                "pc {pc} near {} far {} estimate {estimate} error allowance {}",
                near.pressure,
                far.pressure,
                delta.abs()
            );
            assert!((near.pressure - pc).abs() < (far.pressure - pc).abs());
            assert!((estimate - pc).abs() <= delta.abs());
        }
        flash(&m, &before.trace.path.states[0]);
        if seed.xi == s.xi {
            let initial = &before.points[0];
            let mut o = o.clone();
            o.arc.options.max_steps = 1;
            let mut isobar = s.clone();
            isobar.state.pressure = initial.pressure;
            let cross = curve(
                &m,
                &l,
                &isobar,
                FixedSection::Pressure(initial.pressure),
                &o,
                &mut DriverLimits::default(),
            );
            let q = &cross.arms[0].points[0];
            same(q.temperature, initial.temperature);
            same(q.shadow.xi, initial.shadow.xi);
            let mut swapped = CloudSeed {
                xi: initial.shadow.xi,
                state: DiagramSeed::from_result(&before.trace.path.states[0]).unwrap(),
            };
            swapped.state.phases.swap(0, 1);
            swapped.state.pressure *= 1.0001;
            let opposite = curve(&m, &l, &swapped, fixed, &o, &mut DriverLimits::default());
            let q = &opposite.arms[0].points[0];
            same(q.pressure, initial.pressure);
            same(q.shadow.xi, initial.feed.xi);
        }
    }
}

#[test]
fn wide_bounds_passage() {
    let m = mixture(&[16., 32., 64.], 0.08);
    let l = lever(&m, &[0.3, 0.4, 0.3]);
    for (xi, step, lo, hi) in [
        (0.24, 0.25, 0.02, 0.95),
        (0.28, 0.2, 0.02, 0.95),
        (0.22, 0.3, 0.12, 0.56),
    ] {
        let s = seed(&m, &l, xi, 505., 5e7, [0.16, 0.25], 0.025);
        let mut o = options(lo, hi);
        o.arc.options.initial_step = step;
        o.arc.maximum_step = step;
        let out = curve(
            &m,
            &l,
            &s,
            FixedSection::Temperature(505.),
            &o,
            &mut DriverLimits::default(),
        );
        let pass = &out.critical[0];
        let pc = check_critical(&m, &l, pass);
        let n = out.arms[pass.to.unwrap()].points.len();
        eprintln!(
            "xi {xi} step {step} bounds {lo} {hi} critical {} {pc} outgoing {n} stop {:?}",
            pass.xi, out.arms[pass.from].trace.path.stop
        );
        assert!(n > 1);
        assert_eq!((pass.xi * 1e6).round(), 409199.);
        assert_eq!((pc / 1e3).round(), 51455.);
    }
}

#[test]
fn distinct_threshold_and_homologous_partition() {
    let m = mixture(&[16., 32., 64.], 0.08);
    let l = lever(&m, &[0.3, 0.4, 0.3]);
    let s = seed(&m, &l, 0.24, 505., 5e7, [0.16, 0.25], 0.025);
    let mut o = options(0.12, 0.56);
    o.arc.options.initial_step = 0.25;
    o.arc.maximum_step = 0.25;
    let fixed = FixedSection::Temperature(505.);
    let mut out = curve(&m, &l, &s, fixed, &o, &mut DriverLimits::default());
    let pass = &mut out.critical[0];
    check_critical(&m, &l, pass);
    assert!(pass.to.is_some());
    let arm = &out.arms[pass.from];
    let [turn] = arm.thresholds.as_slice() else {
        panic!()
    };
    let path = &arm.trace.path;
    let r = path.result(turn.best);
    let at = r.state.as_ref().unwrap();
    let xi = |r: &EquilibriumResult| {
        arm.seed.xi + r.coordinates()[r.compiled.layout().column(Lever(0)).unwrap()]
    };
    let error = turn
        .sides
        .map(|id| (xi(path.result(id)) - xi(r)).abs())
        .into_iter()
        .fold(0., f64::max);
    let dx =
        pass.critical.correction[pass.critical.compiled.layout().column(Lever(0)).unwrap()].abs();
    eprintln!(
        "threshold {} critical {} summed error {}",
        xi(r),
        pass.xi,
        error + dx
    );
    assert!((xi(r) - pass.xi).abs() > error + dx);
    assert!(
        (at.phases[0].composition[3] - at.phases[1].composition[3]).abs()
            > r.compiled.inputs().policy.tolerances.row
    );
    let mut worst = 0_f64;
    for a in &out.arms {
        let (n, d) = l.amounts(a.seed.xi).unwrap();
        for (r, p) in a.trace.path.states.iter().zip(&a.points) {
            let at = r.state.as_ref().unwrap();
            let delta = r.coordinates()[r.compiled.layout().column(Lever(0)).unwrap()];
            same(at.feed_total, 1. + delta * d.iter().sum::<f64>());
            for (i, f) in at.feed.iter().enumerate() {
                same(*f, n[i] + delta * d[i]);
            }
            for (w, v) in p.feed.polymer_mass_fractions.iter().zip([0.3, 0.4, 0.3]) {
                same(*w, v);
            }
            let actual = at.phases[1].composition[3].ln();
            worst = worst.max((actual - extrapolate(r)).abs());
            same(actual, extrapolate(r));
        }
    }
    eprintln!("affine error {worst}");

    // Falsify each geometrical test without changing the driver admission flags.
    assert!(pass.bracketed(arm));
    pass.xi += 0.01;
    assert!(!pass.bracketed(arm));
    pass.xi -= 0.01;
    let far = pass.far.as_mut().unwrap();
    let blocks = far.compiled.layout().phases();
    let (i, j) = (blocks[0].composition.start, blocks[1].composition.start);
    let y = &mut far.state.as_mut().unwrap().point;
    y.swap(i, j);
    assert!(!pass.bracketed(arm));
    let far = pass.far.as_mut().unwrap();
    let blocks = far.compiled.layout().phases();
    let y = &mut far.state.as_mut().unwrap().point;
    for (i, j) in blocks[0]
        .composition
        .clone()
        .chain(blocks[0].volume)
        .zip(blocks[1].composition.clone().chain(blocks[1].volume))
    {
        y[j] = y[i];
    }
    assert!(!pass.bracketed(arm));
    let split = mixture(&[16., 32., 32., 64.], 0.08);
    let lever = lever(&split, &[0.3, 0.1, 0.3, 0.3]);
    let s = seed(&split, &lever, 0.24, 505., 5e7, [0.16, 0.25], 0.025);
    o.arc.options.max_steps = 1;
    let other = curve(&split, &lever, &s, fixed, &o, &mut DriverLimits::default());
    let (a, b) = (&arm.points[0], &other.arms[0].points[0]);
    same(a.pressure, b.pressure);
    same(a.shadow.xi, b.shadow.xi);
    same(a.shadow.mn, b.shadow.mn);
    same(a.shadow.mw, b.shadow.mw);
}

fn lean_fixture(chain: f64) -> (HelmholtzModel, MassLever, CloudSeed) {
    let m = mixture(&[16., 32., chain], 0.08);
    let l = lever(&m, &[0.5, 0.49, 0.01]);
    let mut s = seed(&m, &l, 0.75, 450., 31032264., [0.279, 0.133], -0.18);
    let y = vec![
        1. - 0.00484706 - 0.00013577,
        0.00484706,
        0.00013577,
        f64::MIN_POSITIVE,
    ];
    s.state.phases[1].density = 0.133 / m.packing_fraction_coefficient(450., &y).unwrap();
    s.state.phases[1].composition = y;
    (m, l, s)
}

fn check_lean(m: &HelmholtzModel, arm: &CloudArm) -> f64 {
    let path = &arm.trace.path;
    let tol = path
        .rejected
        .last()
        .unwrap()
        .compiled
        .inputs()
        .policy
        .tolerances
        .row;
    let lean = arm.lean.as_ref().unwrap();
    assert_eq!((lean.phase, lean.species), (1, 3));
    assert_eq!(lean.bound, f64::MIN_POSITIVE.ln());
    assert_eq!(lean.ln_x, lean.bound);
    let r = path.arc.auxiliary.last().unwrap();
    assert!(r.success && r.classified_residuals.iter().all(|v| v.abs() <= tol));
    let seed = DiagramSeed::from_result(r).unwrap();
    let f = &seed.phases[0];
    assert_eq!(seed.phases[1].composition[3], 0.);
    let phi = |i: usize| {
        let p = &seed.phases[i];
        m.state(
            seed.temperature,
            p.density,
            &p.composition,
            false,
            Default::default(),
        )
        .unwrap()
        .log_fugacity_coefficient
        .unwrap()[3]
            .unwrap()
    };
    let direct = f.composition[3].ln() + phi(0) - phi(1);
    let predicted = extrapolate(r);
    eprintln!(
        "lean {} direct {} extrapolated {} row norm {}",
        lean.required, direct, predicted, r.residual_norm
    );
    assert!(predicted < lean.bound && lean.required < lean.bound);
    same(lean.required, direct);
    same(lean.required, predicted);
    same(lean.residual, lean.bound - direct);

    direct
}

#[test]
fn lean_bound_after_resolved_states() {
    let (m, l, s) = lean_fixture(3880.);
    let mut o = options(0.5, 0.95);
    o.arc.options.initial_step = 0.3;
    let out = curve(
        &m,
        &l,
        &s,
        FixedSection::Temperature(450.),
        &o,
        &mut DriverLimits::default(),
    );
    let arm = &out.arms[0];
    eprintln!(
        "resolved {} first {} stop {:?}",
        arm.points.len(),
        extrapolate(&arm.trace.path.states[0]),
        arm.trace.path.stop
    );
    assert!(arm.points.len() > 1);
    let first = &arm.trace.path.states[0];
    assert!(first.state.as_ref().unwrap().phases[1].composition[3] > f64::MIN_POSITIVE);
    check_lean(&m, arm);
}

#[test]
fn lean_shadow_certified_on_closed_support() {
    let (m, l, s) = lean_fixture(3900.);
    let mut o = options(0.74, 0.8);
    o.max_branches = 1;
    let out = curve(
        &m,
        &l,
        &s,
        FixedSection::Temperature(450.),
        &o,
        &mut DriverLimits::default(),
    );
    let arm = &out.arms[0];
    let path = &arm.trace.path;
    let rejected = path.rejected.last().unwrap();
    let tol = rejected.compiled.inputs().policy.tolerances.row;
    assert!(
        rejected
            .classified_residuals
            .iter()
            .zip(rejected.compiled.layout().rows())
            .any(|(v, row)| v.abs() > tol && row.kind != epcsaft_eq::layout::RowKind::Chemical)
    );
    let direct = check_lean(&m, arm);
    let lean = arm.lean.as_ref().unwrap();
    let r = path.arc.auxiliary.last().unwrap();
    // Replay the closed state at the lower bound with a shifted material
    // dual. The two chemical rows move together and their difference stays fixed.
    struct Replay(nlp::SolveOutcome);
    impl nlp::NlpBackend for Replay {
        fn solve(
            &mut self,
            _: std::rc::Rc<std::cell::RefCell<dyn nlp::NlpProblem>>,
            _: &nlp::Start,
            _: &nlp::Options,
        ) -> Result<nlp::SolveOutcome, nlp::DriverDefect> {
            Ok(self.0.clone())
        }
    }
    let c = &rejected.compiled;
    let mut y: Vec<_> = c
        .layout()
        .columns()
        .iter()
        .map(|&col| {
            r.compiled
                .layout()
                .column(col)
                .map_or(lean.bound, |i| r.coordinates()[i])
        })
        .collect();
    y[c.layout().column(MoietyDual(3)).unwrap()] += 1.;
    let mut replay = rejected.optimizer_outcome.clone().unwrap();
    let view = nlp_view::EquilibriumNlpView::new(c, &y, false).unwrap();
    replay.evidence.endpoint.as_mut().unwrap().x = view.start(&y, None).unwrap().x;
    let mut closed = CloudCurve::default();
    cloud_shadow_curve(
        &mut Replay(replay),
        &m,
        &l,
        FixedSection::Temperature(450.),
        std::slice::from_ref(&s),
        &o,
        &mut DriverLimits::default(),
        &mut closed,
    )
    .unwrap();
    let arm = &closed.arms[0];
    assert!(arm.trace.path.arc.auxiliary.is_empty());
    let residual = &arm.trace.path.rejected[0].classified_residuals;
    let row = |i| {
        residual[c
            .layout()
            .rows()
            .iter()
            .position(|row| {
                row.kind == epcsaft_eq::layout::RowKind::Chemical
                    && row.index == 3
                    && row.phase == i
            })
            .unwrap()]
    };
    assert!(row(0).abs() > 0.5 && (lean.bound - row(1) - direct).abs() > 0.5);
    same(arm.lean.as_ref().unwrap().required, direct);
    same(arm.lean.as_ref().unwrap().residual, row(1) - row(0));
    let mut w = DriverLimits::default();
    w.remaining.attempts = 1;
    let exhausted = curve(&m, &l, &s, FixedSection::Temperature(450.), &o, &mut w);
    assert!(exhausted.exhausted.is_some() && exhausted.arms[0].lean.is_none());
}

fn used(arm: &CloudArm) -> usize {
    arm.trace.path.arc.log.iter().map(|v| v.work.attempts).sum()
}
#[test]
fn shared_budget_keeps_arm_and_passage_prefixes() {
    let (m, l, s, o) = binary();
    let run = |n| {
        let mut w = DriverLimits::default();
        w.remaining.attempts = n;
        curve(&m, &l, &s, FixedSection::Temperature(423.), &o, &mut w)
    };
    let full = run(usize::MAX);
    let n = used(&full.arms[0]);
    for cap in [2, n, n + 1, n + 2] {
        let out = run(cap);
        eprintln!(
            "budget {cap} attempts {} states {} critical {} reflected {}",
            out.work.attempts,
            out.arms[0].points.len(),
            out.critical.len(),
            out.critical.first().is_some_and(|p| p.far.is_some())
        );
        assert_eq!(out.work.attempts, cap);
        assert!(matches!(
            out.exhausted,
            Some(continuation::ArcLimit::Driver(_))
        ));
        let arm = &out.arms[0];
        assert!(!arm.points.is_empty());
        for (a, b) in arm.points.iter().zip(&full.arms[0].points) {
            same(a.pressure, b.pressure);
        }
        if cap >= n {
            assert_eq!(arm.points.len(), full.arms[0].points.len());
        }
        if cap > n {
            assert!(out.critical[0].critical.success);
        }
        if cap > n + 1 {
            assert!(out.critical[0].far.as_ref().unwrap().success);
        }
    }
}

#[test]
fn monitored_junction_and_unmonitored_extension() {
    let Some(m) = try_packet(false) else { return };
    let l = lever(&m, &[1.]);
    let x = 0.64_f64;
    let xi = l.moments(&[x.ln(), (1. - x).ln()]).unwrap().xi;
    let s = CloudSeed {
        xi,
        state: DiagramSeed {
            temperature: 364.2,
            pressure: 98200.,
            phases: vec![phase(Liquid, x, 23000.), phase(Vapor, 0.73, 33.)],
        },
    };
    let mut o = options(xi - 0.015, xi);
    o.arc.options.initial_step = 0.1;
    o.arc.maximum_step = 0.1;
    let fixed = FixedSection::Temperature(364.2);
    let off = curve(&m, &l, &s, fixed, &o, &mut DriverLimits::default());
    assert!(
        off.junctions.is_empty()
            && off.arms.iter().all(|a| a.trace.monitor.scans.is_empty()
                && a.trace.path.arc.log.iter().all(|e| e.trials == 0))
    );
    o.monitor = Some(MonitorOptions {
        cadence: 1,
        searches: 100,
        trials: 5000,
        phases: None,
    });
    let on = curve(&m, &l, &s, fixed, &o, &mut DriverLimits::default());
    let j = &on.junctions[0];
    assert!(j.success);
    let mut point = DiagramSeed::from_result(j).unwrap();
    let p = point.pressure;
    point.pressure *= 1.0001;
    point.phases[2].density *= 0.9999;
    let independent = three_phase_point(
        &mut PounceBackend,
        &m,
        &point,
        fixed,
        1e-5,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(independent.success);
    let check = DiagramSeed::from_result(&independent).unwrap();
    same(check.pressure, p);
    for (a, b) in point.phases.iter().zip(check.phases) {
        same(a.composition[0], b.composition[0]);
    }
    let limit = point.phases[0].composition[0];
    let last_x = |arm: &CloudArm| {
        arm.trace
            .path
            .states
            .last()
            .unwrap()
            .state
            .as_ref()
            .unwrap()
            .phases[0]
            .composition[0]
    };
    assert!(last_x(&off.arms[1]) > limit);
    assert!(last_x(&on.arms[1]) <= limit);
    assert_eq!(on.arms[1].trace.status, Some(EventStatus::Located));
    eprintln!(
        "junction pressure {p}, x={limit}, trial calls {}",
        on.arms[1]
            .trace
            .path
            .arc
            .log
            .iter()
            .map(|a| a.trials)
            .sum::<usize>()
    );
    let incident = on.arms.iter().find(|a| a.incident == Some(0)).unwrap();
    assert_eq!(incident.seed.state.phases[1].kind, Liquid);
    assert!(incident.trace.incident_slope.is_some_and(|(s, e)| s > e));
    assert!(incident.points.len() > 1);
    let mut w = DriverLimits::default();
    w.remaining.attempts = used(&on.arms[0]) + used(&on.arms[1]) + 1;
    let prefix = curve(&m, &l, &s, fixed, &o, &mut w);
    assert!(prefix.exhausted.is_some());
    assert!(prefix.junctions[0].success);
    assert_eq!(prefix.arms.len(), 2);
}

// #468 Addendum 2. Synthetic homologues only, without packet qualification.
use epcsaft_props::surface::polymer::{
    Distribution, NumberDistribution, PolymerSpec, build_polymer,
};

fn schulz_zimm(nodes: usize) -> (HelmholtzModel, NumberDistribution, CloudCurve) {
    let expansion = build_polymer(
        &PolymerSpec {
            template: document(&[16.], 0.08),
            parent: "s1".into(),
            mass_unit: "kg/mol".into(),
            segments_per_mass: Some((50., "mol/kg".into())),
            repeat_mass: None,
        },
        &Distribution::SchulzZimm {
            mn: 0.32,
            dispersity: 1.01,
            nodes,
        },
    )
    .unwrap();
    let m = HelmholtzModel::new(build_parameters(&expansion.document).unwrap(), vec![]).unwrap();
    let l = lever(&m, &expansion.nodes.w);
    let s = seed(&m, &l, 0.24, 423., 5e7, [0.21, 0.29], 0.08);
    let mut o = options(0.185, 0.56);
    o.arc.options.max_steps = 1;
    o.max_branches = 1;
    let out = curve(
        &m,
        &l,
        &s,
        FixedSection::Temperature(423.),
        &o,
        &mut DriverLimits::default(),
    );
    let point = &out.arms[0].points[0];
    same(point.feed.xi, s.xi);
    same(point.temperature, s.state.temperature);
    assert!(point.shadow.xi > point.feed.xi);
    check_tilt(&expansion.nodes, &out.arms[0]);
    (m, expansion.nodes, out)
}

fn moments(mass: &[f64], numbers: &[f64]) -> [f64; 2] {
    let sum = |q| {
        mass.iter()
            .zip(numbers)
            .map(|(m, n)| n * m.powi(q))
            .sum::<f64>()
    };
    [sum(1) / sum(0), sum(2) / sum(1)]
}

fn check_tilt(q: &NumberDistribution, arm: &CloudArm) {
    let r = &arm.trace.path.states[0];
    let eps = r.compiled.inputs().policy.tolerances.row;
    let p = &r.state.as_ref().unwrap().phases;
    let gap = |i: usize| (p[1].composition[i + 1] / p[0].composition[i + 1]).ln();
    let mass = &q.masses;
    let last = mass.len() - 1;
    let b = (gap(last) - gap(0)) / (mass[last] - mass[0]);
    let mut tilted = vec![];
    let mut residual = 0_f64;
    for (i, &m) in mass.iter().enumerate() {
        let error = (gap(i) - gap(0) - b * (m - mass[0])).abs();
        assert!(error <= eps);
        residual = residual.max(error);
        tilted.push(q.x[i] * (b * m).exp());
    }
    // The common normalization of the tilted number weights cancels.
    let [mn, mw] = moments(mass, &tilted);
    let shadow = &arm.points[0].shadow;
    let errors = [shadow.mn / mn - 1., shadow.mw / mw - 1.];
    eprintln!("A29 N={} affine={residual:e} tilt={errors:?}", mass.len());
    assert!(
        errors
            .iter()
            .all(|x| x.abs() <= (2. * eps).exp_m1() + mass.len() as f64 * f64::EPSILON)
    );
}

#[test]
fn a17_and_a29_synthetic_schulz_zimm() {
    let (m, q, coarse) = schulz_zimm(5);
    let (_, _, fine) = schulz_zimm(10);
    let a = &coarse.arms[0].points[0];
    let b = &fine.arms[0].points[0];
    let delta = [
        a.pressure / b.pressure - 1.,
        a.shadow.mn / b.shadow.mn - 1.,
        a.shadow.mw / b.shadow.mw - 1.,
    ];
    eprintln!(
        "A17 P [Pa] {} vs {}, relative P, Mn, Mw {delta:?}",
        a.pressure, b.pressure
    );
    // Synthetic pressure uses the same-engine comparison. Only the shadow
    // moments use Addendum 2’s three-significant-figure reporting budget.
    same(a.pressure, b.pressure);
    assert!(delta[1..].iter().all(|x| x.abs() <= 5e-4));

    // A29(i): move into the gap along the original mass lever.
    let z = lever(&m, &q.w)
        .amounts((a.feed.xi + a.shadow.xi) / 2.)
        .unwrap()
        .0;
    let mut inputs = gibbs::inputs(&m, z.clone());
    inputs.specification.temperature = Intensive::Fixed(a.temperature);
    inputs.specification.pressure = Intensive::Fixed(a.pressure);
    let eps = inputs.policy.tolerances.row;
    let at = DiagramSeed::from_result(&coarse.arms[0].trace.path.states[0]).unwrap();
    let phase = |i: usize| {
        let mut f = gibbs::phase(Liquid, Free, &(0..z.len()).collect::<Vec<_>>());
        f.name = format!("L{i}");
        f.composition_guess = at.phases[i].composition.clone();
        f.packing_guess = Some(
            at.phases[i].density
                * m.packing_fraction_coefficient(a.temperature, &f.composition_guess)
                    .unwrap(),
        );
        f
    };
    let topology = DeclaredTopology::new(phase(0), vec![phase(1)]).unwrap();
    let c = gibbs::compile(&m, topology, inputs);
    let r = driver::try_solve_compiled(
        &c,
        &StartPoint::coordinates(cold_start(&c).unwrap()),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(
        r.success && r.requested_tolerance_met,
        "{:?} {:?}",
        r.failure,
        r.classified_residuals
    );
    let p = r.state.unwrap().phases;
    assert!(p.iter().all(|v| v.amount > 0.));
    assert!((p[0].composition[0] - z[0]) * (p[1].composition[0] - z[0]) < 0.);
    let totals: Vec<f64> = (0..z.len())
        .map(|i| p.iter().map(|v| v.amount * v.composition[i]).sum())
        .collect();
    let inventory: Vec<_> = totals.iter().zip(&z).map(|(n, x)| n - x).collect();
    let [mn, mw] = moments(&q.masses, &totals[1..]);
    let errors = [mn / q.moments.mn - 1., mw / q.moments.mw - 1.];
    eprintln!("A29 inventory={inventory:?} moments={errors:?}");
    assert!(inventory.iter().chain(&errors).all(|x| x.abs() <= eps));
}
