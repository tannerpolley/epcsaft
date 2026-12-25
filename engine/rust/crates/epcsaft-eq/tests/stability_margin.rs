//! Declared stationary margins on the normalized pressure chart (#726).
use AmountKind::Free;
use MarginRefusal::*;
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::{
    numerical_policy::{EQUILIBRIUM_ROW_RESIDUAL, SolverOption, SolverOptions},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eq::{
    compile::*,
    declared::*,
    driver::solve_compiled,
    stability::{TangentPlane, margin::*},
};
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily,
    actions::{ParameterActionDirection, PressureActionDirection as Direction, PropertyObservable},
    density::DensityBranch,
};
#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;
#[allow(dead_code)]
#[path = "common/held.rs"]
mod held;
#[allow(dead_code)]
mod diagrams {
    include!("common/diagrams.rs");
    pub(super) use vlle::c4;
}

fn same(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 + 1e-10 * b.abs(), "{a:e} vs {b:e}");
}

fn binary() -> HelmholtzModel {
    let model = gibbs::model(&[0, 0]);
    let mut options = SolverOptions::default();
    options.set(SolverOption::Density, 1e-12).unwrap();
    HelmholtzModel::with_options(
        model.parameters().clone(),
        vec![ActiveParameter {
            family: ParameterFamily::Kij,
            indices: vec![1, 2],
        }],
        None,
        options,
    )
    .unwrap()
}

fn direction(composition: &[f64]) -> Direction {
    Direction {
        composition: composition.to_vec(),
        ..Default::default()
    }
}

#[test]
fn polished_composition_is_smooth() {
    let m = binary();
    let at = flash(&m);
    let x = &at.phases[0].composition;
    let y = &at.phases[1].composition;
    let plane = TangentPlane::from_feed(&m, 150., 1e5, Liquid, x, Vapor).unwrap();
    // Two starts already satisfy the row stop but differ by more than the
    // process tolerance. A further correction must remove this seed dependence.
    let [a, b] = [-5e-12, 5e-12].map(|offset| {
        let start = [y[0] + offset, y[1] - offset];
        let raw = plane.evaluate(&start).unwrap();
        assert!(raw.residual() <= EQUILIBRIUM_ROW_RESIDUAL.value && raw.residual() > 1e-12);
        let margin =
            PhaseMargin::evaluate(&m, 150., 1e5, x, Liquid, Vapor, &[0, 1], &start).unwrap();
        let d = margin.first(&direction(&[1., -1.])).unwrap();
        let h = margin.second(&d, &d).unwrap();
        let w = margin.composition()[0];
        let residual = plane.evaluate(margin.composition()).unwrap().residual();
        eprintln!(
            "raw w={} residual={:e}, polished w={w} residual={residual:e}, dw={}, d2w={}",
            start[0],
            raw.residual(),
            d.action().composition[0],
            h.composition[0]
        );
        assert!(residual < 1e-12);
        [w, d.action().composition[0], h.composition[0]]
    });
    for (u, v) in a.into_iter().zip(b) {
        assert!((u - v).abs() <= 1e-12 * u.abs().max(1.));
    }
}

fn equilibrium(
    m: &HelmholtzModel,
    t: f64,
    p: Intensive,
    x: &[f64],
    a: PhaseSpec,
    b: PhaseSpec,
) -> PhasePoint {
    let mut input = gibbs::inputs(m, x.to_vec());
    input.specification.temperature = Intensive::Fixed(t);
    input.specification.pressure = p;
    let c = gibbs::compile(m, DeclaredTopology::new(a, vec![b]).unwrap(), input);
    let r = solve_compiled(&c).unwrap();
    assert!(r.success, "{:?} residual {}", r.failure, r.residual_norm);
    r.state.unwrap()
}

fn phases(w: &[f64], pin: bool) -> (PhaseSpec, PhaseSpec) {
    let mut a = gibbs::phase(Liquid, Free, &[0, 1]);
    a.composition_guess = vec![0.1, 0.9];
    let mut b = gibbs::phase(
        Vapor,
        if pin { AmountKind::Pinned(0.) } else { Free },
        &[0, 1],
    );
    b.composition_guess = w.to_vec();
    (a, b)
}

fn flash(m: &HelmholtzModel) -> PhasePoint {
    let (a, b) = phases(&[0.95, 0.05], false);
    equilibrium(m, 150., Intensive::Fixed(1e5), &[0.5, 0.5], a, b)
}

#[test]
fn flash_and_dew() {
    let m = binary();
    let at = flash(&m);
    let x = &at.phases[0].composition;
    let y = &at.phases[1].composition;
    let point =
        PhaseMargin::evaluate(&m, 150., 1e5, x, Liquid, Vapor, &[0, 1], &[0.9, 0.1]).unwrap();
    eprintln!(
        "flash x={x:?}, y={y:?}, tau={} w={:?}",
        point.tau(),
        point.composition()
    );
    assert!(point.tau().abs() <= EQUILIBRIUM_ROW_RESIDUAL.value);
    for (&a, &b) in point.composition().iter().zip(y) {
        same(a, b);
    }
    for factor in [0.99, 1.01] {
        let dew =
            PhaseMargin::evaluate(&m, 150., 1e5 * factor, y, Vapor, Liquid, &[0, 1], x).unwrap();
        eprintln!("dew factor={factor} tau={}", dew.tau());
        assert!(dew.tau() * (factor - 1.) < 0.);
    }
}

fn co2_n2() -> HelmholtzModel {
    // Gross 2005 Table A1, literature Q, as in the neutral bubble cross-check.
    use epcsaft_props::surface::{ParameterDocument, ParameterEntry, build_parameters};
    let mut d = ParameterDocument {
        component_ids: vec!["carbon-dioxide".into(), "nitrogen".into()],
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "quadrupole-quadrupole".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for (field, values, unit) in [
        ("charge_number", [0., 0.], "elementary-charge"),
        ("molar_mass", [44.01, 28.01], "gram / mole"),
        ("segment_count", [1.5131, 1.1504], "dimensionless"),
        ("sigma_constant", [3.1869, 3.3848], "angstrom"),
        ("dispersion_energy_over_k", [163.33, 91.4], "kelvin"),
        ("quadrupole_moment", [4.4, 1.43], "debye * angstrom"),
        ("quadrupole_count", [1., 1.], "dimensionless"),
    ] {
        for (i, magnitude) in values.into_iter().enumerate() {
            d.entries.push(ParameterEntry {
                identity: format!("{field}/{i}"),
                field: field.into(),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            });
        }
    }
    d.entries.push(ParameterEntry {
        identity: "k".into(),
        field: "k_ij".into(),
        index: vec![0, 1],
        magnitude: 0.,
        unit: "dimensionless".into(),
    });
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}

#[test]
fn bubble_and_partial_volumes() {
    let m = co2_n2();
    let x = [0.95, 0.05];
    let (mut a, b) = phases(&[0.35, 0.65], true);
    a.composition_guess = x.to_vec();
    let at = equilibrium(&m, 240., Intensive::Free(Some(5.15e6)), &x, a, b);
    let p = at.pressure;
    let run = |factor| {
        PhaseMargin::evaluate(
            &m,
            240.,
            p * factor,
            &x,
            Liquid,
            Vapor,
            &[0, 1],
            &[0.4, 0.6],
        )
        .unwrap()
    };
    let center = run(1.);
    let (lo, hi) = (run(0.99).tau(), run(1.01).tau());
    eprintln!("CO2 bubble P={p} tau={lo},{},{hi}", center.tau());
    assert!(lo < 0. && hi > 0. && center.tau().abs() <= EQUILIBRIUM_ROW_RESIDUAL.value);
    let volumes = |x: &[f64], branch| {
        m.state_at_pressure(240., p, x, branch, None, true, false, Default::default())
            .unwrap()
            .partial_molar_volume
            .unwrap()
    };
    let w = center.composition();
    let l = volumes(&x, DensityBranch::Liquid);
    let v = volumes(w, DensityBranch::Vapor);
    let dp = Direction {
        pressure: 1.,
        ..direction(&[0.; 2])
    };
    let dtau = center.first(&dp).unwrap().action().tau;
    let expected = (0..2)
        .map(|i| w[i] * (v[i].unwrap() - l[i].unwrap()))
        .sum::<f64>()
        / (R * 240.);
    eprintln!("P*d_taup={} vs {}", p * dtau, p * expected);
    same(p * dtau, p * expected);
}

#[test]
fn liquid_tie_line() {
    let m = diagrams::c4();
    let mut a = gibbs::phase(Liquid, Free, &[0, 1]);
    let mut b = a.clone();
    b.name = "organic".into();
    a.composition_guess = vec![0.99936, 0.00064];
    b.composition_guess = vec![0.31960, 0.68040];
    let at = equilibrium(&m, 298.15, Intensive::Fixed(1e5), &[0.5, 0.5], a, b);
    let x = at.phases[1].composition[0];
    for delta in [-1e-3, 1e-3] {
        let point = PhaseMargin::evaluate(
            &m,
            298.15,
            1e5,
            &[x + delta, 1. - x - delta],
            Liquid,
            Liquid,
            &[0, 1],
            &at.phases[0].composition,
        )
        .unwrap();
        eprintln!("LLE endpoint={x} delta={delta} tau={}", point.tau());
        assert!(point.tau() * delta < 0.);
    }
}

#[test]
fn brine_bubble_and_projected_actions() {
    let m = held::chlorides(1);
    let x = [0.96, 0.02, 0.02];
    let a = gibbs::phase(Liquid, Free, &[0, 1, 2]);
    let b = gibbs::phase(Vapor, AmountKind::Pinned(0.), &[0]);
    let at = equilibrium(&m, 298.15, Intensive::Free(Some(3000.)), &x, a, b);
    let dry = [1., 0., 0.];
    for factor in [0.99, 1.01] {
        let p = at.pressure * factor;
        let point = PhaseMargin::evaluate(&m, 298.15, p, &x, Liquid, Vapor, &[0], &[1.]).unwrap();
        let phi = |u: &[f64], branch| {
            m.pressure_actions(
                298.15,
                p,
                u,
                branch,
                &[PropertyObservable::LogFugacityCoefficient],
                &[],
            )
            .unwrap()
            .results[0]
                .value
                .unwrap()
        };
        let expected = phi(&dry, DensityBranch::Vapor) - x[0].ln() - phi(&x, DensityBranch::Liquid);
        eprintln!(
            "Held bubble={} factor={factor} tau={} reference={expected}",
            at.pressure,
            point.tau()
        );
        assert!((point.tau() - expected).abs() <= 1e-12 && point.tau() * (factor - 1.) > 0.);
        assert_eq!(point.value(2).unwrap_err().refusal, InactiveSupport);
        let z = [0., 1., -1.];
        let g = [0, 1, 2].map(|i| {
            let tangent = [0, 1, 2].map(|j| f64::from(i == j) - z[i] * z[j] / 2. - x[j]);
            let d = point.first(&direction(&tangent)).unwrap();
            let h = point.second(&d, &d).unwrap();
            assert_eq!(d.action().composition, [0.; 3]);
            assert_eq!(h.composition, [0.; 3]);
            same(h.tau, h.bordered_tau);
            d.action().tau
        });
        for v in [z, x] {
            let dot = [0, 1, 2].map(|i| v[i] * g[i]);
            assert!(
                dot.iter().sum::<f64>().abs() <= 1e-10 * dot.iter().map(|a| a.abs()).sum::<f64>()
            );
        }
    }
}

fn rows(a: &MarginAction) -> [f64; 3] {
    same(a.tau, a.bordered_tau);
    same(a.composition.iter().sum(), 0.);
    [a.tau, a.composition[0], a.composition[1]]
}

fn ladder(exact: [f64; 3], stencils: [[f64; 3]; 3], floor: f64) -> f64 {
    let mut worst = 0_f64;
    for (i, v) in exact.into_iter().enumerate() {
        let [coarse, middle, fine] = stencils.map(|u| u[i]);
        let change = (fine - middle).abs();
        let allowance = 2. * change / 3. + floor;
        assert!(
            change <= (middle - coarse).abs() + floor * 1.5
                && allowance < fine.abs()
                && (fine - v).abs() <= allowance,
            "row={i} exact={v:e}, ladder={coarse:e},{middle:e},{fine:e}, allowance={allowance:e}"
        );
        worst = worst.max((fine - v).abs() / allowance);
    }
    worst
}

#[test]
fn normalized_chart_ladders() {
    let m = binary();
    let scales = [2., 20000., 0.01, 0.005];
    let run = |u: [f64; 4]| {
        let m = m.with_active_values(&[u[3] * scales[3]]).unwrap();
        let x = 0.2 + u[2] * scales[2];
        PhaseMargin::evaluate(
            &m,
            200. + u[0] * scales[0],
            1e6 + u[1] * scales[1],
            &[x, 1. - x],
            Liquid,
            Vapor,
            &[0, 1],
            &[0.8, 0.2],
        )
        .unwrap()
    };
    let zero = direction(&[0.; 2]);
    let axes = [
        Direction {
            temperature: scales[0],
            ..zero.clone()
        },
        Direction {
            pressure: scales[1],
            ..zero.clone()
        },
        direction(&[scales[2], -scales[2]]),
        Direction {
            parameter: vec![ParameterActionDirection {
                coordinate: m.active_parameters()[0].clone(),
                value: scales[3],
            }],
            ..zero
        },
    ];
    let center = run([0.; 4]);
    let first = axes.map(|d| center.first(&d).unwrap());
    let mut worst = 0_f64;
    for i in 0..4 {
        for j in i..=4 {
            let exact = if j == 4 {
                rows(first[i].action())
            } else {
                rows(&center.second(&first[i], &first[j]).unwrap())
            };
            // Slice 8 double-centered stencil, with the normalized operand floor
            // propagated through each difference independently.
            let stencils = [1., 0.5, 0.25].map(|h| {
                let at = |a: f64, b: f64| {
                    let mut u = [0.; 4];
                    u[i] += a * h;
                    if j != 4 {
                        u[j] += b * h;
                    }
                    let p = run(u);
                    [p.tau(), p.composition()[0], p.composition()[1]]
                };
                let diff = |a: [f64; 3], b: [f64; 3]| [0, 1, 2].map(|r| (a[r] - b[r]) / (2. * h));
                if j == 4 {
                    diff(at(1., 0.), at(-1., 0.))
                } else {
                    diff(
                        diff(at(1., 1.), at(1., -1.)),
                        diff(at(-1., 1.), at(-1., -1.)),
                    )
                }
            });
            worst = worst.max(ladder(exact, stencils, if j == 4 { 4e-12 } else { 16e-12 }));
        }
    }
    eprintln!("max fraction of ladder allowance {worst}");
}

#[test]
fn trace_curvature_and_one_sided_limit() {
    let m = gibbs::model(&[0, 0, 0]);
    // Omit the third neutral to keep the trial distinct as x[1] vanishes.
    let run = |h: f64| {
        let x = [0.7 * (1. - h), h, 0.3 * (1. - h)];
        let point = if h == 0. {
            PhaseMargin::evaluate(&m, 350., 1e6, &x, Vapor, Vapor, &[0], &[1.])
        } else {
            PhaseMargin::evaluate(&m, 350., 1e6, &x, Vapor, Vapor, &[0, 1], &[0.9, 0.1])
        }
        .unwrap();
        let first = point.first(&direction(&[-x[0], 1. - x[1], -x[2]])).unwrap();
        let limit = first.action().tau
            + if h == 0. {
                0.
            } else {
                point.composition()[1] / h
            };
        let a = point.first(&direction(&[-1., 1., 0.])).unwrap();
        (limit, rows(&point.second(&a, &a).unwrap()))
    };
    let [a, b, c, d] = [1e-4, 1e-5, 1e-8, 1e-12].map(|h| run(h).1);
    eprintln!("trace hessians {a:?},{b:?},{c:?},{d:?}");
    for i in 0..3 {
        let slope = (a[i] - b[i]).abs() / 9e-5;
        assert!((c[i] - d[i]).abs() <= 1e-10 * d[i].abs() + 1e-8 * slope);
    }
    let limit = run(0.).0;
    let [coarse, mid, fine] = [1e-5, 5e-6, 2.5e-6].map(|h| run(h).0);
    eprintln!("one sided {limit} vs {coarse},{mid},{fine}");
    assert!((fine - limit).abs() <= (mid - coarse).abs() / 2. + 1e-12);
}

#[test]
fn crossing_hessian_column() {
    let m = binary();
    let at = flash(&m);
    let run = |delta: f64| {
        PhaseMargin::evaluate(
            &m,
            150.,
            1e5 * (1. + delta),
            &at.phases[0].composition,
            Liquid,
            Vapor,
            &[0, 1],
            &[0.9, 0.1],
        )
        .unwrap()
    };
    let center = run(0.);
    let pressure = Direction {
        pressure: 1e5,
        ..direction(&[0.; 2])
    };
    let dp = center.first(&pressure).unwrap();
    for axis in [
        Direction {
            temperature: 1.,
            ..direction(&[0.; 2])
        },
        pressure,
        direction(&[1., -1.]),
        Direction {
            parameter: vec![ParameterActionDirection {
                coordinate: m.active_parameters()[0].clone(),
                value: 1.,
            }],
            ..direction(&[0.; 2])
        },
    ] {
        let exact = rows(&center.second(&dp, &center.first(&axis).unwrap()).unwrap());
        let values = [0.02, 0.01, 0.005].map(|h| {
            let [plus, minus] = [h, -h].map(|v| rows(run(v).first(&axis).unwrap().action()));
            [0, 1, 2].map(|i| (plus[i] - minus[i]) / (2. * h))
        });
        eprintln!(
            "crossing column {exact:?}, max allowance fraction {}",
            ladder(exact, values, 1e-12 / 0.005)
        );
    }
}

#[test]
fn refusal_precedence() {
    let m = held::chlorides(1);
    let x = [0.96, 0.02, 0.02];
    let run = |t, x: &[f64], s: &[usize], w: &[f64]| {
        PhaseMargin::evaluate(&m, t, 3000., x, Liquid, Vapor, s, w)
            .unwrap_err()
            .refusal
    };
    for (s, w) in [
        (&[][..], &[][..]),
        (&[1, 1], &[1., 1.]),
        (&[3], &[1.]),
        (&[1], &[0.]),
    ] {
        assert_eq!(run(-1., &x, s, w), InvalidSupport);
    }
    assert_eq!(run(-1., &x, &[1], &[1.]), ChargedTrialSupport);
    assert_eq!(run(-1., &x, &[0], &[1.]), InvalidInput);
    for x in [
        [1., 0.1, 0.],
        [0.9, 0.1, 0.],
        [0., 0., 0.],
        [1.2, -0.1, -0.1],
    ] {
        assert_eq!(run(298.15, &x, &[0], &[1.]), InvalidInput);
    }
    assert_eq!(
        run(298.15, &[0., 0.5, 0.5], &[0], &[1.]),
        ParentSupportAbsent
    );
    let m = binary();
    let x = [0.2, 0.8];
    let status = |p, parent, trial| {
        PhaseMargin::evaluate(&m, 150., p, &x, parent, trial, &[0, 1], &x)
            .unwrap_err()
            .refusal
    };
    assert_eq!(status(1e5, Liquid, Liquid), ReturnedToParent);
    assert_eq!(status(1e8, Vapor, Liquid), ParentBranchMismatch);
    assert_eq!(status(1e8, Liquid, Vapor), TrialBranchMismatch);
}

#[test]
fn near_critical_value_survives_derivative_refusal() {
    // #723 C2 ethanol/butane critical point. A small offset along the
    // flat tangent is outside the coincidence distance.
    let m = diagrams::gross(&[0, 2]);
    let x = [0.5, 0.5];
    let run = |offset: f64| {
        PhaseMargin::evaluate(
            &m,
            468.3269228816098,
            6263253.226963902,
            &x,
            Liquid,
            Liquid,
            &[0, 1],
            &[0.5 + offset, 0.5 - offset],
        )
    };
    assert_eq!(run(0.).unwrap_err().refusal, ReturnedToParent);
    // Use an offset above the coincidence distance and inside the
    // derivative refusal band on this EOS branch.
    let q = run(1.5e-6).unwrap();
    let tau = q.value(0).unwrap();
    let Err(e) = q.first(&direction(&[1., -1.])) else {
        panic!("expected an ill-conditioned tangent")
    };
    eprintln!("critical w={:?} tau={tau} {e:?}", q.composition());
    assert_eq!(e.refusal, IllConditioned);
    assert_eq!(q.value(0).unwrap(), tau);
    assert!(tau.abs() <= EQUILIBRIUM_ROW_RESIDUAL.value);
}

#[test]
fn stationary_saddle() {
    // A liquid between the two minima on the water/pentanol tie line.
    let m = diagrams::c4();
    let x = [0.31960, 0.68040];
    let plane = TangentPlane::from_feed(&m, 298.15, 1e5, Liquid, &x, Liquid).unwrap();
    let slope = |u: f64| {
        let q = plane.evaluate(&[u, 1. - u]).unwrap();
        (q.gradient[0] - q.gradient[1], q.tpd)
    };
    let (mut l, mut r) = (0.5, 0.99);
    assert!(slope(l).0 > 0. && slope(r).0 < 0.);
    for _ in 0..f64::MANTISSA_DIGITS {
        let c = (l + r) / 2.;
        if slope(c).0 > 0. {
            l = c;
        } else {
            r = c;
        }
    }
    let scale = (-slope(l).1).exp();
    let start = [l * scale, (1. - l) * scale];
    eprintln!("saddle w={l}, slope={:?}", slope(l));
    assert_eq!(
        PhaseMargin::evaluate(&m, 298.15, 1e5, &x, Liquid, Liquid, &[0, 1], &start)
            .unwrap_err()
            .refusal,
        TrialSaddle
    );
}

#[test]
fn trial_failures_precede_opposite_side() {
    let m = binary();
    let trial = |p| {
        PhaseMargin::evaluate(&m, 150., p, &[0.99, 0.01], Liquid, Vapor, &[1], &[1.]).unwrap_err()
    };
    // At the lower pressure only a liquid root is available. At the
    // higher pressure pure ethane leaves the admissible density interval.
    assert_eq!(trial(3e9).refusal, TrialBranchMismatch);
    let unavailable = trial(4e9);
    eprintln!("high pressure {unavailable:?}");
    assert_eq!(unavailable.refusal, TrialDensityUnavailable);
    let lost = PhaseMargin::evaluate(
        &m,
        150.,
        1e5,
        &[1., f64::from_bits(1)],
        Liquid,
        Vapor,
        &[0, 1],
        &[0.5, 0.5],
    )
    .unwrap_err();
    assert_eq!(lost.refusal, TrialSupportLost);
    // In this restricted trial the subnormal amount must change by a
    // nonintegral multiple of its spacing to satisfy the stationarity row.
    let m = gibbs::model(&[0, 0, 0]);
    let trial = |h| {
        PhaseMargin::evaluate(
            &m,
            150.,
            1e7,
            &[0.3, h, 0.7 - h],
            Liquid,
            Vapor,
            &[0, 1],
            &[0.3, 0.7],
        )
        .unwrap_err()
    };
    assert_eq!(trial(1e-8).refusal, TrialBranchMismatch);
    let capped = trial(1e-317);
    eprintln!("subnormal {capped:?}");
    assert_eq!(capped.refusal, TrialUnconverged);
}

#[test]
fn ideal_restricted_support_trace() {
    let mut p = epcsaft_core::Parameters::default();
    let f = std::sync::Arc::make_mut(&mut p.fixed);
    f.ideal_gas = true;
    f.molar_mass_kg_per_mol = vec![0.018; 3];
    f.charge_number = vec![0; 3];
    let m = HelmholtzModel::new(p, vec![]).unwrap();
    for h in [1e-8, 1e-12] {
        let x = [0.7, h, 0.3 - h];
        let s = x[0] + h;
        let run = |parent, trial| {
            PhaseMargin::evaluate(&m, 300., 1e5, &x, parent, trial, &[1, 0], &[0.1, 0.9])
        };
        let point = run(Vapor, Vapor).unwrap();
        same(point.tau(), -s.ln());
        let a = point.first(&direction(&[0., 1., -1.])).unwrap();
        let exact = 2. * x[0] / s.powi(3);
        let actual = rows(&point.second(&a, &a).unwrap());
        eprintln!("ideal trace {h:e}: {actual:?}");
        for (v, want) in actual.into_iter().zip([1. / s.powi(2), exact, -exact]) {
            assert!((v / want - 1.).abs() <= 1e-10);
        }
        assert_eq!(
            run(Vapor, Liquid).unwrap_err().refusal,
            TrialDensityUnavailable
        );
        assert_eq!(
            run(Liquid, Vapor).unwrap_err().refusal,
            ParentDensityUnavailable
        );
    }
}
