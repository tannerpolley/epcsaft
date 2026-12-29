//! Opt-in searches on the same declared states and grid as Full.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::{
    Jet, Parameters, Scalar,
    implicit::Lanes,
    interval::Interval as I,
    jet::StateJet,
    numerical_policy::{CLOSE_PACKING_FRACTION, EQUILIBRIUM_ROW_RESIDUAL},
    parameters::PolarFamily,
};
use epcsaft_eos::helmholtz::enclosure::Neutral;
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::{DriverLimits, EquilibriumResult, solve_compiled},
    nlp::PounceBackend,
    problem::*,
    stability::*,
};
use epcsaft_props::{
    DerivativeOrder, HelmholtzModel,
    density::{DensityBranch, DensityRequest},
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
use std::sync::Arc;
#[path = "common/gibbs.rs"]
#[allow(dead_code)]
mod gibbs;
#[path = "common/vlle.rs"]
#[allow(dead_code)]
mod vlle;
use gibbs::*;

fn neutral(n: usize) -> HelmholtzModel {
    if n <= 2 {
        return model(&vec![0; n]);
    }
    let mut d = ParameterDocument {
        component_ids: (0..n).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..n {
        for (field, magnitude, unit) in [
            ("charge_number", 0., "elementary-charge"),
            ("segment_count", 1. + 0.3 * i as f64, "dimensionless"),
            ("sigma_constant", 3.4 + 0.1 * i as f64, "angstrom"),
            ("dispersion_energy_over_k", 150. + 20. * i as f64, "kelvin"),
            ("molar_mass", 18., "gram / mole"),
        ] {
            d.entries.push(ParameterEntry {
                identity: format!("{field}/{i}"),
                field: field.into(),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            });
        }
        for j in 0..i {
            d.entries.push(ParameterEntry {
                identity: format!("k{i},{j}"),
                field: "k_ij".into(),
                index: vec![i, j],
                magnitude: 0.05,
                unit: "dimensionless".into(),
            });
        }
    }
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}

#[test]
fn branches_and_elementary_enclosures() {
    type J = Jet<I, 2>;
    let a = J::seed(I::new(-1., 2.), &[I::ONE]);
    let b = J::select_less(a, J::ZERO, || -a, || a);
    assert!(
        b.get(0).contains(2.)
            && b.get(0).contains(1.)
            && b.get(1).contains(-1.)
            && b.get(1).contains(1.)
    );
    assert_eq!(f64::select_less(1., 2., || 3., || panic!()), 3.);
    for x in [f64::from_bits(1), 1e-300, 0.001, 0.5, 1., 2., 500., 1e300] {
        assert!(I::point(x).log().contains(x.ln()));
        assert!(I::point(x).sqrt().contains(x.sqrt()));
    }
    for x in [-750., -700., -2., 0., 0.5, 700.] {
        assert!(I::point(x).exp().contains(x.exp()));
    }
    let p = J::seed(I::new(-3., -2.), &[I::ONE]).pow(J::from_f64(2.));
    assert!(p.get(0).contains(9.) && p.get(1).contains(-4.) && p.get(1).contains(-6.));
    assert!(!a.abs().is_finite() && !(I::ONE / I::new(-1., 1.)).is_finite());
}

#[test]
fn ten_thousand_shared_residual_enclosures() {
    let mut seed = 3383_u64;
    let mut random = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let mut count = 0;
    let mut checks = 0;
    for n in 1..=3 {
        let mut p = neutral(n).parameters().clone();
        for i in 0..n {
            for j in 0..n {
                if i != j {
                    p.k_ij[i * n + j] = -0.1;
                    p.l_ij[i * n + j] = 0.07;
                }
            }
        }
        let model = HelmholtzModel::new(p, vec![]).unwrap();
        for k in 0..800 {
            let t = 110. + 400. * random();
            let chart = Neutral::new(t, model.parameters()).unwrap();
            // Pick the all-high corner inside the ceiling, so every corner
            // and every interior sample is feasible, without rejection.
            let eta = match k % 8 {
                0 => 1e-12,
                1 => CLOSE_PACKING_FRACTION.value * (1. - 1e-8),
                _ => 0.73 * random(),
            };
            let weights: Vec<_> = (0..n).map(|_| 0.01 + random()).collect();
            let total = weights.iter().sum::<f64>();
            let bounds: Vec<_> = chart
                .packing()
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    let high = eta * weights[i] / (total * p.upper());
                    let low = match k % 5 {
                        0 if i == 0 && n > 1 => 0.,
                        1 => high * 0.9999,
                        2 => high * 1e-10,
                        _ => high * random(),
                    };
                    I::new(low, high)
                })
                .collect();
            let a = chart.residual(&bounds).unwrap();
            for sample in 0..(1 << n) + 2 {
                let r: Vec<_> = bounds
                    .iter()
                    .enumerate()
                    .map(|(i, v)| {
                        if sample >= 1 << n {
                            (v.lower() + random() * (v.upper() - v.lower()))
                                .clamp(v.lower(), v.upper())
                        } else if sample & (1 << i) == 0 {
                            v.lower()
                        } else {
                            v.upper()
                        }
                    })
                    .collect();
                let order = if r.contains(&0.) {
                    DerivativeOrder::Value
                } else {
                    DerivativeOrder::IsothermalPhaseHessian
                };
                let e = model.evaluate(t, 1., &r, order).unwrap();
                let width = e.gradient.len();
                let mut check = |v: I, y: f64| {
                    assert!(
                        v.is_finite() && y.is_finite() && v.contains(y),
                        "n={n} k={k} t={t} box={bounds:?} rho={r:?} {v:?} misses {y}"
                    );
                    checks += 1;
                };
                check(a.center(), e.value);
                if width > 0 {
                    for i in 0..n {
                        check(a.get(i + 1), e.gradient[i + 2]);
                        for j in 0..n {
                            check(
                                a.get(StateJet::<I, 10>::pair_lane(i, j).unwrap()),
                                e.hessian[(i + 2) * width + j + 2],
                            );
                        }
                    }
                }
                count += 1;
            }
        }
        let vacuum = Neutral::new(300., model.parameters())
            .unwrap()
            .residual(&vec![I::new(0., 1.); n])
            .unwrap();
        assert!(
            vacuum.center().contains(0.)
                && (1..=n).all(|i| vacuum.get(i).is_finite() && vacuum.get(i).contains(0.))
        );
    }
    eprintln!("{count} points, {checks} containment checks");
    assert!(count >= 10_000);
}

#[test]
fn analytic_ideal_global_minimum_and_exact_box_ranges() {
    let mut p = Parameters::default();
    let f = Arc::make_mut(&mut p.fixed);
    f.ideal_gas = true;
    f.molar_mass_kg_per_mol = vec![0.018; 2];
    f.charge_number = vec![0; 2];
    let model = HelmholtzModel::new(p, vec![]).unwrap();
    let parent = CertifiedParent::exact(300., 1e5, &[0.25, 0.75], 40.);
    assert!(matches!(
        stability_test_certified(
            &model,
            &parent,
            &CertifiedOptions {
                boxes: 1,
                candidates: &[]
            }
        ),
        CertifiedOutcome::CertifiedStable {
            lower_bound: 0.,
            delta: 0.,
            ..
        }
    ));
    let reference = [1., 3.];
    for i in 0..12 {
        for j in 0..12 {
            let rho = [i, j].map(|v| I::new(v as f64 * 0.5, v as f64 * 0.5 + 1.));
            let range = ideal_distance(&rho, &reference.map(I::point));
            let (mut low, mut high) = (0., 0.);
            for (&v, &s) in rho.iter().zip(&reference) {
                let f = |t: f64| if t == 0. { s } else { t * (t / s).ln() - t + s };
                low += f(s.clamp(v.lower(), v.upper()));
                high += f(v.lower()).max(f(v.upper()));
            }
            assert!(
                range.is_finite() && range.contains(low) && range.contains(high),
                "{range:?} {low} {high}"
            );
        }
    }
}

fn two_liquids() -> (HelmholtzModel, CompiledSystem, EquilibriumResult) {
    let mut p = neutral(2).parameters().clone();
    p.k_ij[1] = 0.5;
    p.k_ij[2] = 0.5;
    let model = HelmholtzModel::new(p, vec![]).unwrap();
    let mut a = inputs(&model, vec![1., 1.]);
    a.specification.temperature = Intensive::Fixed(135.);
    let c = compile(&model, one(2), a);
    let r = solve_compiled(&c).unwrap();
    assert!(r.success, "{:?}", r.failure);
    (model, c, r)
}
const GRID_DENOMINATOR: u64 = 32;
fn grid_min(c: &CompiledSystem, r: &EquilibriumResult) -> StabilityTrial {
    let options = StabilityOptions {
        trials: Some(vec![phase(Liquid, Free, &[0, 1])]),
        grid: Some(GridOptions {
            denominator: GRID_DENOMINATOR,
            ceiling: 64,
            refine: true,
        }),
        ..Default::default()
    };
    let grid = stability_test(
        &mut PounceBackend,
        c,
        r,
        &options,
        &mut DriverLimits::default(),
    )
    .unwrap();
    let best = &grid.trials[grid.refinements[0].1];
    assert!(
        best.resolved_descent && best.quantities["tpd_over_rt"] < 0.,
        "{best:?}"
    );
    best.clone()
}
#[test]
fn finite_global_recovers_refined_basin_from_the_central_start() {
    let (_, c, r) = two_liquids();
    let reference = grid_min(&c, &r);
    let mut options = GlobalStabilityOptions {
        full: StabilityOptions {
            trials: Some(vec![phase(Liquid, Free, &[0, 1])]),
            trial_budget: Some(1),
            ..Default::default()
        },
        restarts: 8,
        iterations: 2048,
        evaluations: 4096,
    };
    let complete = stability_test(
        &mut PounceBackend,
        &c,
        &r,
        &StabilityOptions {
            trial_budget: None,
            ..options.full.clone()
        },
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(complete.trials.len(), 3);
    assert!(
        complete
            .trials
            .iter()
            .all(|v| v.quantities["reconstructed_stationarity_residual"]
                <= EQUILIBRIUM_ROW_RESIDUAL.value)
    );
    let best = complete
        .witnesses()
        .min_by(|a, b| a.quantities["tpd_over_rt"].total_cmp(&b.quantities["tpd_over_rt"]))
        .unwrap();
    assert_eq!(best.seed, "near-pure-0");
    let original = stability_test(
        &mut PounceBackend,
        &c,
        &r,
        &options.full,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(original.trials.len(), 1);
    assert_eq!(original.trials[0].seed, "positive-neutral-base");
    assert!(original.witnesses().next().is_none());
    let run = |o: &GlobalStabilityOptions| {
        stability_test_global(&mut PounceBackend, &c, &r, o, &mut DriverLimits::default()).unwrap()
    };
    let global = run(&options);
    assert_eq!(
        global.full.trials[0].quantities,
        original.trials[0].quantities
    );
    // Grid refinement preserves the sampled support. Its endpoint is a
    // pure face, whereas the missing Full seed optimizes both components.
    // Require the same grid cell, no higher TPD, and the actual stationary
    // composition of the removed start under the full support.
    let recovered = global
        .additional_witnesses
        .iter()
        .find(|v| {
            (v.composition[0] - reference.composition[0]).abs() < 1. / GRID_DENOMINATOR as f64
                && v.quantities["tpd_over_rt"] <= reference.quantities["tpd_over_rt"]
        })
        .unwrap();
    assert!((recovered.composition[0] - best.composition[0]).abs() <= 1e-10);
    assert!(
        (recovered.quantities["tpd_over_rt"] - best.quantities["tpd_over_rt"]).abs()
            <= 1e-10 * best.quantities["tpd_over_rt"].abs()
    );
    for (i, v) in global.additional_witnesses.iter().enumerate() {
        assert!(global.additional_witness_optimizer(i).is_none());
        assert!(
            v.resolved_descent
                && v.quantities["split_delta_g_over_rt"]
                    < -v.quantities["split_error_estimate_over_rt"]
        );
        assert!(
            v.raw_residuals
                .iter()
                .all(|g| g.abs() <= EQUILIBRIUM_ROW_RESIDUAL.value)
        );
    }
    eprintln!(
        "grid {:?}, global {:?}, restarts {}, evaluations {}",
        reference.composition,
        global
            .additional_witnesses
            .iter()
            .map(|v| &v.composition)
            .collect::<Vec<_>>(),
        global.restarts,
        global.evaluations
    );
    options.evaluations = 1;
    let limited = run(&options);
    assert!(
        limited.exhausted && limited.evaluations == 1 && limited.additional_witnesses.is_empty()
    );
    options.evaluations = 4096;
    options.iterations = 1;
    let limited = run(&options);
    assert!(
        limited.exhausted && limited.iterations == 1 && limited.additional_witnesses.is_empty()
    );
    options.restarts = 0;
    assert_eq!(run(&options).restarts, 0);
}

#[test]
fn negative_liquid_point_includes_verified_plane() {
    let (model, c, r) = two_liquids();
    let best = grid_min(&c, &r);
    let rho = best.quantities["molar_density_mol_m3"];
    let point: Vec<_> = best.composition.iter().map(|x| x * rho).collect();
    let at = r.state.as_ref().unwrap();
    let parent = CertifiedParent::exact(
        at.temperature,
        at.pressure,
        &[0.5, 0.5],
        at.phases[0].volume.recip(),
    );
    let outcome = stability_test_certified(
        &model,
        &parent,
        &CertifiedOptions {
            boxes: 1,
            candidates: std::slice::from_ref(&point),
        },
    );
    eprintln!("negative {outcome:?}");
    assert!(
        matches!(outcome,CertifiedOutcome::CertifiedUnstable{rho,distance} if rho==point && distance.upper()<0. && distance.is_finite())
    );
}
#[test]
fn pure_nonideal_requires_all_boxes_and_verified_parent() {
    let m = neutral(1);
    let density = m
        .density_root(
            300.,
            1e5,
            &[1.],
            DensityRequest {
                branch: DensityBranch::Vapor,
                ..Default::default()
            },
        )
        .unwrap()
        .molar_density;
    let parent = CertifiedParent::exact(300., 1e5, &[1.], density);
    let test = |boxes| {
        stability_test_certified(
            &m,
            &parent,
            &CertifiedOptions {
                boxes,
                candidates: &[],
            },
        )
    };
    let small = test(1);
    eprintln!("small {small:?}");
    assert!(
        matches!(small,CertifiedOutcome::Undecided{remaining_boxes,lower_bound} if remaining_boxes>0&&lower_bound.is_finite()&&lower_bound<0.)
    );
    let full = test(4096);
    eprintln!("full {full:?}");
    assert!(
        matches!(full,CertifiedOutcome::CertifiedStable{lower_bound,delta,..} if lower_bound>=-delta && delta<1e-8)
    );
    for bad in [
        CertifiedParent::exact(300., 1e5, &[1.], 1e12),
        CertifiedParent::exact(300., 1e5, &[0.], density),
        CertifiedParent::exact(300., 1e5, &[1., 1.], density),
    ] {
        assert!(matches!(
            stability_test_certified(
                &m,
                &bad,
                &CertifiedOptions {
                    boxes: 1,
                    candidates: &[]
                }
            ),
            CertifiedOutcome::InvalidInput
        ));
    }
}

#[test]
fn chemistry_and_dimension_refusals() {
    let mut p = neutral(1).parameters().clone();
    p.dipole_moment_dipole_unit = vec![1.];
    let f = Arc::make_mut(&mut p.fixed);
    f.polar_family = PolarFamily::DipoleDipole.into();
    f.dipole_count = vec![1.];
    let polar = HelmholtzModel::new(p, vec![]).unwrap();
    for (m, expected) in [
        (vlle::c4(), Unsupported::Association),
        (polar, Unsupported::Multipole),
        (model(&[0, 1, -1]), Unsupported::Electrolyte),
        (neutral(4), Unsupported::Dimension),
    ] {
        let n = m.parameters().component_count();
        let x = vec![1. / n as f64; n];
        let parent = CertifiedParent::exact(300., 1e5, &x, 40.);
        assert!(
            matches!(stability_test_certified(&m,&parent,&CertifiedOptions{boxes:1,candidates:&[]}),CertifiedOutcome::Unsupported(reason) if reason==expected)
        );
    }
}

fn certify_fluid(t: f64, p: f64, x: &[f64], branch: DensityBranch, boxes: usize) {
    let m = neutral(x.len());
    let density = m
        .density_root(
            t,
            p,
            x,
            DensityRequest {
                branch,
                ..Default::default()
            },
        )
        .unwrap()
        .molar_density;
    let parent = CertifiedParent::exact(t, p, x, density);
    let candidate: Vec<_> = x.iter().map(|&v| v * density).collect();
    let start = std::time::Instant::now();
    let result = stability_test_certified(
        &m,
        &parent,
        &CertifiedOptions {
            boxes,
            candidates: &[candidate],
        },
    );
    eprintln!(
        "T={t}, P={p}, x={x:?}, density={density}, {result:?} in {:?}",
        start.elapsed()
    );
    assert!(
        matches!(result,CertifiedOutcome::CertifiedStable{lower_bound,delta,..} if lower_bound>=-delta && delta.is_finite()),
        "{result:?}"
    );
}

#[test]
fn completed_proof_supersedes_numerical_parent_witness() {
    for t in [200., 300., 400.] {
        certify_fluid(t, 1e5, &[1.], DensityBranch::Vapor, 4096);
    }
}

#[test]
fn dense_binary_liquids_close_around_the_parent() {
    for (t, x) in [(150., 0.5), (300., 0.1), (300., 0.01)] {
        certify_fluid(t, 5e6, &[x, 1. - x], DensityBranch::Liquid, 100_000);
    }
}

#[test]
fn ternary_gas() {
    certify_fluid(400., 1e5, &[0.4, 0.3, 0.3], DensityBranch::Vapor, 200_000);
}

#[test]
#[ignore = "extended dense ternary whole-domain verification"]
fn ternary_liquid() {
    certify_fluid(
        150.,
        5e6,
        &[0.4, 0.3, 0.3],
        DensityBranch::Liquid,
        5_000_000,
    );
}

#[test]
fn solved_coexisting_phases_share_one_uncertain_plane() {
    let m = neutral(2);
    let mut a = inputs(&m, vec![1., 1.]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(2e6);
    let c = compile(&m, vle(2, Free), a);
    let solved = solve_compiled(&c).unwrap();
    assert!(solved.success, "{:?}", solved.failure);
    let s = solved.state.unwrap();
    let [liquid, vapor] = s.phases.as_slice() else {
        panic!()
    };
    let candidates = [liquid
        .composition
        .iter()
        .map(|v| v / liquid.volume)
        .collect()];
    let tol = EQUILIBRIUM_ROW_RESIDUAL.value;
    for dx in [0., -1e-11, 1e-11] {
        let x = [vapor.composition[0] + dx, vapor.composition[1] - dx];
        let parent = CertifiedParent {
            temperature: s.temperature,
            pressure: s.pressure,
            phases: vec![
                CertifiedPhase {
                    composition: &x,
                    density: vapor.volume.recip(),
                },
                CertifiedPhase {
                    composition: &liquid.composition,
                    density: liquid.volume.recip(),
                },
            ],
            plane_uncertainty_over_rt: vec![tol; 2],
            pressure_uncertainty_over_rt: tol,
        };
        if dx < 0. {
            // The candidate is genuinely below the displaced nominal plane.
            // With only pressure uncertainty, the negative estimate survives
            // as a witness while the enclosure and open domain stay visible.
            let mut single =
                CertifiedParent::exact(s.temperature, s.pressure, &x, vapor.volume.recip());
            let limited = CertifiedOptions {
                boxes: 1,
                candidates: &candidates,
            };
            let CertifiedOutcome::CertifiedUnstable { distance, .. } =
                stability_test_certified(&m, &single, &limited)
            else {
                panic!("expected a strictly negative nominal point")
            };
            assert!(distance.upper() < 0.);
            single.pressure_uncertainty_over_rt = -distance.lower();
            let witness = stability_test_certified(&m, &single, &limited);
            eprintln!("pressure-only uncertainty {witness:?}");
            assert!(
                matches!(witness, CertifiedOutcome::NumericalWitness { distance, enclosure, remaining_boxes, lower_bound, .. }
                if distance < 0. && enclosure.contains(0.) && remaining_boxes > 0 && lower_bound.is_finite() && lower_bound <= distance)
            );
        }
        let start = std::time::Instant::now();
        let result = stability_test_certified(
            &m,
            &parent,
            &CertifiedOptions {
                boxes: 100_000,
                candidates: &candidates,
            },
        );
        eprintln!("VLE dx={dx} {result:?} in {:?}", start.elapsed());
        assert!(
            matches!(result,CertifiedOutcome::CertifiedStable{lower_bound,delta,..} if lower_bound>=-delta && delta>=tol/liquid.volume),
            "{result:?}"
        );
    }
}
