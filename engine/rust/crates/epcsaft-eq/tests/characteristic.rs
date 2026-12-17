use CharacteristicCause as Cause;
use CharacteristicCurve::*;
use CharacteristicLevel as Level;
use epcsaft_core::Failure;
use epcsaft_eq::characteristic::*;
use epcsaft_props::HelmholtzModel;
use epcsaft_props::surface::{ParameterDocument, ParameterEntry, build_parameters};

fn request() -> CharacteristicRequest {
    CharacteristicRequest {
        composition: vec![1.],
        scales: [1., 1.],
        lower: [0.5, 0.],
        upper: [2., 2.],
        start: [1., 1.],
        end: [1., 1.],
        direction: [1., 0.],
        options: ContinuationOptions {
            initial_step: 0.1,
            minimum_step: 1e-6,
            max_steps: 200,
            max_retries_per_step: 12,
            ..Default::default()
        },
        ..Default::default()
    }
}
fn level(f: f64, g: CurvePair) -> Level {
    Level {
        residual: f,
        gradient: g,
        mechanical_slope: 1.,
        ..Default::default()
    }
}
fn verify(out: &CharacteristicTrace, cause: Cause) {
    assert_eq!(out.cause, cause, "{} {:?}", out.message, out.last_finite);
    assert_eq!(out.points.len(), out.accepted_steps + 1);
    for p in &out.points {
        assert!(p.level.residual.abs() + p.level.residual_error <= out.request.tolerance);
        assert!(p.projected_error <= out.request.tolerance);
        assert!(p.level.mechanical_slope > p.level.mechanical_error);
    }
}
#[test]
fn hyperbola_and_budget() {
    let mut r = request();
    let f = |t: f64, d: f64| Ok(level(t * d - 1., [d, t]));
    let out = trace_level(&r, f).unwrap();
    verify(&out, Cause::Bound);
    let p = out.points.last().unwrap();
    assert_eq!(p.temperature, 2.);
    assert!((p.molar_density - 0.5).abs() <= r.tolerance);
    r.options.max_steps = 1;
    let out = trace_level(&r, f).unwrap();
    verify(&out, Cause::StepBudget);
    assert_eq!(out.accepted_steps, 1);
}
#[test]
fn singular_and_ambiguous_orientation() {
    let r = request();
    let out = trace_level(&r, |t, d| {
        Ok(level(
            (t - 1.).powi(2) + (d - 1.).powi(2),
            [2. * t - 2., 2. * d - 2.],
        ))
    })
    .unwrap();
    assert_eq!(out.cause, Cause::Singular);
    assert!(out.points.is_empty() && out.last_finite.is_some());
    let out = trace_level(&r, |t, _| Ok(level(t - 1., [1., 0.]))).unwrap();
    assert_eq!(out.stop, ContinuationStop::SingularJacobian);
    verify(&out, Cause::Transversality);
}
#[test]
fn domain_trials_and_retries() {
    let r = request();
    let out = trace_level(&r, |t, d| {
        if t > 1.35 {
            Err(Failure::Domain("excluded".into()))
        } else {
            Ok(level(d - 1., [0., 1.]))
        }
    })
    .unwrap();
    verify(&out, Cause::Domain);
    assert_eq!(out.first_failure, Some(Cause::Domain));
    assert!(out.retries > 0);
    assert!(out.points.last().unwrap().temperature <= 1.35);
    assert!(!out.invalid_trials.is_empty() && out.invalid_trials.iter().all(|q| q[0] > 1.35));
}
#[test]
fn mechanical_crossing_and_unresolved_error() {
    let r = request();
    for uncertain in [false, true] {
        let out = trace_level(&r, |t, d| {
            let mut l = level(d - 1., [0., 1.]);
            l.mechanical_slope = 1.347 - t;
            if uncertain && t >= 1.347 {
                l.mechanical_slope = 0.;
                l.mechanical_error = 2. * r.tolerance
            }
            Ok(l)
        })
        .unwrap();
        let [a, b] = out.mechanical_bracket.unwrap();
        assert!(a.temperature < 1.347 && b.temperature >= 1.347);
        if uncertain {
            verify(&out, Cause::Resolution);
            assert!(out.first_numerical_failure.unwrap().residual > r.tolerance)
        } else {
            verify(&out, Cause::MechanicalLimit);
            assert_eq!(out.stop, ContinuationStop::BranchLost);
            assert!(
                b.temperature - a.temperature <= r.tolerance
                    || b.level.mechanical_slope.abs() <= r.tolerance
            );
            assert!(!out.rejected.is_empty())
        }
    }
}
#[test]
fn subdivision_preserves_first_of_three_crossings() {
    let mut r = request();
    r.lower = [1., 0.];
    r.start = [1., 1.99982];
    r.end = r.start;
    r.options.initial_step = 1.;
    r.options.max_steps = 1;
    r.options.max_retries_per_step = 0;
    for obscure in [false, true] {
        let mut calls = 0;
        let out = trace_level(&r, |t, rho| {
            calls += 1;
            let x = t - 1.;
            let k = 30.;
            let (a, b, c, d) = (0.05 - x, 0.1 - x, 0.36 - x, 1. + k * x);
            let g = 0.1 * (a * b * c * k - (a * b + b * c + a * c) * d);
            let mut l = level(rho - 2. + 0.1 * a * b * c * d, [g, 1.]);
            if obscure && rho == 2. && (x - 0.05).abs() <= r.tolerance {
                l.gradient_error[0] = g.abs()
            }
            Ok(l)
        })
        .unwrap();
        assert_eq!(out.evaluations, calls);
        assert_eq!(out.attempts, 1);
        assert!(!out.brackets.is_empty());
        if obscure {
            assert!(matches!(
                out.cause,
                Cause::Transversality | Cause::Resolution
            ));
            assert_eq!(out.accepted_steps, 0);
            assert!(!out.rejected.is_empty())
        } else {
            verify(&out, Cause::Bound);
            let p = out.points.last().unwrap();
            assert_eq!(p.molar_density, 2.);
            assert!((p.temperature - 1.05).abs() <= r.tolerance)
        }
    }
}
fn model(n: usize) -> HelmholtzModel {
    let energies = &[150.03, 191.42][..n];
    let mut d = ParameterDocument {
        component_ids: (0..energies.len()).map(|i| format!("c{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    for (i, &energy) in energies.iter().enumerate() {
        for (field, magnitude, unit) in [
            ("charge_number", 0., "elementary-charge"),
            ("molar_mass", [16.043, 30.07][i], "gram / mole"),
            ("segment_count", [1., 1.6069][i], "dimensionless"),
            ("sigma_constant", [3.7039, 3.5206][i], "angstrom"),
            ("dispersion_energy_over_k", energy, "kelvin"),
        ] {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                magnitude,
                unit: unit.into(),
                index: vec![i],
            })
        }
        if i == 1 {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                identity: "k".into(),
                magnitude: 0.,
                unit: "dimensionless".into(),
                index: vec![1, 0],
            })
        }
    }
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
#[test]
fn methane_and_binary_levels() {
    for x in [vec![1.], vec![0.95, 0.05]] {
        let m = model(x.len());
        for curve in [Zeno, Boyle, Amagat, JouleThomson] {
            let mut r = request();
            r.curve = curve;
            r.composition = x.clone();
            r.scales = [300., 10000.];
            r.lower = [100., 0.];
            r.upper = [1200., 1000.];
            r.options.initial_step = 0.025;
            r.direction = [0., 1.];
            match curve {
                Amagat => {
                    r.start = [300., 25000.];
                    r.end = [300., 32000.];
                    r.direction = [-1., 0.];
                    r.lower[0] = 290.;
                    r.upper[1] = 33000.
                }
                JouleThomson => {
                    r.start = [950., 100.];
                    r.end = [1150., 100.];
                    r.lower[1] = 100.
                }
                _ => {
                    r.start = [450., 0.];
                    r.end = [600., 0.]
                }
            }
            let out = trace_characteristic(&m, &r).unwrap();
            verify(&out, Cause::Bound);
            let p = out.points.last().unwrap();
            assert!(out.accepted_steps > 0);
            if curve == Amagat {
                assert_eq!(p.temperature, 290.)
            } else {
                assert_eq!(p.molar_density, 1000.)
            }
            if curve == Zeno {
                let ideal = p.molar_density
                    * epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K
                    * p.temperature;
                assert!((p.level.pressure / ideal - 1.).abs() < r.tolerance)
            }
        }
    }
}

// Both ends of the thermal interval are admitted, but l_ij exceeds unity inside it.
#[test]
fn excluded_temperature_interval_cannot_be_crossed() {
    let mut p = model(2).parameters().clone();
    let f = std::sync::Arc::make_mut(&mut p.fixed);
    f.temperature_law_reference_k = vec![300.];
    f.temperature_law_slot = vec![[2, 1, 0]];
    f.temperature_law_term_law = vec![0; 3];
    f.temperature_law_term_power = vec![0, 1, 2];
    p.temperature_law_coefficient = vec![0.983, -0.018, -0.003];
    let m = HelmholtzModel::new(p, vec![]).unwrap();
    let mut r = request();
    r.curve = Amagat;
    r.composition = vec![0.999, 0.001];
    r.scales = [300., 10000.];
    r.lower = [290., 0.];
    r.upper = [300., 33000.];
    r.start = [300., 25000.];
    r.end = [300., 32000.];
    r.direction = [-1., 0.];
    r.options.initial_step = 0.05;
    let out = trace_characteristic(&m, &r).unwrap();
    verify(&out, Cause::Domain);
    assert_eq!(out.first_failure, Some(Cause::Domain));
    assert!(!out.invalid_trials.is_empty());
    let limit = 297. + (0.01_f64 / 0.003).sqrt();
    assert!(out.points.iter().all(|p| p.temperature > limit));
}

#[test]
fn scaled_gradients_match_centered_differences() {
    let m = model(2);
    let mut r = request();
    r.composition = vec![0.75, 0.25];
    r.scales = [300., 10000.];
    for curve in [Zeno, Boyle, Amagat, JouleThomson] {
        r.curve = curve;
        let at = |t: f64, d: f64| characteristic_level(&m, &r, 300. * t, 10000. * d).unwrap();
        let center = at(1., 0.5);
        for j in 0..2 {
            let difference = |h: f64| {
                let (dt, dr) = if j == 0 { (h, 0.) } else { (0., h) };
                let a = at(1. + dt, 0.5 + dr);
                let b = at(1. - dt, 0.5 - dr);
                (
                    (a.residual - b.residual) / (2. * h),
                    (a.residual_error + b.residual_error) / (2. * h),
                )
            };
            let (coarse, _) = difference(0.0005);
            let (fine, floor) = difference(0.00025);
            let truncation = (fine - coarse).abs() / 3.;
            assert!(
                (center.gradient[j] - fine).abs()
                    <= 2. * truncation + floor + center.gradient_error[j],
                "{curve:?} axis {j}"
            );
        }
    }
}
