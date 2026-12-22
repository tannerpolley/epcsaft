//! Manufactured S10 rows before any open-system solve.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::{
    Jet, Scalar, Taylor,
    physical_constants::{GAS_CONSTANT_J_PER_MOL_K as R, MOLAR_CHARGE_C_PER_MOL as F},
};
use epcsaft_eq::{compile::*, declared::*, open::*};
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily,
    actions::{ParameterActionDirection, PressureActionDirection},
};
use std::f64::consts::LN_10;
#[path = "common/gibbs.rs"]
#[allow(dead_code)]
mod gibbs;
use gibbs::*;

const T: f64 = 280.;
const P: f64 = 5e6;
const X: [f64; 4] = [0.8, 0.05, 0.05, 0.1];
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
fn loading(target: f64) -> OpenCondition {
    OpenCondition::LoadingRatio {
        numerator: vec![0., 0., 0., 1.],
        denominator: vec![1., 0., 0., 0.],
        target,
    }
}
type D = Taylor<f64, 3>;
fn evaluate(c: &OpenCondition, h: f64) -> ConditionValue<D> {
    let s = |v, d| D::seed(v + h * d, d);
    let x = [s(X[0], -0.1), s(X[1], 0.), s(X[2], 0.), s(X[3], 0.1)];
    let l = [s(0.8, 0.2), s(-3., 0.1), s(1., 0.), s(2., 0.3)];
    c.evaluate(
        &ConditionState {
            temperature: s(T, 10.),
            pressure: s(P, 2e5),
            x: &x,
            log_x: &x.map(Scalar::log),
            density_activity: &l,
            log_reference: Some(match c {
                OpenCondition::Redox { reaction, .. } => {
                    s(1., 0.4) * D::constant(reaction.stoichiometry[3])
                }
                _ => s(1., 0.4),
            }),
        },
        s(c.target(), 0.2),
    )
    .unwrap()
}
// ALG-ACTIONS. Centered differences of values and first actions, scaled step
// 1e-5 and the same evaluation floor as sensitivity::solved_state_difference.
const H: f64 = 1e-5;
fn differences(center: D, plus: D, minus: D) {
    for i in 0..2 {
        let (a, p, m) = (
            center.derivative(i + 1),
            plus.derivative(i),
            minus.derivative(i),
        );
        let check = epcsaft_core::convergence::difference_check(
            format!("order {}", i + 1),
            a,
            p,
            m,
            f64::EPSILON * p.abs(),
            f64::EPSILON * m.abs(),
            H,
            1e-6,
            10.,
        )
        .unwrap();
        assert_eq!(check.status, "passed", "{check:?}");
    }
}
#[test]
fn inverse_conditions_raw_target_columns_and_exact_curvature() {
    let m = model(&[0, 1, -1, 0]);
    let a = inputs(&m, X.to_vec());
    let f = 2_f64.exp() * R * T;
    let partial = 0.1 * P;
    let aw = (-0.2_f64).exp();
    let pe = (10_f64.ln() - 4.) / LN_10;
    let eh = pe * R * T * LN_10 / F;
    for (c, expected, slope, kind) in [
        (
            OpenCondition::Fugacity {
                species: 3,
                target_pa: f,
            },
            f,
            -1. / f,
            Vapor,
        ),
        (
            OpenCondition::PartialPressure {
                species: 3,
                target_pa: partial,
            },
            partial,
            -1. / partial,
            Vapor,
        ),
        (
            OpenCondition::WaterActivity {
                solvent: 0,
                target: aw,
            },
            aw,
            -1. / aw,
            Liquid,
        ),
        (
            OpenCondition::PH {
                solvent: 0,
                hydrogen: 1,
                target: 4. / LN_10,
            },
            4. / LN_10,
            LN_10,
            Liquid,
        ),
        (redox(RedoxTarget::Pe(pe), 1., 10.), pe, LN_10, Liquid),
        (
            redox(RedoxTarget::EhV(eh), 1., 10.),
            eh,
            F / (R * T),
            Liquid,
        ),
        (loading(0.125), 0.125, -0.8, Liquid),
    ] {
        c.validate(&a.species, &phase(kind, Free, &[0, 1, 2, 3]), T, P)
            .unwrap();
        let v = evaluate(&c, 0.);
        close(v.actual.center(), expected);
        close(v.raw.center(), 0.);
        close(v.raw_target_derivative.center(), slope);
        let plus = evaluate(&c, H);
        let minus = evaluate(&c, -H);
        differences(v.actual, plus.actual, minus.actual);
        differences(v.raw, plus.raw, minus.raw);
        differences(v.residual, plus.residual, minus.residual);
        let constant = |v| Jet::<f64, 4>::constant(v);
        let row = c
            .evaluate(
                &ConditionState {
                    temperature: constant(T),
                    pressure: constant(P),
                    x: &X.map(constant),
                    log_x: &X.map(|v| constant(v.ln())),
                    density_activity: &[0.8, -3., 1., 2.].map(constant),
                    log_reference: Some(constant(1.)),
                },
                Jet::seed(expected, &[1., 1.]),
            )
            .unwrap();
        close(row.raw.lanes()[1], slope);
        close(
            row.raw.mixed(),
            if matches!(
                c,
                OpenCondition::Fugacity { .. }
                    | OpenCondition::PartialPressure { .. }
                    | OpenCondition::WaterActivity { .. }
            ) {
                slope * slope
            } else {
                0.
            },
        );
    }
    let v = evaluate(&loading(0.25), 0.);
    close(v.raw.center(), -0.1);
    close(v.residual.center(), -0.125);
}
#[test]
fn reverse_half_reaction_and_invert_equilibrium_constant() {
    let forward = evaluate(&redox(RedoxTarget::Pe(3.), 1., 10.), 0.);
    let reverse = evaluate(&redox(RedoxTarget::Pe(3.), -1., 0.1), 0.);
    close(forward.raw.center(), -reverse.raw.center());
    close(forward.actual.center(), reverse.actual.center());
    let same_k = evaluate(&redox(RedoxTarget::Pe(3.), -1., 10.), 0.);
    close(same_k.actual.center() - forward.actual.center(), -2.);
}

#[test]
fn one_kg_ideal_buffer_inverse_capacity() {
    let (c, ka) = (0.01, 1e-5);
    let mut last = 0.;
    for ph in [4., 5., 6.] {
        // Parameterize the closed acid balance by dissociated acid mol.
        let h = 10_f64.powf(-ph);
        let anion = D::seed(c * ka / (ka + h), 1.);
        let proton = D::constant(ka) * (D::constant(c) - anion) / anion;
        let base = anion - proton;
        let solvent = D::constant(1. / 0.018);
        let total = solvent + D::constant(c) + proton + base;
        let x = [
            solvent / total,
            proton / total,
            anion / total,
            (D::constant(c) - anion) / total,
            base / total,
        ];
        let log_x = x.map(Scalar::log);
        let row = OpenCondition::PH {
            solvent: 0,
            hydrogen: 1,
            target: ph,
        }
        .evaluate(
            &ConditionState {
                temperature: D::constant(T),
                pressure: D::constant(P),
                x: &x,
                log_x: &log_x,
                density_activity: &log_x,
                log_reference: Some((x[0] * D::constant(0.018)).log()),
            },
            D::constant(ph),
        )
        .unwrap();
        close(row.actual.center(), ph);
        close(base.center(), c * ka / (ka + h) - h);
        close(
            base.derivative(1) / row.actual.derivative(1),
            LN_10 * (h + c * ka * h / (ka + h).powi(2)),
        );
        assert!(base.center() > last);
        if ph == 5. {
            close(base.center(), c / 2. - ka);
        }
        last = base.center();
    }
}

#[test]
fn weighted_solvent_reference_and_redox_law_actions() {
    let theta = ActiveParameter {
        family: ParameterFamily::Kij,
        indices: vec![1, 4],
    };
    let m = HelmholtzModel::new(
        model(&[0, 1, -1, 0]).parameters().clone(),
        vec![theta.clone()],
    )
    .unwrap();
    let mut c = redox(RedoxTarget::EhV(0.05), 1., 1.);
    if let OpenCondition::Redox { reaction, .. } = &mut c {
        reaction.law = ReactionLaw::Correlation(ReactionLogPolynomial {
            coefficients: [1., 400., 0.1, 0.001, 200., 1e-6],
            reference_temperature: 300.,
            temperature_min: 260.,
            temperature_max: 320.,
            standard_state_id: reaction.standard.standard_state_id.clone(),
        });
    }
    let req = c.reference_request(4).unwrap().unwrap();
    for (dt, dp, dk) in [(20., 0., 0.), (0., P, 0.), (0., 0., 0.1), (20., P, 0.1)] {
        let sample = |h: f64| {
            let model = m.with_active_values(&[h * dk]).unwrap();
            let t = T + h * dt;
            let p = P + h * dp;
            let center = MolalReference::prepare(&model, t, p, req.solvent, req.source_pa).unwrap();
            let d = PressureActionDirection {
                temperature: dt,
                pressure: dp,
                parameter: vec![ParameterActionDirection {
                    coordinate: theta.clone(),
                    value: dk,
                }],
                ..Default::default()
            };
            let series = center.taylor(&model, &req.weights, &d, 2).unwrap();
            let reference =
                D::from_coefficients(std::array::from_fn(|i| series.contraction[i].unwrap()));
            let row = c
                .evaluate(
                    &ConditionState {
                        temperature: D::seed(t, dt),
                        pressure: D::seed(p, dp),
                        x: &X.map(D::constant),
                        log_x: &X.map(|v| D::constant(v.ln())),
                        density_activity: &[D::ZERO; 4],
                        log_reference: Some(reference),
                    },
                    D::constant(c.target()),
                )
                .unwrap();
            [reference, row.raw, row.actual]
        };
        let [v, raw, actual] = sample(0.);
        let (plus, minus) = (sample(H), sample(-H));
        assert_ne!(v.derivative(1), 0.);
        for (i, center) in [v, raw, actual].into_iter().enumerate() {
            differences(center, plus[i], minus[i]);
        }
    }
    let source = MolalReference::prepare(&m, T, 2. * P, 0, Some(P)).unwrap();
    let pure = m
        .solvent_reference(T, P, &[1., 0., 0., 0.])
        .unwrap()
        .solvent_state;
    let d = PressureActionDirection {
        pressure: P,
        ..Default::default()
    };
    for (condition, i) in [
        (
            OpenCondition::PH {
                hydrogen: 1,
                solvent: 0,
                target: 7.,
            },
            1,
        ),
        (
            OpenCondition::WaterActivity {
                solvent: 0,
                target: 1.,
            },
            0,
        ),
    ] {
        let weights = condition.reference_request(4).unwrap().unwrap().weights;
        let values = source.taylor(&m, &weights, &d, 2).unwrap().contraction;
        close(
            values[0].unwrap(),
            pure.log_phi[i].unwrap()
                + (P / (R * T)).ln()
                + if i == 0 { 0. } else { 0.018_f64.ln() },
        );
        assert_eq!(values[1..], [Some(0.), Some(0.)]);
    }
}

#[test]
fn joint_box_exact_charge_and_affine_bubble_arithmetic() {
    let a = inputs(&model(&[0, 1, -1, 0]), vec![1., 0.1, 0.1, 1.]);
    let top = one(4);
    let k = Titrant {
        name: "acid".into(),
        direction: vec![-1., 1., 1., 0.],
        lower: -0.1,
        upper: 0.6,
        seed: 0.,
        phase: 0,
        condition: loading(0.2),
    };
    let mut second = Titrant {
        name: "base".into(),
        ..k.clone()
    };
    let check = |ks: &[Titrant]| validate_titrants(&top, &a, ks);
    check(std::slice::from_ref(&k)).unwrap();
    assert!(
        check(&[Titrant {
            condition: OpenCondition::Fugacity {
                species: 0,
                target_pa: -1.
            },
            ..k.clone()
        }])
        .is_err()
    );
    let restricted = phase(Liquid, Free, &[0, 1, 2]);
    for condition in [redox(RedoxTarget::Pe(1.), 1., 10.), loading(0.2)] {
        condition
            .validate(&a.species, &top.phases()[0], T, P)
            .unwrap();
        assert!(condition.validate(&a.species, &restricted, T, P).is_err());
    }
    check(std::slice::from_ref(&second)).unwrap();
    assert!(check(&[k.clone(), second.clone()]).is_err());
    second.direction = vec![0., 0., 0., 1.];
    check(&[k.clone(), second.clone()]).unwrap();
    let n = affine_feed(&a.feed.values, &[k.clone(), second], &[0.1, -0.1]).unwrap();
    assert_eq!(n, [0.9, 0.2, 0.2, 0.9]);
    for v in [-0.1, 0., 0.123456789, 0.6] {
        let n = affine_feed(&a.feed.values, std::slice::from_ref(&k), &[v]).unwrap();
        for (i, &value) in n.iter().enumerate() {
            assert_eq!(
                value.to_bits(),
                (a.feed.values[i] + v * k.direction[i]).to_bits()
            );
        }
    }
    assert!(check(&[k.clone(), k.clone()]).is_err());
    for bad in [
        Titrant {
            seed: 0.8,
            ..k.clone()
        },
        Titrant {
            upper: f64::INFINITY,
            ..k.clone()
        },
        Titrant {
            lower: 0.6,
            ..k.clone()
        },
        Titrant {
            direction: vec![1.],
            ..k.clone()
        },
        Titrant {
            direction: vec![0., 1., 1. + f64::EPSILON, 0.],
            ..k.clone()
        },
        Titrant {
            direction: vec![0., 0., 0., f64::NAN],
            ..k.clone()
        },
        Titrant {
            direction: a.feed.values.clone(),
            lower: -1.,
            ..k.clone()
        },
    ] {
        assert!(check(&[bad]).is_err());
    }
    let mut free = a.clone();
    free.specification.pressure = Intensive::Free(Some(P));
    assert!(validate_titrants(&top, &free, std::slice::from_ref(&k)).is_err());
    let pinned =
        DeclaredTopology::new(phase(Liquid, AmountKind::Pinned(1.), &[0, 1, 2, 3]), vec![])
            .unwrap();
    assert!(validate_titrants(&pinned, &a, std::slice::from_ref(&k)).is_err());
    let mut charged = a.clone();
    charged.feed.values[1] = 0.2;
    assert!(validate_titrants(&top, &charged, &[k]).is_err());
}
#[test]
fn refuse_missing_or_mismatched_standards_support_and_invalid_targets() {
    let a = inputs(&model(&[0, 1, -1, 0]), X.to_vec());
    let top = one(4);
    let check = |c: &OpenCondition| c.validate(&a.species, &top.phases()[0], T, P);
    assert!(RedoxTarget::new(Some(1.), Some(0.)).is_err());
    assert!(RedoxTarget::new(None, None).is_err());
    for bad in [
        OpenCondition::PartialPressure {
            species: 0,
            target_pa: 1.,
        },
        OpenCondition::Fugacity {
            species: 4,
            target_pa: P,
        },
        OpenCondition::PH {
            solvent: 0,
            hydrogen: 2,
            target: 2.,
        },
        OpenCondition::PH {
            solvent: 1,
            hydrogen: 1,
            target: 2.,
        },
        OpenCondition::WaterActivity {
            solvent: 0,
            target: 0.,
        },
        OpenCondition::LoadingRatio {
            numerator: vec![1.; 4],
            denominator: vec![0.; 4],
            target: 0.1,
        },
        OpenCondition::LoadingRatio {
            numerator: vec![-1.; 4],
            denominator: vec![1.; 4],
            target: 0.1,
        },
        loading(-0.1),
    ] {
        assert!(check(&bad).is_err());
    }
    let vapor = phase(Vapor, Free, &[0, 3]);
    assert!(
        OpenCondition::PartialPressure {
            species: 3,
            target_pa: P + 1.
        }
        .validate(&a.species, &vapor, T, P)
        .is_err()
    );
    check(&OpenCondition::PH {
        solvent: 0,
        hydrogen: 1,
        target: -1.,
    })
    .unwrap();
    for edit in 0..8 {
        let mut c = redox(RedoxTarget::Pe(1.), 1., 10.);
        if let OpenCondition::Redox {
            standard, reaction, ..
        } = &mut c
        {
            match edit {
                0 => reaction.nu_e = 1.,
                1 => reaction.nu_e = 0.,
                2 => reaction.law = ReactionLaw::EquilibriumConstant(0.),
                3 => standard.electrode_reference = "other".into(),
                4 => {
                    reaction.standard.standard_state_id.clear();
                    standard.standard_state_id.clear();
                }
                5 => standard.solvent = 3,
                6 => {
                    standard.reference.source_basis =
                        ReferenceSourceBasis::RawMoleFractionInfiniteDilution;
                    reaction.standard.reference = standard.reference;
                }
                _ => {
                    reaction.law = ReactionLaw::Correlation(ReactionLogPolynomial {
                        coefficients: [0.; 6],
                        reference_temperature: 300.,
                        temperature_min: 300.,
                        temperature_max: 330.,
                        standard_state_id: standard.standard_state_id.clone(),
                    })
                }
            }
        }
        assert!(check(&c).is_err());
    }
    let state = ConditionState {
        temperature: T,
        pressure: P,
        x: &[0., 0., 0., 1.],
        log_x: &[0.; 4],
        density_activity: &[0.; 4],
        log_reference: None,
    };
    assert!(loading(1.).evaluate(&state, 1.).is_err());
    assert!(
        redox(RedoxTarget::Pe(1.), 1., 10.)
            .evaluate(&ConditionState { x: &X, ..state }, 1.)
            .is_err()
    );
}
