//! Manufactured centers. Inventories fix every species amount in the tests
//! below. A single shared ion fixes the electrical potential difference.
use super::*;
use crate::{
    compile::compile_declared,
    declared::{
        CompartmentSpec, DeclaredInputs, DeclaredProblem, DeclaredTopology, PressureOffset,
    },
    math::Matrix,
    open::{HalfReaction, OpenCondition, RedoxStandard, RedoxTarget, Titrant},
    sensitivity::{
        QualifiedState, SolvedStateActionDirection as D, SolvedStateObservable as O,
        admission::closed_response, solved_state_actions,
    },
};
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use SolvedStateObservableKind as K;
use epcsaft_props::{
    ActiveParameter, HelmholtzModel, ParameterFamily,
    density::{DensityBranch, DensityRequest},
};
#[path = "../../tests/common/gibbs.rs"]
#[allow(dead_code)]
mod gibbs;
use gibbs::{inputs, model, one, phase, reaction};

const H: f64 = 1e-5;
fn difference(label: &str, exact: f64, plus: f64, minus: f64, h: f64, floor: f64) {
    let check = epcsaft_core::convergence::difference_check(
        label.into(),
        exact,
        plus,
        minus,
        floor + f64::EPSILON * plus.abs(),
        floor + f64::EPSILON * minus.abs(),
        h,
        1e-6,
        10.,
    )
    .unwrap();
    assert_eq!(check.status, "passed", "{check:?}");
}
fn action(c: &CompiledSystem, y: &[f64], o: O, ds: &[D]) -> f64 {
    let r = solved_state_actions(&QualifiedState::new(c, y), &[o], ds).unwrap();
    r.results[0]
        .action
        .unwrap_or_else(|| panic!("{o:?}: {:?}", r.results))
}
fn at_phase(kind: K, p: usize) -> O {
    O {
        phase: p,
        ..O::new(kind)
    }
}
fn derivatives(c: &CompiledSystem, y: &[f64]) {
    let n = y.len();
    let at = prepare_point(c, y, Default::default()).unwrap();
    let j = jacobian_at(c, &at, false).unwrap();
    let weights = (0..n)
        .map(|i| (i + 1) as f64 / n as f64)
        .collect::<Vec<_>>();
    let hess = constraint_hessian_at(c, &at, &weights).unwrap();
    use crate::nlp::{NlpProblem, TrialOutcome};
    let mut view = crate::nlp_view::EquilibriumNlpView::new(c, y, false).unwrap();
    let x = view.start(y, None).unwrap().x;
    let mut chart_j = vec![0.; n * n];
    let mut triangle = vec![0.; n * (n + 1) / 2];
    assert!(matches!(
        view.jac_g(&x, &mut chart_j).unwrap(),
        TrialOutcome::Accept(())
    ));
    assert!(matches!(
        view.h(&x, 1., &weights, &mut triangle).unwrap(),
        TrialOutcome::Accept(())
    ));
    for i in 0..n {
        for col in 0..n {
            let expected = j[i * n + col] * view.chart()[col];
            assert!((chart_j[i * n + col] - expected).abs() <= 1e-10 * expected.abs().max(1.));
            if col <= i {
                let expected = hess[i * n + col] * view.chart()[i] * view.chart()[col];
                assert!(
                    (triangle[i * (i + 1) / 2 + col] - expected).abs()
                        <= 1e-10 * expected.abs().max(1.)
                );
            }
        }
    }
    let gradient = |at: &PhasePoint| {
        let jac = jacobian_at(c, at, false).unwrap();
        (0..n)
            .map(|col| (0..n).map(|r| weights[r] * jac[r * n + col]).sum::<f64>())
            .collect::<Vec<_>>()
    };
    for col in 0..n {
        let h = H * c.chart_scale(c.layout().columns()[col]);
        let displaced = |step: f64| {
            let mut p = y.to_vec();
            p[col] += step;
            let at = prepare_point(c, &p, Default::default()).unwrap();
            (evaluate_at(c, &at).unwrap(), gradient(&at))
        };
        let ((up, gu), (down, gd)) = (displaced(h), displaced(-h));
        // Values and gradients contain sums of reduced chemical potentials
        // and EOS contractions. Retain the larger reported EOS evaluation floor.
        let floor = up.floor.max(down.floor).max(f64::EPSILON);
        for i in 0..n {
            difference(
                &format!("J[{i},{col}]"),
                j[i * n + col],
                up.values[i],
                down.values[i],
                h,
                floor,
            );
            assert_eq!(hess[i * n + col], hess[col * n + i]);
            difference(
                &format!("H[{i},{col}]"),
                hess[i * n + col],
                gu[i],
                gd[i],
                h,
                floor,
            );
        }
    }
}
fn load(i: usize, n: usize) -> OpenCondition {
    let mut a = vec![0.; n];
    a[i] = 1.;
    let mut b = vec![0.; n];
    b[0] = 1.;
    OpenCondition::LoadingRatio {
        numerator: a,
        denominator: b,
        target: 0.1,
    }
}
fn dose(condition: OpenCondition, direction: Vec<f64>) -> Titrant {
    Titrant {
        name: "dose".into(),
        direction,
        lower: 0.,
        upper: 0.2,
        seed: 0.,
        phase: 0,
        condition,
    }
}
fn open_system(
    m: &HelmholtzModel,
    top: DeclaredTopology,
    a: DeclaredInputs,
    ks: Vec<Titrant>,
) -> Result<CompiledSystem> {
    compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::with_titrants(top, a, ks)?,
    )
}
#[test]
fn reachable_face_and_reaction_quotient() {
    let m = model(&[0, 1, -1, 0]);
    let a = inputs(&m, vec![1., 0., 0., 0.]);
    let k = dose(load(1, 4), vec![0., 1., 1., 0.]);
    let c = open_system(&m, one(4), a.clone(), vec![k.clone()]).unwrap();
    assert_eq!(c.removed_species(), [3]);
    assert_eq!(c.phases()[0].support, [0, 1, 2]);
    assert_eq!(c.n_feed(), [1., 0.1, 0.1, 0.]);
    assert_eq!(c.topology().titrants(), std::slice::from_ref(&k));
    assert_eq!(c.inventory_upper_bounds()[1], 0.2);
    let mut bad = k;
    bad.condition = load(3, 4);
    assert!(open_system(&m, one(4), a, vec![bad]).is_err());
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 1.]);
    a.reactions.push(reaction(&[-1., 1.], 1.));
    let mut b = dose(load(1, 2), vec![0., 1.]);
    b.name = "second".into();
    let error = open_system(&m, one(2), a, vec![dose(load(1, 2), vec![1., 0.]), b])
        .err()
        .unwrap();
    assert!(
        matches!(error,DeclaredError::InvalidInput(s) if s.contains("dependent titrant column 1 (second)"))
    );
}

fn redox(target: RedoxTarget) -> OpenCondition {
    let standard = RedoxStandard {
        standard_state_id: "molal".into(),
        solvent: 0,
        reference: ReactionReference {
            reference_pressure_pa: Some(4e6),
            source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
        },
        electrode_reference: "SHE".into(),
    };
    OpenCondition::Redox {
        target,
        standard: standard.clone(),
        reaction: Box::new(HalfReaction {
            stoichiometry: vec![0., -1., 0., 1.],
            nu_e: -1.,
            law: ReactionLaw::Correlation(ReactionLogPolynomial {
                coefficients: [1., 400., 0.1, 0.001, 200., 1e-6],
                reference_temperature: 300.,
                temperature_min: 260.,
                temperature_max: 320.,
                standard_state_id: "molal".into(),
            }),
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
fn density(m: &HelmholtzModel, t: f64, p: f64, x: &[f64], kind: PhaseKind) -> f64 {
    m.density_root(
        t,
        p,
        x,
        DensityRequest {
            branch: if kind == Liquid {
                DensityBranch::Liquid
            } else {
                DensityBranch::Vapor
            },
            ..Default::default()
        },
    )
    .unwrap()
    .molar_density
}
fn pack_phase(m: &HelmholtzModel, t: f64, n: &[f64], rho: f64) -> (f64, Vec<f64>, f64) {
    let total = n.iter().sum::<f64>();
    let x = n.iter().map(|v| v / total).collect::<Vec<_>>();
    let eta = super::phase::packing(m, t, &x, &m.active_parameter_values()) * rho;
    (total, x, eta)
}
fn open_point(condition: OpenCondition, xi: f64, d: &D, h: f64) -> (CompiledSystem, Vec<f64>, f64) {
    let vapor = matches!(condition, OpenCondition::PartialPressure { .. });
    let mut m = if vapor {
        model(&[0, 0])
    } else {
        model(&[0, 1, -1, 0])
    };
    if !vapor {
        m = HelmholtzModel::new(
            m.parameters().clone(),
            vec![ActiveParameter {
                family: ParameterFamily::Kij,
                indices: vec![1, 4],
            }],
        )
        .unwrap()
        .with_active_values(&[0.03 + h * d.active_parameters.first().copied().unwrap_or(0.)])
        .unwrap();
    }
    let mut a = inputs(
        &m,
        if vapor {
            vec![1., 0.2]
        } else {
            vec![1., 0.02, 0.02, 0.1]
        },
    );
    for (v, &s) in a.feed.values.iter_mut().zip(&d.feed_amounts_mol) {
        *v += h * s;
    }
    let t = 280. + h * d.temperature_k;
    let p = if vapor { 1e5 } else { 5e6 } + h * d.pressure_pa;
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(p);
    let kind = if vapor { Vapor } else { Liquid };
    let top = if vapor {
        DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap()
    } else {
        one(4)
    };
    let k = dose(
        condition,
        if vapor {
            vec![0., 1.]
        } else {
            vec![0., 1., 1., 0.]
        },
    );
    manufactured_open(&m, top, a, k, xi, kind)
}

fn manufactured_open(
    m: &HelmholtzModel,
    top: DeclaredTopology,
    a: DeclaredInputs,
    mut k: Titrant,
    xi: f64,
    kind: PhaseKind,
) -> (CompiledSystem, Vec<f64>, f64) {
    let Intensive::Fixed(t) = a.specification.temperature else {
        unreachable!()
    };
    let Intensive::Fixed(p) = a.specification.pressure else {
        unreachable!()
    };
    k.seed = xi;
    let c = open_system(m, top.clone(), a.clone(), vec![k.clone()]).unwrap();
    let rho = density(m, t, p, c.feed_composition(), kind);
    let (total, x, eta) = pack_phase(m, t, c.n_feed(), rho);
    let mut y = c
        .layout()
        .pack(|col| match col {
            Coordinate::LogMoleFraction { species, .. } => x[species],
            Coordinate::LogPacking(_) => eta,
            Coordinate::Amount(_) => total,
            Coordinate::Titrant(_) => xi,
            _ => 0.,
        })
        .unwrap();
    let at = prepare_point(&c, &y, Default::default()).unwrap();
    let values = evaluate_at(&c, &at).unwrap();
    for (r, row) in c.layout().rows().iter().enumerate() {
        if row.kind == RowKind::Chemical {
            y[c.layout().primal_size() + row.index] = values.values[r];
        }
    }
    let target = values.conditions[0].actual;
    set_target(&mut k.condition, target);
    let c = open_system(m, top, a, vec![k]).unwrap();
    assert!(classified_residual_norm(&c, &y).unwrap() < 1e-10);
    (c, y, target)
}
#[test]
fn all_condition_rows_and_inverse_responses() {
    use OpenCondition::*;
    for condition in [
        Fugacity {
            species: 1,
            target_pa: 1e5,
        },
        PartialPressure {
            species: 1,
            target_pa: 1e4,
        },
        WaterActivity {
            solvent: 0,
            target: 1.,
        },
        PH {
            solvent: 0,
            hydrogen: 1,
            target: 5.,
        },
        redox(RedoxTarget::Pe(1.)),
        redox(RedoxTarget::EhV(0.1)),
        load(1, 4),
    ] {
        let point = |h| open_point(condition.clone(), 0.04 + h, &D::default(), 0.);
        let (c, y, value) = point(0.);
        derivatives(&c, &y);
        let at = prepare_point(&c, &y, Default::default()).unwrap();
        let jac = Matrix::new(y.len(), y.len(), jacobian_at(&c, &at, false).unwrap()).unwrap();
        let s = closed_response(&c, &at, &jac).unwrap();
        assert_eq!(s.rank, 1);
        let h = H * c.chart_scale(Coordinate::Titrant(0));
        let ((up, u, plus), (down, v, minus)) = (point(h), point(-h));
        difference(
            "dc/dxi",
            s.matrix[(0, 0)],
            plus,
            minus,
            h,
            at.phases[0].derivative.gradient_floor,
        );
        let target = D {
            condition_targets: vec![value.abs().max(1.)],
            ..Default::default()
        };
        let step = target.condition_targets[0];
        let dx = action(
            &c,
            &y,
            O::new(K::TitrantAmount),
            std::slice::from_ref(&target),
        );
        assert!((dx * s.matrix[(0, 0)] / step - 1.).abs() < 1e-10);
        // Along xi -> c(xi), the derivative of the scaled inverse
        // response is the second target action divided by the first.
        let o = O::new(K::TitrantAmount);
        let second = action(&c, &y, o, &[target.clone(), target.clone()]);
        difference(
            "inverse response curvature",
            second / dx,
            action(&up, &u, o, std::slice::from_ref(&target)),
            action(&down, &v, o, std::slice::from_ref(&target)),
            h,
            at.phases[0].derivative.gradient_floor,
        );
        assert!((action(&c, &y, O::new(K::ConditionValue), &[target]) / step - 1.).abs() < 1e-10);
    }
}

#[test]
fn open_control_and_parameter_target_actions() {
    let ph = OpenCondition::PH {
        solvent: 0,
        hydrogen: 1,
        target: 5.,
    };
    let eh = redox(RedoxTarget::EhV(0.1));
    let target = D {
        condition_targets: vec![1.],
        ..Default::default()
    };
    for (condition, d) in [
        (
            ph.clone(),
            D {
                active_parameters: vec![0.1],
                ..Default::default()
            },
        ),
        (
            ph.clone(),
            D {
                pressure_pa: 5e6,
                ..Default::default()
            },
        ),
        (
            ph,
            D {
                feed_amounts_mol: vec![0.1, 0., 0., 0.],
                ..Default::default()
            },
        ),
        (
            eh,
            D {
                temperature_k: 20.,
                ..Default::default()
            },
        ),
    ] {
        let point = |h| open_point(condition.clone(), 0.04, &d, h);
        let (c, y, _) = point(0.);
        let (up, u, vp) = point(H);
        let (down, v, vm) = point(-H);
        let o = O::new(K::TitrantAmount);
        let scale = action(&c, &y, o, std::slice::from_ref(&target));
        let slope = action(&c, &y, o, std::slice::from_ref(&d));
        // Along this independently manufactured closed branch xi is fixed,
        // so dxi/dw = -(dxi/dtarget) dc/dw.
        let floor = prepare_point(&c, &y, Default::default()).unwrap().phases[0]
            .derivative
            .gradient_floor;
        difference("closed control", -slope / scale, vp, vm, H, floor);
        let mixed = action(&c, &y, o, &[d.clone(), target.clone()]);
        let transpose = action(&c, &y, o, &[target.clone(), d.clone()]);
        assert!((mixed - transpose).abs() <= 1e-10 * mixed.abs().max(1.));
        let pure = action(&c, &y, o, &[target.clone(), target.clone()]);
        let read = |system: &CompiledSystem, point: &[f64]| {
            action(system, point, o, std::slice::from_ref(&target))
        };
        difference(
            "mixed control-target",
            mixed - pure * slope / scale,
            read(&up, &u),
            read(&down, &v),
            H,
            floor,
        );
        if !d.active_parameters.is_empty() || d.temperature_k != 0. {
            // Differentiating the control response along that same branch
            // exercises the standard's own second derivative.
            difference(
                "closed control curvature",
                action(&c, &y, o, &[d.clone(), d.clone()]) - mixed * slope / scale,
                action(&up, &u, o, std::slice::from_ref(&d)),
                action(&down, &v, o, std::slice::from_ref(&d)),
                H,
                floor,
            );
        }
    }
}

fn compartments(rigid: bool, d: &D, h: f64) -> (CompiledSystem, Vec<f64>) {
    // The common cation 1 is distributed by the charges of the two
    // independently confined anions. Each solvent belongs to one side.
    let m = model(&[0, 1, -1, -1, 0]);
    let mut a = inputs(&m, vec![1., 0.09, 0.03, 0.06, 0.8]);
    for (v, &s) in a.feed.values.iter_mut().zip(&d.feed_amounts_mol) {
        *v += h * s;
    }
    let t = 280. + h * d.temperature_k;
    let p = 5e6 + h * d.pressure_pa;
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Fixed(p);
    let n = &a.feed.values;
    let outside = [n[0], n[2], n[2], 0., 0.];
    let inside = [0., n[3], 0., n[3], n[4]];
    let offset = |i| d.pressure_offsets_pa.get(i).copied().unwrap_or(0.);
    let outer = 2e5 + h * offset(0);
    let rho = |n: &[f64], p| {
        let x = n
            .iter()
            .map(|v| v / n.iter().sum::<f64>())
            .collect::<Vec<_>>();
        density(&m, t, p, &x, Liquid)
    };
    let first = pack_phase(&m, t, &outside, rho(&outside, p + outer));
    let (inner, second) = if rigid {
        let base = [0., 0.06 / 0.92, 0., 0.06 / 0.92, 0.8 / 0.92];
        let volume = 0.92 / density(&m, 280., 6e6, &base, Liquid)
            + h * d.phase_volumes_m3.first().copied().unwrap_or(0.);
        let second = pack_phase(&m, t, &inside, inside.iter().sum::<f64>() / volume);
        let v = volume / second.0;
        let grad = m
            .evaluate(t, v, &second.1, DerivativeOrder::PhaseHessian)
            .unwrap()
            .gradient;
        let absolute = R * t * (v.recip() - grad[1]);
        (
            PressureOffset::Free {
                guess_pa: absolute - p,
                volume_m3: volume,
            },
            second,
        )
    } else {
        let inner = -1e5 + h * offset(1);
        (
            PressureOffset::Fixed(inner),
            pack_phase(&m, t, &inside, rho(&inside, p + inner)),
        )
    };
    let mut b = phase(Liquid, Free, &[1, 3, 4]);
    b.name = "inside".into();
    let top = DeclaredTopology::new(phase(Liquid, Free, &[0, 1, 2]), vec![b]).unwrap();
    let problem = DeclaredProblem::with_compartments(
        top,
        a,
        vec![
            CompartmentSpec {
                offset: PressureOffset::Fixed(outer),
                confined_carriers: vec![2],
            },
            CompartmentSpec {
                offset: inner,
                confined_carriers: vec![3],
            },
        ],
    )
    .unwrap();
    let c = compile_declared(&CompiledModel::Helmholtz(m), &problem).unwrap();
    let phases = [first, second];
    let mut y = c
        .layout()
        .pack(|col| match col {
            Coordinate::LogMoleFraction { phase, species } => phases[phase].1[species],
            Coordinate::LogPacking(i) => phases[i].2,
            Coordinate::Amount(i) => phases[i].0,
            Coordinate::PressureOffset(_) => inner.seed_pa(),
            _ => 0.,
        })
        .unwrap();
    let r = evaluate(&c, &y).unwrap();
    let l = |p, i| {
        r.values[c
            .layout()
            .rows()
            .iter()
            .position(|row| row.kind == RowKind::Chemical && row.phase == p && row.index == i)
            .unwrap()]
    };
    let phi = l(1, 1) - l(0, 1);
    y[c.layout().column(Coordinate::ChargeDual(1)).unwrap()] = phi;
    for (i, mu) in [l(0, 0), l(0, 1), l(0, 2), l(1, 3) + phi, l(1, 4)]
        .into_iter()
        .enumerate()
    {
        y[c.layout().primal_size() + i] = mu;
    }
    let norm = classified_residual_norm(&c, &y).unwrap();
    assert!(
        norm < 1e-10,
        "{norm} {:?}",
        evaluate(&c, &y).unwrap().values
    );
    (c, y)
}
#[test]
fn compartment_projection_pressure_work_and_voltage_actions() {
    let pressure = D {
        pressure_pa: 5e6,
        ..Default::default()
    };
    let carrier = D {
        feed_amounts_mol: vec![0., 0.02, 0., 0.02, 0.],
        ..Default::default()
    };
    let temp = D {
        temperature_k: 20.,
        ..Default::default()
    };
    let voltage = at_phase(K::PotentialDifference, 1);
    for rigid in [true, false] {
        let (c, y) = compartments(rigid, &D::default(), 0.);
        let at = prepare_point(&c, &y, Default::default()).unwrap();
        let view = crate::nlp_view::EquilibriumNlpView::new(&c, &y, false).unwrap();
        assert_eq!(
            view.chart()[c.layout().phases()[0].amount.unwrap()],
            c.feed_total()
        );
        if rigid {
            derivatives(&c, &y);
            let col = c.layout().column(Coordinate::PressureOffset(1)).unwrap();
            assert_eq!(view.chart()[col], at.phases[1].pressure);
            let curvature = super::membrane::rigid_curvature(&c, &at).unwrap();
            assert_eq!(curvature.projected.rows(), 1);
            assert!(curvature.minimum.unwrap() > curvature.band);
            let jac = jacobian_at(&c, &at, false).unwrap();
            for (i, r) in c.layout().rows().iter().enumerate() {
                if r.kind.stationarity() {
                    continue;
                }
                let z = &curvature.tangent;
                let product = (0..z.rows())
                    .map(|j| jac[i * y.len() + j] * z[(j, 0)])
                    .sum::<f64>();
                assert!(product.abs() < 1e-10, "{r:?}: {product}");
            }
        } else {
            let grad = objective_gradient_at(&c, &at).unwrap();
            let hess = objective_hessian_at(&c, &at).unwrap();
            for j in 0..c.layout().primal_size() {
                let side = |h: f64| {
                    let mut u = y.clone();
                    u[j] += h;
                    let at = prepare_point(&c, &u, Default::default()).unwrap();
                    (
                        evaluate_at(&c, &at).unwrap(),
                        objective_gradient_at(&c, &at).unwrap(),
                    )
                };
                // A mechanical stationary point has a vanishing packing
                // gradient. Check truncation at the specified half step.
                let ((u, gu), (v, gv)) = (side(H / 2.), side(-H / 2.));
                let floor = u.floor.max(v.floor);
                difference(
                    "G gradient",
                    grad[j],
                    u.objective,
                    v.objective,
                    H / 2.,
                    floor,
                );
                for i in 0..c.layout().primal_size() {
                    difference(
                        &format!("G Hessian {i},{j}"),
                        hess[i * y.len() + j],
                        gu[i],
                        gv[i],
                        H / 2.,
                        floor,
                    );
                }
            }
        }
        let control = if rigid {
            D {
                phase_volumes_m3: vec![1e-6],
                ..Default::default()
            }
        } else {
            D {
                pressure_offsets_pa: vec![0., 1e6],
                ..Default::default()
            }
        };
        for d in [&temp, &pressure, &carrier, &control] {
            let (plus, up) = compartments(rigid, d, H);
            let (minus, down) = compartments(rigid, d, -H);
            let read = |system: &CompiledSystem, point: &[f64], o| {
                crate::sensitivity::solved_state_observable_value(
                    &QualifiedState::new(system, point),
                    o,
                )
                .unwrap()
                .value
                .unwrap()
            };
            // Propagate the solved charge dual's radius into volts.
            let voltage_floor = |system: &CompiledSystem, point: &[f64]| {
                let e = crate::sensitivity::equilibrium_numerical_estimates(&QualifiedState::new(
                    system, point,
                ))
                .unwrap();
                e.coordinates.radius[system.layout().column(Coordinate::ChargeDual(1)).unwrap()]
                    * R
                    * system.seed_temperature()
                    / epcsaft_core::physical_constants::MOLAR_CHARGE_C_PER_MOL
            };
            let floor = (voltage_floor(&plus, &up) + voltage_floor(&minus, &down)) / 2.;
            for o in [
                voltage,
                at_phase(K::ConfinedCharge, 1),
                at_phase(K::PhasePressure, 1),
                at_phase(K::PhaseVolume, 1),
                at_phase(K::PressureOffset, 1),
            ] {
                let exact = action(&c, &y, o, std::slice::from_ref(d));
                let (u, v) = (read(&plus, &up, o), read(&minus, &down, o));
                let scale = match o.kind {
                    K::PressureOffset | K::PhasePressure => {
                        R * at.temperature / at.phases[1].volume
                    }
                    K::PhaseVolume => u,
                    _ => 1.,
                };
                difference(
                    &format!("{o:?} {d:?}"),
                    exact,
                    u,
                    v,
                    H,
                    if o.kind == K::PotentialDifference {
                        floor
                    } else {
                        at.phases[1].derivative.gradient_floor * scale
                    },
                );
            }
            let first = |system: &CompiledSystem, point: &[f64]| {
                action(system, point, voltage, std::slice::from_ref(&carrier))
            };
            let mixed = action(&c, &y, voltage, &[d.clone(), carrier.clone()]);
            difference(
                "voltage mixed action",
                mixed,
                first(&plus, &up),
                first(&minus, &down),
                H,
                at.phases[1].derivative.gradient_floor,
            );
        }
    }
}

#[test]
fn simultaneous_response_distinguishes_dependent_targets_from_dependent_doses() {
    let (base, y, _) = open_point(load(1, 4), 0.04, &D::default(), 0.);
    let first = base.topology().titrants[0].clone();
    let mut second = dose(load(3, 4), vec![1., 0., 0., 1.]);
    second.name = "solvent and solute".into();
    second.seed = 0.02;
    set_target(&mut second.condition, 0.1);
    let mut inputs = base.inputs().clone();
    inputs.feed.values[0] -= second.seed;
    inputs.feed.values[3] -= second.seed;
    for duplicate in [false, true] {
        if duplicate {
            second.condition = first.condition.clone();
        }
        let c = open_system(
            base.model().helmholtz().unwrap(),
            one(4),
            inputs.clone(),
            vec![first.clone(), second.clone()],
        )
        .unwrap();
        let mut y = y.clone();
        y.insert(
            c.layout().column(Coordinate::Titrant(1)).unwrap(),
            second.seed,
        );
        assert!(classified_residual_norm(&c, &y).unwrap() < 1e-10);
        let at = prepare_point(&c, &y, Default::default()).unwrap();
        let j = Matrix::new(y.len(), y.len(), jacobian_at(&c, &at, false).unwrap()).unwrap();
        let s = closed_response(&c, &at, &j).unwrap();
        assert_eq!(s.rank, if duplicate { 1 } else { 2 });
        for (i, targets) in [vec![1., 0.], vec![0., 1.]].into_iter().enumerate() {
            let d = D {
                condition_targets: targets,
                ..Default::default()
            };
            let batch = solved_state_actions(
                &QualifiedState::new(&c, &y),
                &[at_phase(K::TitrantAmount, 0), at_phase(K::TitrantAmount, 1)],
                &[d],
            )
            .unwrap();
            for (r, v) in batch.results.iter().enumerate() {
                if duplicate {
                    assert_eq!(v.status, SolvedStateActionStatus::RankDeficient);
                } else {
                    let value = (0..2)
                        .map(|k| s.matrix[(r, k)] * batch.results[k].action.unwrap())
                        .sum::<f64>();
                    assert!((value - f64::from(i == r)).abs() < 1e-10);
                }
            }
        }
    }
}

#[test]
fn solved_difference_recompiles_active_eos_neighbors() {
    let m = HelmholtzModel::new(
        model(&[0, 0]).parameters().clone(),
        vec![ActiveParameter {
            family: ParameterFamily::SigmaConstant,
            indices: vec![0],
        }],
    )
    .unwrap();
    let c = gibbs::compile(
        &m,
        DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
        inputs(&m, vec![0.5, 0.5]),
    );
    let r = crate::driver::solve_compiled(&c).unwrap();
    assert!(r.success, "{:?}", r.failure);
    let d = D {
        active_parameters: vec![1.],
        ..Default::default()
    };
    let checks =
        crate::solved_state_difference(&r, &[O::new(K::PhaseMolarDensity)], &d, H, 1e-6, 10.)
            .unwrap();
    assert_eq!(checks[0].status, "passed", "{:?}", checks[0]);
    assert_ne!(checks[0].exact, 0.);
}

#[test]
fn disconnected_gauges_forbid_cross_component_feed_actions() {
    let m = model(&[0, 1, -1, 1, -1]);
    let a = inputs(&m, vec![1., 0.1, 0.1, 0.2, 0.2]);
    let mut second = phase(Liquid, Free, &[0, 3, 4]);
    second.name = "second".into();
    let top = DeclaredTopology::new(phase(Liquid, Free, &[0, 1, 2]), vec![second]).unwrap();
    let problem =
        DeclaredProblem::with_compartments(top, a, vec![CompartmentSpec::default(); 2]).unwrap();
    let c = compile_declared(&CompiledModel::Helmholtz(m), &problem).unwrap();
    assert_eq!(c.gauges.as_ref().unwrap().gauges, [0, 1]);
    assert!(c.layout().phases().iter().all(|p| p.charge_dual.is_none()));
    use epcsaft_props::actions::PropertyActionStatus;
    assert_eq!(
        c.feed_support_status(&[0., 0., 0., 1., 0., 0., 1.])
            .unwrap(),
        PropertyActionStatus::IonicInsertion
    );
    assert_eq!(
        c.feed_support_status(&[0., 0., 0., 1., 1., 0., 0.])
            .unwrap(),
        PropertyActionStatus::Available
    );
}

#[test]
fn two_rigid_volumes_each_constrain_the_physical_tangent() {
    let m = model(&[0, 0]);
    let a = inputs(&m, vec![1., 1.]);
    let fluid = |name: &str| PhaseSpec {
        name: name.into(),
        ..phase(Liquid, Free, &[0, 1])
    };
    // The two volume constraints allow three phases with just two balances.
    let top = DeclaredTopology::new(fluid("outside"), vec![fluid("a"), fluid("b")]).unwrap();
    let specs = [
        PressureOffset::Fixed(0.),
        PressureOffset::Free {
            guess_pa: 2e5,
            volume_m3: 1e-4,
        },
        PressureOffset::Free {
            guess_pa: -3e5,
            volume_m3: 2e-4,
        },
    ]
    .map(|offset| CompartmentSpec {
        offset,
        confined_carriers: vec![],
    });
    let problem = DeclaredProblem::with_compartments(top, a, specs.into()).unwrap();
    let c = compile_declared(&CompiledModel::Helmholtz(m), &problem).unwrap();
    let y = c.generic_point().unwrap();
    let at = prepare_point(&c, &y, Default::default()).unwrap();
    let h = thermodynamic_hessian_at(&c, &at).unwrap();
    let z = membrane::rigid_curvature(&c, &at).unwrap().tangent;
    assert_eq!((z.rows(), z.cols()), (12, 5));
    let j = jacobian_at(&c, &at, false).unwrap();
    for p in 1..=2 {
        let row = c
            .layout()
            .rows()
            .iter()
            .position(|r| r.kind == RowKind::PhaseVolume && r.phase == p)
            .unwrap();
        for k in 0..z.cols() {
            let v = (0..z.rows())
                .map(|i| j[row * y.len() + i] * z[(i, k)])
                .sum::<f64>();
            assert!(v.abs() < 1e-10, "phase {p}, tangent {k}: {v}");
        }
        // This off-stationary entry contains exactly one local pressure work term.
        let f = &at.phases[p];
        let block = &c.layout().phases()[p];
        let expected = -f.volume
            * (f.derivative.gradient[1] - sum(&f.composition) / f.volume
                + f.pressure / (R * at.temperature));
        let actual = h[block.amount.unwrap() * y.len() + block.volume.unwrap()];
        assert!((actual - expected).abs() < 1e-10 * expected.abs().max(1.));
    }
}

fn thermal_open(
    condition: OpenCondition,
    xi: f64,
    neutral: f64,
) -> (CompiledSystem, Vec<f64>, f64) {
    use epcsaft_props::{
        ThermochemistryRecord,
        ideal::{Anchor, Correlation, Form, Interval},
    };

    let interval = Interval {
        lower: 200.,
        upper: 500.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![35., 0.1],
                Anchor {
                    t: 300.,
                    h: 1000.,
                    s: 40.,
                },
            ),
        },
    };
    let record = ThermochemistryRecord {
        standard_pressure: 1e5,
        component_intervals: vec![vec![interval]; 4],
        formation_references: vec![],
    };

    let m = HelmholtzModel::with_options(
        model(&[0, 1, -1, 0]).parameters().clone(),
        vec![ActiveParameter {
            family: ParameterFamily::Kij,
            indices: vec![1, 4],
        }],
        Some(record),
        Default::default(),
    )
    .unwrap();
    manufactured_open(
        &m,
        one(4),
        inputs(&m, vec![1., 0.02, 0.02, neutral]),
        dose(condition, vec![0., 1., 1., 0.]),
        xi,
        Liquid,
    )
}

fn ph() -> OpenCondition {
    OpenCondition::PH {
        solvent: 0,
        hydrogen: 1,
        target: 5.,
    }
}

#[test]
fn inert_dose_is_unresolved_before_equilibration() {
    for (condition, useful) in [
        (ph(), false),
        (load(1, 4), false),
        (
            OpenCondition::WaterActivity {
                solvent: 0,
                target: 1.,
            },
            false,
        ),
        (ph(), true),
    ] {
        let (base, mut y, _) = open_point(condition, 0.04, &D::default(), 0.);
        let mut a = base.inputs().clone();
        let mut doses = vec![];
        let mut inert = base.topology().titrants[0].clone();
        inert.direction = base.n_feed().to_vec();
        inert.name = "inert".into();
        if useful {
            let mut salt = base.topology().titrants[0].clone();
            salt.condition = load(1, 4);
            set_target(&mut salt.condition, 0.06);
            doses.push(salt);
        } else {
            a.feed.values = base.n_feed().to_vec();
        }
        for (v, d) in a.feed.values.iter_mut().zip(&inert.direction) {
            *v -= inert.seed * d;
        }
        doses.push(inert);
        let c = open_system(base.model().helmholtz().unwrap(), one(4), a, doses).unwrap();
        if useful {
            y.insert(c.layout().column(Coordinate::Titrant(1)).unwrap(), 0.04);
        }
        assert!(classified_residual_norm(&c, &y).unwrap() < 1e-10);
        let at = prepare_point(&c, &y, Default::default()).unwrap();
        let jac = Matrix::new(y.len(), y.len(), jacobian_at(&c, &at, false).unwrap()).unwrap();
        let s = closed_response(&c, &at, &jac).unwrap();
        assert_eq!(s.rank, usize::from(useful));
        assert_eq!(s.condition, None);
        assert!(
            s.matrix
                .column(usize::from(useful))
                .iter()
                .all(|&v| v == 0.)
        );
        let d = D {
            condition_targets: vec![1.; s.matrix.cols()],
            ..Default::default()
        };
        let batch = solved_state_actions(
            &QualifiedState::new(&c, &y),
            &[at_phase(K::TitrantAmount, 0)],
            &[d],
        )
        .unwrap();
        assert_eq!(
            batch.results[0].status,
            SolvedStateActionStatus::RankDeficient
        );
    }
}

#[test]
fn ph_constrained_cp_feed_and_parameter_actions() {
    let (c, _, _) = thermal_open(ph(), 0.04, 0.1);
    let r = crate::driver::solve_compiled(&c).unwrap();
    assert!(r.success, "{:?}", r.failure);
    let cp = O::new(K::EquilibriumIsobaricHeatCapacity);
    for d in [
        D {
            feed_amounts_mol: vec![1., 0., 0., 0.],
            ..Default::default()
        },
        D {
            active_parameters: vec![0.1],
            ..Default::default()
        },
    ] {
        let checks = crate::solved_state_difference(&r, &[cp], &d, H, 1e-6, 10.).unwrap();
        assert_eq!(checks[0].status, "passed", "{:?}", checks[0]);
        assert_ne!(checks[0].exact, 0.);
    }
}

#[test]
fn solved_feed_normalizes_cp_and_its_target_action() {
    let cp = |xi, seed| {
        let (base, y, _) = thermal_open(load(1, 4), xi, 0.1);
        let mut k = base.topology().titrants[0].clone();
        k.seed = seed;
        let c = open_system(
            base.model().helmholtz().unwrap(),
            one(4),
            base.inputs().clone(),
            vec![k],
        )
        .unwrap();
        let d = D {
            condition_targets: vec![1.],
            ..Default::default()
        };
        let batch = solved_state_actions(
            &QualifiedState::new(&c, &y),
            &[O::new(K::EquilibriumIsobaricHeatCapacity)],
            &[d],
        )
        .unwrap();
        let r = &batch.results[0];
        assert_eq!(r.status, SolvedStateActionStatus::Available);
        [r.value.unwrap(), r.action.unwrap()]
    };
    let a = cp(0.04, 0.04);
    let b = cp(0.04, 0.19);
    let plus = cp(0.04 + H, 0.04)[0];
    let minus = cp(0.04 - H, 0.04)[0];
    for (x, y) in a.into_iter().zip(b) {
        assert!((x - y).abs() <= 1e-12 * x.abs().max(1.));
    }
    // The solvent inventory is one mole, so d(target)/d(xi) = 1.
    difference("dCp/dtarget", a[1], plus, minus, H, 1e-10);
}

#[test]
fn neutral_trace_entropy_detects_target_induced_amount_change() {
    use epcsaft_props::actions::PropertyObservable;
    let (c, y, _) = thermal_open(ph(), 0.04, 0.);
    let o = O {
        property: Some(PropertyObservable::TotalEntropy),
        ..at_phase(K::PhaseProperty, 0)
    };
    let trace = D {
        feed_amounts_mol: vec![0., 0., 0., 1.],
        ..Default::default()
    };
    for d in [
        D {
            condition_targets: vec![1.],
            ..Default::default()
        },
        D {
            feed_amounts_mol: vec![1., 0., 0., 0.],
            ..Default::default()
        },
    ] {
        let batch =
            solved_state_actions(&QualifiedState::new(&c, &y), &[o], &[trace.clone(), d]).unwrap();
        assert_eq!(
            batch.results[0].status,
            SolvedStateActionStatus::SupportChange
        );
    }
}
