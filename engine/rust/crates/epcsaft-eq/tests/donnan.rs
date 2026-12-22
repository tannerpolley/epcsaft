//! S11 compartment equilibria. Potentials are always second minus first.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::physical_constants::{
    GAS_CONSTANT_J_PER_MOL_K as R, MOLAR_CHARGE_C_PER_MOL as F,
};
use epcsaft_eq::{
    compile::*,
    declared::*,
    driver::{EquilibriumResult, TopologyEvent, solve_compiled},
    nlp::PounceBackend,
    sensitivity::{
        SolvedStateActionDirection as D, SolvedStateActionStatus as S, SolvedStateObservable as O,
        SolvedStateObservableKind as K, solved_state_actions,
    },
    solved_state_difference,
    stability::*,
};
use epcsaft_props::{
    DerivativeOrder, HelmholtzModel,
    density::{DensityBranch, DensityRequest},
};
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
const T: f64 = 298.15;
const P: f64 = 5e6;
fn cell(
    m: &HelmholtzModel,
    n: Vec<f64>,
    supports: [&[usize]; 2],
    guesses: [Vec<f64>; 2],
    spec: [CompartmentSpec; 2],
    swap: bool,
) -> CompiledSystem {
    let mut a = inputs(m, n);
    a.specification.temperature = Intensive::Fixed(T);
    let mut phases = guesses
        .into_iter()
        .enumerate()
        .map(|(i, x)| {
            let mut p = phase(Liquid, Free, supports[i]);
            p.name = format!("liquid{i}");
            p.composition_guess = x;
            p
        })
        .collect::<Vec<_>>();
    let mut compartments = spec.to_vec();
    if swap {
        phases.reverse();
        compartments.reverse();
    }
    let top = DeclaredTopology::new(phases.remove(0), phases).unwrap();
    compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::with_compartments(top, a, compartments).unwrap(),
    )
    .unwrap()
}
fn normalized(mut v: Vec<f64>) -> Vec<f64> {
    let s: f64 = v.iter().sum();
    for x in &mut v {
        *x /= s;
    }
    v
}
fn rho(m: &HelmholtzModel, x: &[f64]) -> f64 {
    m.density_root(
        T,
        P,
        x,
        DensityRequest {
            branch: DensityBranch::Liquid,
            ..Default::default()
        },
    )
    .unwrap()
    .molar_density
}
fn audit(r: &EquilibriumResult) -> [Vec<f64>; 2] {
    let m = r.compiled.model().helmholtz().unwrap();
    let at = r.state.as_ref().unwrap();
    for (i, closure) in r.phase_pressure_closures().unwrap().iter().enumerate() {
        assert_eq!(closure.target_pressure_pa, at.phases[i].pressure);
        assert_eq!(r.phase_snapshot(i).unwrap().pressure, at.phases[i].pressure);
    }
    for (j, &feed) in at.feed.iter().enumerate() {
        close(
            at.phases.iter().map(|f| f.amount * f.composition[j]).sum(),
            feed,
        );
    }
    let mut pressures = [0.; 2];
    let l = std::array::from_fn(|p| {
        let f = &at.phases[p];
        let x = &f.composition;
        let g = m
            .evaluate(T, f.volume, x, DerivativeOrder::PhaseHessian)
            .unwrap()
            .gradient;
        pressures[p] = R * T * (1. / f.volume - g[1]);
        close(pressures[p], f.pressure);
        close(
            x.iter()
                .zip(&r.compiled.inputs().species)
                .map(|(v, s)| v * s.charge as f64)
                .sum(),
            0.,
        );
        x.iter()
            .enumerate()
            .map(|(i, v)| {
                if *v > 0. {
                    (v / f.volume).ln() + g[2 + i]
                } else {
                    0.
                }
            })
            .collect::<Vec<_>>()
    });
    close(
        (pressures[1] - pressures[0]) / P,
        (at.phases[1].pressure - at.phases[0].pressure) / P,
    );
    let y = F * r.voltage(0, 1).unwrap().unwrap_or(0.) / (R * T);
    for &i in &r.compiled.phases()[0].support {
        if r.compiled.phases()[1].support.contains(&i) {
            close(
                l[1][i] - l[0][i] + r.compiled.inputs().species[i].charge as f64 * y,
                0.,
            );
        }
    }
    l
}
fn checks(r: &EquilibriumResult, o: O, ds: &[D]) {
    for d in ds {
        for h in [1e-5, 5e-6] {
            for check in solved_state_difference(r, &[o], d, h, 1e-6, 10.).unwrap() {
                assert_eq!(check.status, "passed", "{check:?} {d:?}");
            }
        }
    }
    for pair in ds.windows(2) {
        let action = |v: &[D]| {
            solved_state_actions(&r.action_state(), &[o], v)
                .unwrap()
                .results[0]
                .action
                .unwrap()
        };
        close(action(pair), action(&[pair[1].clone(), pair[0].clone()]));
    }
}
#[test]
fn osmotic_pressure() {
    // Same ion-specific suppression as the Donnan fixture. The last
    // neutral component is absent and removed by inventory reduction.
    let m = model(&[0, 1, -1, 0]);
    let x = normalized(vec![1., 0.002, 0.002, 0.]);
    let volume = 1.004 / rho(&m, &x);
    let system = |offset| {
        cell(
            &m,
            vec![2., 0.002, 0.002, 0.],
            [&[0], &[0, 1, 2]],
            [vec![1.], x.clone()],
            [
                CompartmentSpec::default(),
                CompartmentSpec {
                    offset,
                    ..Default::default()
                },
            ],
            false,
        )
    };
    let r = solve(&system(PressureOffset::Free {
        guess_pa: 2e5,
        volume_m3: volume,
    }));
    audit(&r);
    assert_eq!(r.voltage(0, 1).unwrap(), None);
    let state = r.state.as_ref().unwrap();
    let f = &state.phases[1];
    close(f.amount * f.volume, volume);
    let pi = f.pressure - P;
    close(r.relative_pressure_pa(1).unwrap(), pi);
    assert!(pi > 0., "osmotic pressure {pi}");
    println!("osmotic pressure {pi:.9} Pa");
    let replay = solve(&system(PressureOffset::Fixed(pi)));
    audit(&replay);
    for (a, b) in state
        .phases
        .iter()
        .zip(&replay.state.as_ref().unwrap().phases)
    {
        close(a.amount, b.amount);
        close(a.volume, b.volume);
    }
    let mut w = DriverLimits::new(&Default::default());
    assert!(
        stability_test(
            &mut PounceBackend,
            &r.compiled,
            &r,
            &Default::default(),
            &mut w
        )
        .is_err()
    );
    assert!(
        discover_from(
            &mut PounceBackend,
            &r.compiled,
            None,
            &Default::default(),
            &mut w
        )
        .is_err()
    );
}
fn bath(sign: i32, i: f64, salt: f64, swap: bool) -> EquilibriumResult {
    permeating(model(&[0, 1, -1, sign]), sign, i, salt, 2. * i, swap)
}
fn permeating(
    m: HelmholtzModel,
    sign: i32,
    i: f64,
    salt: f64,
    carrier: f64,
    swap: bool,
) -> EquilibriumResult {
    let water = 1. / 0.018;
    let outside = normalized(vec![water, i, i, 0.]);
    let cs = rho(&m, &outside) * outside[1];
    let volume = i / cs;

    let (plus, minus) = if sign == 1 {
        (salt, salt + carrier)
    } else {
        (salt + carrier, salt)
    };
    let inside = normalized(vec![water, plus - i, minus - i, carrier]);
    let c = cell(
        &m,
        vec![2. * water, plus, minus, carrier],
        [&[0, 1, 2], &[0, 1, 2, 3]],
        [outside, inside],
        [
            CompartmentSpec::default(),
            CompartmentSpec {
                offset: PressureOffset::Free {
                    volume_m3: volume,
                    guess_pa: 2. * cs * R * T,
                },
                confined_carriers: vec![3],
            },
        ],
        swap,
    );
    solve(&c)
}
fn identity(r: &EquilibriumResult, sign: i32) -> (f64, f64, f64, f64, f64) {
    let l = audit(r);
    let at = r.state.as_ref().unwrap();
    let a = &at.phases[0];
    let b = &at.phases[1];
    let cs = a.composition[1] / a.volume;
    let q = r.confined_charge().unwrap()[1];
    close(q, b.amount * b.composition[3] * sign as f64);
    close(l[1][1] + l[1][2], l[0][1] + l[0][2]);
    let ratio = |j: usize| {
        l[0][j] - (a.composition[j] / a.volume).ln() - l[1][j] + (b.composition[j] / b.volume).ln()
    };
    let gamma = ((ratio(1) + ratio(2)) / 2.).exp();
    let delta = (ratio(1) - ratio(2)) / 2.;
    let psi = r.voltage(0, 1).unwrap().unwrap();
    let y = F * psi / (R * T);
    let u = q / (2. * cs * b.amount * b.volume);
    close(y, delta + (u / gamma).asinh());
    assert_eq!((y - delta).signum(), q.signum());
    let ionic = a.composition[1] / (a.composition[0] * 0.018);
    println!(
        "sign {sign} I {ionic:.13e} ratio {u:.12} y {y:.10} mV {:.9} delta {delta:.7e} gamma-1 {:.7e}",
        psi * 1000.,
        gamma - 1.
    );

    if delta.abs() < (y - delta).abs() {
        assert_eq!(y.signum(), q.signum());
    }
    (ionic, u, psi, delta, y)
}
#[test]
fn tiny_carrier_does_not_resolve_coalescence() {
    let m = model(&[0, 1, -1, -1]);
    let f = 1e-13;
    let c = cell(
        &m,
        vec![2., 0.02 + f, 0.02, f],
        [&[0, 1, 2], &[0, 1, 2, 3]],
        [
            normalized(vec![1., 0.01, 0.01, 0.]),
            normalized(vec![1., 0.01 + f, 0.01, f]),
        ],
        [
            CompartmentSpec::default(),
            CompartmentSpec {
                offset: PressureOffset::Fixed(0.),
                confined_carriers: vec![3],
            },
        ],
        false,
    );
    let r = solve_compiled(&c).unwrap();
    assert_eq!(
        r.topology_event,
        TopologyEvent::Coalescence(0, 1),
        "{:?} {}",
        r.failure,
        r.residual_norm
    );
    assert!(!r.success);
    let a = solved_state_actions(
        &r.action_state(),
        &[O::new(K::PhaseAmount)],
        &[D {
            temperature_k: 1.,
            ..Default::default()
        }],
    )
    .unwrap();
    assert_eq!(a.results[0].status, S::NonuniqueCoalescedPhases);
    assert!(a.results[0].action.is_none());
}
#[test]
fn asymmetric_donnan() {
    for sign in [1, -1] {
        let mut p = model(&[0, 1, -1, sign]).parameters().clone();
        p.sigma_constant[1] = 2.4;
        p.sigma_constant[2] = 4.2;
        let m = HelmholtzModel::new(p, vec![]).unwrap();
        let r = permeating(m.clone(), sign, 0.1, 0.15, 0.2, false);
        let (_, _, _, delta, _) = identity(&r, sign);
        if sign == 1 {
            // At high salt the activity asymmetry reverses the voltage.
            let dilute = permeating(m, sign, 2., 4., 0.02, false);
            let (_, _, _, delta, y) = identity(&dilute, sign);
            assert!(delta.abs() > (y - delta).abs());
            assert!(y < 0.);
        }
        assert!(delta.abs() > 1e-3);
        let obs = [
            K::PotentialDifference,
            K::PhaseAmount,
            K::PhasePressure,
            K::PhaseMoleFraction,
        ]
        .map(|k| O {
            phase: 1,
            component: usize::from(k == K::PhaseMoleFraction),
            ..O::new(k)
        });
        for d in [
            D {
                temperature_k: T,
                ..Default::default()
            },
            D {
                pressure_pa: 5e7,
                ..Default::default()
            },
            D {
                feed_amounts_mol: vec![0., 1., 1., 0.],
                ..Default::default()
            },
            D {
                feed_amounts_mol: vec![10. / 0.018, 0., 0., 0.],
                ..Default::default()
            },
            D {
                feed_amounts_mol: vec![0., -0.1 * sign as f64, 0., 0.1],
                ..Default::default()
            },
            D {
                phase_volumes_m3: vec![0.0005],
                ..Default::default()
            },
        ] {
            for h in [1e-5, 5e-6] {
                for check in solved_state_difference(&r, &obs, &d, h, 1e-6, 10.).unwrap() {
                    assert_eq!(check.status, "passed", "{check:?} {d:?}");
                }
            }
        }
    }
}
#[test]
fn nonideal_donnan() {
    for sign in [1, -1] {
        // Total co-ion inventories in the finite, symmetric salt bath.
        // Each inventory was calibrated using the native salt-feed actions.
        // Verify the resulting external molality and charge ratio independently.
        for (i, salt) in [
            (1e-2, 1.4462515263638722e-2),
            (1e-3, 1.4246765187924861e-3),
            (1e-4, 1.4175662873364446e-4),
            (1e-5, 1.4152785409055688e-5),
        ] {
            let r = bath(sign, i, salt, false);
            let (ionic, u, psi, _, _) = identity(&r, sign);
            close(ionic, i);
            close(u, sign as f64);
            let voltage = O {
                phase: 1,
                ..O::new(K::PotentialDifference)
            };
            let salt_action = solved_state_actions(
                &r.action_state(),
                &[voltage],
                &[D {
                    feed_amounts_mol: vec![0., i, i, 0.],
                    ..Default::default()
                }],
            )
            .unwrap();
            assert!(salt_action.results[0].action.unwrap().is_finite());
            if i == 1e-2 {
                let rev = bath(sign, i, salt, true);
                close(rev.voltage(0, 1).unwrap().unwrap(), -psi);
                assert_eq!(rev.pressure_reference(), Some(1));
            }
        }
    }
}

// With two confined solvents a common cation balances two distinct
// immobile anions. The solvent amounts fix each side independently.
fn confined(rigid: bool, h: f64, change: &D) -> EquilibriumResult {
    use epcsaft_props::{ActiveParameter, ParameterFamily};
    let initial = model(&[0, 1, -1, -1, 0]);
    let center = epcsaft_props::HelmholtzModel::new(
        initial.parameters().clone(),
        vec![ActiveParameter {
            family: ParameterFamily::Kij,
            indices: vec![1, 5],
        }],
    )
    .unwrap()
    .with_active_values(&[0.03])
    .unwrap();
    let m = center
        .with_active_values(&[0.03 + h * change.active_parameters.first().copied().unwrap_or(0.)])
        .unwrap();
    let left = normalized(vec![1., 0.03, 0.03, 0., 0.]);
    let right = normalized(vec![0., 0.06, 0., 0.06, 0.8]);
    let offset = if rigid {
        PressureOffset::Free {
            volume_m3: 0.92 / rho(&center, &right),
            guess_pa: 1e5,
        }
    } else {
        PressureOffset::Fixed(-1e5)
    };
    let c = cell(
        &m,
        vec![1., 0.09, 0.03, 0.06, 0.8],
        [&[0, 1, 2], &[1, 3, 4]],
        [left, right],
        [
            CompartmentSpec {
                offset: PressureOffset::Fixed(2e5),
                confined_carriers: vec![2],
            },
            CompartmentSpec {
                offset,
                confined_carriers: vec![3],
            },
        ],
        false,
    );
    if change.pressure_pa == 0. {
        return solve(&c);
    }
    let mut a = c.inputs().clone();
    a.specification.pressure = Intensive::Fixed(P + h * change.pressure_pa);
    solve(
        &compile_declared(
            c.model(),
            &DeclaredProblem::new(c.topology().clone(), a).unwrap(),
        )
        .unwrap(),
    )
}
#[test]
fn offset_and_volume_actions() {
    let voltage = O {
        phase: 1,
        ..O::new(K::PotentialDifference)
    };
    for rigid in [false, true] {
        let r = confined(rigid, 0., &D::default());
        audit(&r);
        assert_eq!(r.voltage_references(), [0]);
        assert_eq!(r.confined_charge().unwrap(), [-0.03, -0.06]);
        let phases = &r.state.as_ref().unwrap().phases;
        close(phases[0].pressure, P + 2e5);
        if !rigid {
            close(phases[1].pressure - phases[0].pressure, -3e5);
            close(r.relative_pressure_pa(1).unwrap(), -3e5);
        }
        let theta = D {
            active_parameters: vec![0.1],
            ..Default::default()
        };
        let mechanical = if rigid {
            D {
                phase_volumes_m3: vec![1e-6],
                ..Default::default()
            }
        } else {
            D {
                pressure_offsets_pa: vec![0., 5e7],
                ..Default::default()
            }
        };
        let ds = [
            D {
                temperature_k: 10.,
                ..Default::default()
            },
            D {
                pressure_pa: 5e7,
                ..Default::default()
            },
            D {
                feed_amounts_mol: vec![0., 0.01, 0.01, 0., 0.],
                ..Default::default()
            },
            theta.clone(),
            mechanical.clone(),
        ];
        checks(&r, voltage, &ds);
        let bad = D {
            feed_amounts_mol: vec![0., 0., 0., 0.01, 0.],
            ..Default::default()
        };
        let action = solved_state_actions(&r.action_state(), &[voltage], &[bad]);
        assert!(action.is_err() || action.unwrap().results[0].action.is_none());
        for (vary, probe) in [(&theta, &mechanical), (&ds[1], &ds[2])] {
            let mixed = solved_state_actions(
                &r.action_state(),
                &[voltage],
                &[vary.clone(), probe.clone()],
            )
            .unwrap()
            .results[0]
                .action
                .unwrap();
            let first = |h| {
                let neighbor = confined(rigid, h, vary);
                solved_state_actions(
                    &neighbor.action_state(),
                    &[voltage],
                    std::slice::from_ref(probe),
                )
                .unwrap()
                .results[0]
                    .action
                    .unwrap()
            };
            for h in [1e-5, 5e-6] {
                let (p, m) = (first(h), first(-h));
                let check = epcsaft_core::convergence::difference_check(
                    "voltage".into(),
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
    }
}

#[test]
fn zero_offsets_preserve_the_supplied_ionic_liquid_split() {
    use epcsaft_props::{ActiveParameter, ParameterFamily};
    let m = model(&[0, 0, 1, -1]);
    let m = HelmholtzModel::new(
        m.parameters().clone(),
        vec![ActiveParameter {
            family: ParameterFamily::Kij,
            indices: vec![1, 4],
        }],
    )
    .unwrap()
    .with_active_values(&[0.5])
    .unwrap();
    let mut a = inputs(&m, vec![0.49, 0.49, 0.01, 0.01]);
    a.specification.temperature = Intensive::Fixed(T);
    let mut left = phase(Liquid, Free, &[0, 1, 2, 3]);
    left.composition_guess = vec![0.97, 0.01, 0.01, 0.01];
    let mut right = left.clone();
    right.name = "right".into();
    right.composition_guess.swap(0, 1);
    let top = DeclaredTopology::new(left, vec![right]).unwrap();
    let ordinary = solve(&compile(&m, top.clone(), a.clone()));
    let zero =
        DeclaredProblem::with_compartments(top, a, vec![CompartmentSpec::default(); 2]).unwrap();
    let extended = solve(&compile_declared(&CompiledModel::Helmholtz(m), &zero).unwrap());
    assert_eq!(ordinary.coordinates(), extended.coordinates());
    assert_eq!(ordinary.work_consumed, extended.work_consumed);
    println!("ionic LLE {:?}", extended.work_consumed);
}
#[test]
fn disappearing_carrier_phase_is_retained() {
    use epcsaft_eq::driver::{StartPoint, TopologyEvent, try_solve_compiled};
    let r = confined(false, 0., &D::default());
    let mut y = r.coordinates().to_vec();
    let j = r.compiled.layout().phases()[1].amount.unwrap();
    y[j] = 0.;
    assert_eq!(
        epcsaft_eq::driver::check_topology(&r.compiled, &y).unwrap(),
        TopologyEvent::PhaseDisappearance(1)
    );
    // Put the policy threshold just above the known inside fraction.
    // A zero starting amount alone can legitimately move back inside.
    let mut inputs = r.compiled.inputs().clone();
    inputs.policy.phase_disappearance_amount = 0.48;
    let declared = DeclaredProblem::new(r.compiled.topology().clone(), inputs).unwrap();
    let c = compile_declared(r.compiled.model(), &declared).unwrap();
    let failed = try_solve_compiled(
        &c,
        &StartPoint::coordinates(r.coordinates().to_vec()),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(failed.topology_event, TopologyEvent::PhaseDisappearance(1));
    assert_eq!(failed.vanished_phase.as_ref().unwrap().0, 1);
    assert!(!failed.success);
    assert!(failed.voltage(0, 1).is_err());
    assert_eq!(
        failed.compiled.topology().compartments()[1].confined_carriers,
        [3]
    );
}
