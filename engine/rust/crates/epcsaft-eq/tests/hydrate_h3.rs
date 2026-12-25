//! Fixed-TP free hydrate. Synthetic reference pressure, volume and guest interval.
mod hydrate;
use Intensive::Fixed;
use epcsaft_eq::{
    compile::{CompiledModel, CompiledSystem, compile_declared},
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::{
        EquilibriumResult, EquilibriumStart, constraint_weights, solve_compiled,
        solve_equilibrium_starts,
    },
    layout::{Coordinate, RowKind},
    math::{FullPivLU, LuControls, Matrix},
    nlp::PounceBackend,
    problem::*,
    rows,
    sensitivity::{
        SolvedStateActionDirection, SolvedStateObservable, solved_state_actions,
        solved_state_observable_value,
    },
};
use epcsaft_props::{
    CageGuestOccupancy, GuestOccupancy, HelmholtzModel, ThermochemistryRecord,
    ideal::{Anchor, Correlation, Form, Interval},
};
use hydrate::{P0, ROW, inputs, model, topology};

fn mixed() -> DeclaredInputs {
    let mut a = inputs(Fixed(278.), Fixed(3.5e6));
    a.species.push(Species {
        id: "CO2".into(),
        charge: 0,
        molar_mass_kg_per_mol: Some(0.04401),
    });
    a.feed.values = vec![1., 0.08, 0.02];
    let reference = a.source_reference.as_mut().unwrap();
    reference
        .species_reference
        .push(SpeciesReference::InfiniteDilution);
    reference.solute_molality_ratios.push(1.);
    let s = &mut a.solids[0];
    s.amount = AmountKind::Free;
    s.dissolution.stoichiometry.push(0.);
    for (site, (a, b_k)) in s
        .cage
        .as_mut()
        .unwrap()
        .cages
        .iter_mut()
        .zip([(0.2474, 3410.), (42.46, 2813.)])
    {
        site.guests.push(CageGuestOccupancy {
            species_index: 2,
            occupancy: GuestOccupancy::TwoParameter {
                a_k_per_pa: a / (1000. * P0),
                b_k,
                temperature_min_k: 260.,
                temperature_max_k: 300.,
            },
        });
    }
    a
}
fn solve(a: DeclaredInputs, liquid_only: bool) -> EquilibriumResult {
    let n = a.species.len();
    let mut top = topology(n);
    if liquid_only {
        top = DeclaredTopology::new(top.phases()[0].clone(), vec![]).unwrap();
    }
    let c = compile_declared(&model(n), &DeclaredProblem::new(top, a).unwrap()).unwrap();
    solve_compiled(&c).unwrap()
}
fn state(r: &EquilibriumResult) -> (&CompiledSystem, &rows::PhasePoint) {
    assert!(
        r.success,
        "{:?} residuals {:?} point {:?} attempts {:?}",
        r.failure,
        r.classified_residuals,
        r.coordinates(),
        r.attempts
    );
    (&r.compiled, r.state.as_ref().unwrap())
}
fn action_refused(r: &EquilibriumResult) {
    let result = solved_state_actions(
        &r.action_state(),
        &[SolvedStateObservable::new(
            SolvedStateObservableKind::SolidAmount,
        )],
        &[SolvedStateActionDirection {
            pressure_pa: 1.,
            ..Default::default()
        }],
    )
    .unwrap();
    assert_eq!(
        result.results[0].status,
        SolvedStateActionStatus::FreeCageHydrate
    );
}
#[test]
fn mixed_guest_inventory_and_curvature() {
    let r = solve(mixed(), false);
    let (c, p) = state(&r);
    let l = c.layout();
    assert_eq!(
        (
            l.unknown_count(),
            l.rows().len(),
            l.optimizer_size(),
            l.constraint_rows().count()
        ),
        (20, 20, 17, 7)
    );
    let j = c.solids()[0].column.unwrap();
    let amount = p.point[j];
    let occ = rows::cage_occupancy(c, p, 0).unwrap().unwrap();
    let affinity = rows::solid_affinity(c, p, 0).unwrap();
    eprintln!(
        "A24 n={amount} affinity={affinity} occupancy={occ:?} minimum={:?} equilibrated={:?} band={:?}",
        r.reduced_hessian_minimum, r.reduced_hessian_equilibrated, r.reduced_hessian_band
    );
    assert!((0.05..=0.5).contains(&amount) && affinity.abs() <= ROW);
    assert!(r.reduced_hessian_equilibrated.unwrap() > r.reduced_hessian_band.unwrap());
    for (i, &feed) in c.n_feed().iter().enumerate() {
        let fluid = p
            .phases
            .iter()
            .map(|f| f.amount * f.composition[i])
            .sum::<f64>();
        let fixed = fluid + amount * c.inputs().solids[0].dissolution.stoichiometry[i] - feed;
        let error = fixed
            + if i == 0 {
                0.
            } else {
                amount * occ.trapped_guest_moles_per_water[i - 1]
            };
        eprintln!("species {i} fluid={fluid} error={error} constant balance fault={fixed}");
        assert!(error.abs() <= ROW * c.feed_total());
        if i > 0 {
            assert!(fixed.abs() > ROW * c.feed_total());
        }
    }
    action_refused(&r);
    let checks = c.jacobian_difference(&p.point, 1e-6, 1e-6, 10.).unwrap();
    assert_eq!(checks.len(), 400);
    eprintln!(
        "max Jacobian ratio {}",
        checks.iter().map(|v| v.ratio).fold(0., f64::max)
    );
    for check in checks {
        assert_eq!(check.status, "passed", "{check:?}");
    }
    let mut weights = constraint_weights(c, p);
    let h = rows::hessian_at(c, p, &weights).unwrap();
    for (row, w) in l.constraint_rows().zip(&mut weights) {
        if l.rows()[row].kind == RowKind::CageNormalization {
            *w = 0.;
        }
    }
    let fault = rows::hessian_at(c, p, &weights).unwrap();
    let n = p.point.len();
    assert!(h[j * n + j].abs() <= ROW);
    let mut negative = false;
    for (k, &col) in l.columns().iter().enumerate() {
        let Coordinate::LogCageFraction(_, m, slot) = col else {
            continue;
        };
        let site = &occ.cages[m];
        let theta = if slot == 0 {
            site.empty_fraction
        } else {
            site.guest_occupancies[slot - 1]
        };
        assert!((p.point[k].exp() - theta).abs() <= ROW);
        let nu = c.inputs().solids[0].cage.as_ref().unwrap().cages[m].multiplicity_per_water;
        let diag = amount * nu * theta;
        let cross = nu * theta * (1. + site.empty_fraction.ln());
        eprintln!(
            "slot {m},{slot} diag={} cross={} zero-weight diag={}",
            h[k * n + k],
            h[j * n + k],
            fault[k * n + k]
        );
        assert!(h[k * n + k] > 0. && (h[k * n + k] - diag).abs() <= ROW * diag);
        assert!((h[j * n + k] - cross).abs() <= ROW * cross.abs());
        for (b, other) in l.columns().iter().enumerate() {
            if k != b && matches!(other, Coordinate::LogCageFraction(..)) {
                assert!(h[k * n + b].abs() <= ROW * diag);
            }
        }
        assert!((fault[k * n + k] - diag).abs() > ROW * diag);
        if site.empty_fraction.ln() < -2. {
            assert!(fault[k * n + k] < 0.);
            negative = true;
        }
    }
    assert!(negative);
}

#[test]
fn conserved_guest_gauge() {
    let r = solve(mixed(), false);
    let (c, p) = state(&r);
    let base = rows::evaluate_at(c, p).unwrap();
    let mut moved = p.clone();
    let delta = 0.75;
    moved.standard.derivative[0][1] += delta;
    let compare = |q: &rows::PhasePoint| {
        let eval = rows::evaluate_at(c, q).unwrap();
        let error = c
            .layout()
            .rows()
            .iter()
            .enumerate()
            .filter(|(_, row)| {
                matches!(
                    row.kind,
                    RowKind::Chemical | RowKind::CageOccupancy | RowKind::SolidAffinity
                )
            })
            .map(|(i, _)| (eval.values[i] - base.values[i]).abs())
            .fold(0., f64::max);
        let occ = |point| {
            rows::cage_occupancy(c, point, 0)
                .unwrap()
                .unwrap()
                .cages
                .into_iter()
                .flat_map(|m| std::iter::once(m.empty_fraction).chain(m.guest_occupancies))
                .collect::<Vec<_>>()
        };
        let fractions = occ(q)
            .iter()
            .zip(occ(p))
            .map(|(a, b)| (a - b).abs())
            .fold(0., f64::max);
        (error, fractions, eval.objective - base.objective)
    };
    let bad = compare(&moved);
    let shift = FullPivLU::factor(
        &c.b().transpose(),
        LuControls {
            pivot_tolerance: 3. * f64::EPSILON,
            residual_tolerance: 1e-12,
        },
    )
    .unwrap()
    .solve(&[0., delta, 0.])
    .unwrap();
    for (v, d) in moved.point[c.layout().primal_size()..]
        .iter_mut()
        .zip(shift)
    {
        *v += d;
    }
    let good = compare(&moved);
    eprintln!("gauge (row, fraction, objective) {good:?}, standard alone {bad:?}");
    assert!(
        good.0 <= 1e-12
            && good.1 <= 1e-12
            && (good.2 - delta * c.n_feed()[1]).abs() <= 1e-12 * base.objective.abs()
    );
    assert!(bad.0 > ROW && bad.1 > ROW);
}

fn binary(guest: f64, pressure: f64) -> DeclaredInputs {
    let mut a = inputs(Fixed(280.), Fixed(pressure));
    a.solids[0].amount = AmountKind::Free;
    a.feed.values = vec![1. - guest, guest];
    a
}
#[test]
fn one_fluid_and_absent_actions() {
    // Synthetic ideal-gas cp for both fluids, no lattice calorics.
    let interval = Interval {
        lower: 200.,
        upper: 400.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![52., 0.12],
                Anchor {
                    t: 300.,
                    h: 0.,
                    s: 0.,
                },
            ),
        },
    };
    let thermal = ThermochemistryRecord {
        standard_pressure: 1e5,
        component_intervals: vec![vec![interval]; 2],
        formation_references: vec![],
    };
    let m = CompiledModel::Helmholtz(
        HelmholtzModel::with_options(
            model(2).helmholtz().unwrap().parameters().clone(),
            vec![],
            Some(thermal),
            Default::default(),
        )
        .unwrap(),
    );
    for (feed, present) in [(0.001, true), (0.0005, false)] {
        let r = solve_compiled(&liquid(&m, feed)).unwrap();
        for k in [
            SolvedStateObservableKind::SystemEnthalpy,
            SolvedStateObservableKind::SystemEntropy,
            SolvedStateObservableKind::SystemInternalEnergy,
        ] {
            let v = solved_state_observable_value(&r.action_state(), SolvedStateObservable::new(k))
                .unwrap();
            eprintln!("present={present} {k:?} {:?} {:?}", v.status, v.value);
            if present {
                assert_eq!(v.status, SolvedStateActionStatus::MissingThermochemistry);
                assert!(v.value.is_none());
            } else {
                assert_eq!(v.status, SolvedStateActionStatus::Available);
                assert!(v.value.is_some_and(f64::is_finite));
            }
        }
        let (c, p) = state(&r);
        let n = c.solids()[0].column.map_or(0., |j| p.point[j]);
        let affinity = rows::solid_affinity(c, p, 0).unwrap();
        eprintln!(
            "L+H guest={feed} n={n} affinity={affinity} fluid={:?}",
            p.phases[0].composition
        );
        assert_eq!(r.active_solids, [present]);
        assert!(if present {
            n > 0. && affinity.abs() <= ROW
        } else {
            n == 0. && affinity < 0.
        });
        action_refused(&r);
    }
}
#[test]
fn excess_phase_keeps_the_supersaturated_state() {
    let mut a = binary(0.3, 8e6);
    a.feed.values[0] = 1.;
    let r = solve(a, false);
    assert!(
        !r.success
            && matches!(r.failure,Some(DeclaredError::RefusedOperation{operation:RefusedOperation::ExcessHydratePhase,ref detail}) if ["sI","L","V"].iter().all(|s|detail.contains(s))),
        "{:?}",
        r.failure
    );
    let p = r.state.as_ref().unwrap();
    let affinity = rows::solid_affinity(&r.compiled, p, 0).unwrap();
    eprintln!(
        "excess {:?} affinity={affinity} amounts={:?}",
        r.failure,
        p.phases.iter().map(|f| f.amount).collect::<Vec<_>>()
    );
    assert!(affinity > ROW && p.phases.len() == 2 && r.active_solids == [false]);
}

#[test]
fn small_excess_preserves_onset_occupancies() {
    let mut a = mixed();
    a.specification.pressure = Intensive::Free(Some(3.5e6));
    a.solids[0].amount = AmountKind::Saturated;
    let onset = solve(a.clone(), false);
    let (c, p) = state(&onset);
    let reference = rows::cage_occupancy(c, p, 0).unwrap().unwrap();
    // Follow the tie line by adding just the water and guests in a small
    // amount of incipient hydrate. All fluid intensives must stay fixed.
    let excess = 1e-5;
    a.specification.pressure = Fixed(p.pressure);
    a.solids[0].amount = AmountKind::Free;
    for (n, q) in a
        .feed
        .values
        .iter_mut()
        .zip(std::iter::once(1.).chain(reference.trapped_guest_moles_per_water))
    {
        *n += excess * q;
    }
    let r = solve(a, false);
    let (present, at) = state(&r);
    let amount = at.point[present.solids()[0].column.unwrap()];
    let actual = rows::cage_occupancy(present, at, 0).unwrap().unwrap();
    let mut error = 0_f64;
    for (x, y) in reference.cages.iter().zip(&actual.cages) {
        for (a, b) in std::iter::once(&x.empty_fraction)
            .chain(&x.guest_occupancies)
            .zip(std::iter::once(&y.empty_fraction).chain(&y.guest_occupancies))
        {
            assert!((a - b).abs() <= ROW);
            error = error.max((a - b).abs());
        }
    }
    eprintln!(
        "small excess P={} n={amount} max fraction error={error}",
        p.pressure
    );
    assert!((amount - excess).abs() <= ROW * c.feed_total());
}

#[test]
fn empty_only_family_has_an_interior_domain() {
    let mut a = mixed();
    // A synthetic empty family cannot affect the partition or the feed.
    let sites = &mut a.solids[0].cage.as_mut().unwrap().cages;
    let mut empty = sites[0].clone();
    for guest in &mut empty.guests {
        guest.occupancy = GuestOccupancy::Excluded;
    }
    sites.insert(0, empty);
    let r = solve(a, false);
    let (c, at) = state(&r);
    let occ = rows::cage_occupancy(c, at, 0).unwrap().unwrap();
    let u = at.point[c
        .layout()
        .column(Coordinate::LogCageFraction(0, 0, 0))
        .unwrap()];
    let n = at.point[c.solids()[0].column.unwrap()];
    eprintln!(
        "empty family n={n} empty={} log={u}",
        occ.cages[0].empty_fraction
    );
    assert!(
        n > 0.
            && u.abs() <= ROW
            && occ.cages[0].empty_fraction == 1.
            && occ.cages[0].guest_occupancies == [0., 0.]
    );
    assert_eq!(c.layout().unknown_count(), 21);
}

#[test]
fn removed_guest_has_no_slot_or_inventory() {
    let mut a = mixed();
    a.specification.pressure = Fixed(8e6);
    a.specification.temperature = Fixed(280.);
    a.feed.values = vec![0.999, 0.001, 0.];
    let r = solve(a, true);
    let (c, p) = state(&r);
    assert_eq!(r.active_solids, [true]);
    assert_eq!(c.removed_species(), [2]);
    let occ = rows::cage_occupancy(c, p, 0).unwrap().unwrap();
    for (m, site) in occ.cages.iter().enumerate() {
        assert!(
            c.layout()
                .column(Coordinate::LogCageFraction(0, m, 2))
                .is_none()
        );
        assert_eq!(site.guest_occupancies[1], 0.);
    }
    assert_eq!(occ.trapped_guest_moles_per_water[1], 0.);
}

fn liquid(m: &CompiledModel, feed: f64) -> CompiledSystem {
    let top = DeclaredTopology::new(topology(2).phases()[0].clone(), vec![]).unwrap();
    compile_declared(m, &DeclaredProblem::new(top, binary(feed, 8e6)).unwrap()).unwrap()
}

#[test]
fn previous_absent_across_boundary() {
    let m = model(2);
    let absent = solve_compiled(&liquid(&m, 0.0005)).unwrap();
    assert!(absent.success && absent.active_solids == [false]);
    for (feed, present) in [(0.0005, false), (0.001, true)] {
        let c = liquid(&m, feed);
        let starts = solve_equilibrium_starts(
            &mut PounceBackend,
            &c,
            &[EquilibriumStart {
                previous: Some(absent.clone()),
                ..Default::default()
            }],
            &Default::default(),
        )
        .unwrap();
        let r = starts.results[0].as_ref().unwrap();
        let (system, at) = state(r);
        assert_eq!(r.active_solids, [present]);
        let affinity = rows::solid_affinity(system, at, 0).unwrap();
        assert!(if present {
            affinity.abs() <= ROW && at.point[system.solids()[0].column.unwrap()] > 0.
        } else {
            affinity < -ROW
        });
    }
}

#[test]
fn vanished_hydrate_retains_both_candidates() {
    // Supersaturate the solved fluid by a trace: affinity resolves before
    // the lever amount passes the free-phase disappearance threshold.
    let reference = solve(binary(0.001, 8e6), true);
    let x = state(&reference).1.phases[0].composition[1];
    let r = solve(binary(x + 1e-9, 8e6), true);
    assert!(
        !r.success
            && matches!(
                r.failure,
                Some(DeclaredError::RefusedOperation {
                    operation: RefusedOperation::HydrateClassification,
                    ..
                })
            ),
        "{:?}",
        r.failure
    );
    let at = r.state.as_ref().unwrap();
    assert!(rows::solid_affinity(&r.compiled, at, 0).unwrap() > ROW);
    let present = r.vanished_hydrate.as_deref().unwrap();
    let (c, p) = state(present);
    let h = p.point[c.solids()[0].column.unwrap()];
    eprintln!("vanished h={h} residual={}", present.residual_norm);
    assert!(
        h > 0.
            && h <= p.feed_total * c.inputs().policy.phase_disappearance_amount
            && present.residual_norm <= ROW
    );
}

fn structure_ii(m: &CompiledModel, water: f64) -> CompiledSystem {
    let mut a = mixed();
    a.specification.pressure = Fixed(3e6);
    a.feed.values = vec![water, 0.35, 0.15];
    a.species[2].id = "propane".into();
    a.species[2].molar_mass_kg_per_mol = Some(0.044096);
    let solid = &mut a.solids[0];
    solid.dissolution.name = "sII".into();
    solid.dissolution.law = hydrate::thermal(883.82, -4984.42, 38.12, 0.141);
    solid.molar_volume_m3_per_mol = 23.1950e-6;
    let cages = &mut solid.cage.as_mut().unwrap().cages;
    let guest = |a: f64, b_k| GuestOccupancy::TwoParameter {
        a_k_per_pa: a / (1000. * P0),
        b_k,
        temperature_min_k: 260.,
        temperature_max_k: 300.,
    };
    cages[0].multiplicity_per_water = 2. / 17.;
    cages[1].multiplicity_per_water = 1. / 17.;
    cages[0].guests[0].occupancy = guest(0.2207, 3453.);
    cages[0].guests[1].occupancy = GuestOccupancy::Excluded;
    cages[1].guests[0].occupancy = guest(100., 1916.);
    cages[1].guests[1].occupancy = guest(5.455, 4638.);
    compile_declared(m, &DeclaredProblem::new(topology(3), a).unwrap()).unwrap()
}

#[test]
fn hydrocarbon_liquid_lever_rule() {
    let m = hydrate::guest_model(3, "propane", [2.002, 3.6184, 208.11, 44.096]);
    let reference = solve_compiled(&structure_ii(&m, 0.9)).unwrap();
    let (c, at) = state(&reference);
    assert!(at.phases[0].composition[2] > 0.8);
    let uptake = rows::cage_occupancy(c, at, 0)
        .unwrap()
        .unwrap()
        .trapped_guest_moles_per_water;
    // Three phases and three components at fixed TP: the reference
    // compositions are invariant; only the three extensive amounts vary.
    let lever = Matrix::from_fn(3, 3, |i, j| {
        if j < 2 {
            at.phases[j].composition[i]
        } else if i == 0 {
            1.
        } else {
            uptake[i - 1]
        }
    });
    let lu = FullPivLU::factor(
        &lever,
        LuControls {
            pivot_tolerance: 3. * f64::EPSILON,
            residual_tolerance: 1e-12,
        },
    )
    .unwrap();
    for water in [0.7, 1., 1.1, 1.3] {
        let system = structure_ii(&m, water);
        let expected = lu.solve(system.n_feed()).unwrap();
        let r = solve_compiled(&system).unwrap();
        let (c, p) = state(&r);
        let actual = [
            p.phases[0].amount,
            p.phases[1].amount,
            p.point[c.solids()[0].column.unwrap()],
        ];
        eprintln!(
            "w={water} actual={actual:?} lever={expected:?} residual={}",
            r.residual_norm
        );
        assert!(r.residual_norm <= ROW);
        for (n, target) in actual.iter().zip(expected) {
            assert!(target > 0. && (n - target).abs() <= ROW * c.feed_total());
        }
    }
}

#[test]
fn collapsed_vapor_is_not_a_classification_conflict() {
    let m = hydrate::guest_model(3, "propane", [2.002, 3.6184, 208.11, 44.096]);
    let c = structure_ii(&m, 1.1);
    // Leave room for the absent and first present solve only.
    let mut limits = epcsaft_eq::driver::DriverLimits::default();
    limits.remaining.attempts = 2;
    let failed = epcsaft_eq::driver::solve_policy(
        &c,
        &Default::default(),
        &mut PounceBackend,
        &mut limits,
        None,
        false,
        false,
    )
    .unwrap();
    let p = failed.state.as_ref().unwrap();
    let h = p.point[c.solids()[0].column.unwrap()];
    eprintln!(
        "failed h={h} residual={} event={:?} failure={:?}",
        failed.residual_norm, failed.topology_event, failed.failure
    );
    assert!(
        !failed.success
            && failed.residual_norm > ROW
            && h <= 0.
            && failed.topology_event == epcsaft_eq::driver::TopologyEvent::PhaseDisappearance(1)
            && failed.vanished_hydrate.is_none()
    );
    assert!(!matches!(
        failed.failure,
        Some(DeclaredError::RefusedOperation {
            operation: RefusedOperation::HydrateClassification,
            ..
        })
    ));
}

#[test]
fn zero_hydrate_with_unsatisfied_rows_is_not_a_conflict() {
    // A zero amount alone is inconclusive. Supply an inadmissible empty
    // fraction so the bounded corrector must retain the uncorrected point.
    let c = liquid(&model(2), 0.001);
    let mut seed = solve_compiled(&c).unwrap().coordinates().to_vec();
    let j = c.solids()[0].column.unwrap();
    seed[j] = 0.;
    seed[c
        .layout()
        .column(Coordinate::LogCageFraction(0, 0, 0))
        .unwrap()] = 0.01;
    let failed = epcsaft_eq::driver::solve_policy(
        &c,
        &epcsaft_eq::driver::StartPoint::coordinates(seed),
        &mut PounceBackend,
        &mut Default::default(),
        None,
        false,
        false,
    )
    .unwrap();
    eprintln!(
        "zero h residual={} failure={:?}",
        failed.residual_norm, failed.failure
    );
    assert_eq!(failed.state.as_ref().unwrap().point[j], 0.);
    assert!(!failed.success && failed.residual_norm > ROW && failed.vanished_hydrate.is_none());
    assert!(matches!(
        failed.failure,
        Some(DeclaredError::InvalidInput(_))
    ));
}
