use AmountKind::{Free, Pinned};
use PhaseKind::{Liquid, Vapor};
use TargetKind::{Enthalpy, Entropy, InternalEnergy, Volume};
use epcsaft_eq::declared::*;
use epcsaft_eq::feed::{Chart, feed_composition, feed_inventory};
use epcsaft_eq::layout::{
    BalanceShape, Condition, Coordinate as C, EnvelopeCoordinate, Layout, Row, RowKind as R,
};
use epcsaft_eq::nlp::Dual;

// Named tolerances and bounds in native/core/numerical_policy.hpp and
// the stoichiometric charge test in native/equilibrium/request_compile.cpp.
fn policy() -> EquilibriumPolicy {
    EquilibriumPolicy {
        tolerances: Tolerances {
            composition_sum: 1e-12,
            reaction_charge: f64::EPSILON.sqrt(),
            row: 1e-10,
        },
        packing_floor: f64::MIN_POSITIVE,
        packing_ceiling: 0.74,
        phase_disappearance_amount: 1e-8,
    }
}

fn phase(name: &str, kind: PhaseKind, amount: AmountKind) -> PhaseSpec {
    PhaseSpec {
        name: name.into(),
        kind,
        amount,
        support: vec![0, 1],
        composition_guess: vec![],
        packing_guess: None,
    }
}
fn liquid() -> PhaseSpec {
    phase("L", Liquid, Free)
}
fn two(amount: AmountKind) -> DeclaredTopology {
    DeclaredTopology::new(liquid(), vec![phase("V", Vapor, amount)]).unwrap()
}
fn one() -> DeclaredTopology {
    DeclaredTopology::new(liquid(), vec![]).unwrap()
}
fn species(id: &str, charge: i32, mass: f64) -> Species {
    Species {
        id: id.into(),
        charge,
        molar_mass_kg_per_mol: Some(mass),
    }
}
fn feed(kind: FeedKind, values: Vec<f64>) -> Feed {
    Feed {
        kind,
        values,
        solvent: vec![],
        solvent_mass_kg: 1.0,
    }
}
fn inputs() -> DeclaredInputs {
    DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: vec![species("A", 0, 0.125), species("B", 0, 0.25)],
        specification: Specification {
            temperature: Intensive::Fixed(300.0),
            pressure: Intensive::Fixed(1e5),
            targets: vec![],
        },
        feed: feed(FeedKind::Amounts, vec![2.0, 6.0]),
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        source_reference: None,
        solids: vec![],
        loading: None,
        policy: policy(),
        limits: EquilibriumWorkLimits::default(),
    }
}
fn flash(t: bool, p: bool, targets: &[TargetKind]) -> DeclaredInputs {
    let mut a = inputs();
    if t {
        a.specification.temperature = Intensive::Free(Some(300.0));
    }
    if p {
        a.specification.pressure = Intensive::Free(Some(1e5));
    }
    a.specification.targets = targets
        .iter()
        .map(|&k| (k, TargetValue::Extensive(1.0)))
        .collect();
    a
}
fn layout(topology: DeclaredTopology, a: DeclaredInputs) -> Layout {
    let rank = a.species.len() - a.reactions.len();
    let problem = DeclaredProblem::new(topology, a).unwrap();
    Layout::new(
        &problem,
        BalanceShape {
            rank,
            conserves_total_moles: true,
        },
    )
    .unwrap()
}
fn kinds(l: &Layout) -> Vec<R> {
    l.rows().iter().map(|r| r.kind).collect()
}

#[test]
fn topology_rejects_invalid_support_identifiers_and_pins() {
    for support in [vec![], vec![0, 0]] {
        let mut p = liquid();
        p.support = support;
        assert!(DeclaredTopology::new(p, vec![]).is_err());
    }
    for pin in [-0.1, 1.01, f64::NAN] {
        assert!(DeclaredTopology::new(phase("L", Liquid, Pinned(pin)), vec![]).is_err());
    }
    assert!(DeclaredTopology::new(liquid(), vec![liquid()]).is_err());
    assert!(DeclaredTopology::new(phase(" ", Vapor, Free), vec![]).is_err());
    let mut p = liquid();
    p.support = vec![0, 2];
    assert!(DeclaredProblem::new(DeclaredTopology::new(p, vec![]).unwrap(), inputs()).is_err());
    let mut a = inputs();
    a.species[1].id = "A".into();
    assert!(DeclaredProblem::new(one(), a).is_err());
    for pins in [[0.2, 0.3], [0.7, 0.6]] {
        let topology = DeclaredTopology::new(
            phase("L", Liquid, Pinned(pins[0])),
            vec![phase("V", Vapor, Pinned(pins[1]))],
        )
        .unwrap();
        assert!(DeclaredProblem::new(topology, flash(true, true, &[])).is_err());
    }
}

#[test]
fn refresh_only_accepts_compatible_state_updates() {
    let mut a = flash(true, false, &[Enthalpy]);
    let original = DeclaredProblem::new(two(Free), a.clone()).unwrap();
    a.feed.values = vec![1.0, 3.0];
    a.specification.pressure = Intensive::Fixed(2e5);
    a.specification.targets[0].1 = TargetValue::Extensive(-10.0);
    let next = DeclaredProblem::new(two(Free), a.clone()).unwrap();
    assert!(!same_problem_state(&original, &next));
    assert_eq!(original.refresh_problem(next).unwrap().total_mol(), 4.0);
    let mut changed_face = a.clone();
    changed_face.feed.values = vec![0.0, 4.0];
    assert!(!original.can_refresh_from(&DeclaredProblem::new(two(Free), changed_face).unwrap()));
    a.specification.targets[0].1 = TargetValue::Molar(-10.0);
    for incompatible in [
        DeclaredProblem::new(two(Free), a).unwrap(),
        DeclaredProblem::new(one(), flash(true, false, &[Enthalpy])).unwrap(),
        DeclaredProblem::new(two(Free), flash(true, false, &[Entropy])).unwrap(),
        DeclaredProblem::new(two(Pinned(0.0)), flash(false, true, &[])).unwrap(),
    ] {
        assert!(original.refresh_problem(incompatible).is_err());
    }
}

#[test]
fn physical_feed_bases_and_weighted_solvents() {
    let a = inputs();
    let s = &a.species;
    let t = &a.policy.tolerances;
    for (kind, v, expected, total) in [
        (FeedKind::Amounts, vec![2.0, 6.0], vec![2.0, 6.0], 8.0),
        (
            FeedKind::MoleFractions,
            vec![0.25, 0.75],
            vec![0.25, 0.75],
            1.0,
        ),
        (
            FeedKind::MassFractions,
            vec![0.25, 0.75],
            vec![2.0, 3.0],
            5.0,
        ),
    ] {
        let f = feed(kind, v);
        assert_eq!(resolve_feed(s, &f, t).unwrap(), expected);
        let (x, n) = feed_inventory(s, &f, t).unwrap();
        assert_eq!(n, total);
        assert_eq!(x[0], expected[0] / total);
    }
    let mut f = feed(FeedKind::Molalities, vec![0.0, 1.5]);
    f.solvent = vec![0];
    f.solvent_mass_kg = 2.0;
    assert_eq!(resolve_feed(s, &f, t).unwrap(), [16.0, 3.0]);
    let mut s = s.clone();
    s.push(species("C", 0, 0.0625));
    f.solvent.push(1);
    f.values = vec![2.0, 1.0, 1.5];
    assert_eq!(resolve_feed(&s, &f, t).unwrap(), [8.0, 4.0, 3.0]);
    f.values = vec![0.0, 0.0, 1.5];
    assert!(resolve_feed(&s, &f, t).is_err());
    f.solvent = vec![0, 0];
    assert!(resolve_feed(&s, &f, t).is_err());
    s[0].molar_mass_kg_per_mol = None;
    assert!(resolve_feed(&s, &feed(FeedKind::MassFractions, vec![0.5, 0.5, 0.0]), t).is_err());
    assert!(resolve_feed(&s, &feed(FeedKind::MoleFractions, vec![0.5, 0.25, 0.0]), t).is_err());
}

#[test]
fn admitted_charge_roundoff_is_removed_before_normalizing() {
    let s = [species("A", 1, 0.1), species("B", -1, 0.2)];
    let f = feed(FeedKind::Amounts, vec![1.0 + f64::EPSILON, 1.0]);
    assert_eq!(
        feed_inventory(&s, &f, &policy().tolerances).unwrap(),
        (vec![0.5, 0.5], 2.0)
    );
    assert!(
        feed_composition(
            &s,
            &feed(FeedKind::Amounts, vec![1.1, 1.0]),
            &policy().tolerances
        )
        .is_err()
    );
}

#[test]
fn tp_uses_support_order_and_separates_stationarity() {
    let mut l = liquid();
    l.support.reverse();
    let topology = DeclaredTopology::new(l, vec![phase("V", Vapor, Free)]).unwrap();
    let l = layout(topology, inputs());
    assert_eq!(
        l.columns(),
        [
            C::LogMoleFraction {
                phase: 0,
                species: 1
            },
            C::LogMoleFraction {
                phase: 0,
                species: 0
            },
            C::Amount(0),
            C::LogPacking(0),
            C::LogMoleFraction {
                phase: 1,
                species: 0
            },
            C::LogMoleFraction {
                phase: 1,
                species: 1
            },
            C::Amount(1),
            C::LogPacking(1),
            C::MoietyDual(0),
            C::MoietyDual(1)
        ]
    );
    assert_eq!(
        l.rows()[0],
        Row {
            kind: R::Chemical,
            phase: 0,
            index: 1
        }
    );
    assert_eq!(
        kinds(&l),
        [
            R::Chemical,
            R::Chemical,
            R::Pressure,
            R::Chemical,
            R::Chemical,
            R::Pressure,
            R::Moiety,
            R::Moiety,
            R::Normalization,
            R::Normalization
        ]
    );
    assert_eq!(l.constraint_rows().collect::<Vec<_>>(), [6, 7, 8, 9]);
    assert_eq!(l.phases()[1].composition, 4..6);
    assert_eq!(l.optimizer_size(), 8);
    assert_eq!(l.unknown_count(), 10);
}

#[test]
fn chart_and_warm_duals_are_invariant_to_feed_units() {
    let l = layout(two(Free), inputs());
    for total in [8.0, 32.0] {
        let mut q = vec![1.0; 8];
        q[2] = total / 4.0;
        q[6] = 0.0;
        let chart = Chart::new(&l, &q, total, false).unwrap();
        assert_eq!(chart.diagonal()[6], total * 1e-8);
        assert_eq!(chart.diagonal()[2], total / 4.0);
        let x = chart.solver(&q).unwrap();
        assert_eq!(x[2], 1.0);
        assert_eq!(chart.physical(&x).unwrap(), q);
        let mut d = Dual {
            lambda: vec![-total; 4],
            z_l: vec![total; 8],
            z_u: vec![2.0 * total; 8],
        };
        d.z_l[6] = 0.0;
        d.z_u[6] = 0.0;
        let persisted = chart.persist_dual(&d).unwrap();
        assert_eq!(persisted.lambda, [-1.0; 4]);
        assert_eq!(persisted.z_l, [1.0, 1.0, 4.0, 1.0, 1.0, 1.0, 0.0, 1.0]);
        assert_eq!(persisted.z_u[2], 8.0);
        assert_eq!(chart.warm_dual(&persisted).unwrap(), d);
        let retry = Chart::new(&l, &q, total, true).unwrap();
        assert_eq!(retry.diagonal(), [1.0; 8]);
        assert_eq!(retry.warm_dual(&persisted).unwrap().z_l[2], 4.0);
        d.z_l.pop();
        assert!(chart.persist_dual(&d).is_err());
    }
}

#[test]
fn flash_targets_and_intensive_columns_follow_incumbent_order() {
    for (t, p, targets, rows) in [
        (true, false, vec![Enthalpy], vec![R::Enthalpy]),
        (true, false, vec![Entropy], vec![R::Entropy]),
        (false, true, vec![Volume], vec![R::Volume]),
        (
            true,
            true,
            vec![InternalEnergy, Volume],
            vec![R::Volume, R::InternalEnergy],
        ),
        (
            true,
            true,
            vec![Entropy, Enthalpy],
            vec![R::Enthalpy, R::Entropy],
        ),
        (false, true, vec![Enthalpy], vec![R::Enthalpy]),
        (false, true, vec![Entropy], vec![R::Entropy]),
        (false, true, vec![InternalEnergy], vec![R::InternalEnergy]),
        (true, false, vec![Volume], vec![R::Volume]),
        (true, false, vec![InternalEnergy], vec![R::InternalEnergy]),
    ] {
        let l = layout(two(Free), flash(t, p, &targets));
        assert_eq!(&kinds(&l)[10..], rows);
        assert_eq!(l.column(C::Temperature), t.then_some(8));
        assert_eq!(l.column(C::Pressure), p.then_some(8 + usize::from(t)));
        assert_eq!(l.optimizer_size(), l.rows().len());
        assert_eq!(l.constraint_rows().count(), l.rows().len());
    }
    assert_eq!(TargetValue::Molar(-3.0).extensive(8.0).unwrap(), -24.0);
}

#[test]
fn incompatible_specifications_are_rejected_before_layout() {
    for (t, p, targets) in [
        (false, false, vec![Enthalpy]),
        (false, true, vec![]),
        (true, true, vec![InternalEnergy]),
        (true, true, vec![Volume, Enthalpy]),
        (true, true, vec![Entropy, Entropy]),
        (true, true, vec![InternalEnergy, Entropy]),
    ] {
        assert!(DeclaredProblem::new(two(Free), flash(t, p, &targets)).is_err());
    }
    assert!(DeclaredProblem::new(two(Pinned(0.0)), inputs()).is_err());
    let mut a = flash(false, true, &[Volume]);
    a.specification.targets[0].1 = TargetValue::Molar(0.0);
    assert!(DeclaredProblem::new(one(), a).is_err());
    let mut a = flash(true, true, &[Enthalpy, Entropy]);
    a.specification.pressure = Intensive::Free(None);
    assert!(DeclaredProblem::new(one(), a).is_err());
    let three = DeclaredTopology::new(
        liquid(),
        vec![phase("V", Vapor, Free), phase("L2", Liquid, Free)],
    )
    .unwrap();
    let uv = flash(true, true, &[Volume, InternalEnergy]);
    assert!(DeclaredProblem::new(three, uv.clone()).is_ok());
    let excess = DeclaredTopology::new(
        liquid(),
        (2..=5)
            .map(|i| phase(&format!("L{i}"), Liquid, Free))
            .collect(),
    )
    .unwrap();
    assert!(DeclaredProblem::new(excess, uv).is_err());
    let mut a = flash(false, true, &[Volume]);
    a.species[0].charge = 3;
    a.species[1].charge = -1;
    assert!(DeclaredProblem::new(one(), a).is_ok());
}

#[test]
fn affine_loading_adds_one_coordinate_and_one_row() {
    let mut a = flash(false, true, &[]);
    a.loading = Some(AffineLoading {
        initial: vec![2.0, 4.0],
        direction: vec![0.0, 1.0],
        lower: 1.0,
        upper: 3.0,
        seed: 2.0,
        pressure_pa: 1e5,
    });
    let l = layout(two(Pinned(0.0)), a.clone());
    assert_eq!(l.column(C::Amount(1)), None);
    assert_eq!(l.column(C::Loading), Some(7));
    assert_eq!(l.column(C::Pressure), Some(8));
    assert_eq!(kinds(&l).last(), Some(&R::SaturationPressure));
    assert!(DeclaredProblem::new(two(Pinned(0.1)), a.clone()).is_err());
    a.feed.values[1] = 5.0;
    assert!(DeclaredProblem::new(two(Pinned(0.0)), a.clone()).is_err());
    a.feed.values[1] = 6.0;
    a.species[0].charge = 3;
    a.species[1].charge = -1;
    assert!(DeclaredProblem::new(two(Pinned(0.0)), a).is_err());
}

#[test]
fn prescribed_liquids_have_one_independent_charge_and_no_amounts() {
    let mut a = flash(false, true, &[]);
    a.feed.values.clear();
    a.species[0].charge = 1;
    a.species[1].charge = -1;
    a.prescribed_liquid_composition = Some(vec![0.5, 0.5]);
    let mut b = phase("L2", Liquid, Free);
    b.composition_guess = vec![0.5, 0.5];
    let topology = DeclaredTopology::new(liquid(), vec![b]).unwrap();
    let l = layout(topology.clone(), a.clone());
    assert_eq!(l.free_amounts().count(), 0);
    assert_eq!(l.phases()[0].charge_dual, None);
    assert_eq!(l.phases()[1].charge_dual, Some(9));
    assert_eq!(
        &kinds(&l)[6..],
        [
            R::Electro,
            R::Normalization,
            R::PrescribedComposition,
            R::PrescribedComposition
        ]
    );
    assert_eq!(l.rows()[6].phase, 1);
    let mut start = vec![0.0; 10];
    start[6] = 131072.0;
    let chart = Chart::new(&l, &start, 1.0, false).unwrap();
    assert_eq!(chart.solver(&start).unwrap()[6], 1.0);
    let d = Dual {
        lambda: vec![0.0; 10],
        z_l: vec![1.0; 10],
        z_u: vec![0.0; 10],
    };
    let persisted = chart.persist_dual(&d).unwrap();
    assert_eq!(persisted.z_l[6], 1.0 / 131072.0);
    assert_eq!(chart.warm_dual(&persisted).unwrap(), d);
    a.prescribed_liquid_composition = Some(vec![0.6, 0.4]);
    assert!(DeclaredProblem::new(topology, a).is_err());
}

fn reaction() -> ReactionSpec {
    ReactionSpec {
        name: "R".into(),
        stoichiometry: vec![-1.0, 1.0],
        law: ReactionLaw::EquilibriumConstant(2.0),
        reference: None,
    }
}

#[test]
fn free_solids_append_stationarity_but_zero_pins_have_no_column() {
    let mut a = inputs();
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0.0, 1.0],
        standard_molality_mol_per_kg: 1.0,
        species_reference: vec![],
    });
    let mut law = reaction();
    law.reference = Some(ReactionReference {
        reference_pressure_pa: Some(1e5),
        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
    });
    law.stoichiometry = vec![0.0, 1.0];
    let mut solid = SolidSpec {
        cage: None,
        dissolution: law,
        molar_volume_m3_per_mol: 1e-5,
        amount: Pinned(0.0),
        pressure_min_pa: None,
        pressure_max_pa: None,
    };
    a.solids.push(solid.clone());
    solid.amount = Free;
    a.solids.push(solid);
    assert!(DeclaredProblem::new(one(), a.clone()).is_err());
    a.solids[1].dissolution.name = "S".into();
    let l = layout(one(), a.clone());
    assert_eq!(l.column(C::SolidAmount(0)), None);
    assert_eq!(l.column(C::SolidAmount(1)), Some(4));
    assert_eq!(
        l.rows().last(),
        Some(&Row {
            kind: R::SolidAffinity,
            phase: 0,
            index: 1
        })
    );
    assert_eq!(l.constraint_rows().collect::<Vec<_>>(), [3, 4, 5]);
    a.solids[0].amount = Pinned(0.25);
    assert!(DeclaredProblem::new(one(), a).is_err());
}

#[test]
fn only_explicit_critical_states_admit_two_free_intensives_without_targets() {
    let critical = Condition::Critical {
        density_guess: 800.0,
        mode_guess: vec![],
    };
    let spinodal = Condition::Spinodal {
        density_guess: 800.0,
        mode_guess: vec![1.0, 0.0],
        density_nodes: vec![400.0, 800.0],
    };
    let a = flash(true, true, &[]);
    assert!(DeclaredProblem::new(one(), a.clone()).is_err());
    let l = Layout::special(&one(), &a, &critical).unwrap();
    let declared = layout(one().with_critical_state(800., vec![]), a.clone());
    assert_eq!(declared.columns(), l.columns());
    assert_eq!(declared.rows(), l.rows());
    assert!(DeclaredProblem::new(one().with_critical_state(0., vec![]), a.clone()).is_err());
    assert_eq!(
        &l.columns()[4..8],
        [C::Mode(0), C::Mode(1), C::Temperature, C::Pressure]
    );
    assert_eq!(
        &kinds(&l)[6..],
        [
            R::CriticalMode,
            R::CriticalMode,
            R::CriticalNormalization,
            R::CriticalCubic
        ]
    );
    assert_eq!(l.rows()[9].index, 3);
    assert!(Layout::special(&one(), &a, &spinodal).is_err());
    let a = flash(false, true, &[]);
    let l = Layout::special(&one(), &a, &spinodal).unwrap();
    assert_eq!(&l.columns()[4..7], [C::Mode(0), C::Mode(1), C::Pressure]);
    assert_eq!(
        &kinds(&l)[6..],
        [R::SpinodalMode, R::SpinodalMode, R::SpinodalNormalization]
    );
    let bad = Condition::Spinodal {
        density_guess: 800.0,
        mode_guess: vec![],
        density_nodes: vec![800.0, 800.0],
    };
    assert!(Layout::special(&one(), &a, &bad).is_err());
}

#[test]
fn envelope_and_azeotrope_keep_distinct_balance_rows() {
    let topology = two(Pinned(0.0));
    let a = flash(true, true, &[]);
    let env = Condition::Envelope {
        coordinate: EnvelopeCoordinate::LogK(1),
        target: 0.0,
    };
    let l = Layout::special(&topology, &a, &env).unwrap();
    assert_eq!(
        &kinds(&l)[6..],
        [
            R::Moiety,
            R::Moiety,
            R::Normalization,
            R::Normalization,
            R::EnvelopeCondition
        ]
    );
    assert!(Layout::special(&two(Pinned(0.5)), &a, &env).is_err());
    let l = Layout::special(&topology, &flash(false, true, &[]), &Condition::Azeotrope).unwrap();
    assert_eq!(
        &kinds(&l)[6..],
        [
            R::Moiety,
            R::Normalization,
            R::Normalization,
            R::AzeotropeCondition
        ]
    );
    assert_eq!(l.rows()[6].index, 1);
    assert_eq!(l.unknown_count(), l.rows().len());
}

#[test]
fn ideal_solution_has_no_phase_volume_or_duals_and_gas_uses_density() {
    for (model, kind) in [
        (ModelKind::IdealMolarity, R::ReactionMolarity),
        (ModelKind::IdealMoleFraction, R::ReactionMassAction),
    ] {
        let mut a = inputs();
        a.model = model;
        a.reactions.push(reaction());
        let l = layout(one(), a);
        assert_eq!(
            l.columns(),
            [C::LogRelativeAmount(0), C::LogRelativeAmount(1)]
        );
        assert_eq!(kinds(&l), [kind, R::Moiety]);
    }
    let mut a = inputs();
    a.model = ModelKind::IdealGas;
    let vapor = DeclaredTopology::new(phase("V", Vapor, Free), vec![]).unwrap();
    assert_eq!(layout(vapor, a).column(C::LogDensity(0)), Some(3));
}

#[test]
fn reaction_comparisons_preserve_law_identity_and_status_names() {
    let mut r = reaction();
    r.law = ReactionLaw::Correlation(ReactionLogPolynomial {
        coefficients: [0.0; 6],
        reference_temperature: 300.0,
        temperature_min: 200.0,
        temperature_max: 400.0,
        standard_state_id: "basis".into(),
    });
    let mut other = r.clone();
    let ReactionLaw::Correlation(c) = &mut other.law else {
        unreachable!()
    };
    c.temperature_min = 210.0;
    assert!(!same_reaction(&r, &other, true, false));
    assert!(same_reaction(&r, &other, false, false));
    let ReactionLaw::Correlation(c) = &mut other.law else {
        unreachable!()
    };
    c.coefficients[4] = 0.5;
    assert!(!same_reaction(&r, &other, false, false));
    assert!(same_reaction(&r, &other, true, true));
    other.stoichiometry.reverse();
    assert!(!same_reaction(&r, &other, true, true));
    assert_eq!(
        solved_state_status_name(SolvedStateActionStatus::PhaseBoundaryNotDifferentiable),
        "phase_boundary_not_differentiable"
    );
}

#[test]
fn coordinate_map_keeps_independent_fractions_and_linear_amounts() {
    let l = layout(one(), inputs());
    let natural = [0.25, 0.5, 8.0, 0.125, -3.0, 0.0];
    let point = l.pack(|c| natural[l.column(c).unwrap()]).unwrap();
    assert_eq!(
        point,
        [0.25_f64.ln(), 0.5_f64.ln(), 8.0, 0.125_f64.ln(), -3.0, 0.0]
    );
    // Smooth parity criterion from #610. The input deliberately lies off normalization.
    for (x, y) in l.unpack(&point).unwrap().into_iter().zip(natural) {
        assert!((x - y).abs() <= 1e-12 * y.abs().max(1.0));
    }
    assert!(l.pack(|_| 1.0).is_err());
    let mut bad = point;
    bad[3] = 0.0;
    assert!(l.unpack(&bad).is_err());
}

#[test]
fn reaction_balance_shape_controls_molar_admission_and_rank() {
    let mut a = flash(true, false, &[Enthalpy]);
    let mut r = reaction();
    r.stoichiometry[1] = 2.0;
    a.reactions.push(r);
    a.specification.targets[0].1 = TargetValue::Molar(1.0);
    let p = DeclaredProblem::new(one(), a).unwrap();
    assert!(
        Layout::new(
            &p,
            BalanceShape {
                rank: 1,
                conserves_total_moles: false
            }
        )
        .is_err()
    );
    let p = DeclaredProblem::new(two(Free), inputs()).unwrap();
    assert!(
        Layout::new(
            &p,
            BalanceShape {
                rank: 1,
                conserves_total_moles: true
            }
        )
        .is_err()
    );
}

#[test]
fn flash_pair_depends_on_the_intensives_and_targets() {
    for (t, p, targets, pair) in [
        (false, false, vec![], false),
        (true, false, vec![Enthalpy], false),
        (true, false, vec![Entropy], false),
        (false, true, vec![Volume], false),
        (true, true, vec![Volume, InternalEnergy], false),
        (true, false, vec![Volume], true),
        (true, false, vec![InternalEnergy], true),
        (false, true, vec![Enthalpy], true),
        (false, true, vec![Entropy], true),
        (false, true, vec![InternalEnergy], true),
        (true, true, vec![Entropy, Enthalpy], true),
    ] {
        let a = flash(t, p, &targets);
        assert_eq!(a.specification.flash_pair(), pair, "{t} {p} {targets:?}");
        if pair {
            let mut missing = a;
            if t {
                missing.specification.temperature = Intensive::Free(None);
            } else {
                missing.specification.pressure = Intensive::Free(None);
            }
            assert!(matches!(DeclaredProblem::new(one(), missing),
                Err(DeclaredError::InvalidInput(s)) if s.contains("explicit guess")));
        }
    }
}
