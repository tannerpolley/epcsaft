//! S6 fixed-TP witnesses. These synthetic salt laws exercise the equilibrium
//! algebra and support decisions, without claiming measured solubilities.
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_eq::{
    boundary_event::*, compile::*, declared::*, math::*, sensitivity::SensitivityPolicy,
    solid_lcp::LcpControls, solids::*,
};
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

const POLICY: SensitivityPolicy = SensitivityPolicy {
    lu: LuControls {
        pivot_tolerance: 1e-14,
        residual_tolerance: 1e-12,
    },
    action_backward_error: 1e-10,
    condition_limit: None,
    polish_correction_limit: 1e-12,
};
const LP: SimplexControls = SimplexControls {
    lu: POLICY.lu,
    feasibility_tolerance: 1e-12,
    optimality_tolerance: 1e-12,
    ray_tolerance: 1e-12,
    row_scale_cap: 1e12,
    max_iterations: 500,
};
const A: [f64; 4] = [0., 1., 1., 0.];
const B: [f64; 4] = [0., 0., 1., 1.];
const FEED: [f64; 4] = [10., 1., 2., 1.];

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 * b.abs().max(1.), "{a} vs {b}")
}
fn salt(name: &str, nu: [f64; 4]) -> SolidSpec {
    SolidSpec {
        dissolution: ReactionSpec {
            name: name.into(),
            stoichiometry: nu.to_vec(),
            law: ReactionLaw::EquilibriumConstant(1.),
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(5e6),
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
            }),
        },
        amount: AmountKind::Free,
        molar_volume_m3_per_mol: 2.7e-5,
        pressure_min_pa: Some(1e5),
        pressure_max_pa: Some(6e6),
    }
}
fn system(solids: Vec<SolidSpec>) -> CompiledSystem {
    let mut d = ParameterDocument {
        component_ids: (0..4).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "fully-dissociated-debye-huckel".into(),
        ionic_dispersion_choice: "all-ion-pairs".into(),
        permittivity_choice: "ion-specific-suppression".into(),
        ..Default::default()
    };
    let mut species = vec![];
    for (i, charge) in [0, 1, -1, 1].into_iter().enumerate() {
        species.push(Species {
            id: format!("s{i}"),
            charge,
            molar_mass_kg_per_mol: (i == 0).then_some(0.018),
        });
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };
        add("charge_number", charge.into(), "elementary-charge");
        add("segment_count", 1.5, "dimensionless");
        add("sigma_constant", 3.1, "angstrom");
        add("dispersion_energy_over_k", 340., "kelvin");
        if i == 0 {
            add("molar_mass", 18., "gram / mole");
            add("relative_permittivity", 78., "dimensionless");
        } else {
            add("packing_diameter", 2.6, "angstrom");
            add("debye_huckel_diameter", 2.7, "angstrom");
            add("ion_suppression_coefficient", 1.7, "dimensionless");
        }
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                index: vec![i, j],
                identity: format!("k{i},{j}"),
                magnitude: 0.,
                unit: "dimensionless".into(),
            })
        }
    }
    let model = HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap();
    let phase = PhaseSpec {
        name: "brine".into(),
        kind: PhaseKind::Liquid,
        amount: AmountKind::Free,
        support: vec![0, 1, 2, 3],
        composition_guess: vec![],
        packing_guess: None,
    };
    let a = DeclaredInputs {
        model: ModelKind::Helmholtz,
        species,
        specification: Specification {
            temperature: Intensive::Fixed(280.),
            pressure: Intensive::Fixed(5e6),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values: FEED.to_vec(),
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        source_reference: Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0., 1., 2., 1.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![],
        }),
        solids,
        loading: None,
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: 1e-10,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
        limits: Default::default(),
    };
    let problem = DeclaredProblem::new(DeclaredTopology::new(phase, vec![]).unwrap(), a).unwrap();
    compile_declared(&CompiledModel::Helmholtz(model), &problem).unwrap()
}

fn start<'a>(c: &'a CompiledSystem, amounts: &[f64]) -> SolidActiveSetState<'a> {
    admit_solids(c, SolidRequest::PureEquilibrium)
        .unwrap()
        .initialize(amounts, &[], &vec![1e-13; amounts.len()], LP)
        .unwrap()
}
fn classify(
    state: &mut SolidActiveSetState<'_>,
    c: &CompiledSystem,
    n: &[f64],
    lambda: [f64; 4],
    supply: [f64; 4],
    fluid_change: Option<GibbsChange>,
) -> Result<SolidDecision, SolidError> {
    let k = c.layout().unknown_count();
    state.classify(SolidPoint {
        classified_residual_norm: 0.,
        amounts_mol: n,
        lambda: &lambda,
        affinity_errors: &vec![1e-13; n.len()],
        defining: DefiningRows {
            jacobian: &Matrix::identity(k),
            physical_scale: &vec![1.; k],
            residual: &vec![0.; k],
            row_floor: &vec![1e-14; k],
            policy: POLICY,
        },
        available_mol: Some(&Matrix::new(1, 4, supply.to_vec()).unwrap()),
        fluid_change,
    })
}

#[test]
fn pressure_closure_and_classified_rows() {
    let s = salt("halite", A);
    let g = solid_gibbs(&s, 2., &[0., 300., -100., 0.], 280., 6e6).unwrap();
    close(g, 2. + 227. / (R * 280.));
    let record = SolidCalorics {
        enthalpy: [300., 4., 2.],
        entropy: [7., 0.3, 0.01],
    };
    let actual = record.at_system_pressure(&s, 6e6).unwrap();
    assert_eq!(actual.enthalpy, [327., 4., 2.]);
    assert_eq!(actual.entropy, record.entropy);
    close(solid_enthalpy(&s, 0.25, 6e6, Some(record)).unwrap(), 81.75);
    assert_eq!(solid_enthalpy(&s, 0., 6e6, None).unwrap(), 0.);
    assert!(solid_enthalpy(&s, 1., 6e6, None).is_err());
    assert!(record.at_system_pressure(&s, 7e6).is_err());
    let c = system(vec![s]);
    for request in [
        SolidRequest::NewtonAttempt,
        SolidRequest::SolidSolution,
        SolidRequest::Kinetics,
        SolidRequest::CageHydrate,
    ] {
        assert!(admit_solids(&c, request).is_err());
    }
    let solids = admit_solids(&c, SolidRequest::PureEquilibrium).unwrap();
    let g = solids.gibbs_over_rt()[0];
    let row = solids.row(0, 0.25, true, &[0., g + 1., 0., 0.]).unwrap();
    close(row.objective_over_rt_mol, 0.25 * g);
    assert_eq!(row.balance_mol, [0., 0.25, 0.25, 0.]);
    close(row.residual.unwrap(), -1.);
    close(row.violation, 1.);
    let absent = solids.row(0, 0., false, &[0., g - 1., 0., 0.]).unwrap();
    assert_eq!(absent.residual, Some(0.));
    assert_eq!(absent.violation, 0.);
}

#[test]
fn declaration_order_preserves_proportional_inventory_from_either_copy() {
    for reverse in [false, true] {
        let a = salt("single", A);
        let mut b = salt("double", [0., 2., 2., 0.]);
        b.molar_volume_m3_per_mol *= 2.;
        let c = system(if reverse { vec![b, a] } else { vec![a, b] });
        let g = c.solids()[0].log_k / c.solids()[0].balance[1];
        let mut st = start(&c, &[0., 0.25]);
        assert_eq!(
            classify(&mut st, &c, &[0., 0.25], [0., g, 0., 0.], FEED, None).unwrap(),
            SolidDecision::Repolish
        );
        let first = if reverse { 0.125 } else { 0.5 };
        assert_eq!(st.seed_mol(), [first, 0.]);
        assert_eq!(
            classify(&mut st, &c, &[first, 0.], [0., g, 0., 0.], FEED, None).unwrap(),
            SolidDecision::Classified
        );
        let at = st.candidate().unwrap();
        assert!(at.nonunique_split());
        assert_eq!(at.status, [SolidStatus::Present, SolidStatus::Tied]);
        assert_eq!(at.ties[0].tied_with, [0]);
        assert_eq!(at.rows[1].amount_mol, 0.);
        assert_eq!(at.rows[1].affinity, 0.);
        assert_eq!(start(&c, &[0.25, 0.25]).seed_mol(), [first + 0.25, 0.]);
    }
}

#[test]
fn crossing_log_k_slopes_and_a_resolved_cheaper_polymorph() {
    let law = |name: &str, slope: f64| {
        let mut s = salt(name, A);
        s.dissolution.law = ReactionLaw::Correlation(ReactionLogPolynomial {
            coefficients: [-280. * slope, 0., 0., slope, 0., 0.],
            reference_temperature: 280.,
            temperature_min: 250.,
            temperature_max: 310.,
            standard_state_id: "molality".into(),
        });
        s
    };
    let c = system(vec![law("alpha", 0.), law("beta", 0.125)]);
    let mut st = start(&c, &[0.25, 0.]);
    classify(
        &mut st,
        &c,
        &[0.25, 0.],
        [0., c.solids()[0].log_k, 0., 0.],
        FEED,
        None,
    )
    .unwrap();
    let tie = &st.candidate().unwrap().ties[0];
    let slopes: Vec<_> = c.solids().iter().map(|s| s.log_k_slope.unwrap()).collect();
    close(tie.exchange_action(&slopes).unwrap(), 0.125);
    close(tie.exchange_action(&[1., 1.]).unwrap(), 0.);
    let mut cheaper = salt("beta", A);
    cheaper.dissolution.law = ReactionLaw::EquilibriumConstant((-0.01f64).exp());
    let c = system(vec![salt("alpha", A), cheaper]);
    assert_eq!(start(&c, &[0.25, 0.25]).seed_mol(), [0., 0.5]);
}

#[test]
fn projected_radii_drop_a_positive_trace_and_retain_pinned_supersaturation() {
    let mut b = salt("sylvite", B);
    b.amount = AmountKind::Pinned(0.);
    let c = system(vec![salt("halite", A), b]);
    let g = c.solids()[0].log_k;
    let h = c.solids()[1].log_k;
    let mut st = start(&c, &[1., 0.]);
    let k = c.layout().unknown_count();
    let i = c.solids()[0].column.unwrap();
    let mut residual = vec![0.; k];
    residual[i] = 4e-14;
    let floor = vec![1e-14; k];
    let jacobian = Matrix::from_fn(k, k, |r, j| if r == j { 2. } else { 0. });
    let rows = DefiningRows {
        jacobian: &jacobian,
        physical_scale: &vec![3.; k],
        residual: &residual,
        row_floor: &floor,
        policy: POLICY,
    };
    let margins = st.classification_margins(&rows, &[0., 0.]).unwrap();
    close(margins[0] * 1e14, 2.5);
    assert_eq!(
        st.classify(SolidPoint {
            classified_residual_norm: 0.,
            amounts_mol: &[2e-14, 0.],
            lambda: &[0., g, 0., h + 1.],
            affinity_errors: &[0., 0.],
            defining: rows,
            available_mol: None,
            fluid_change: None
        })
        .unwrap(),
        SolidDecision::Repolish
    );
    assert_eq!(st.present(), [false, false]);
    let margins = st
        .classification_margins(
            &DefiningRows {
                jacobian: &jacobian,
                physical_scale: &vec![3.; k],
                residual: &residual,
                row_floor: &floor,
                policy: POLICY,
            },
            &[3e-14, 0.],
        )
        .unwrap();
    close(margins[0] * 1e14, 4.);
    assert_eq!(
        classify(&mut st, &c, &[0., 0.], [0., g - 1., 0., h + 1.], FEED, None).unwrap(),
        SolidDecision::Classified
    );
    let at = st.candidate().unwrap();
    assert_eq!(at.status, [SolidStatus::Absent, SolidStatus::Pinned]);
    assert_eq!(at.rows[1].residual, None);
    close(at.rows[1].affinity, 1.);
    assert_eq!(at.rows[1].violation, 0.);
}

#[test]
fn shared_chloride_capacity_selects_the_larger_gain_then_requires_actual_descent() {
    let c = system(vec![salt("halite", A), salt("sylvite", B)]);
    let g = c.solids()[0].log_k;
    let h = c.solids()[1].log_k;
    for change in [0.1, 1.] {
        let mut st = admit_solids(&c, SolidRequest::PureEquilibrium)
            .unwrap()
            .initialize(&[1., 1.], &[1. / 14., 1.], &[0., 0.], LP)
            .unwrap();
        assert_eq!(st.present(), [false, false]);
        assert_eq!(
            classify(
                &mut st,
                &c,
                &[0., 0.],
                [0., g + 2., 0., h + 1.],
                [10., 1., 1., 1.],
                None
            )
            .unwrap(),
            SolidDecision::Repolish
        );
        assert_eq!(st.present(), [true, false]);
        assert_eq!(st.seed_mol(), [0., 0.]);
        let result = classify(
            &mut st,
            &c,
            &[0.5, 0.],
            [0., g, 0., h - 1.],
            FEED,
            Some(GibbsChange {
                change,
                error: 1e-12,
            }),
        );
        if change < 1. {
            assert_eq!(result.unwrap(), SolidDecision::Classified);
            assert!(st.addition_baseline().is_none());
        } else {
            assert!(matches!(result, Err(SolidError::UnresolvedDecrease(_))));
            assert_eq!(st.candidate().unwrap().rows[0].amount_mol, 0.5);
        }
    }
}

#[test]
fn water_inventory_limits_a_stoichiometric_hydrate() {
    let c = system(vec![
        salt("hydrate", [10., 1., 1., 0.]),
        salt("anhydrous", A),
    ]);
    let g = c.solids()[0].log_k;
    let h = c.solids()[1].log_k;
    let lambda = [(g - h + 1.) / 10., h + 1., 0., 0.];
    for water in [0., 10.] {
        let mut st = start(&c, &[0., 0.]);
        classify(&mut st, &c, &[0., 0.], lambda, [water, 1., 1., 0.], None).unwrap();
        assert_eq!(st.present(), [water > 0., water == 0.]);
    }
}

#[test]
fn no_supply_cycle_and_round_limit_keep_the_violating_candidate() {
    let c = system(vec![salt("halite", A), salt("sylvite", B)]);
    let g = c.solids()[0].log_k;
    let h = c.solids()[1].log_k;
    let lambda = [0., g - 1., 0., h + 1.];
    let mut none = start(&c, &[0., 0.]);
    assert!(matches!(
        classify(&mut none, &c, &[0., 0.], lambda, [10., 0., 0., 0.], None),
        Err(SolidError::UnresolvedAddition { gain: 0., .. })
    ));
    close(none.candidate().unwrap().rows[1].violation, 1.);
    let mut cycle = start(&c, &[0., 1.]);
    classify(&mut cycle, &c, &[0., -0.1], lambda, FEED, None).unwrap();
    assert!(matches!(
        classify(&mut cycle, &c, &[0., 0.], lambda, FEED, None),
        Err(SolidError::RepeatedSupport)
    ));
    close(cycle.candidate().unwrap().rows[1].violation, 1.);
    let mut exhausted = start(&c, &[1., 1.]);
    classify(&mut exhausted, &c, &[1., 0.], lambda, FEED, None).unwrap();
    classify(&mut exhausted, &c, &[0., 0.], lambda, FEED, None).unwrap();
    assert!(matches!(
        classify(&mut exhausted, &c, &[0., 0.], lambda, FEED, None),
        Err(SolidError::RoundLimit)
    ));
    assert_eq!(exhausted.rounds(), 3);
    close(exhausted.candidate().unwrap().rows[1].violation, 1.);
}

#[test]
fn pinned_center_eliminates_regular_rows_and_keeps_the_whole_incident_face() {
    let mut a = salt("first", A);
    let mut b = salt("second", A);
    a.amount = AmountKind::Pinned(0.);
    b.amount = AmountKind::Pinned(0.);
    let c = system(vec![a, b]);
    let mut st = start(&c, &[0., 0.]);
    classify(
        &mut st,
        &c,
        &[0., 0.],
        [0., c.solids()[0].log_k, 0., 0.],
        FEED,
        None,
    )
    .unwrap();
    assert_eq!(st.candidate().unwrap().weak.len(), 2);
    // 2w - 2 + 2u1 + 2u2 = 0, d1=d2=-w. Hence h=-1, M=ones.
    let j = Matrix::new(1, 1, vec![2.]).unwrap();
    let fu = Matrix::new(1, 2, vec![2., 2.]).unwrap();
    let dw = Matrix::new(2, 1, vec![-1., -1.]).unwrap();
    let du = Matrix::new(2, 2, vec![0.; 4]).unwrap();
    let run = |ids: &[usize]| {
        st.boundary_actions(
            ids,
            true,
            false,
            BoundaryLinearization {
                jacobian: &j,
                f_q_v: &[-2.],
                f_u: &fu,
                d_q_v: &[0., 0.],
                d_w: &dw,
                d_u: &du,
            },
            POLICY,
            LcpControls {
                pivot_tolerance: 1e-14,
                action_backward_error: 1e-10,
                amount_tolerance: 0.,
                max_subsets: 8,
            },
        )
    };
    assert!(matches!(
        run(&[0]),
        Err(SolidError::Boundary(BoundaryError::SimultaneousEvents))
    ));
    let r = run(&[0, 1]).unwrap();
    assert_eq!(r.forcing_h, [-1., -1.]);
    assert_eq!(r.reduced_matrix_m, Matrix::new(2, 2, vec![1.; 4]).unwrap());
    assert_eq!(r.before.regular_slopes, [vec![1.]]);
    assert_eq!(r.after.regular_slopes, [vec![0.], vec![0.]]);
    let family = &r.after.incident.families[0];
    assert_eq!(family.vertices, [0, 1]);
    assert_eq!(family.null_space.len(), 1);
    for b in &r.after.incident.branches {
        close(b.amount_slopes.iter().sum(), 1.);
        assert_eq!(b.dual_slopes, [0., 0.]);
    }
}

#[test]
fn a_resolved_cost_difference_inside_row_tolerance_is_not_a_tie() {
    let mut cheaper = salt("cheaper", A);
    cheaper.dissolution.law = ReactionLaw::EquilibriumConstant((-5e-11f64).exp());
    let c = system(vec![salt("original", A), cheaper]);
    let mut st = start(&c, &[0.5, 0.]);
    assert_eq!(
        classify(
            &mut st,
            &c,
            &[0.5, 0.],
            [0., c.solids()[0].log_k, 0., 0.],
            FEED,
            None
        )
        .unwrap(),
        SolidDecision::Repolish
    );
    assert_eq!(st.seed_mol(), [0., 0.5]);
    classify(
        &mut st,
        &c,
        &[0., 0.5],
        [0., c.solids()[1].log_k, 0., 0.],
        FEED,
        None,
    )
    .unwrap();
    assert_eq!(
        st.candidate().unwrap().status,
        [SolidStatus::Absent, SolidStatus::Present]
    );
    let mut st = start(&c, &[0.5, 0.]);
    classify(
        &mut st,
        &c,
        &[0.5, 0.],
        [0., c.solids()[1].log_k, 0., 0.],
        FEED,
        None,
    )
    .unwrap();
    assert_eq!(
        st.candidate().unwrap().status,
        [SolidStatus::Present, SolidStatus::Weak]
    );
}

#[test]
fn uncertain_positive_affinity_cannot_enter_and_infeasible_parents_supply_no_baseline() {
    let c = system(vec![salt("halite", A)]);
    let g = c.solids()[0].log_k;
    let k = c.layout().unknown_count();
    for error in [1e-6, 1e-13] {
        let mut st = start(&c, &[0.]);
        let action = st.classify(SolidPoint {
            classified_residual_norm: 1e-5,
            amounts_mol: &[0.],
            lambda: &[0., g + 1e-7, 0., 0.],
            affinity_errors: &[error],
            defining: DefiningRows {
                jacobian: &Matrix::identity(k),
                physical_scale: &vec![1.; k],
                residual: &vec![0.; k],
                row_floor: &vec![0.; k],
                policy: POLICY,
            },
            available_mol: Some(&Matrix::new(1, 4, FEED.to_vec()).unwrap()),
            fluid_change: None,
        });
        if error > 1e-7 {
            assert!(matches!(action, Err(SolidError::UnresolvedAffinity(0))));
            assert!(st.candidate().unwrap().rows[0].violation > 1e-10);
        } else {
            assert_eq!(action.unwrap(), SolidDecision::Repolish);
            assert!(st.addition_baseline().is_none());
            assert!(st.baseline_round().is_none());
        }
    }
}

#[test]
fn consecutive_feasible_additions_advance_baseline_round() {
    let c = system(vec![salt("halite", A), salt("sylvite", B)]);
    let k = c.layout().unknown_count();
    let mut st = start(&c, &[0., 0.]);
    let g0 = st.system().gibbs_over_rt()[0];
    let g1 = st.system().gibbs_over_rt()[1];
    let j = Matrix::identity(k);
    let scale = vec![1.; k];
    let zero = vec![0.; k];
    let avail = Matrix::new(1, 4, FEED.to_vec()).unwrap();
    // Round 1: halite (A=[0,1,1,0]) enters from feasible fluid-only state; sylvite (B=[0,0,1,1]) is undersaturated.
    assert_eq!(
        st.classify(SolidPoint {
            classified_residual_norm: 0.,
            amounts_mol: &[0., 0.],
            lambda: &[0., g0 + 0.2, 0., g1 - 0.5],
            affinity_errors: &[0., 0.],
            defining: DefiningRows {
                jacobian: &j,
                physical_scale: &scale,
                residual: &zero,
                row_floor: &zero,
                policy: POLICY,
            },
            available_mol: Some(&avail),
            fluid_change: None,
        })
        .unwrap(),
        SolidDecision::Repolish
    );
    let first_round = st.baseline_round().unwrap();
    // Round 2: halite verified feasible (SI_0 = 0) and sylvite immediately enters (SI_1 = +0.3); baseline_round advances.
    assert_eq!(
        st.classify(SolidPoint {
            classified_residual_norm: 0.,
            amounts_mol: &[0.2, 0.],
            lambda: &[0., g0, 0., g1 + 0.3],
            affinity_errors: &[0., 0.],
            defining: DefiningRows {
                jacobian: &j,
                physical_scale: &scale,
                residual: &zero,
                row_floor: &zero,
                policy: POLICY,
            },
            available_mol: Some(&avail),
            fluid_change: Some(GibbsChange {
                change: 0.0,
                error: 0.0,
            }),
        })
        .unwrap(),
        SolidDecision::Repolish
    );
    let second_round = st.baseline_round().unwrap();
    assert!(second_round > first_round);
    // Round 3: both present (SI_0 = SI_1 = 0) and classified; baseline clears.
    assert_eq!(
        st.classify(SolidPoint {
            classified_residual_norm: 0.,
            amounts_mol: &[0.2, 0.2],
            lambda: &[0., g0, 0., g1],
            affinity_errors: &[0., 0.],
            defining: DefiningRows {
                jacobian: &j,
                physical_scale: &scale,
                residual: &zero,
                row_floor: &zero,
                policy: POLICY,
            },
            available_mol: Some(&avail),
            fluid_change: Some(GibbsChange {
                change: 0.0,
                error: 0.0,
            }),
        })
        .unwrap(),
        SolidDecision::Classified
    );
    assert!(st.baseline_round().is_none());
}

#[test]
fn solid_intervals_are_validated_and_part_of_refresh_identity() {
    use epcsaft_props::ideal::{Anchor, Correlation, Form, Interval};
    let base = system(vec![salt("A", A)]);
    let problem = base.problem().unwrap();
    let mut interval = Interval {
        lower: 260.,
        upper: 300.,
        lower_inclusive: true,
        upper_inclusive: false,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![25.],
                Anchor {
                    t: 280.,
                    h: 1.,
                    s: 2.,
                },
            ),
        },
    };
    let with = |i: &Interval| problem.clone().with_solid_calorics(vec![vec![i.clone()]]);
    let original = with(&interval).unwrap();
    let compiled = compile_declared(base.model(), &original).unwrap();
    assert_eq!(compiled.solid_calorics()[0][0].lower, 260.);
    assert!(refresh_compiled(&compiled, &with(&interval).unwrap()).is_ok());
    if let Form::Polynomial(_, anchor) = &mut interval.correlation.form {
        anchor.h = 3.;
    }
    let changed = with(&interval).unwrap();
    assert!(!same_problem_state(&original, &changed));
    assert!(refresh_compiled(&compiled, &changed).is_err());
    interval.upper = 280.;
    assert!(with(&interval).is_err());
    assert!(compiled.with_solid_calorics(vec![vec![interval]]).is_err());
}

#[test]
fn omitted_vapor_keeps_start_width_and_only_neutral_columns() {
    let base = system(vec![]);
    let mut a = base.inputs().clone();
    a.source_reference = None;
    let liquid = base.phases()[0].clone();
    let mut vapor = PhaseSpec {
        name: "gas".into(),
        kind: PhaseKind::Vapor,
        support: vec![],
        amount: AmountKind::Free,
        composition_guess: vec![1., 0., 0., 0.],
        packing_guess: None,
    };
    let resolve =
        |v| DeclaredTopology::resolve_phases(base.model(), &a.species, vec![liquid.clone(), v]);
    let topology = resolve(vapor.clone()).unwrap();
    assert_eq!(topology.phases()[1].composition_guess, [1.]);
    vapor.support = vec![0, 1, 2];
    assert!(
        matches!(resolve(vapor), Err(DeclaredError::InvalidInput(s)) if s.contains("charged component index 1"))
    );
    let problem = DeclaredProblem::new(topology, a).unwrap();
    let compiled = compile_declared(base.model(), &problem).unwrap();
    assert_eq!(compiled.declared_supports()[1], [0, 1, 2, 3]);
    assert_eq!(compiled.phases()[1].support, [0]);
}

#[test]
fn malformed_solid_law_is_distinct_from_valid_law_outside_its_range() {
    let base = system(vec![salt("A", A)]);
    let mut a = base.inputs().clone();
    let mut law = ReactionLogPolynomial {
        coefficients: [0.; 6],
        reference_temperature: 280.,
        temperature_min: 280.,
        temperature_max: 290.,
        standard_state_id: "source".into(),
    };
    let mut declare = |law: &ReactionLogPolynomial| {
        a.solids[0].dissolution.law = ReactionLaw::Correlation(law.clone());
        DeclaredProblem::new(base.topology().clone(), a.clone())
    };
    assert!(declare(&law).is_ok());
    law.temperature_min = 281.;
    assert!(matches!(declare(&law), Err(DeclaredError::InvalidInput(s))
        if s.contains("temperature outside reaction correlation") && s.contains("280.000000 K")));
    law.temperature_max = 280.;
    assert_eq!(
        declare(&law).unwrap_err(),
        DeclaredError::InvalidInput("invalid reaction correlation".into())
    );
}

#[test]
fn dependent_double_salt_is_reduced_before_factoring() {
    let mut double = salt("NaCl.KCl", [0., 1., 2., 1.]);
    double.molar_volume_m3_per_mol *= 2.;
    let c = system(vec![salt("NaCl", A), salt("KCl", B), double]);
    let mut set = start(&c, &[0.25, 0.125, 0.5]);
    assert_eq!(set.seed_mol(), [0.75, 0.625, 0.]);
    let lambda = [0., c.solids()[0].log_k, 0., c.solids()[1].log_k];
    let decision = classify(&mut set, &c, &[0.75, 0.625, 0.], lambda, FEED, None).unwrap();
    assert_eq!(decision, SolidDecision::Classified);
    let at = set.candidate().unwrap();
    assert_eq!(
        at.status,
        [
            SolidStatus::Present,
            SolidStatus::Present,
            SolidStatus::Tied
        ]
    );
    assert_eq!(at.ties[0].tied_with, [0, 1]);
    close(at.rows[2].affinity, 0.);
}
