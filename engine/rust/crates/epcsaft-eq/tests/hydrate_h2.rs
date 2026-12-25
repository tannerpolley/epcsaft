//! Native onset witnesses. Molecular inputs from nasrifar-2010-mdea/1,
//! explicit zero binary interaction and no ideal-gas thermochemistry.
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_eq::{
    compile::{CompiledModel, compile_declared},
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::{CageSelection, EquilibriumResult, cage_onsets, solve_compiled},
    layout::{Coordinate, RowKind},
    math::{FullPivLU, LuControls, Matrix},
    problem::*,
    rows,
    sensitivity::{SolvedStateActionDirection, SolvedStateObservable, solved_state_actions},
};
use epcsaft_props::{
    CageGuestOccupancy, CageHydrateSpec, CageSpec, GuestOccupancy, HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

const ROW: f64 = 1e-10;
const P0: f64 = 101325.;
const IDS: [&str; 2] = ["water", "methane"];

fn model() -> CompiledModel {
    let mut d = ParameterDocument {
        component_ids: IDS.map(String::from).to_vec(),
        site_ids: ["water/a", "water/b"].map(String::from).to_vec(),
        site_component: vec![0, 0],
        site_multiplicity: vec![1, 1],
        base_choice: "pc-saft".into(),
        association_choice: "general-site".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    let mut add = |field: &str, index: &[usize], magnitude, unit: &str| {
        d.entries.push(ParameterEntry {
            identity: format!("{field}/{index:?}"),
            field: field.into(),
            index: index.to_vec(),
            magnitude,
            unit: unit.into(),
        });
    };
    for (i, [m, s, e, w]) in [
        [1.0656, 3.0007, 366.51, 18.01528],
        [1., 3.7039, 150.03, 16.043],
    ]
    .into_iter()
    .enumerate()
    {
        add("molar_mass", &[i], w, "gram / mole");
        add("charge_number", &[i], 0., "elementary-charge");
        add("segment_count", &[i], m, "dimensionless");
        add("sigma_constant", &[i], s, "angstrom");
        add("dispersion_energy_over_k", &[i], e, "kelvin");
    }
    add("k_ij", &[1, 0], 0., "dimensionless");
    add("association_energy_over_k", &[0, 1], 2500.7, "kelvin");
    add("association_volume", &[0, 1], 0.034868, "dimensionless");
    CompiledModel::Helmholtz(HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap())
}

fn topology() -> DeclaredTopology {
    let phase = |name: &str, kind| PhaseSpec {
        name: name.into(),
        kind,
        amount: AmountKind::Free,
        support: vec![0, 1],
        composition_guess: vec![],
        packing_guess: None,
    };
    DeclaredTopology::new(
        phase("L", PhaseKind::Liquid),
        vec![phase("V", PhaseKind::Vapor)],
    )
    .unwrap()
}

fn thermal(mu: f64, h: f64, cp: f64, slope: f64) -> ReactionLaw {
    let t0 = 273.15;
    let v = h + cp * t0 + slope * t0 * t0 / 2.;
    ReactionLaw::Correlation(ReactionLogPolynomial {
        coefficients: [
            (mu - v) / (R * t0) + slope * t0 / (2. * R),
            v / R,
            (cp + slope * t0) / R,
            -slope / (2. * R),
            0.,
            0.,
        ],
        reference_temperature: t0,
        temperature_min: 260.,
        temperature_max: 300.,
        standard_state_id: "pure-liquid".into(),
    })
}

fn inputs(temperature: Intensive, pressure: Intensive) -> DeclaredInputs {
    // Antunes Table 2. P°, volume and occupancy interval are synthetic.
    let law = thermal(1263., -4622.6, 37.32, 0.179);
    let cages = [(1. / 23., 0.7228, 3187.), (3. / 23., 23.35, 2653.)]
        .into_iter()
        .map(|(multiplicity_per_water, a, b_k)| CageSpec {
            multiplicity_per_water,
            guests: vec![CageGuestOccupancy {
                species_index: 1,
                occupancy: GuestOccupancy::TwoParameter {
                    a_k_per_pa: a / (1000. * P0),
                    b_k,
                    temperature_min_k: 260.,
                    temperature_max_k: 300.,
                },
            }],
        })
        .collect();
    let solid = SolidSpec {
        cage: Some(CageHydrateSpec { cages }),
        amount: AmountKind::Saturated,
        molar_volume_m3_per_mol: 22.6695e-6,
        pressure_min_pa: None,
        pressure_max_pa: None,
        dissolution: ReactionSpec {
            name: "sI".into(),
            stoichiometry: vec![1., 0.],
            law,
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(P0),
                source_basis: ReferenceSourceBasis::RawMoleFractionInfiniteDilution,
            }),
        },
    };
    DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: IDS
            .into_iter()
            .zip([0.01801528, 0.016043])
            .map(|(id, m)| Species {
                id: id.into(),
                charge: 0,
                molar_mass_kg_per_mol: Some(m),
            })
            .collect(),
        specification: Specification {
            temperature,
            pressure,
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values: vec![1., 0.5],
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        source_reference: Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0., 1.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![
                SpeciesReference::PureLiquid,
                SpeciesReference::InfiniteDilution,
            ],
        }),
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        solids: vec![solid],
        loading: None,
        limits: Default::default(),
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: ROW,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
    }
}

use Intensive::{Fixed, Free};
fn solve(a: DeclaredInputs) -> EquilibriumResult {
    let c = compile_declared(&model(), &DeclaredProblem::new(topology(), a).unwrap()).unwrap();
    solve_compiled(&c).unwrap()
}

fn check(r: &EquilibriumResult, coordinate: Coordinate) -> f64 {
    let c = &r.compiled;
    assert!(
        r.success,
        "{:?} {:?} {:?} {:?}",
        r.failure, r.classified_residuals, r.raw_point, r.attempts
    );
    assert_eq!(c.layout().unknown_count(), 11);
    assert_eq!(c.layout().rows().len(), 11);
    let i = c.layout().row_index(RowKind::SolidAffinity, 0).unwrap();
    let j = c.layout().column(coordinate).unwrap();
    let at = r.state.as_ref().unwrap();
    let checks = c.jacobian_difference(&at.point, 1e-6, 1e-6, 10.).unwrap();
    assert_eq!(checks.len(), 121);
    for x in &checks {
        assert_eq!(x.status, "passed", "{x:?}");
    }
    let matrix = Matrix::new(11, 11, rows::jacobian_at(c, at, false).unwrap()).unwrap();
    let lu = FullPivLU::factor(
        &matrix,
        LuControls {
            pivot_tolerance: f64::EPSILON * 11.,
            residual_tolerance: 1e-12,
        },
    )
    .unwrap();
    let mut unit = vec![0.; 11];
    unit[i] = 1.;
    // Inverse column retains all coupled fluid equations at zero increment.
    let response = lu.solve(&unit).unwrap()[j].abs();
    eprintln!(
        "{coordinate:?}: {} slope={} max ratio={}",
        at.point[j],
        1. / response,
        checks.iter().map(|x| x.ratio).fold(0., f64::max)
    );
    ROW * response
}

#[test]
fn inverse_onsets_and_actions() {
    let tx = solve(inputs(Fixed(278.), Free(Some(3e6))));
    let dp = check(&tx, Coordinate::Pressure);
    let p = tx.state.as_ref().unwrap().pressure;
    let px = solve(inputs(Free(Some(280.)), Fixed(p)));
    let dt = check(&px, Coordinate::Temperature);
    let t = px.state.as_ref().unwrap().temperature;
    let back = solve(inputs(Fixed(t), Free(Some(3e6))));
    assert!(back.success, "{:?}", back.failure);
    let err = (back.state.unwrap().pressure - p).abs();
    eprintln!(
        "round trip T error={} limit={dt}, P error={err} limit={dp}",
        (t - 278.).abs()
    );
    assert!((t - 278.).abs() <= dt && err <= dp);
    let refusal = solved_state_actions(
        &tx.action_state(),
        &[SolvedStateObservable::new(
            SolvedStateObservableKind::Pressure,
        )],
        &[SolvedStateActionDirection::default()],
    )
    .unwrap_err();
    assert!(format!("{refusal:?}").contains("solved-state actions unavailable"));
}

fn interval(s: &mut SolidSpec, lo: f64, hi: f64) {
    let GuestOccupancy::TwoParameter {
        temperature_min_k,
        temperature_max_k,
        ..
    } = &mut s.cage.as_mut().unwrap().cages[0].guests[0].occupancy
    else {
        panic!()
    };
    *temperature_min_k = lo;
    *temperature_max_k = hi;
}

#[test]
fn guest_limit() {
    for (seed, pressure, lo, hi) in [(280., 4e6, 279., 290.), (275., 4_237_142.2, 260., 277.)] {
        let mut a = inputs(Free(Some(seed)), Fixed(pressure));
        let baseline = solve(a.clone());
        assert!(baseline.success && !(lo..=hi).contains(&baseline.state.unwrap().temperature));
        interval(&mut a.solids[0], lo, hi);
        for tol in [ROW, 1e-6] {
            a.policy.tolerances.row = tol;
            let r = solve(a.clone());
            eprintln!("tol={tol} {:?} norm={}", r.failure, r.residual_norm);
            assert!(
                !r.success
                    && r.residual_norm > tol
                    && matches!(r.failure,Some(DeclaredError::RefusedOperation{operation:RefusedOperation::CentralSolve,detail}) if detail.contains("guest methane") && detail.contains(&format!("[{lo}, {hi}]")))
            );
        }
    }
}

#[test]
fn unavailable_competitor() {
    let mut tx = inputs(Fixed(278.), Free(Some(3e6)));
    // A22 Osiadacz Table 2 liquid branch. Duplicate sI isolates range handling.
    tx.solids[0].dissolution.law = thermal(1263.60, -4620.42, 38.12, 0.141);
    let mut copy = tx.solids[0].clone();
    copy.dissolution.name = "sII".into();
    tx.solids.push(copy);
    for mode in ["guest", "law", "px", "pressure", "available_at_root"] {
        let mut a = tx.clone();
        match mode {
            "guest" => interval(&mut a.solids[1], 279., 300.),
            "law" => {
                if let ReactionLaw::Correlation(c) = &mut a.solids[1].dissolution.law {
                    c.temperature_min = 279.;
                }
            }
            "px" => {
                a.specification.temperature = Free(Some(280.));
                a.specification.pressure = Fixed(4_244_930.48);
                interval(&mut a.solids[1], 260., 277.);
            }
            "pressure" => a.solids[1].pressure_max_pa = Some(2.9e6),
            _ => a.solids[1].pressure_min_pa = Some(3.5e6),
        }
        let pair = cage_onsets(&model(), &topology(), a).unwrap();
        let [first, second] = pair.as_slice() else {
            panic!()
        };
        assert!(first.result.success, "{mode} {:?}", first.result.failure);
        assert!((first.result.state.as_ref().unwrap().pressure - 4_244_930.48).abs() < 1.);
        assert_eq!(second.selection, CageSelection::SolveFailed);
        assert!(matches!(
            second.result.failure,
            Some(DeclaredError::InvalidInput(_))
        ));
        if mode == "available_at_root" {
            assert!(first.competitors["sII"].unwrap().abs() <= ROW);
        } else {
            assert_eq!(first.selection, CageSelection::Undecided);
            assert_eq!(first.competitors["sII"], None);
        }
    }
    let mut invalid = tx.clone();
    invalid.solids[1].pressure_max_pa = Some(2.9e6);
    invalid.solids[1].dissolution.stoichiometry[0] = 2.;
    assert!(cage_onsets(&model(), &topology(), invalid).is_err());
    tx.limits.iterations = Some(0);
    let limited = cage_onsets(&model(), &topology(), tx).unwrap();
    assert_eq!(limited.len(), 2);
    for row in limited {
        assert_eq!(row.selection, CageSelection::SolveFailed);
        assert!(
            matches!(row.result.failure, Some(DeclaredError::Budget(_))),
            "{:?}",
            row.result.failure
        );
    }
}

#[test]
fn refused_declarations() {
    let reject = |edit: fn(&mut DeclaredInputs), reason: &str| {
        let mut a = inputs(Fixed(278.), Free(Some(3e6)));
        edit(&mut a);
        let e = DeclaredProblem::new(topology(), a).unwrap_err();
        assert!(format!("{e:?}").contains(reason), "{e:?}");
    };
    reject(
        |a| a.specification.temperature = Free(Some(278.)),
        "two free intensives",
    );
    reject(|a| a.solids[0].amount = AmountKind::Free, "Free cage");
    reject(
        |a| a.reactions.push(a.solids[0].dissolution.clone()),
        "reactions",
    );
    reject(
        |a| {
            let mut s = a.solids[0].clone();
            s.cage = None;
            a.solids.push(s);
        },
        "pure solids",
    );
    reject(
        |a| a.solids.push(a.solids[0].clone()),
        "exactly one Saturated",
    );
}

#[test]
fn monitor_matches_the_onset_kernel_away_from_zero() {
    let mut a = inputs(Fixed(278.), Fixed(3e6));
    a.solids[0].amount = AmountKind::Pinned(0.);
    let monitor = solve(a);
    assert!(monitor.success, "{:?}", monitor.failure);
    let at = monitor.state.as_ref().unwrap();
    let reported = rows::solid_affinity(&monitor.compiled, at, 0).unwrap();
    assert!(
        rows::cage_occupancy(&monitor.compiled, at, 0)
            .unwrap()
            .unwrap()
            .saturation_term
            > 0.
    );
    let tx = inputs(Fixed(278.), Free(Some(3e6)));
    let c = compile_declared(&model(), &DeclaredProblem::new(topology(), tx).unwrap()).unwrap();
    let y = c
        .layout()
        .columns()
        .iter()
        .map(|&col| match col {
            Coordinate::Pressure => at.pressure,
            _ => at.point[monitor.compiled.layout().column(col).unwrap()],
        })
        .collect::<Vec<_>>();
    let row = c.layout().row_index(RowKind::SolidAffinity, 0).unwrap();
    let kernel = -rows::evaluate(&c, &y).unwrap().values[row];
    eprintln!("monitor affinity={reported}, kernel={kernel}");
    assert!(reported.abs() > ROW && (kernel - reported).abs() <= ROW * reported.abs());
}

#[test]
fn nested_failure_preserves_the_fluid_candidate() {
    use epcsaft_eq::{
        driver::{DriverLimits, StartPoint, continue_compiled},
        nlp::PounceBackend,
    };
    let run = |a| {
        let c = compile_declared(&model(), &DeclaredProblem::new(topology(), a).unwrap()).unwrap();
        let mut limits = DriverLimits::default();
        limits.remaining.evaluations = 1;
        continue_compiled(&c, &StartPoint::default(), &mut PounceBackend, &mut limits).unwrap()
    };
    let mut fixed = inputs(Fixed(278.), Fixed(3e6));
    fixed.solids[0].amount = AmountKind::Pinned(0.);
    let expected = run(fixed);
    let r = run(inputs(Fixed(278.), Free(Some(3e6))));
    assert!(!r.success && matches!(r.failure, Some(DeclaredError::Budget(_))));
    assert!(!r.coordinates().is_empty());
    assert_eq!(r.coordinates(), expected.coordinates());
    assert_eq!(r.work_consumed, expected.work_consumed);
    assert_eq!(r.compiled.inputs().solids[0].amount, AmountKind::Pinned(0.));
}
