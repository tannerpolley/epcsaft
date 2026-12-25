mod common;
use common::Call;
use epcsaft_eq::{AslFeedMap, AslPhase, AslSolid, EquilibriumAslRecord as Record, problem::*};
use epcsaft_props::surface::asl_record::{AslDocument, AslEntry, PropertyAslRecord};

use epcsaft_eq::{
    asl_record::EquilibriumAslDeclaration as Cell,
    compile::{CompiledModel, compile_declared},
    declared::{CompartmentSpec, DeclaredProblem, DeclaredTopology, PressureOffset},
    driver::{EquilibriumResult, solve_compiled},
    open::{HalfReaction, OpenCondition, RedoxStandard, RedoxTarget, Titrant},
    sensitivity::{
        SolvedStateActionDirection as D, SolvedStateObservable as O,
        SolvedStateObservableKind as K, solved_state_actions,
    },
};
use epcsaft_props::{
    density::{DensityBranch, DensityRequest},
    surface::asl_record::ActiveParameter,
};

fn fixture() -> PropertyAslRecord {
    PropertyAslRecord::decode(include_str!(
        "../../../../tests/fixtures/asl/property.v5.txt"
    ))
    .unwrap()
}
fn methane() -> String {
    let mut r = fixture();
    r.model.calorics = None;
    let mut d = AslDocument {
        component_ids: vec!["methane".into()],
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    for (field, magnitude, unit) in [
        ("charge_number", 0., "elementary-charge"),
        ("segment_count", 1., "dimensionless"),
        ("sigma_constant", 3.7039, "angstrom"),
        ("dispersion_energy_over_k", 150.03, "kelvin"),
        ("molar_mass", 16.04, "gram / mole"),
    ] {
        d.entries.push(AslEntry {
            identity: field.into(),
            field: field.into(),
            index: vec![0],
            magnitude,
            unit: unit.into(),
        });
    }
    r.model.document = d;
    r.model
        .active_parameters
        .push(epcsaft_props::surface::asl_record::ActiveParameter {
            family: epcsaft_props::ParameterFamily::DispersionEnergyOverK as usize,
            indices: vec![0],
        });
    r.encode().unwrap()
}
#[test]
fn saturation_charts() {
    let mut c = Call::new(methane(), vec![150., 150.03], 0);
    let p = c.call(22, 0, 2).unwrap();
    let (s, k, mixed) = (c.g[0], c.h[0], c.h[1]);
    assert!(p > 0. && s > 0. && k > 0.);
    assert_eq!(c.call(23, 1, 1).unwrap(), s);
    assert_eq!(c.g[0], k);
    assert_eq!(c.g[1], mixed);
    for kind in [22, 23] {
        assert_eq!(
            c.call(kind, 1, 2).unwrap_err(),
            "\"epcsaft_pure_saturation:unavailable_derivative:third order required for slope Hessian"
        );
        assert!(c.g[0].is_nan() && c.h[0].is_nan());
    }
    c.fixed.fill(1);
    assert_eq!(c.call(22, 1, 2).unwrap(), s);
    assert_eq!((c.g[0], c.h[0]), (9., 9.));
    c.fixed.fill(0);
    c.q[0] = p;
    assert!((c.call(22, 2, 2).unwrap() / 150. - 1.).abs() < 1e-11);
    assert!((c.g[0] * s - 1.).abs() < 1e-11);
    assert!((c.h[0] * s.powi(3) / k + 1.).abs() < 1e-10);
}
#[test]
fn phase_partition() {
    let raw = include_str!("../../../../tests/fixtures/asl/equilibrium.v9.txt");
    let r = Record::decode(raw).unwrap();
    let mut q = vec![r.temperature, r.pressure];
    q.extend(&r.map.anchor);
    q.extend(r.model.build_model().unwrap().active_parameter_values());
    let mut c = Call::new(raw.into(), q, 0);
    c.fixed.fill(1);
    c.fixed[2] = 0;
    let left = c.call(0, 0, 2).unwrap();
    let (g, h) = (c.g[2], c.h[5]);
    assert_eq!((c.g[1], c.h[4]), (9., 9.));
    let right = c.call(0, 1, 2).unwrap();
    assert!((left + right - r.feed_amounts[0]).abs() < 1e-10);
    assert!((g + c.g[2] - 1.).abs() < 1e-10);
    assert!((h + c.h[5]).abs() < 1e-10);
    assert_eq!(c.call(6, 0, 2).unwrap(), left);
    assert_eq!(c.g[2], g);
    assert!(c.h[5].is_nan());
    assert_eq!(c.call(12, 0, 2).unwrap(), left);
    assert_eq!((c.g[2], c.h[5]), (9., 9.));
}

#[test]
fn no_continuation_budget_preserves_the_direct_phase_refusal() {
    let raw = include_str!("../../../../tests/fixtures/asl/equilibrium.v9.txt");
    let mut r = Record::decode(raw).unwrap();
    r.options = Default::default();
    let mut q = vec![r.temperature, r.pressure, 0.995, 0.005];
    q.extend(r.model.build_model().unwrap().active_parameter_values());
    let mut c = Call::new(r.encode().unwrap(), q, 0);
    let message = c.call(0, 0, 0).unwrap_err();
    assert!(message.starts_with("epcsaft_equilibrium:phase_boundary_not_differentiable"));
    assert!(message.contains("phase L1 vanished"));
}

#[test]
fn encoder_refuses_cage_even_on_a_free_solid() {
    let mut record = salt(0.);
    record.solids[0].solid.cage = Some(epcsaft_props::CageHydrateSpec { cages: vec![] });
    assert!(record.encode().unwrap_err().contains("cage"));
}

fn salt(log_k: f64) -> Record {
    let mut model = fixture().model;
    // Isolate the solid complementarity chart from site-association refinement.
    let d = &mut model.document;
    d.association_choice = "none".into();
    d.site_component.clear();
    d.site_multiplicity.clear();
    d.entries.retain(|e| !e.field.starts_with("association_"));
    let calorics = model.calorics.as_ref().unwrap().component_intervals[0].clone();
    let mut r = Record {
        model,
        temperature: 300.,
        pressure: 1e5,
        feed_amounts: vec![1., 0.05, 0.05],
        topology_declared: true,
        map: AslFeedMap {
            offset: vec![0.; 3],
            matrix: vec![vec![1., 0.], vec![0., 1.], vec![0., 1.]],
            anchor: vec![1., 0.05],
            candidate_solids: true,
            ..Default::default()
        },
        phases: vec![AslPhase {
            phase: PhaseSpec {
                name: "L".into(),
                kind: PhaseKind::Liquid,
                support: vec![0, 1, 2],
                amount: AmountKind::Free,
                composition_guess: vec![],
                packing_guess: None,
            },
            support_declared: true,
            fraction: 0.,
        }],
        source_reference: Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0., 1., 1.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![],
        }),
        solids: vec![AslSolid {
            solid: SolidSpec {
                cage: None,
                dissolution: ReactionSpec {
                    name: "salt".into(),
                    stoichiometry: vec![0., 1., 1.],
                    law: ReactionLaw::Correlation(ReactionLogPolynomial {
                        coefficients: [log_k, 0., 0., 0., 0., 0.],
                        reference_temperature: 300.,
                        temperature_min: 250.,
                        temperature_max: 350.,
                        standard_state_id: "standard".into(),
                    }),
                    reference: Some(ReactionReference {
                        reference_pressure_pa: Some(1e5),
                        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                    }),
                },
                molar_volume_m3_per_mol: 2.7e-5,
                amount: AmountKind::Free,
                pressure_min_pa: None,
                pressure_max_pa: None,
            },
            calorics,
        }],
        ..Default::default()
    };
    r.options.max_steps = 128;
    r
}
fn candidate(k: f64) -> Call {
    let mut c = Call::new(salt(k).encode().unwrap(), vec![300., 1e5, 1., 0.05], 1);
    c.fixed = vec![1, 1, 1, 0];
    c
}
#[test]
fn cached_solid_anchor_requires_the_exact_mapped_feed() {
    let mut record = salt(-4.);
    record.map.candidate_solids = false;
    let q = vec![300., 1e5, 1., 0.05];
    let mut exact = Call::new(record.clone().encode().unwrap(), q.clone(), 1);
    assert!(exact.call(2, 0, 0).unwrap() > 0.);
    record.feed_amounts[0] = record.feed_amounts[0].next_up();
    let mut rounded = Call::new(record.encode().unwrap(), q, 1);
    assert!(
        rounded
            .call(2, 0, 0)
            .unwrap_err()
            .contains("central result does not match the compiled system")
    );
}

#[test]
fn candidates() {
    let mut c = candidate(10.);
    let si = c.call(5, 0, 2).unwrap();
    assert!(si < 0.);
    for kind in [2, 4] {
        assert_eq!(c.call(kind, 0, 2).unwrap(), 0.);
        assert_eq!((c.g[3], c.h[9]), (0., 0.));
    }
    assert!((c.call(0, 0, 2).unwrap() - 0.05).abs() < 1e-10);
    assert!((c.g[3] - 1.).abs() < 1e-10);
    let mut weak = candidate(10. + si * std::f64::consts::LN_10);
    assert_eq!(weak.call(14, 0, 2).unwrap(), 0.);
    assert!(
        weak.call(2, 0, 1)
            .unwrap_err()
            .starts_with("'epcsaft_equilibrium:phase_boundary_not_differentiable")
    );
    assert!(weak.g[3].is_nan());
    assert_eq!(weak.g[0], 9.);
    let mut c = candidate(-4.);
    let n = c.call(2, 0, 2).unwrap();
    assert!(n > 0. && n < 0.05);
    let solid = c.call(4, 0, 1).unwrap();
    let liquid = c.call(3, 0, 1).unwrap();
    let total = c.call(1, 0, 1).unwrap();
    assert!((solid + liquid - total).abs() < 1e-9);
}

#[test]
fn pressure_work_and_ionic_enthalpy_gauge() {
    let mut shifted = salt(-4.);
    let components = &mut shifted.model.calorics.as_mut().unwrap().component_intervals;
    components[1][0].anchors[1] += 5000.;
    components[2][0].anchors[1] -= 5000.;
    let mut c = candidate(-4.);
    c.q[1] = 2e5;
    c.fixed = vec![1, 0, 1, 0];
    let mut other = Call::new(shifted.encode().unwrap(), c.q.clone(), 1);
    other.fixed.clone_from(&c.fixed);
    let n = c.call(2, 0, 1).unwrap();
    let dn = c.g[1];
    let h = c.call(4, 0, 1).unwrap();
    let v = 2.7e-5;
    assert!((h - n * (1000. + v * 1e5)).abs() < 1e-9);
    assert!((c.g[1] - (dn * (1000. + v * 1e5) + n * v)).abs() < 1e-12);
    for kind in [1, 3] {
        let h = c.call(kind, 0, 2).unwrap();
        let changed = other.call(kind, 0, 2).unwrap();
        assert!((changed - h).abs() < 1e-9);
        for (a, b) in c.g.iter().chain(&c.h).zip(other.g.iter().chain(&other.h)) {
            assert!((a - b).abs() < 1e-9);
        }
    }
}

#[test]
fn concurrent_alternating_records_and_legacy_absence() {
    let mut legacy = salt(10.);
    legacy.map.candidate_solids = false;
    let mut c = Call::new(legacy.encode().unwrap(), vec![300., 1e5, 1., 0.05], 0);
    assert!(
        c.call(14, 0, 2)
            .unwrap_err()
            .starts_with("epcsaft_equilibrium:phase_boundary_not_differentiable")
    );
    assert!(c.g.iter().chain(&c.h).all(|x| x.is_nan()));
    std::thread::scope(|scope| {
        for i in 0..4 {
            scope.spawn(move || {
                for j in 0..2 {
                    let present = (i + j) % 2 == 0;
                    let mut c = candidate(if present { -4. } else { 10. });
                    assert!(c.call(2, 1, 2).unwrap_err().starts_with('"'));
                    assert!(c.g[3].is_nan() && c.h[9].is_nan());
                    assert_eq!(c.call(2, 0, 2).unwrap() > 0., present);
                }
            });
        }
    });
}

#[test]
fn legacy_wire_bytes() {
    let raw = include_str!("../../../../tests/fixtures/asl/equilibrium.v9.txt");
    assert_eq!(Record::decode(raw).unwrap().encode().unwrap(), raw);
    let mut candidate = salt(-4.);
    let v10 = candidate.clone().encode().unwrap();
    candidate.map.candidate_solids = false;
    let v9 = candidate.encode().unwrap();
    assert_eq!(
        v10,
        v9.replacen(
            "26:epcsaft.asl.equilibrium.v9,",
            "27:epcsaft.asl.equilibrium.v10,",
            1
        )
    );
    assert_eq!(Record::decode(&v10).unwrap().encode().unwrap(), v10);
}

// The four-component electrolyte of the native S10/S11 witnesses. Species 3
// is neutral for redox and a confined anion for the membrane.
fn electrolyte(z3: i32) -> Record {
    let mut r = salt(0.);
    r.model.calorics = None;
    r.solids.clear();
    r.source_reference = None;
    r.map.candidate_solids = false;
    r.pressure = 5e6;
    r.temperature = 280.;
    let mut doc = AslDocument {
        component_ids: (0..4).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "fully-dissociated-debye-huckel".into(),
        ionic_dispersion_choice: "all-ion-pairs".into(),
        permittivity_choice: "ion-specific-suppression".into(),
        ..Default::default()
    };
    for (i, z) in [0, 1, -1, z3].into_iter().enumerate() {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            doc.entries.push(AslEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };
        add("charge_number", z.into(), "elementary-charge");
        add("segment_count", 1.5, "dimensionless");
        add("sigma_constant", 3.1, "angstrom");
        add(
            "dispersion_energy_over_k",
            if i == 3 { 320. } else { 340. },
            "kelvin",
        );
        if z == 0 {
            add("molar_mass", 18., "gram / mole");
            add("relative_permittivity", 78., "dimensionless");
        } else {
            add("packing_diameter", 2.6, "angstrom");
            add("debye_huckel_diameter", 2.7, "angstrom");
            add("ion_suppression_coefficient", 1.7, "dimensionless");
        }
        for j in 0..i {
            doc.entries.push(AslEntry {
                field: "k_ij".into(),
                identity: format!("k{i},{j}"),
                index: vec![i, j],
                magnitude: if z3 == 0 && (i, j) == (1, 0) {
                    0.03
                } else {
                    0.
                },
                unit: "dimensionless".into(),
            });
        }
    }
    r.model.document = doc;
    r
}

fn native(cell: &Cell) -> EquilibriumResult {
    let model = cell.model.build_model().unwrap();
    let problem = cell.declaration(&model).unwrap();
    let c = compile_declared(&CompiledModel::Helmholtz(model), &problem).unwrap();
    let s = solve_compiled(&c).unwrap();
    assert!(
        s.success,
        "{:?} residual {} {:?}",
        s.failure, s.residual_norm, s.classified_residuals
    );
    s
}
fn callback(cell: &Cell, q: Vec<f64>) -> Call {
    let wire = cell.clone().encode().unwrap();
    assert!(wire.starts_with("27:epcsaft.asl.equilibrium.v11,"));
    let decoded = Record::decode(&wire).unwrap();
    assert_eq!(decoded.titrants, cell.titrants);
    assert_eq!(decoded.compartments, cell.compartments);
    assert_eq!(decoded.encode().unwrap(), wire);
    Call::new(wire, q, 0)
}
fn close(a: f64, b: f64) {
    assert!(
        a.is_finite()
            && b.is_finite()
            && (a - b).abs() <= 1e-12_f64.max(1e-10 * a.abs().max(b.abs())),
        "{a} != {b}"
    );
}
fn check_outlet(
    c: &mut Call,
    s: &EquilibriumResult,
    id: usize,
    kind: K,
    phase: usize,
    dirs: [(usize, D); 2],
) {
    let o = O {
        phase,
        ..O::new(kind)
    };
    c.fixed.fill(1);
    for (i, _) in &dirs {
        c.fixed[*i] = 0
    }
    let action = |ds: &[D]| {
        let batch = solved_state_actions(&s.action_state(), &[o], ds).unwrap();
        let v = &batch.results[0];
        assert_eq!(v.status, SolvedStateActionStatus::Available);
        (v.value.unwrap(), v.action.unwrap())
    };
    let v = c.call(id + 12, phase, 0).unwrap();
    close(v, c.call(id + 6, phase, 1).unwrap());
    for (i, d) in &dirs {
        let (expected, g) = action(std::slice::from_ref(d));
        close(v, expected);
        assert_eq!(c.g[*i], g);
    }
    let g = c.g.clone();
    close(v, c.call(id, phase, 2).unwrap());
    for (i, d) in &dirs {
        assert_eq!(g[*i], c.g[*i]);
        for (j, e) in &dirs {
            if i <= j {
                assert_eq!(c.h[j * (j + 1) / 2 + i], action(&[d.clone(), e.clone()]).1)
            }
        }
    }
    let [(i, _), (j, _)] = dirs;
    println!(
        "{kind:?}[{phase}] {v:.15e} g[{i},{j}] {:.15e} {:.15e} H[{i},{j}] {:.15e}",
        c.g[i],
        c.g[j],
        c.h[j * (j + 1) / 2 + i]
    );
    assert!(c.call(id, usize::MAX, 2).is_err());
    assert!(c.g[i].is_nan() && c.h[j * (j + 1) / 2 + i].is_nan());
    assert!(c.call(id, phase + 1, 0).is_err());
}

fn open_cell(condition: OpenCondition) -> Cell {
    let mut r = electrolyte(0);
    // Synthetic solvent mass halves M_w m° so that the closed-state
    // molal activity exceeds one and the callback target is negative.
    r.model
        .document
        .entries
        .iter_mut()
        .find(|e| e.field == "molar_mass" && e.index == [0])
        .unwrap()
        .magnitude = 9.;
    r.phases[0].phase.support.push(3);
    r.model.active_parameters = vec![ActiveParameter {
        family: epcsaft_props::ParameterFamily::Kij as usize,
        indices: vec![1, 4],
    }];
    r.map.offset = vec![0., 0., 0., 0.1];
    r.map.matrix.push(vec![0., 0.]);
    r.map.anchor = vec![1., 0.02];
    r.feed_amounts = vec![1., 0.02, 0.02, 0.1];
    r.with_titrants(vec![Titrant {
        name: "dose".into(),
        direction: vec![0., 1., 1., 0.],
        lower: 0.,
        upper: 0.2,
        seed: 0.03,
        phase: 0,
        condition,
    }])
}
fn redox(target: RedoxTarget) -> OpenCondition {
    let standard = RedoxStandard {
        standard_state_id: "test-molal".into(),
        solvent: 0,
        reference: ReactionReference {
            reference_pressure_pa: Some(5e6),
            source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
        },
        electrode_reference: "SHE".into(),
    };
    OpenCondition::Redox {
        standard: standard.clone(),
        target,
        reaction: Box::new(HalfReaction {
            stoichiometry: vec![0., -1., 0., 1.],
            nu_e: -1.,
            law: ReactionLaw::EquilibriumConstant(0.01),
            standard,
        }),
    }
}

#[test]
fn open_signed_targets_and_parameter_actions() {
    use OpenCondition::*;
    for condition in [
        PH {
            solvent: 0,
            hydrogen: 1,
            target: 0.,
        },
        redox(RedoxTarget::Pe(0.)),
        redox(RedoxTarget::EhV(0.)),
    ] {
        let mut cell = open_cell(condition);
        // Generate an attainable signed target from a closed state at dose 0.04.
        let m = cell.model.build_model().unwrap();
        let mut inputs = cell.declaration(&m).unwrap().inputs().clone();
        inputs.feed.values = vec![1., 0.06, 0.06, 0.1];
        let top = DeclaredTopology::new(cell.phases[0].phase.clone(), vec![]).unwrap();
        let closed = solve_compiled(
            &compile_declared(
                &CompiledModel::Helmholtz(m),
                &DeclaredProblem::new(top, inputs).unwrap(),
            )
            .unwrap(),
        )
        .unwrap();
        let condition = &mut cell.titrants[0].condition;
        let target = closed.condition(0, condition).unwrap().actual;
        assert!(target < 0., "{target} {condition:?}");
        match condition {
            PH { target: t, .. }
            | Redox {
                target: RedoxTarget::Pe(t) | RedoxTarget::EhV(t),
                ..
            } => *t = target,
            _ => unreachable!(),
        }
        let s = native(&cell);
        let mut c = callback(&cell, vec![280., 5e6, 1., 0.02, 0.03, target]);
        let dirs = [
            (
                4,
                D {
                    active_parameters: vec![1.],
                    ..Default::default()
                },
            ),
            (
                5,
                D {
                    condition_targets: vec![1.],
                    ..Default::default()
                },
            ),
        ];
        check_outlet(&mut c, &s, 25, K::TitrantAmount, 0, dirs.clone());
        check_outlet(&mut c, &s, 26, K::ConditionValue, 0, dirs);
        close(c.call(37, 0, 0).unwrap(), 0.04);
        // Stay on the local branch. The pe response has a nearby turning point.
        c.q[5] += 1e-5;
        close(c.call(38, 0, 0).unwrap(), c.q[5]);
        let moved = c.call(37, 0, 0).unwrap();
        assert!((moved - 0.04).abs() > 1e-8);
        c.q[4] += 1e-5;
        assert!((c.call(37, 0, 0).unwrap() - moved).abs() > 1e-8);
        c.q[4] = 0.03;
        c.q[5] = target;
        close(c.call(37, 0, 0).unwrap(), 0.04);
        // A neutral salt increment displaces the same amount of titrant.
        c.q[3] = 0.021;
        close(c.call(37, 0, 0).unwrap(), 0.039);
        c.phase = 1;
        close(c.call(12, 0, 0).unwrap(), 0.06);
        c.q[3] = -0.02;
        assert!(c.call(37, 0, 0).unwrap_err().contains("outside_interval"));
    }
}

#[test]
fn bound_keeps_value_and_refuses_actions() {
    let mut cell = open_cell(OpenCondition::LoadingRatio {
        numerator: vec![0., 1., 0., 0.],
        denominator: vec![1., 0., 0., 0.],
        target: 0.2,
    });
    cell.map.anchor[1] = 0.;
    cell.feed_amounts = vec![1., 0., 0., 0.1];
    cell.titrants[0].seed = 0.;
    let mut c = callback(&cell, vec![280., 5e6, 1., 0., 0.03, 0.2]);
    c.fixed.fill(1);
    c.fixed[5] = 0;
    for order in [1, 2] {
        let message = c.call(25, 0, order).unwrap_err();
        assert!(
            message.contains("phase_boundary_not_differentiable"),
            "{message}"
        );
        assert!(c.g[5].is_nan());
        close(c.call(37, 0, 0).unwrap(), 0.2);
    }
    close(c.call(25, 0, 0).unwrap(), 0.2);
    c.q.pop();
    assert!(c.call(37, 0, 0).unwrap_err().contains("dimension mismatch"));
}

fn membrane(osmotic: bool) -> Cell {
    use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
    let mut r = electrolyte(if osmotic { 0 } else { -1 });
    r.temperature = 298.15;
    r.pressure = 5e6;
    let w = if osmotic { 1. } else { 1. / 0.018 };
    let i = if osmotic { 0.002 } else { 0.01 };
    let salt = if osmotic { i } else { 1.4462515263638722e-2 };
    let carrier = if osmotic { 0. } else { 2. * i };
    let normalize = |mut x: Vec<f64>| {
        let total = x.iter().sum::<f64>();
        for v in &mut x {
            *v /= total;
        }
        x
    };
    let bath = normalize(vec![w, i, i, 0.]);
    let rho = r
        .model
        .build_model()
        .unwrap()
        .density_root(
            r.temperature,
            r.pressure,
            &bath,
            DensityRequest {
                branch: DensityBranch::Liquid,
                ..Default::default()
            },
        )
        .unwrap()
        .molar_density;
    let volume = (w + 2. * i) / rho;
    let guess = if osmotic {
        2e5
    } else {
        2. * rho * bath[1] * R * r.temperature
    };
    let mut second = r.phases[0].clone();
    second.phase.name = "inside".into();
    if osmotic {
        r.phases[0].phase.support = vec![0];
        r.phases[0].phase.composition_guess = vec![1.];
        second.phase.composition_guess = bath;
    } else {
        r.phases[0].phase.composition_guess = bath;
        second.phase.support.push(3);
        second.phase.composition_guess = normalize(vec![w, salt + carrier - i, salt - i, carrier]);
    }
    r.phases.push(second);
    r.map = AslFeedMap {
        anchor: vec![salt, carrier],
        offset: vec![2. * w, 0., 0., 0.],
        matrix: vec![vec![0., 0.], vec![1., 1.], vec![1., 0.], vec![0., 1.]],
        minimum_gap: 1e-8,
        ..Default::default()
    };
    if osmotic {
        r.map.matrix[1][1] = 0.;
    }
    r.feed_amounts = r.map.amounts(&r.map.anchor, false).unwrap();
    r.with_compartments(vec![
        CompartmentSpec::default(),
        CompartmentSpec {
            offset: PressureOffset::Free {
                volume_m3: volume,
                guess_pa: guess,
            },
            confined_carriers: if osmotic { vec![] } else { vec![3] },
        },
    ])
}
#[test]
fn donnan_rigid_and_fixed_control_actions() {
    let mut cell = membrane(false);
    let s = native(&cell);
    let PressureOffset::Free { volume_m3, .. } = cell.compartments[1].offset else {
        unreachable!()
    };
    let mut q = vec![
        cell.temperature,
        cell.pressure,
        cell.map.anchor[0],
        cell.map.anchor[1],
        0.,
        volume_m3,
    ];
    let mut c = callback(&cell, q.clone());
    let t = D {
        temperature_k: 1.,
        ..Default::default()
    };
    let carrier = D {
        feed_amounts_mol: vec![0., 1., 0., 1.],
        ..Default::default()
    };
    let volume = D {
        phase_volumes_m3: vec![1.],
        ..Default::default()
    };
    check_outlet(
        &mut c,
        &s,
        30,
        K::PotentialDifference,
        1,
        [(0, t.clone()), (3, carrier.clone())],
    );
    close(c.call(42, 1, 0).unwrap(), s.voltage(0, 1).unwrap().unwrap());
    assert!(c.call(42, 0, 0).is_err());
    check_outlet(
        &mut c,
        &s,
        29,
        K::ConfinedCharge,
        1,
        [(3, carrier.clone()), (5, volume.clone())],
    );
    check_outlet(
        &mut c,
        &s,
        27,
        K::PhasePressure,
        1,
        [(3, carrier.clone()), (5, volume)],
    );
    let p = c.call(39, 1, 0).unwrap();
    c.q[5] *= 1.001;
    close(c.call(40, 1, 0).unwrap(), c.q[5]);
    assert_ne!(c.call(39, 1, 0).unwrap(), p);
    c.q[5] = volume_m3;
    assert_eq!(c.call(39, 1, 0).unwrap(), p);
    c.q[5] = 0.;
    assert!(c.call(39, 1, 0).unwrap_err().contains("positive volume"));

    // Replay the same equilibrium with both offsets now fixed and signed.
    cell.pressure += 1e4;
    q[1] = cell.pressure;
    q[4] = -1e4;
    q[5] = p - cell.pressure;
    cell.compartments[0].offset = PressureOffset::Fixed(q[4]);
    cell.compartments[1].offset = PressureOffset::Fixed(q[5]);
    let fixed = native(&cell);
    let mut c = callback(&cell, q);
    close(c.call(40, 1, 0).unwrap(), volume_m3);
    check_outlet(
        &mut c,
        &fixed,
        28,
        K::PhaseVolume,
        1,
        [
            (
                1,
                D {
                    pressure_pa: 1.,
                    ..Default::default()
                },
            ),
            (3, carrier),
        ],
    );
    check_outlet(
        &mut c,
        &fixed,
        30,
        K::PotentialDifference,
        1,
        [
            (0, t),
            (
                4,
                D {
                    pressure_offsets_pa: vec![1., 0.],
                    ..Default::default()
                },
            ),
        ],
    );
    c.q[4] -= 1.;
    close(c.call(39, 0, 0).unwrap(), 5e6 - 1.);
    c.q[5] += 1.;
    close(c.call(39, 1, 0).unwrap(), p + 1.);
    c.q[4] = -c.q[1];
    assert!(
        c.call(39, 0, 0)
            .unwrap_err()
            .contains("nonpositive compartment pressure")
    );
}

#[test]
fn solvent_only_voltage_is_unavailable() {
    let cell = membrane(true);
    let PressureOffset::Free { volume_m3, .. } = cell.compartments[1].offset else {
        unreachable!()
    };
    let mut c = callback(
        &cell,
        vec![cell.temperature, cell.pressure, 0.002, 0., 0., volume_m3],
    );
    c.fixed.fill(1);
    c.fixed[5] = 0;
    for (id, order) in [(42, 0), (36, 1), (30, 2)] {
        let message = c.call(id, 1, order).unwrap_err();
        assert!(
            message.contains("central_property_unavailable"),
            "{message}"
        );
        assert!(c.call(39, 1, 0).unwrap() > 5e6);
    }
}

#[test]
fn proportional_dose_retains_rank_failure() {
    let mut cell = open_cell(OpenCondition::LoadingRatio {
        numerator: vec![0., 1., 0., 0.],
        denominator: vec![1., 0., 0., 0.],
        target: 0.1,
    });
    cell.map.anchor[1] = 0.1;
    cell.feed_amounts = vec![1., 0.1, 0.1, 0.1];
    cell.titrants[0].direction = cell.feed_amounts.clone();
    let mut c = callback(&cell, vec![280., 5e6, 1., 0.1, 0.03, 0.1]);
    let message = c.call(25, 0, 2).unwrap_err();
    assert!(
        message.contains("rank_deficient") && message.contains("response rank=Some(0)"),
        "{message}"
    );
}

#[test]
fn v11_conditions_and_malformed_records() {
    let mut cell = open_cell(redox(RedoxTarget::Pe(-2.)));
    if let OpenCondition::Redox { reaction, .. } = &mut cell.titrants[0].condition {
        reaction.law = ReactionLaw::Correlation(ReactionLogPolynomial {
            coefficients: [1., 2., 3., 4., 5., 6.],
            reference_temperature: 298.,
            temperature_min: 260.,
            temperature_max: 320.,
            standard_state_id: reaction.standard.standard_state_id.clone(),
        });
    }
    for (i, condition) in [
        OpenCondition::Fugacity {
            species: 1,
            target_pa: 5e4,
        },
        OpenCondition::PartialPressure {
            species: 3,
            target_pa: 1e5,
        },
        OpenCondition::WaterActivity {
            solvent: 0,
            target: 0.95,
        },
    ]
    .into_iter()
    .enumerate()
    {
        cell.titrants.push(Titrant {
            name: format!("dose{i}"),
            condition,
            phase: i % 2,
            ..cell.titrants[0].clone()
        });
    }
    let raw = cell.clone().encode().unwrap();
    assert_eq!(Record::decode(&raw).unwrap().titrants, cell.titrants);
    for (bad, cause) in [
        (raw.replace("2:pe,", "2:??,"), "unsupported open condition"),
        (raw[..raw.len() - 1].into(), "malformed netstring"),
        (format!("{raw}1:x,"), "trailing equilibrium record data"),
    ] {
        let mut c = Call::new(bad, vec![280., 5e6, 1., 0.02, 0.03, -2., 5e4, 1e5, 0.95], 0);
        assert!(c.call(25, 0, 1).unwrap_err().contains(cause));
    }
    cell.compartments.push(CompartmentSpec::default());
    assert!(cell.encode().is_err());
}
