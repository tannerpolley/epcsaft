mod common;
use common::Call;
use epcsaft_eq::{AslFeedMap, AslPhase, AslSolid, EquilibriumAslRecord as Record, problem::*};
use epcsaft_props::surface::asl_record::{AslDocument, AslEntry, PropertyAslRecord};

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
