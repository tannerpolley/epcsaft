use epcsaft_props::surface::asl_record::*;
use epcsaft_props::surface::{
    DomainBound, DomainLimit, DomainParameters, DomainPoint, DomainQuantity, admit_domains,
    outside_domains,
};

const PROPERTY: &str = include_str!("../../../../tests/fixtures/asl/property.v5.txt");
const CHARGE: &[i32] = &[0, 2, -1];
const MASS: &[f64] = &[0.02, 0.04, 0.035];

#[test]
fn canonical_binary64_wire_values() {
    for (value, expected) in [
        (0.0, "0x0p+0"),
        (-0.0, "-0x0p+0"),
        (f64::MIN_POSITIVE, "0x1p-1022"),
        (f64::from_bits(1), "0x0.0000000000001p-1022"),
        (f64::MIN_POSITIVE.next_down(), "0x0.fffffffffffffp-1022"),
        (1.0, "0x1p+0"),
        (-1.5, "-0x1.8p+0"),
        (1e300, "0x1.7e43c8800759cp+996"),
        (f64::MAX, "0x1.fffffffffffffp+1023"),
    ] {
        assert_eq!(canonical_hexfloat(value), expected);
        assert_eq!(parse_hexfloat(expected).unwrap().to_bits(), value.to_bits());
    }
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(try_canonical_hexfloat(value).is_err());
        let mut record = PropertyAslRecord::default();
        record.model.solver_options[0] = value;
        assert!(record.encode().is_err());
    }
    for bad in [
        "NaN",
        "-inf",
        "0x1p-1075",
        "0x1p+1024",
        "0x.p1",
        "0x1p2 ",
        "0x1p1x",
    ] {
        assert!(parse_hexfloat(bad).is_err(), "{bad}");
    }
    // Long mantissas straddling a half-ulp tie.
    assert_eq!(parse_hexfloat("0x1.00000000000008p0"), Ok(1.0));
    assert_eq!(parse_hexfloat("0x0p99999999999999999999999"), Ok(0.0));
    assert_eq!(
        parse_hexfloat("0x1.00000000000008001p0"),
        Ok(1.0_f64.next_up())
    );
}

#[test]
fn reader_distinguishes_exact_subnormals_from_decimal_underflow() {
    let exact = format!("{:.1074}", f64::from_bits(1));
    let wire = PROPERTY.replacen("6:0x0p+0,", &format!("{}:{exact},", exact.len()), 1);
    let decoded = PropertyAslRecord::decode(&wire).unwrap();
    assert_eq!(decoded.model.document.entries[1].magnitude.to_bits(), 1);
    let inexact = PROPERTY.replacen("6:0x0p+0,", "6:5e-324,", 1);
    assert!(PropertyAslRecord::decode(&inexact).is_err());
}

#[test]
fn native_property_fixture_is_byte_exact() {
    let mut record = PropertyAslRecord::decode(PROPERTY).unwrap();
    assert_eq!(record.model.document.entries.len(), 27);
    assert_eq!(
        record.model.calorics.as_ref().unwrap().component_intervals[0][0].anchors,
        [300., 1000., 50.]
    );
    assert_eq!(record.clone().encode().unwrap(), PROPERTY);
    record.solvent = Some("water".into());
    assert_eq!(record.solvent_index(CHARGE), Ok(Some(0)));
    assert_eq!(
        property_asl_record(record.clone(), CHARGE).unwrap(),
        PROPERTY.replace("6:solids,", "7:solvent,5:water,6:solids,")
    );
    for solvent in ["", "missing", "sodium-cation"] {
        record.solvent = Some(solvent.into());
        assert!(property_asl_record(record.clone(), CHARGE).is_err());
    }
    record.solvent = Some("water".into());
    record.model.document.component_ids.push("water".into());
    assert!(record.solvent_index(CHARGE).is_err());
}

#[test]
fn netstrings_enforce_framing_schema_and_bounds() {
    for (from, to) in [
        ("23:epcsaft", "023:epcsaft"),
        ("23:epcsaft", "+23:epcsaft"),
        ("23:epcsaft", "23epcsaft"),
        ("v5,", "v5"),
        ("v5,", "v4,"),
        ("1:0,13:component_ids", "1:2,13:component_ids"),
        ("component_ids,1:3,", "component_ids,2:65,"),
        ("5:water,", "1:é,"),
        ("5:water,", "5:wa\0er,"),
        ("1:3,9:0x1.2cp+8", "1:2,9:0x1.2cp+8"),
    ] {
        assert!(
            PropertyAslRecord::decode(&PROPERTY.replacen(from, to, 1)).is_err(),
            "{to}"
        );
    }
    for suffix in ["!", "0:,"] {
        assert!(PropertyAslRecord::decode(&format!("{PROPERTY}{suffix}")).is_err());
    }
    let mut r = PropertyAslRecord::default();
    r.model.document.component_ids = vec![String::new(); 64];
    r.model.document.component_ids[0] = "é,:".repeat(1024);
    let wire = r.clone().encode().unwrap();
    assert!(wire.contains("4096:é,:"));
    assert_eq!(PropertyAslRecord::decode(&wire).unwrap(), r);
    r.model.document.component_ids[0].push('a');
    assert!(r.clone().encode().is_err());
    assert!(PropertyAslRecord::decode(&wire.replacen("4096:", "4097:a", 1)).is_err());
    r.model.document.component_ids = vec![String::new(); 65];
    assert!(r.encode().is_err());
}

#[test]
fn parameter_list_has_its_own_limit_and_total_byte_cap() {
    let mut r = PropertyAslRecord::default();
    r.model.document.entries = vec![AslEntry::default(); 4096];
    let wire = r.clone().encode().unwrap();
    assert_eq!(
        PropertyAslRecord::decode(&wire)
            .unwrap()
            .model
            .document
            .entries
            .len(),
        4096
    );
    r.model.document.entries.push(AslEntry::default());
    assert!(r.clone().encode().is_err());
    r.model.document.entries = vec![
        AslEntry {
            identity: "a".repeat(4096),
            ..Default::default()
        };
        1024
    ];
    assert_eq!(r.encode().unwrap_err(), "ASL record exceeds 4 MiB");
    assert_eq!(
        PropertyAslRecord::decode(&"a".repeat(4 * 1024 * 1024 + 1)).unwrap_err(),
        "equilibrium record exceeds 4 MiB"
    );
}

#[test]
fn ionic_record_has_distinct_tag_and_fixed_pairs() {
    let model = PropertyAslRecord::decode(PROPERTY).unwrap().model;
    let charges = &[0, 1, -1];
    let mut r = IonicReferenceAslRecord {
        model,
        solvent_fractions: vec![1., 0., 0.],
        ions: [1, 2],
        stoichiometry: [1, 1],
    };
    let wire = ionic_reference_asl_record(r.clone(), charges, MASS).unwrap();
    assert!(wire.starts_with("30:epcsaft.asl.ionic_reference.v1,13:component_ids,"));
    assert!(wire.ends_with("17:solvent_fractions,1:3,6:0x1p+0,6:0x0p+0,6:0x0p+0,4:ions,1:2,1:1,1:2,13:stoichiometry,1:2,1:1,1:1,"));
    assert_eq!(IonicReferenceAslRecord::decode(&wire).unwrap(), r);
    assert!(IonicReferenceAslRecord::decode(PROPERTY).is_err());
    assert!(IonicReferenceAslRecord::decode(&wire.replace("4:ions,1:2,", "4:ions,1:1,")).is_err());
    assert!(IonicReferenceAslRecord::decode(&(wire + "0:,")).is_err());
    r.stoichiometry = [1, 2];
    assert!(r.validate(charges, MASS).is_err());
    r.stoichiometry = [1, 1];
    r.solvent_fractions = vec![0.8, 0.1, 0.1];
    assert!(r.validate(charges, MASS).unwrap_err().contains("ion-free"));
}

#[test]
fn solid_reference_and_thermal_blocks_preserve_native_order() {
    let mut r = PropertyAslRecord::default();
    r.model.document.dipole_chain_policy = Some("policy".into());
    r.model.document.association_volume_scale = Some("scale".into());
    r.model.calorics = Some(Thermochemistry {
        standard_pressure: 1e5,
        component_intervals: vec![vec![IdealInterval {
            form: "nasa9".into(),
            coefficients: vec![1.; 9],
            ..Default::default()
        }]],
        formation_references: vec![Some(FormationReference {
            enthalpy_basis: 2,
            entropy_basis: 1,
            reference_state: "gas".into(),
            reference_temperature: 298.15,
            enthalpy_offset: Some(-100.),
            entropy_offset: None,
        })],
    });
    r.solids.push(SolidRow {
        name: "salt".into(),
        stoichiometry: vec![1., 2.],
        coefficients: [1., 2., 3., 4., 5., 6.],
        reference_temperature: 300.,
        temperature_min: 250.,
        temperature_max: 350.,
        standard_state_id: "aq".into(),
        reference: Some(ReactionReference {
            reference_pressure_pa: Some(1e5),
            source_basis: 1,
        }),
        pressure_min_pa: None,
        pressure_max_pa: Some(1e6),
        molar_volume_m3_per_mol: 1e-5,
    });
    assert!(r.clone().encode().is_err());
    r.neutral_reference = Some(NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![1., 2.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![1, 0, 0],
    });
    let wire = r.clone().encode().unwrap();
    assert!(wire.contains("6:solids,1:1,16:source_reference,1:1,1:1,1:0,"));
    assert!(
        wire.contains("6:0x1p+2,9:0x1.2cp+8,9:0x1.f4p+7,9:0x1.5ep+8,8:0x1.4p+2,8:0x1.8p+2,2:aq,")
    );
    assert!(wire.contains("15:pressure_bounds,1:0,1:1,"));
    assert_eq!(PropertyAslRecord::decode(&wire).unwrap(), r);
    r.model.calorics.as_mut().unwrap().component_intervals[0][0]
        .coefficients
        .pop();
    assert!(r.encode().is_err());
}

#[test]
fn selectors_and_active_slots_use_independent_offsets() {
    let rows = property_asl_rows(3, 2);
    assert_eq!(rows[3], ("first_solid", 5));
    assert_eq!(rows[4], ("osmotic_pressure", 7));
    assert_eq!(rows[11], ("joule_thomson_coefficient", 14));
    assert_eq!(caloric_asl_rows()[0], ("molar_entropy", 0));
    let mut model = ModelRecord {
        active_parameters: vec![ActiveParameter {
            family: 0,
            indices: vec![0, 2],
        }],
        ..Default::default()
    };
    let mut values = vec![vec![1., 2., 1.]];
    model.rebind(&mut values, &[-0.0]).unwrap();
    assert_eq!(
        values[0].iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        [(-0.0f64).to_bits(), 2f64.to_bits(), (-0.0f64).to_bits()]
    );
    assert!(model.rebind(&mut values, &[]).is_err());
    model.active_parameters[0].indices.push(3);
    assert!(model.rebind(&mut values, &[5.]).is_err());
    assert_eq!(values[0][0].to_bits(), (-0.0f64).to_bits());
}

fn parameters() -> DomainParameters<'static> {
    DomainParameters {
        charge_number: CHARGE,
        molar_mass_kg_per_mol: MASS,
        local_field_permittivity: false,
        has_iapws_r897_orientation: false,
    }
}

fn bound(quantity: DomainQuantity, limit: DomainLimit, value: f64) -> DomainBound {
    DomainBound {
        packet: "packet".into(),
        domain_id: "fit".into(),
        solute: "salt".into(),
        unit: quantity.unit().into(),
        quantity,
        limit,
        solvent: 0,
        solutes: vec![1, 2],
        bound: value,
    }
}

#[test]
fn pressure_is_shifted_before_binary_rounding() {
    // Native to_chars(fixed) followed by parse_decimal_double, including a
    // shortest-decimal halfway case and an integer with shortened Display.
    for (value, unit, expected) in [
        (1., "bar", 1e5_f64),
        (1., "megapascal", 1e6),
        (0.1, "megapascal", 1e5),
        (0.29, "bar", 29000.),
        (0.000123, "megapascal", 123.),
        (
            1e15 + 0.25,
            "megapascal",
            f64::from_bits(0x444b1ae4d6e2ef52),
        ),
        (1e18 + 128.0, "bar", f64::from_bits(0x44b52d02c7e14af7)),
        (f64::from_bits(1), "bar", f64::from_bits(0x18b51)),
    ] {
        let mut b = bound(DomainQuantity::Pressure, DomainLimit::Minimum, value);
        b.unit = unit.into();
        let admitted = admit_domains(parameters(), vec![b]).unwrap();
        assert!(admitted.pressure);
        assert_eq!(admitted.values()[0].unit, "pascal");
        assert_eq!(
            admitted.values()[0].bound.to_bits(),
            expected.to_bits(),
            "{value} {unit}"
        );
    }
}

#[test]
fn admission_checks_units_indices_and_paired_si_limits() {
    use DomainLimit::*;
    use DomainQuantity::*;
    let mut lo = bound(Pressure, Minimum, 1.);
    lo.unit = "bar".into();
    let mut hi = bound(Pressure, Maximum, 99999.);
    assert!(admit_domains(parameters(), vec![lo.clone(), hi.clone()]).is_err());
    hi.domain_id = "another".into();
    assert!(admit_domains(parameters(), vec![lo.clone(), hi]).is_ok());
    lo.bound = f64::MAX;
    assert!(admit_domains(parameters(), vec![lo]).is_err());
    for v in [-1., f64::NAN, f64::INFINITY] {
        assert!(admit_domains(parameters(), vec![bound(Temperature, Minimum, v)]).is_err());
    }
    for q in [
        SoluteMolality,
        IonicStrength,
        IonMoleFraction,
        Temperature,
        Pressure,
    ] {
        let mut b = bound(q, Minimum, 0.);
        b.solutes.push(3);
        assert!(admit_domains(parameters(), vec![b.clone()]).is_err());
        b.solutes.clear();
        b.unit = "MPa".into();
        assert!(admit_domains(parameters(), vec![b]).is_err());
    }
    for q in [SoluteMolality, IonicStrength] {
        let mut b = bound(q, Minimum, 0.);
        b.solvent = 3;
        assert!(admit_domains(parameters(), vec![b.clone()]).is_err());
        b.solvent = 0;
        b.solutes.clear();
        assert!(admit_domains(parameters(), vec![b]).is_err());
    }
}

#[test]
fn violations_follow_the_requested_phase_and_keep_all_five_axes() {
    use DomainLimit::*;
    use DomainQuantity::*;
    let bounds = admit_domains(
        parameters(),
        vec![
            bound(SoluteMolality, Maximum, 5.),
            bound(IonicStrength, Maximum, 10.),
            bound(IonMoleFraction, Maximum, 0.25),
            bound(Temperature, Minimum, 250.),
            bound(Pressure, Maximum, 1e5),
        ],
    )
    .unwrap();
    let mut rows = vec![];
    let point = DomainPoint {
        composition: &[1., 0., 0., 0.625, 0.125, 0.25],
        temperature: Some(240.),
        pressure: Some(2e5),
        row: 7,
        phase: 1,
        validate_composition: false,
    };
    outside_domains(&mut rows, parameters(), Some(&bounds), point).unwrap();
    let expected = [
        ("solute_molality", "above", "mole / kilogram", 10., 5.),
        ("ionic_strength", "above", "mole / kilogram", 30., 10.),
        ("ion_mole_fraction", "above", "dimensionless", 0.375, 0.25),
        ("temperature", "below", "kelvin", 240., 250.),
        ("pressure", "above", "pascal", 2e5, 1e5),
    ];
    assert_eq!(rows.len(), expected.len());
    for (r, e) in rows.iter().zip(expected) {
        assert_eq!((r.quantity, r.sense, r.unit.as_str(), r.value, r.bound), e);
        assert_eq!((r.row, r.phase), (7, 1));
        assert_eq!(
            (r.packet.as_str(), r.domain_id.as_str(), r.solute.as_str()),
            ("packet", "fit", "salt")
        );
    }
    let pure = DomainPoint {
        composition: &[1., 0., 0.],
        temperature: Some(250.),
        pressure: Some(1e5),
        validate_composition: true,
        ..Default::default()
    };
    outside_domains(&mut rows, parameters(), Some(&bounds), pure).unwrap();
    assert_eq!(rows.len(), 5);
    let missing_solvent = DomainPoint {
        composition: &[0., 0.5, 0.5],
        validate_composition: true,
        ..Default::default()
    };
    outside_domains(&mut rows, parameters(), Some(&bounds), missing_solvent).unwrap();
    assert_eq!(rows.len(), 6);
    assert_eq!(rows[5].quantity, "ion_mole_fraction");
    for x in [
        &[1., 1., 0.][..],
        &[1., -1., 1.],
        &[f64::NAN, 0., 0.],
        &[1.],
    ] {
        assert!(
            outside_domains(
                &mut rows,
                parameters(),
                None,
                DomainPoint {
                    composition: x,
                    ..pure
                }
            )
            .is_err()
        );
    }
}

#[test]
fn iapws_bounds_are_conditional_and_strict() {
    for local in [false, true] {
        for orientation in [false, true] {
            let p = DomainParameters {
                local_field_permittivity: local,
                has_iapws_r897_orientation: orientation,
                ..parameters()
            };
            let bounds = admit_domains(p, vec![]).unwrap();
            if !local || !orientation {
                assert!(bounds.values().is_empty());
                continue;
            }
            let mut rows = vec![];
            for t in [238., 873., 237., 874.] {
                outside_domains(
                    &mut rows,
                    p,
                    Some(&bounds),
                    DomainPoint {
                        temperature: Some(t),
                        ..Default::default()
                    },
                )
                .unwrap();
            }
            assert_eq!(rows.len(), 2);
            assert_eq!(
                (rows[0].value, rows[0].bound, rows[0].sense),
                (237., 238., "below")
            );
            assert_eq!(
                (rows[1].value, rows[1].bound, rows[1].sense),
                (874., 873., "above")
            );
            assert_eq!(rows[0].packet, "IAPWS");
            assert_eq!(rows[0].domain_id, "R8-97 extrapolation");
        }
    }
}
