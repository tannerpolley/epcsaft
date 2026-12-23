use epcsaft_core::{
    Failure,
    parameters::{ASSOCIATION_ION_PAIR_EDGE, AssociationRuleKind},
    physical_constants::GAS_CONSTANT_J_PER_MOL_K as R,
};
use epcsaft_eos::ideal::{Correlation, Form, Interval};
use epcsaft_props::{ParameterFamily::*, surface::*, *};
use std::collections::BTreeSet;

const ONE: &str = "dimensionless";
const K: &str = "kelvin";
const A: &str = "angstrom";
fn add(d: &mut ParameterDocument, name: &str, ix: &[usize], magnitude: f64, unit: &str) {
    d.entries.push(ParameterEntry {
        field: name.into(),
        identity: format!("{name}/{ix:?}"),
        index: ix.to_vec(),
        magnitude,
        unit: unit.into(),
    });
}
fn base(z: &[i32]) -> ParameterDocument {
    let mut d = ParameterDocument {
        component_ids: (0..z.len()).map(|i| format!("species-{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        polar_choice: "none".into(),
        ..Default::default()
    };
    if z.iter().any(|&v| v != 0) {
        d.electrolyte_choice = "fully-dissociated-debye-huckel".into();
        d.ionic_dispersion_choice = "all-ion-pairs".into();
        d.permittivity_choice = "ion-specific-suppression".into();
    }
    for (i, &charge) in z.iter().enumerate() {
        add(
            &mut d,
            "charge_number",
            &[i],
            charge.into(),
            "elementary-charge",
        );
        add(&mut d, "segment_count", &[i], 1.25, ONE);
        add(&mut d, "sigma_constant", &[i], 3.4, A);
        add(&mut d, "dispersion_energy_over_k", &[i], 150., K);
        if charge == 0 {
            add(&mut d, "molar_mass", &[i], 18., "gram / mole");
        } else {
            add(&mut d, "packing_diameter", &[i], 2.6, A);
            add(&mut d, "debye_huckel_diameter", &[i], 2.7, A);
            add(&mut d, "ion_suppression_coefficient", &[i], 1.7, ONE);
        }
        for j in 0..i {
            add(&mut d, "k_ij", &[i, j], 0.04, ONE)
        }
    }
    d
}
fn sites(d: &mut ParameterDocument, components: &[i32]) {
    d.association_choice = "general-site".into();
    d.site_component = components.to_vec();
    d.site_multiplicity = vec![1; components.len()];
    d.site_ids = components
        .iter()
        .enumerate()
        .map(|(i, &c)| format!("{}/site-{i}", d.component_ids[c as usize]))
        .collect();
}
fn axis(family: ParameterFamily, indices: &[usize]) -> ActiveParameter {
    ActiveParameter {
        family,
        indices: indices.to_vec(),
    }
}
fn admitted(d: &ParameterDocument, active: Vec<ActiveParameter>) -> HelmholtzModel {
    HelmholtzModel::new(build_parameters(d).unwrap(), active).unwrap()
}
fn density_law() -> ParameterDocument {
    let mut d = base(&[0, 1, -1]);
    d.permittivity_choice = "solvent-density-temperature".into();
    d.entries
        .retain(|e| e.field != "ion_suppression_coefficient");
    add(&mut d, "dielectric_volume", &[0], 0.036, "liter / mole");
    add(&mut d, "dielectric_temperature", &[0], 500., K);
    d
}
fn bimsa() -> ParameterDocument {
    let mut d = base(&[0, 1, -1]);
    d.electrolyte_choice = "symmetric-bimsa".into();
    add(&mut d, "relative_permittivity", &[0], 78., ONE);
    for i in [1, 2] {
        add(&mut d, "msa_diameter", &[i], 3., A)
    }
    sites(&mut d, &[1, 2]);
    add(&mut d, "contact_distance", &[1, 0], 2.8, A);
    d
}
#[test]
fn temperature_dependent_geometry_is_admitted_even_for_absent_components() {
    let mut d = base(&[0, 0]);
    add(&mut d, "sigma_term_exponent", &[0, 1], -0.001, "1 / kelvin");
    add(&mut d, "sigma_term_amplitude", &[0, 1], -5., A);
    let model = admitted(&d, vec![]);
    let x = [1., 0.];
    model.virial_coefficients(500., &x, false, false).unwrap();
    assert!(matches!(
        model.virial_coefficients(300., &x, false, false),
        Err(Failure::Domain(_))
    ));
    assert!(matches!(
        density::density_bounds(model.parameters(), 300., 1e5, &x, &mut Default::default()),
        Err(Failure::Domain(_))
    ));
}

#[test]
fn all_family_coordinates_extract_rebind_and_reencode_in_native_order() {
    let mut seen = BTreeSet::new();
    let mut exercise = |d: &ParameterDocument, cases: &[(ParameterFamily, &[usize], f64)]| {
        let model = admitted(d, cases.iter().map(|&(f, i, _)| axis(f, i)).collect());
        let values = model.active_parameter_values();
        let mut updated = values.clone();
        for (i, &(family, _, expected)) in cases.iter().enumerate() {
            assert_eq!(values[i], expected, "{family:?}");
            seen.insert(family);
            updated[i] *= 0.5;
        }
        let fitted = model.with_active_values(&updated).unwrap();
        let encoded = fitted_document(d, fitted.parameters()).unwrap();
        let reread = build_parameters(&encoded).unwrap();
        for (i, &(family, indices, _)) in cases.iter().enumerate() {
            for &index in indices {
                assert_eq!(
                    family.values(&reread)[index].to_bits(),
                    updated[i].to_bits()
                )
            }
        }
        assert_eq!(model.active_parameter_values(), values);
    };
    let mut d = base(&[0, 0]);
    d.polar_choice = "dipole-quadrupole".into();
    d.dipole_chain_policy = Some("cap-mixed-at-two".into());
    for i in 0..2 {
        add(&mut d, "dipole_moment", &[i], 1.1, "debye");
        add(&mut d, "dipole_count", &[i], 1., ONE);
        add(&mut d, "quadrupole_moment", &[i], 2.2, "debye * angstrom");
        add(&mut d, "quadrupole_count", &[i], 1., ONE);
    }
    add(&mut d, "k_ij_qq", &[1, 0], 0.03, ONE);
    add(&mut d, "k_ij_mu_q", &[1, 0], 0.09, ONE);
    add(&mut d, "l_ij", &[1, 0], 0.01, ONE);
    add(&mut d, "k_ij_reciprocal_temperature_slope", &[0, 1], 2., K);
    add(&mut d, "k_ij_reference_temperature", &[0, 1], 298., K);
    add(&mut d, "sigma_term_exponent", &[0, 1], -0.001, "1 / kelvin");
    add(&mut d, "sigma_term_amplitude", &[0, 1], 0.12, A);
    sites(&mut d, &[0, 1]);
    for i in 0..2 {
        add(&mut d, "site_pathway", &[i], 1., ONE)
    }
    for i in 0..3 {
        add(&mut d, "pathway_weight", &[i], 0.25, ONE)
    }
    add(&mut d, "pathway_loading", &[0, 1], 0., ONE);
    add(&mut d, "association_energy_over_k", &[0, 1], 700., K);
    add(&mut d, "association_volume", &[1, 0], 0.05, ONE);
    exercise(
        &d,
        &[
            (SegmentCount, &[0], 1.25),
            (SigmaConstant, &[1], 3.4),
            (DispersionEnergyOverK, &[0], 150.),
            (Kij, &[1, 2], 0.04),
            (Lij, &[1, 2], 0.01),
            (AssociationEnergyOverK, &[1, 2], 700.),
            (AssociationVolume, &[1, 2], 0.05),
            (KijReciprocalTemperatureSlope, &[1, 2], 2.),
            (PathwayWeight, &[2], 0.25),
            (DipoleMoment, &[1], 1.1),
            (QuadrupoleMoment, &[1], 2.2),
            (SigmaTermAmplitude, &[0], 0.12),
            (KijQQ, &[1, 2], 0.03),
            (KijMuQ, &[1, 2], 0.09),
        ],
    );
    let mut salt = base(&[0, 1, 1, -1]);
    salt.electrolyte_choice = "born".into();
    for i in 0..4 {
        add(&mut salt, "solvation_factor", &[i], 1., ONE);
        if i != 0 {
            add(&mut salt, "born_diameter", &[i], 3.1, A)
        }
    }
    add(&mut salt, "born_c_dielectric", &[], 0.2, ONE);
    add(&mut salt, "born_c_shell", &[], 0.3, ONE);
    add(
        &mut salt,
        "ionic_region_relative_permittivity",
        &[],
        2.,
        ONE,
    );
    add(
        &mut salt,
        "permittivity_term_coefficient",
        &[0, 0, 0],
        78.,
        ONE,
    );
    add(
        &mut salt,
        "cation_pair_mixing",
        &[0, 2, 1, 3],
        0.42,
        "kilogram / mole",
    );
    add(
        &mut salt,
        "cation_triple_mixing",
        &[0, 1, 2, 3],
        0.43,
        "kilogram ** 2 / mole ** 2",
    );
    add(&mut salt, "temperature_law_coefficient", &[0, 0], 0.07, ONE);
    add(&mut salt, "l_ij_temperature_law", &[0, 2, 0], 300., K);
    exercise(
        &salt,
        &[
            (BornDiameter, &[1], 3.1),
            (DebyeHuckelDiameter, &[3], 2.7),
            (PackingDiameter, &[1], 2.6),
            (IonSuppressionCoefficient, &[2], 1.7),
            (BornCDielectric, &[0], 0.2),
            (IonicRegionRelativePermittivity, &[0], 2.),
            (CationPairMixing, &[0], 0.42),
            (CationTripleMixing, &[0], 0.43),
            (TemperatureLawCoefficient, &[0], 0.07),
            (PermittivityTermCoefficient, &[0], 78.),
        ],
    );
    exercise(
        &density_law(),
        &[
            (DielectricVolume, &[0], 0.036 * 0.001),
            (DielectricTemperature, &[0], 500.),
        ],
    );
    exercise(
        &bimsa(),
        &[(MsaDiameter, &[1, 2], 3.), (ContactDistance, &[1, 2], 2.8)],
    );
    let transport = transport_document();
    exercise(
        &transport,
        &[
            (Viscosity, &[2], 3.),
            (ThermalConductivity, &[3], 4.),
            (SelfDiffusion, &[1], 2.),
            (BinaryDiffusion, &[1], 2.),
            (BinaryCorrection, &[0], 1.),
            (Influence, &[0], 1.),
            (InfluenceCorrection, &[0], 1.),
        ],
    );
    assert_eq!(seen.into_iter().collect::<Vec<_>>(), ParameterFamily::ALL);
    assert_eq!(BornCDielectric as usize, 11);
    assert_eq!(KijMuQ as usize, 27);
}
fn transport_document() -> ParameterDocument {
    let mut transport = base(&[0, 0]);
    let fingerprint = transport.eos_fingerprint();
    for (form, indices, slots) in [
        ("transport.molecular_cubic", &[0][..], "A B C D"),
        ("transport.internal_switch", &[0], "A B C D"),
        ("transport.self_cubic", &[0], "a b c"),
        ("transport.binary_entropy", &[1, 0], "alpha2 alpha3"),
        ("transport.binary_entropy", &[0, 1], "xi"),
        ("influence.explicit_pairs", &[1], "c"),
        ("influence.explicit_pairs", &[0, 1], "beta"),
    ] {
        let rule = if form == "transport.internal_switch" {
            "R6.B2_122_common"
        } else {
            ""
        };
        for (i, slot) in slots.split_whitespace().enumerate() {
            let unit = if form.starts_with("influence.") && slot == "c" {
                "J*m**5/mol**2"
            } else {
                ONE
            };
            add(
                &mut transport,
                &format!("{form}.{slot}"),
                indices,
                (i + 1) as f64,
                unit,
            );
            transport.entries.last_mut().unwrap().identity =
                format!("fixture|slot|unknown|pc-saft|{rule}|,,,|{fingerprint}|{fingerprint}");
        }
    }
    transport
}

#[test]
fn direct_eos_mutation_invalidates_transport_binding() {
    let mut p = build_parameters(&transport_document()).unwrap();
    p.dispersion_energy_over_k[0] += 10.0;
    assert!(matches!(
        HelmholtzModel::with_options(p, vec![], None, Default::default()),
        Err(Failure::Declaration(msg, _)) if msg == "stale native EOS binding"
    ));
}

#[test]
fn unit_roles_choices_and_unconsumed_entries_are_refused() {
    for (unit, v) in [
        ("gram / mole", 18.),
        ("kg / mol", 0.018),
        ("kilogram / mole", 0.018),
    ] {
        let mut d = base(&[0]);
        let mass = d.entries.last_mut().unwrap();
        mass.unit = unit.into();
        mass.magnitude = v;
        assert_eq!(
            build_parameters(&d).unwrap().fixed.molar_mass_kg_per_mol,
            [v * if unit == "gram / mole" { 0.001 } else { 1. }]
        );
    }
    for (name, ix, value, unit) in [
        ("bogus", &[0][..], 1., ONE),
        ("charged_molecule_ion", &[0], 1., ONE),
        ("packing_diameter", &[2], 2., A),
        ("k_ij", &[0, 1], 0., ONE),
        ("born_diameter", &[0], 3., A),
        ("local_field_reduction", &[], 0., ONE),
    ] {
        let mut d = base(&[0, 0]);
        add(&mut d, name, ix, value, unit);
        assert!(build_parameters(&d).is_err(), "{name}");
    }
    let mut d = base(&[0]);
    d.entries[0].magnitude = 0.25;
    assert!(build_parameters(&d).is_err());
    let mut d = base(&[0]);
    d.entries[2].unit = "nm".into();
    assert!(matches!(
        build_parameters(&d),
        Err(Failure::Declaration(msg, _))
            if msg.contains("unit nm") && msg.contains("expected angstrom")
    ));
    let mut d = base(&[0]);
    d.polar_choice = "unknown".into();
    assert!(build_parameters(&d).is_err());
    let mut d = base(&[0]);
    sites(&mut d, &[0]);
    add(&mut d, "association_site_role", &[0], 2., ONE);
    assert!(build_parameters(&d).is_err());
}
#[test]
fn fitting_preserves_orientation_and_zero_sign_and_rejects_loss() {
    let d = base(&[0, 0]);
    let mut p = build_parameters(&d).unwrap();
    p.k_ij[1] = -0.;
    p.k_ij[2] = -0.;
    let result = fitted_document(&d, &p).unwrap();
    assert_eq!(result.entries.last().unwrap().index, [1, 0]);
    assert_eq!(
        result.entries.last().unwrap().magnitude.to_bits(),
        (-0f64).to_bits()
    );
    p.k_ij[2] = 0.;
    assert!(fitted_document(&d, &p).is_err());
    let mut p = build_parameters(&d).unwrap();
    p.l_ij[1] = 0.01;
    assert!(fitted_document(&d, &p).is_err());
    let d = density_law();
    let mut p = build_parameters(&d).unwrap();
    p.dielectric_volume_m3_per_mol[0] = 0.000017;
    assert!(fitted_document(&d, &p).is_err());
}
#[test]
fn symmetric_diameter_and_contact_share_only_declared_coordinates() {
    let d = bimsa();
    let p = build_parameters(&d).unwrap();
    assert_eq!(
        p.fixed.association_active,
        [0, ASSOCIATION_ION_PAIR_EDGE, ASSOCIATION_ION_PAIR_EDGE, 0]
    );
    for a in [
        axis(MsaDiameter, &[1]),
        axis(ContactDistance, &[0]),
        axis(AssociationVolume, &[1, 2]),
        axis(DebyeHuckelDiameter, &[1]),
        axis(BornDiameter, &[1]),
    ] {
        assert!(HelmholtzModel::new(p.clone(), vec![a]).is_err())
    }
    let model = HelmholtzModel::new(p, vec![axis(MsaDiameter, &[1, 2])]).unwrap();
    assert!(model.with_active_values(&[2.7]).is_err());
    assert!(model.validate_electroneutrality(&[0.8, 0.1, 0.1]).is_ok());
    assert!(model.validate_electroneutrality(&[0.7, 0.1, 0.2]).is_err());
    let mut bad = d;
    add(&mut bad, "association_volume", &[0, 1], 0.2, ONE);
    assert!(build_parameters(&bad).is_err());
}
#[test]
fn thermal_packet_scales_all_coefficients_and_preserves_basis() {
    let interval = Interval {
        lower: 200.,
        upper: 500.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 100000.,
            form: Form::DimensionlessNine([1., 2., 3., 4., 5., 6., 7., 8., 9.]),
        },
    };
    let mut record = ThermochemistryRecord {
        standard_pressure: 101325.,
        component_intervals: vec![vec![interval]],
        formation_references: vec![],
    };
    let prepared = prepare_thermochemistry(record.clone(), 2. * R).unwrap();
    let Form::DimensionlessNine(values) = prepared.component_intervals[0][0].correlation.form
    else {
        panic!()
    };
    assert_eq!(values, [2., 4., 6., 8., 10., 12., 14., 16., 18.]);
    assert_eq!(prepared.standard_pressure, 101325.);
    for gas in [0., -R, f64::INFINITY, f64::NAN] {
        assert!(prepare_thermochemistry(record.clone(), gas).is_err())
    }
    record.component_intervals[0][0].correlation.form = Form::DimensionlessSeven([1.; 7]);
    assert!(prepare_thermochemistry(record.clone(), R).is_err());
    record.component_intervals[0].clear();
    assert!(prepare_thermochemistry(record, R).is_err());
}

#[test]
fn association_rules_and_laws_own_their_edges() {
    let mut d = base(&[0, 0]);
    sites(&mut d, &[0, 0, 1, 1]);
    for i in 0..4 {
        add(
            &mut d,
            "association_site_role",
            &[i],
            if i % 2 == 0 { 1. } else { -1. },
            ONE,
        )
    }
    for pair in [[0, 1], [2, 3]] {
        add(&mut d, "association_energy_over_k", &pair, 1000., K);
        add(&mut d, "association_volume", &pair, 0.02, ONE);
    }
    add(
        &mut d,
        "association_combining_rule",
        &[0, 3, 1, 0, 2, 3],
        0.,
        "",
    );
    d.entries.last_mut().unwrap().identity = "arithmetic-energy-geometric-volume".into();
    add(
        &mut d,
        "association_energy_correction",
        &[0, 0, 3],
        0.1,
        ONE,
    );
    let p = build_parameters(&d).unwrap();
    let rule = p.fixed.association_thermal_rule[0];
    assert_eq!(rule.kind, AssociationRuleKind::ArithmeticGeometric);
    assert_eq!(
        (rule.first_self, rule.second_self, rule.energy_correction),
        (1, 11, 0)
    );
    assert_eq!(p.fixed.site_ids, d.site_ids);
    assert!(axis(AssociationEnergyOverK, &[3, 12]).validate(&p).is_err());
    let model = HelmholtzModel::new(p, vec![axis(TemperatureLawCoefficient, &[0])]).unwrap();
    let e = model
        .evaluate(320., 0.001, &[0.5, 0.5], DerivativeOrder::Gradient)
        .unwrap();
    assert_eq!(e.site_fractions.len(), 4);
    assert!(e.gradient[4] != 0.);
    d.association_volume_scale = Some("diameter-cubed".into());
    let p = build_parameters(&d).unwrap();
    assert!(axis(Lij, &[1, 2]).validate(&p).is_err());
    add(&mut d, "l_ij", &[0, 1], 0.1, ONE);
    assert!(build_parameters(&d).is_err());
}
#[test]
fn law_targets_bind_before_terms_and_refuse_unconsumed_constants() {
    let mut d = base(&[0, 0]);
    d.entries.retain(|e| e.field != "k_ij");
    sites(&mut d, &[0, 1]);
    for (law, (name, unit)) in [
        ("k_ij", ONE),
        ("l_ij", ONE),
        ("association_energy_over_k", K),
        ("association_volume", ONE),
    ]
    .into_iter()
    .enumerate()
    {
        add(&mut d, "temperature_law_coefficient", &[law, 0], 0.01, unit);
        add(
            &mut d,
            &format!("{name}_temperature_law"),
            &[law, 1, 0],
            300.,
            K,
        );
    }
    let p = build_parameters(&d).unwrap();
    assert_eq!(
        p.fixed.temperature_law_slot,
        [[1, 1, 0], [2, 1, 1], [3, 1, 2], [4, 1, 3]]
    );
    for family in [Kij, Lij, AssociationEnergyOverK, AssociationVolume] {
        assert!(axis(family, &[1, 2]).validate(&p).is_err())
    }
    add(&mut d, "k_ij", &[0, 1], 0., ONE);
    assert!(build_parameters(&d).is_err());
}
#[test]
fn grouped_projection_and_charge_graph_capacity_are_fixed() {
    let mut d = base(&[0]);
    d.entries
        .retain(|e| matches!(e.field.as_str(), "molar_mass" | "charge_number"));
    for i in 0..2 {
        add(&mut d, "group_m", &[i, 0], 1., ONE);
        add(&mut d, "group_occurrences", &[i, 0], 1., ONE);
        add(&mut d, "group_epsilon", &[i, 0], 100. + 100. * i as f64, K);
        add(&mut d, "group_sigma", &[i, 0], 3., A);
        add(&mut d, "group_dipole", &[i, 0], 0., "debye");
    }
    add(&mut d, "group_bond_count", &[], 1., ONE);
    add(&mut d, "group_bond", &[0, 1], 1., ONE);
    add(&mut d, "charge_graph_energy", &[], 1., ONE);
    add(&mut d, "charge_graph_polarization", &[], 0., ONE);
    add(&mut d, "charge_graph_self_energy", &[], 0., ONE);
    add(&mut d, "charge_graph_denominator", &[0, 0], 2., ONE);
    add(&mut d, "charge_graph_numerator", &[0, 0, 0], 1., ONE);
    add(&mut d, "charge_graph_numerator", &[0, 1, 1], -1., ONE);
    add(&mut d, "charge_graph_length", &[0, 0, 1], 2., A);
    add(&mut d, "charge_graph_bond", &[0, 0, 0, 1], 1., ONE);
    let model = admitted(&d, vec![]);
    let p = model.parameters();
    assert_eq!(p.dispersion_energy_over_k, [150.]);
    assert_eq!(p.segment_count, [2.]);
    assert_eq!(p.sigma_constant, [3.]);
    for family in [SegmentCount, SigmaConstant, DispersionEnergyOverK] {
        assert!(axis(family, &[0]).validate(p).is_err())
    }
    d.entries.last_mut().unwrap().magnitude = 1.1;
    assert!(build_parameters(&d).is_err());
    d.entries.last_mut().unwrap().magnitude = 1.;
    d.entries
        .iter_mut()
        .find(|e| e.field == "charge_graph_numerator")
        .unwrap()
        .magnitude = 2.;
    assert!(build_parameters(&d).is_err());
}
#[test]
fn lexical_local_order_and_odd_pair_orientation() {
    let mut d = base(&[0, 0]);
    d.component_ids = vec!["z".into(), "a".into()];
    d.permittivity_choice = "local-field-density".into();
    add(&mut d, "local_field_reduction", &[], 1., ONE);
    for i in 0..2 {
        add(&mut d, "local_field_orientation_law", &[i], 0., ONE);
        add(
            &mut d,
            "local_field_polarizability",
            &[i],
            0.,
            "coulomb ** 2 * meter ** 2 / joule",
        );
        add(
            &mut d,
            "local_field_reducing_volume",
            &[i],
            0.04,
            "liter / mole",
        );
    }
    add(&mut d, "local_field_cross_even", &[1, 0], 0.1, ONE);
    add(&mut d, "local_field_cross_odd", &[1, 0], 0.3, ONE);
    let m = admitted(&d, vec![]);
    let f = &m.parameters().fixed;
    assert_eq!(f.local_field_order, [1, 0]);
    assert_eq!(f.local_field_cross_odd, [0., -0.3, 0.3, 0.]);
    assert!(
        axis(BornCDielectric, &[0])
            .validate(m.parameters())
            .is_err()
    );
    d.entries.pop();
    assert!(build_parameters(&d).is_err());
}
#[test]
fn ion_free_phase_excludes_singular_columns_before_differentiation() {
    let mut d = base(&[0, 1, -1]);
    add(&mut d, "relative_permittivity", &[0], 78., ONE);
    let m = admitted(&d, vec![]);
    let amounts = [1., 0., 0.];
    let mut phase = m
        .evaluate(310., 0.001, &amounts, DerivativeOrder::PhaseGradient)
        .unwrap();
    m.complete_phase_hessian(&mut phase).unwrap();
    assert_eq!(&phase.gradient[3..], &[0., 0.]);
    assert_eq!(&phase.hessian[15..], &[0.; 10]);
    assert!(phase.volume_second_derivative != 0.);
    assert!(
        matches!(m.evaluate(310.,0.001,&amounts,DerivativeOrder::Gradient),Err(Failure::Unavailable{ref cause,..}) if cause=="IonicInsertion")
    );
}

#[test]
fn mixing_slots_follow_species_names_and_counterion_order() {
    let mut d = base(&[0, 1, 1, -1, -1]);
    d.component_ids.swap(3, 4);
    for (field, value, unit) in [
        ("ion_mixing_kernel", 2., ONE),
        ("ion_mixing_contact", 0., ONE),
        ("ion_mixing_electrostatic", 0., ONE),
        (
            "ion_mixing_reference_density",
            1000.,
            "kilogram / meter ** 3",
        ),
        ("ion_pair_mixing", 0.4, "kilogram / mole"),
    ] {
        add(&mut d, field, &[0, 2, 1], value, unit)
    }
    for i in [3, 4] {
        add(
            &mut d,
            "ion_triple_mixing",
            &[0, 1, 2, i],
            i as f64,
            "kilogram ** 2 / mole ** 2",
        )
    }
    let m = admitted(&d, vec![axis(CationTripleMixing, &[0])]);
    let row = &m.parameters().fixed.cation_mixing[0];
    assert_eq!(row.participants, [0, 1, 2, -1]);
    assert_eq!(row.counter_ions, [4, 3]);
    assert_eq!(m.active_parameter_values(), [4.]);
    let output = fitted_document(&d, m.with_active_values(&[8.]).unwrap().parameters()).unwrap();
    assert_eq!(output.entries.last().unwrap().magnitude, 8.);
    add(
        &mut d,
        "ion_mixing_reference_packing",
        &[0, 1, 2],
        0.15,
        ONE,
    );
    assert!(build_parameters(&d).is_err());
}

#[test]
fn ideal_model_keeps_basis_and_advisory_bounds_across_rebinding() {
    let mut d = base(&[0]);
    d.base_choice = "ideal-gas".into();
    d.entries.retain(|e| e.field == "molar_mass");
    let p = build_parameters(&d).unwrap();
    let bounds = admit_domains(
        DomainParameters {
            charge_number: &p.fixed.charge_number,
            molar_mass_kg_per_mol: &p.fixed.molar_mass_kg_per_mol,
            local_field_permittivity: false,
            has_iapws_r897_orientation: false,
        },
        vec![],
    )
    .unwrap();
    let thermal = ThermochemistryRecord {
        standard_pressure: 100000.,
        component_intervals: vec![vec![]],
        formation_references: vec![],
    };
    let model = d
        .model(
            vec![],
            Some(thermal),
            Default::default(),
            Some(bounds.clone()),
        )
        .unwrap()
        .with_active_values(&[])
        .unwrap();
    assert_eq!(model.domains(), Some(&bounds));
    assert_eq!(model.thermochemistry().unwrap().standard_pressure, 100000.);
    let e = model
        .evaluate(300., 0.01, &[1.], DerivativeOrder::Hessian)
        .unwrap();
    assert_eq!(e.value, 0.);
    assert_eq!(e.hessian, [0.; 9]);
    assert!(model.pure_isothermal(300., 0.01, 1.).is_err());
    add(&mut d, "sigma_constant", &[0], 2., A);
    assert!(build_parameters(&d).is_err());
}

#[test]
fn refusal_names_the_first_invalid_source_even_with_another_nonfinite_entry() {
    let mut d = bimsa();
    let first = d
        .entries
        .iter_mut()
        .find(|e| e.field == "msa_diameter")
        .unwrap();
    first.identity = "ion-size/first".into();
    first.magnitude = -1.;
    d.entries.last_mut().unwrap().magnitude = f64::NAN;
    assert!(matches!(
        build_parameters(&d),
        Err(Failure::Declaration(message, None)) if message == "invalid ion-size/first"
    ));
}

#[test]
fn missing_pair_names_are_canonical_in_both_component_orders() {
    let mut d = base(&[0, 0]);
    d.entries.retain(|e| e.field != "k_ij");
    for _ in 0..2 {
        assert!(matches!(
            build_parameters(&d),
            Err(Failure::Declaration(message, None)) if message == "missing pair/species-0/species-1/k_ij"
        ));
        d.component_ids.reverse();
    }
}
