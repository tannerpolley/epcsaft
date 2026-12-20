use epcsaft_props::{
    HelmholtzModel,
    actions::{PressureActionDirection, PropertyActionStatus},
    density::DensityBranch::*,
    reference::*,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
use std::sync::Arc;

const T: f64 = 280.;
const P: f64 = 5e6;
const PURE: [f64; 4] = [1., 0., 0., 0.];
const SALT: Formula = Formula {
    ions: [1, 2],
    stoichiometry: [1, 1],
};
fn mixture() -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: ["solvent", "cation", "anion", "probe"]
            .map(String::from)
            .to_vec(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "fully-dissociated-debye-huckel".into(),
        ionic_dispersion_choice: "all-ion-pairs".into(),
        permittivity_choice: "ion-specific-suppression".into(),
        ..Default::default()
    };
    for (i, q) in [0, 1, -1, 0].into_iter().enumerate() {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                index: vec![i],
                field: field.into(),
                identity: format!("{field}{i}"),
                magnitude,
                unit: unit.into(),
            })
        };
        add("charge_number", q as f64, "elementary-charge");
        add("segment_count", 1.5, "dimensionless");
        add("sigma_constant", 3.1, "angstrom");
        add(
            "dispersion_energy_over_k",
            if i == 3 { 320. } else { 340. },
            "kelvin",
        );
        if q == 0 {
            add("molar_mass", 18., "gram / mole");
            add("relative_permittivity", 78., "dimensionless")
        } else {
            add("packing_diameter", 2.6, "angstrom");
            add("debye_huckel_diameter", 2.7, "angstrom");
            add("ion_suppression_coefficient", 1.7, "dimensionless")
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
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
fn near(a: f64, b: f64, rel: f64) {
    assert!((a - b).abs() <= rel * a.abs().max(b.abs()), "{a} vs {b}")
}
#[test]
fn charged_liquid_state_and_pressure_actions_share_density() {
    let m = mixture();
    let x = &[0.98, 0.01, 0.01, 0.];
    let state = m
        .state_at_pressure(
            T,
            P,
            x,
            Liquid,
            None,
            false,
            false,
            epcsaft_props::PartialHeatCapacities::Omit,
        )
        .unwrap();
    let center = m.pressure_center(T, P, x, Liquid, None).unwrap();
    assert_eq!(
        state.molar_density.to_bits(),
        center.molar_density.to_bits()
    );
}

#[test]
fn solvent_activity_retains_pressure_state_and_active_columns() {
    use epcsaft_props::{ActiveParameter, ParameterFamily::Kij, PartialHeatCapacities::Omit};
    for active in [
        vec![],
        vec![ActiveParameter {
            family: Kij,
            indices: vec![1, 4],
        }],
    ] {
        let model = HelmholtzModel::new(mixture().parameters().clone(), active).unwrap();
        let reference = model.solvent_reference(T, P, &PURE).unwrap();
        for x in [PURE, [0.98, 0.01, 0.01, 0.]] {
            let expected = model
                .state_at_pressure(T, P, &x, Liquid, None, false, false, Omit)
                .unwrap();
            let result = model.solvent_activity(T, P, &x, &reference).unwrap();
            let s = &result.state;
            assert!(s.closed_at(&model, T, P, &x));
            assert_eq!(
                s.density_pressure_closure
                    .as_ref()
                    .unwrap()
                    .signed_residual_pa,
                expected
                    .density_pressure_closure
                    .as_ref()
                    .unwrap()
                    .signed_residual_pa
            );
            // Unavailable conditioning observations contain NaN sentinels.
            let actual = s.density_convergence.as_ref().unwrap();
            let direct = expected.density_convergence.as_ref().unwrap();
            assert_eq!(actual.stop, direct.stop);
            assert_eq!(actual.residual, direct.residual);
            assert_eq!(actual.iterations, direct.iterations);
            assert_eq!(actual.evaluations, direct.evaluations);
            assert_eq!(s.density_branch, expected.density_branch);
            assert_eq!(
                s.component_property_status,
                expected.component_property_status
            );
            assert_eq!(
                s.log_fugacity_coefficient,
                expected.log_fugacity_coefficient
            );
            assert_eq!(
                s.log_fugacity_parameter_derivative.len(),
                x.len() * model.active_parameters().len()
            );
            assert_eq!(
                s.log_fugacity_parameter_derivative,
                expected.log_fugacity_parameter_derivative
            );
            assert_eq!(
                s.density_parameter_derivative,
                expected.density_parameter_derivative
            );
            assert_eq!(
                s.permittivity_parameter_derivative,
                expected.permittivity_parameter_derivative
            );
            if x == PURE {
                let other = model.solvent_activity(T, P, &x, &reference).unwrap();
                assert!(Arc::ptr_eq(s, &other.state));
                assert_eq!(result.solvent_activity, 1.);
            }
        }
    }
}

#[test]
fn branches_and_mixing() {
    let m = mixture();
    assert_eq!(
        m.pure_reference(T, P, 1, Liquid).unwrap().status,
        MixingStatus::ChargedSpecies
    );
    let pure = m.pure_reference(T, P, 0, Liquid).unwrap();
    let vapor = m.pure_reference(T, 1e5, 0, Vapor).unwrap();
    assert_eq!(
        vapor.status,
        MixingStatus::UnstableReference,
        "{:?}",
        vapor.log_phi_gap
    );
    assert_eq!(pure.status, MixingStatus::Available, "{pure:?}");
    let x = [0.8, 0., 0., 0.2];
    let a = m.mixing_properties(T, P, &x, Liquid, &[Liquid; 4]).unwrap();
    near(
        a.mixing_gibbs.unwrap(),
        a.mixing_enthalpy.unwrap() - T * a.mixing_entropy.unwrap(),
        1e-12,
    );
    let g = |t| {
        m.mixing_properties(t, P, &x, Liquid, &[Liquid; 4])
            .unwrap()
            .excess_gibbs
            .unwrap()
    };
    near(
        a.excess_entropy.unwrap(),
        (g(T - 0.02) - g(T + 0.02)) / 0.04,
        1e-5,
    );
    assert_eq!(a.pure[1].status, MixingStatus::Absent)
}
#[test]
fn neutral_reaction_columns_and_cache() {
    let m = mixture();
    let d = NeutralReferenceDeclaration {
        solvent_index: 0,
        solute_molality_ratios: vec![0., 1., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    };
    let row = ReactionReference {
        stoichiometry: vec![0., 1., 1., -1.],
        reference_pressure_pa: None,
        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
    };
    let get = |t, k| {
        m.reaction_references(t, P, &d, std::slice::from_ref(&row), k)
            .unwrap()
    };
    let all = get(T, 4);
    assert!(Arc::ptr_eq(&all, &get(T, 2)));
    assert_eq!(all[0].derivatives.len(), 15);
    for c in &all[0].derivatives {
        assert_eq!(c.status, PropertyActionStatus::Available, "{c:?}")
    }
    let nth = |t, k| try_value(&get(t, k), k);
    fn try_value(r: &[ReactionDiagnostic], k: usize) -> f64 {
        r[0].derivatives
            .iter()
            .find(|d| d.temperature_order == k && d.pressure_order == 0)
            .unwrap()
            .value
            .unwrap()
    }
    near(
        nth(T, 4),
        (nth(T + 0.02, 3) - nth(T - 0.02, 3)) / 0.04,
        1e-6,
    );
    let mut mixed = d.clone();
    mixed.species_reference = vec![SpeciesReference::InfiniteDilution; 4];
    mixed.species_reference[3] = SpeciesReference::PureLiquid;
    assert!(
        m.reaction_references(T, P, &mixed, std::slice::from_ref(&row), 1)
            .is_err()
    );
    let mut raw = row.clone();
    raw.source_basis = ReferenceSourceBasis::RawMoleFractionInfiniteDilution;
    let mixed = m.reaction_references(T, P, &mixed, &[raw], 1).unwrap();
    let refs = &mixed[0].species;
    near(
        mixed[0].derivatives[0].value.unwrap(),
        refs[1].unwrap() + refs[2].unwrap() - refs[3].unwrap(),
        1e-12,
    );
    let pure = m.solvent_reference(T, P, &PURE).unwrap();
    let series = m
        .reference_taylor(
            &pure.solvent_state,
            &row.stoichiometry,
            &PressureActionDirection {
                temperature: 1.,
                ..Default::default()
            },
            4,
        )
        .unwrap();
    near(series.contraction[4].unwrap() * 24., nth(T, 4), 1e-12);
    let mut fixed = row.clone();
    fixed.reference_pressure_pa = Some(P);
    let r = m
        .reaction_references(T, P, &d, std::slice::from_ref(&fixed), 3)
        .unwrap();
    assert!(
        r[0].derivatives
            .iter()
            .filter(|c| c.pressure_order > 0)
            .all(|c| c.value == Some(0.))
    );
    fixed.stoichiometry[1] = 1. + f64::EPSILON;
    assert!(m.reaction_references(T, P, &d, &[fixed], 1).is_err())
}
#[test]
fn dissociated_scales_reference_and_probe_endpoints() {
    let m = mixture();
    let r = m.infinite_dilution_reference(T, P, &PURE, SALT).unwrap();
    let get = |v| m.electrolyte_activity(T, P, &PURE, v, &r).unwrap();
    let a = get(0.2);
    let y = &a.state.composition;
    near(
        a.mean_ionic_molality_scale,
        a.mean_ionic_mole_fraction_scale / (1. + 0.018 * 0.4),
        1e-13,
    );
    near(
        a.mean_ionic_molarity_scale,
        a.mean_ionic_mole_fraction_scale * r.solvent_state.density() / a.state.density(),
        1e-13,
    );
    near(a.ionic_strength_mol_per_kg, 0.2, 1e-14);
    assert!(
        m.infinite_dilution_reference(T, P, y, SALT)
            .unwrap_err()
            .to_string()
            .contains("IonicReferenceBackground")
    );
    let ph = m.aqueous_ph(T, P, y, &r, 1, 0, 1., "eos").unwrap();
    near(
        ph.ph.unwrap(),
        -(0.2 * a.single_ion[0] * y[0]).log10(),
        1e-13,
    );
    let d = m
        .electrolyte_input_action(
            &r,
            &a,
            0.2,
            ElectrolyteInputDirection {
                molality: 1.,
                ..Default::default()
            },
        )
        .unwrap();
    let plus = get(0.20001);
    let minus = get(0.19999);
    near(
        d.mean_ionic,
        (plus.mean_ionic_molality_scale - minus.mean_ionic_molality_scale) / 0.00002,
        1e-6,
    );
    near(
        d.osmotic.unwrap(),
        (plus.solvent.unwrap().osmotic_coefficient.unwrap()
            - minus.solvent.unwrap().osmotic_coefficient.unwrap())
            / 0.00002,
        1e-5,
    );
    let h = m.henry_constants(T, P, &PURE, &[3]).unwrap();
    near(
        h[0].henry_constant_px.unwrap(),
        P * r.solvent_state.log_phi[3].unwrap().exp(),
        1e-12,
    );
    let k = &m.sechenov(T, P, &PURE, &[3], SALT, 0.2).unwrap()[0];
    assert_eq!(k.status, SechenovStatus::Available);
    near(
        k.candidate.unwrap(),
        (k.brine_log_henry_pm.unwrap() - k.salt_free_log_henry_pm.unwrap())
            / 0.2
            / std::f64::consts::LN_10,
        1e-10,
    );
    assert_eq!(
        m.sechenov(T, P, &PURE, &[3], SALT, 1e-13).unwrap()[0].status,
        SechenovStatus::Unresolved
    );
    let app = m
        .apparent_formula_properties(T, P, &PURE, SALT, 0.001, Some(0.0005))
        .unwrap();
    assert!(app.volume.value.is_some() && app.relative_enthalpy.value.is_some());
    assert_eq!(
        app.enthalpy.status,
        PropertyActionStatus::MissingThermochemistry
    )
}
#[test]
fn liquid_osmotic_closure_and_derivatives() {
    let m = mixture();
    let x = |v| [1. - v, 0., 0., v];
    let close = |v, mode| m.osmotic_pressure(T, P, &x(v), 0, mode).unwrap();
    let cv = close(0.01, OsmoticRequest::ConstantVolume);
    assert_eq!(
        cv.status,
        OsmoticPressureStatus::ConstantVolumeOnly,
        "{cv:?}"
    );
    let a = close(0.01, OsmoticRequest::Exact);
    assert_eq!(a.status, OsmoticPressureStatus::Available, "{a:?}");
    let state = m
        .state_at_pressure(
            T,
            P,
            &x(0.01),
            Liquid,
            None,
            false,
            true,
            epcsaft_props::PartialHeatCapacities::Omit,
        )
        .unwrap();
    let reference = a.solution.as_ref().unwrap();
    assert_eq!(
        reference.root.pressure_density_derivative,
        state.pressure_density_derivative
    );
    assert_eq!(
        reference.root.pressure_closure.achieved_pressure_pa,
        state.pressure
    );
    assert_eq!(reference.root.pressure_residual, state.pressure - P);
    let b = a.candidate().unwrap();
    assert!(
        b.residual_j_per_mol.abs() <= a.chemical_tolerance_j_per_mol
            && b.projected_error_pa <= b.pressure_tolerance_pa
    );
    let d = PressureActionDirection {
        composition: vec![-1., 0., 0., 1.],
        ..Default::default()
    };
    let derivative = |a: &OsmoticPressure, h| {
        m.osmotic_derivatives(a, std::slice::from_ref(&d), h)
            .unwrap()
    };
    let actions = derivative(&a, true);
    let plus = close(0.01001, OsmoticRequest::Exact);
    let minus = close(0.00999, OsmoticRequest::Exact);
    near(
        actions.first[0][0].unwrap(),
        (plus.value().unwrap() - minus.value().unwrap()) / 0.00002,
        1e-6,
    );
    let high = derivative(&plus, false);
    let low = derivative(&minus, false);
    for i in 0..3 {
        near(
            actions.second[0][0][i].unwrap(),
            (high.first[0][i].unwrap() - low.first[0][i].unwrap()) / 0.00002,
            1e-6,
        )
    }
    let limit = m
        .osmotic_pressure(T, 1., &x(0.01), 0, OsmoticRequest::Exact)
        .unwrap();
    assert_eq!(
        limit.status,
        OsmoticPressureStatus::PressureLimit,
        "{}",
        limit.cause
    );
    let refused = close(0.5, OsmoticRequest::Exact);
    assert_eq!(
        refused.status,
        OsmoticPressureStatus::NoCrossing,
        "{}",
        refused.cause
    );
    assert!(refused.value().is_none() && refused.osmotic_pressure_constant_volume.is_some())
}

#[test]
fn pair_edges_leave_the_formula_and_screening_basis_dissociated() {
    use epcsaft_core::parameters::ASSOCIATION_ION_PAIR_EDGE;
    let original = mixture();
    let mut p = original.parameters().clone();
    let f = Arc::make_mut(&mut p.fixed);
    f.site_component = vec![1, 2];
    f.site_multiplicity = vec![1, 1];
    f.association_active = vec![0, ASSOCIATION_ION_PAIR_EDGE, ASSOCIATION_ION_PAIR_EDGE, 0];
    p.association_energy_over_k = vec![0.; 4];
    p.association_volume = vec![0.; 4];
    p.contact_distance_angstrom = vec![0., 3., 3., 0.];
    let paired = HelmholtzModel::new(p, vec![]).unwrap();
    let get = |m: &HelmholtzModel| {
        let r = m.infinite_dilution_reference(T, P, &PURE, SALT).unwrap();
        m.electrolyte_activity(T, P, &PURE, 0.2, &r).unwrap()
    };
    let a = get(&original);
    let b = get(&paired);
    assert_eq!(a.state.composition, b.state.composition);
    assert_eq!(a.ionic_strength_mol_per_kg, b.ionic_strength_mol_per_kg);
    assert_ne!(a.mean_ionic_molality_scale, b.mean_ionic_molality_scale)
}

#[test]
fn fourth_reference_column_is_absent_at_the_liquid_join() {
    use epcsaft_core::parameters::{ElectrostaticMixing, IonMixing, IonMixingKernel};
    let original = mixture();
    let pure = original.solvent_reference(T, P, &PURE).unwrap();
    let mut p = original.parameters().clone();
    let f = Arc::make_mut(&mut p.fixed);
    f.charge_number[2] = 1;
    let v = 1. / pure.solvent_state.density();
    f.cation_mixing.push(IonMixing {
        participants: [0, 1, 2, -1],
        kernel: IonMixingKernel::L,
        form: ElectrostaticMixing::None,
        reference_density_kg_per_m3: (1. / v) * f.molar_mass_kg_per_mol[0],
        ..Default::default()
    });
    p.cation_pair_mixing = vec![0.4];
    let m = HelmholtzModel::new(p, vec![]).unwrap();
    let base = m.solvent_reference(T, P, &PURE).unwrap();
    let series = m
        .reference_taylor(
            &base.solvent_state,
            &[0., 0., 0., 1.],
            &PressureActionDirection {
                temperature: 1.,
                ..Default::default()
            },
            4,
        )
        .unwrap();
    assert!(series.contraction[..4].iter().all(Option::is_some));
    assert_eq!(
        series.status[4],
        PropertyActionStatus::EnergyOrderUnavailable
    );
    assert!(series.contraction[4].is_none())
}

#[test]
fn mixed_batch_reuses_fixed_pressure_and_admitted_centers() {
    use epcsaft_props::workspace::{pop_trace, push_trace, with_trace_span};
    let m = mixture();
    let d = NeutralReferenceDeclaration {
        solvent_index: 0,
        solute_molality_ratios: vec![0., 1., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    };
    let fixed = ReactionReference {
        stoichiometry: vec![0., 1., 1., -1.],
        reference_pressure_pa: Some(P),
        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
    };
    let mut moving = fixed.clone();
    moving.reference_pressure_pa = None;
    let trace = Arc::new(std::sync::Mutex::new(epcsaft_core::trace::Trace::default()));
    push_trace(Arc::downgrade(&trace));
    let first = with_trace_span("batch", || {
        m.reaction_references(T, P, &d, &[moving.clone(), fixed.clone()], 1)
    })
    .unwrap();
    let second = with_trace_span("batch", || {
        m.reaction_references(T, 1.01 * P, &d, &[moving.clone(), fixed.clone()], 1)
    })
    .unwrap();
    pop_trace(&trace);
    assert_ne!(
        first[0].derivatives[0].value,
        second[0].derivatives[0].value
    );
    assert_eq!(
        first[1].derivatives[0].value,
        second[1].derivatives[0].value
    );
    let trace = trace.lock().unwrap();
    assert_eq!(
        trace
            .events
            .iter()
            .filter(|e| e.name == "reference_cache_miss")
            .count(),
        2
    );
    let count = |name: &str| trace.spans.iter().filter(|s| s.name == name).count();
    assert_eq!(count("solve_density"), 2);
    assert_eq!(count("reference_column"), 8);
}

#[test]
fn sparse_parameter_columns_match_directional_insertions() {
    use epcsaft_props::{ActiveParameter, ParameterFamily::Kij, actions::ParameterActionDirection};
    let parameters = vec![
        ActiveParameter {
            family: Kij,
            indices: vec![1, 4],
        },
        ActiveParameter {
            family: Kij,
            indices: vec![6, 9],
        },
    ];
    let m = HelmholtzModel::new(mixture().parameters().clone(), parameters.clone()).unwrap();
    let d = NeutralReferenceDeclaration {
        solvent_index: 0,
        solute_molality_ratios: vec![0., 1., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    };
    let row = ReactionReference {
        stoichiometry: vec![0., 1., 1., -1.],
        reference_pressure_pa: None,
        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
    };
    let cols = m
        .reaction_reference_actions(
            T,
            P,
            &d,
            std::slice::from_ref(&row),
            ReferenceOrders {
                order: 2,
                pressure_order: 0,
                temperature_order: 1,
                parameters: &[0, 1],
                pairs: &[],
            },
        )
        .unwrap();
    let solvent = m.solvent_reference(T, P, &PURE).unwrap();
    assert_eq!(cols[0].derivatives.len(), 6);
    for (j, parameter) in parameters.iter().enumerate() {
        let dir = PressureActionDirection {
            parameter: vec![ParameterActionDirection {
                coordinate: parameter.clone(),
                value: 1.,
            }],
            ..Default::default()
        };
        let reference = m
            .reference_taylor(&solvent.solvent_state, &row.stoichiometry, &dir, 1)
            .unwrap();
        let value = cols[0]
            .derivatives
            .iter()
            .find(|c| c.parameters == [j] && c.temperature_order == 0)
            .unwrap()
            .value
            .unwrap();
        assert_eq!(value, reference.contraction[1].unwrap());
        assert_eq!(value == 0., j == 1);
    }
}
