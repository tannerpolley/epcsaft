//! Declared TP flash controls from #473, validation 79b2aaf5, engine-co2-tridecane-lowt.json.
use epcsaft_core::numerical_policy as policy;
use epcsaft_eq::{declared::*, nlp::PounceBackend};
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

fn co2_tridecane() -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: vec!["CO2".into(), "tridecane".into()],
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..2 {
        for (field, magnitude, unit) in [
            ("charge_number", 0., "elementary-charge"),
            ("segment_count", [2.0729, 5.6877][i], "dimensionless"),
            ("sigma_constant", [2.7852, 3.9143][i], "angstrom"),
            ("dispersion_energy_over_k", [169.21, 249.78][i], "kelvin"),
            ("molar_mass", [44.01, 184.365][i], "gram / mole"),
        ] {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            });
        }
    }
    d.entries.push(ParameterEntry {
        field: "k_ij".into(),
        identity: "k10".into(),
        index: vec![1, 0],
        magnitude: 0.,
        unit: "dimensionless".into(),
    });
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}

fn flash(m: &HelmholtzModel, t: f64, p_mpa: f64, z: f64) -> Result<DeclaredResult, DeclaredError> {
    let phase = |name: &str, kind| PhaseSpec {
        name: name.into(),
        kind,
        amount: AmountKind::Free,
        support: vec![0, 1],
        composition_guess: vec![],
        packing_guess: None,
    };
    let topology = DeclaredTopology::new(
        phase("L", PhaseKind::Liquid),
        vec![phase("V", PhaseKind::Vapor)],
    )
    .unwrap();
    let f = &m.parameters().fixed;
    let inputs = DeclaredInputs {
        model: ModelKind::Helmholtz,
        species: f
            .charge_number
            .iter()
            .enumerate()
            .map(|(i, &charge)| Species {
                id: format!("s{i}"),
                charge,
                molar_mass_kg_per_mol: f.molar_mass_kg_per_mol.get(i).copied().filter(|v| *v > 0.),
            })
            .collect(),
        specification: Specification {
            temperature: Intensive::Fixed(t),
            pressure: Intensive::Fixed(p_mpa * 1e6),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values: vec![z, 1. - z],
            solvent: vec![],
            solvent_mass_kg: 1.,
        },
        prescribed_liquid_composition: None,
        reactions: vec![],
        standard_gibbs_j_per_mol: vec![],
        source_reference: None,
        solids: vec![],
        loading: None,
        policy: EquilibriumPolicy {
            tolerances: Tolerances {
                composition_sum: policy::COMPOSITION_SUM_TOLERANCE.value,
                reaction_charge: f64::EPSILON.sqrt(),
                row: policy::EQUILIBRIUM_ROW_RESIDUAL.value,
            },
            packing_floor: policy::PACKING_FRACTION_FLOOR.value,
            packing_ceiling: policy::PACKING_FRACTION_CEILING.value,
            phase_disappearance_amount: policy::PHASE_DISAPPEARANCE_AMOUNT.value,
        },
        limits: Default::default(),
    };
    let problem = DeclaredProblem::new(topology, inputs).unwrap();
    let system = compile_problem(&CompiledModel::Helmholtz(m.clone()), &problem).unwrap();
    try_solve_compiled(
        &mut PounceBackend,
        &system,
        None,
        &mut DriverLimits::default(),
    )
}

#[test]
fn low_temperature_refusals_identify_the_failed_liquid_composition() {
    let m = co2_tridecane();
    for (t, p) in [
        (100., 10.),
        (100., 50.),
        (100., 200.),
        (110., 50.),
        (110., 200.),
        (120., 200.),
        (130., 200.),
        (140., 200.),
    ] {
        for z in [0.5, 0.8, 0.95] {
            let stage = if t <= 110. && p == 200. && z == 0.5 {
                "parent feed"
            } else {
                "partitioned phase seed"
            };
            let error = flash(&m, t, p, z).err().expect("expected density refusal");
            let DeclaredError::RefusedOperation {
                operation: RefusedOperation::SolvedStateAction,
                detail,
            } = error
            else {
                panic!("{error:?}")
            };
            assert!(
                detail.starts_with(&format!("{stage} (Liquid phase \"L\"): "))
                    && detail.contains("no stable density root (count 0)"),
                "{t} K, {p} MPa, z={z}: {detail}"
            );
        }
    }
}

#[test]
fn warm_flash_admits_distinct_liquid_and_vapor() {
    let r = flash(&co2_tridecane(), 310., 1., 0.5).unwrap();
    let solved = r.qualified().unwrap();
    assert!(r.residual_norm().is_finite());
    let [liquid, vapor] = solved.state().phases.as_slice() else {
        panic!("expected two phases")
    };
    assert!(liquid.composition[0] < 0.5 && vapor.composition[0] > 0.5);
}
