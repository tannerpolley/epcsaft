//! #621 smooth comparison gate (1e-12), exact discrete branches and SI bases.
use AmountKind::{Free, Pinned};
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
use epcsaft_eq::{
    activities::*,
    compile::*,
    declared::*,
    layout::{Condition, Coordinate, RowKind},
};
use epcsaft_props::{
    HelmholtzModel,
    actions::PropertyActionStatus,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};

fn close(a: f64, b: f64) {
    assert!((a - b).abs() <= 1e-12 * b.abs().max(1.), "{a} != {b}")
}
fn phase(kind: PhaseKind, amount: AmountKind, support: &[usize]) -> PhaseSpec {
    PhaseSpec {
        name: format!("{kind:?}"),
        kind,
        amount,
        support: support.to_vec(),
        composition_guess: vec![],
        packing_guess: None,
    }
}
fn one(n: usize) -> DeclaredTopology {
    DeclaredTopology::new(phase(Liquid, Free, &(0..n).collect::<Vec<_>>()), vec![]).unwrap()
}
fn vle(n: usize, amount: AmountKind) -> DeclaredTopology {
    let s = (0..n).collect::<Vec<_>>();
    DeclaredTopology::new(phase(Liquid, Free, &s), vec![phase(Vapor, amount, &s)]).unwrap()
}
fn inputs(m: &HelmholtzModel, values: Vec<f64>) -> DeclaredInputs {
    let f = &m.parameters().fixed;
    DeclaredInputs {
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
            temperature: Intensive::Fixed(280.),
            pressure: Intensive::Fixed(5e6),
            targets: vec![],
        },
        feed: Feed {
            kind: FeedKind::Amounts,
            values,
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
                composition_sum: 1e-12,
                reaction_charge: f64::EPSILON.sqrt(),
                row: 1e-10,
            },
            packing_floor: f64::MIN_POSITIVE,
            packing_ceiling: 0.74,
            phase_disappearance_amount: 1e-8,
        },
        limits: Default::default(),
    }
}
// Same small electrolyte as the property owner's reference tests. The neutral
// cases use the same segment parameters with no electrostatic contribution.
fn model(z: &[i32]) -> HelmholtzModel {
    let ions = z.iter().any(|&v| v != 0);
    let mut d = ParameterDocument {
        component_ids: (0..z.len()).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: if ions {
            "fully-dissociated-debye-huckel"
        } else {
            "none"
        }
        .into(),
        ionic_dispersion_choice: if ions { "all-ion-pairs" } else { "" }.into(),
        permittivity_choice: if ions {
            "ion-specific-suppression"
        } else {
            "none"
        }
        .into(),
        ..Default::default()
    };
    for (i, &q) in z.iter().enumerate() {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };
        add("charge_number", q.into(), "elementary-charge");
        add("segment_count", 1.5, "dimensionless");
        add("sigma_constant", 3.1, "angstrom");
        add(
            "dispersion_energy_over_k",
            if i == 3 { 320. } else { 340. },
            "kelvin",
        );
        if q == 0 {
            add("molar_mass", 18., "gram / mole");
            if ions {
                add("relative_permittivity", 78., "dimensionless");
            }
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
            });
        }
    }
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
fn reaction(nu: &[f64], k: f64) -> ReactionSpec {
    ReactionSpec {
        name: "rx".into(),
        stoichiometry: nu.to_vec(),
        law: ReactionLaw::EquilibriumConstant(k),
        reference: None,
    }
}
fn compile(m: &HelmholtzModel, topology: DeclaredTopology, a: DeclaredInputs) -> CompiledSystem {
    compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::new(topology, a).unwrap(),
    )
    .unwrap()
}
fn reference() -> NeutralReference {
    NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0., 1., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    }
}
fn source() -> ReactionReference {
    ReactionReference {
        reference_pressure_pa: Some(5e6),
        source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
    }
}
fn snapshot(x: &[f64]) -> PhaseSnapshot<'_> {
    PhaseSnapshot {
        kind: Liquid,
        temperature: 280.,
        pressure: 5e6,
        mole_fractions: x,
        amount_mol: Some(2.),
        molar_density: None,
        standard_state_id: None,
    }
}

#[test]
fn neutral_vle_coordinates_refresh_and_saturation() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 3.]);
    let c = compile(&m, vle(2, Free), a.clone());
    assert_eq!(c.balance(), &[1., 3.]);
    assert_eq!(c.phase_offsets(), [0, 4]);
    let point = c.generic_point().unwrap();
    let y = c.layout().unpack(&point).unwrap();
    close(y[0], 1. / 2.37);
    close(y[3], 0.25);
    close(y[7], 0.3);
    assert_eq!(c.coordinate_labels()[4], "ln x[Vapor,component 0]");
    assert_eq!(c.layout().primal_size(), 8);
    assert_eq!(point.len(), 10);
    assert!(c.fixed_standard().is_some());
    a.feed.values = vec![2., 2.];
    let fresh =
        refresh_compiled(&c, &DeclaredProblem::new(vle(2, Free), a.clone()).unwrap()).unwrap();
    assert_eq!(fresh.feed_composition(), &[0.5, 0.5]);
    assert!(refresh_compiled(&c, &DeclaredProblem::new(one(2), a).unwrap()).is_err());
    assert!(c.at_temperature(285.).is_err());
    let m = model(&[0]);
    let mut a = inputs(&m, vec![1.]);
    a.specification.pressure = Intensive::Free(None);
    let c = compile(&m, vle(1, Pinned(0.)), a);
    let moved = c.at_temperature(285.).unwrap();
    assert_eq!(moved.seed_temperature(), 285.);
    assert_eq!(c.seed_temperature(), 280.);
    assert!(moved.fixed_standard().is_none());
    assert!(moved.at_temperature(-1.).is_err());
}

#[test]
fn minimum_norm_dependent_laws_and_missing_thermochemistry() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 0.]);
    a.reactions = vec![reaction(&[-1., 1.], 2.)];
    let c = compile(&m, one(2), a.clone());
    let g = R * 280. * 2f64.ln() / 2.;
    close(c.standard_gibbs()[0], g);
    close(c.standard_gibbs()[1], -g);
    assert_eq!(c.rank(), 1);
    assert_eq!(c.inventory_upper_bounds(), &[1., 1.]);
    let model = CompiledModel::Helmholtz(m);
    a.reactions.push(reaction(&[-2., 2.], 4.));
    let consistent = reaction_standard_series(&model, &a, 280., 5e6, 0).unwrap();
    close(consistent.gibbs[0][0], g);
    assert!(
        matches!(compile_declared(&model,&DeclaredProblem::new(one(2),a.clone()).unwrap()),Err(DeclaredError::InvalidInput(s)) if s.contains("dependent reaction"))
    );
    a.reactions[1].law = ReactionLaw::EquilibriumConstant(5.);
    assert!(
        matches!(reaction_standard_series(&model,&a,280.,5e6,0),Err(DeclaredError::InvalidInput(s)) if s.contains("inconsistent standard"))
    );
    a.reactions.truncate(1);
    a.reactions[0].law = ReactionLaw::SpeciesThermochemistry;
    assert!(matches!(
        compile_declared(&model, &DeclaredProblem::new(one(2), a).unwrap()),
        Err(DeclaredError::RefusedOperation {
            operation: RefusedOperation::Thermochemistry,
            ..
        })
    ));
}

#[test]
fn exact_thermal_gauge_and_fixed_species_refusal() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 2.]);
    let t = 280.;
    let mut r = reaction(&[-1., 1.], 1.);
    r.law = ReactionLaw::Correlation(ReactionLogPolynomial {
        coefficients: [1., 800., 0., 0., 0., 0.],
        reference_temperature: t,
        temperature_min: 250.,
        temperature_max: 350.,
        standard_state_id: EOS_STANDARD_STATE_ID.into(),
    });
    a.reactions.push(r);
    let model = CompiledModel::Helmholtz(m);
    let series = reaction_standard_series(&model, &a, t, 5e6, 3).unwrap();
    for (k, value) in [
        1. + 800. / t,
        -800. / t.powi(2),
        1600. / t.powi(3),
        -4800. / t.powi(4),
    ]
    .into_iter()
    .enumerate()
    {
        close(series.standard.derivative[k][0], value / 2.);
        close(series.standard.derivative[k][1], -value / 2.);
    }
    a.standard_gibbs_j_per_mol = series.gibbs[0].clone();
    a.specification.temperature = Intensive::Free(Some(t));
    a.specification
        .targets
        .push((TargetKind::Enthalpy, TargetValue::Extensive(1.)));
    assert!(compile_declared(&model, &DeclaredProblem::new(one(2), a).unwrap()).is_err());
}

#[test]
fn ionic_reduction_is_limited_to_incipients_and_preserves_charge_directions() {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![2., 0., 0., 1.]);
    a.reactions.push(reaction(&[0., 1., 1., -1.], 2.));
    let full = compile(&m, one(4), a.clone());
    assert_eq!(full.rank(), 3);
    assert_eq!(full.charge_row(), &[None]);
    a.specification.pressure = Intensive::Free(Some(5e6));
    let top = DeclaredTopology::new(
        phase(Liquid, Free, &[0, 3]),
        vec![phase(Vapor, Pinned(0.), &[0, 1, 2, 3])],
    )
    .unwrap();
    assert!(
        compile_declared(
            &CompiledModel::Helmholtz(m.clone()),
            &DeclaredProblem::new(top, a.clone()).unwrap()
        )
        .is_err()
    );
    let top = DeclaredTopology::new(
        phase(Vapor, Free, &[0, 3]),
        vec![phase(Liquid, Pinned(0.), &[0, 1, 2, 3])],
    )
    .unwrap();
    let c = compile(&m, top, a);
    assert_eq!(c.rank(), 2);
    assert_eq!(c.charge_row(), &[None, Some(0)]);
    assert_eq!(c.inventory_restrictions(), &[vec![0., 1., -1., 0.]]);
    assert!(c.log_charge_rows().is_empty());
    assert_eq!(c.layout().rows()[8].kind, RowKind::Electro);
    let trace = compile(&m, one(4), inputs(&m, vec![2., 0., 0., 0.]));
    assert_eq!(trace.removed_species(), &[1, 2, 3]);
    assert_eq!(
        trace
            .feed_support_status(&[0., 0., 0., 1., 0., 0.])
            .unwrap(),
        PropertyActionStatus::Available
    );
    assert_eq!(trace.conserved_traces(), &[(1, 0), (2, 0), (3, 0)]);
}

#[test]
fn solid_standard_volume_pressure_and_unit_activity() {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
    a.source_reference = Some(reference());
    let mut r = reaction(&[0., 1., 1., 0.], 2.);
    r.reference = Some(source());
    a.solids.push(SolidSpec {
        dissolution: r,
        amount: Free,
        molar_volume_m3_per_mol: 2.7e-5,
        pressure_min_pa: Some(1e5),
        pressure_max_pa: Some(6e6),
    });
    let c = compile(&m, one(4), a.clone());
    let s = &c.solids()[0];
    assert_eq!(s.column, c.layout().column(Coordinate::SolidAmount(0)));
    assert_eq!(s.balance, &[0., 1., 1., 0.]);
    close(
        s.log_k,
        2f64.ln() + 2. * 0.018f64.ln() + s.reference.partial(0, 0).unwrap(),
    );
    assert_eq!(s.log_k_slope, None);
    assert_eq!(solid_activities(&c, &[0.]).unwrap(), [None]);
    assert_eq!(solid_activities(&c, &[1.]).unwrap(), [Some(1.)]);
    a.solids[0].amount = Pinned(0.);
    a.solids[0].dissolution.law = ReactionLaw::Correlation(ReactionLogPolynomial {
        coefficients: [1., 0., 0., 0.1, 0., 0.],
        reference_temperature: 280.,
        temperature_min: 250.,
        temperature_max: 350.,
        standard_state_id: "molality".into(),
    });
    let absent = compile(&m, one(4), a.clone());
    assert_eq!(absent.solids()[0].column, None);
    close(
        absent.solids()[0].log_k_slope.unwrap(),
        0.1 + s.reference.partial(1, 0).unwrap(),
    );
    a.specification.pressure = Intensive::Fixed(7e6);
    assert!(DeclaredProblem::new(one(4), a.clone()).is_err());
    a.specification.pressure = Intensive::Fixed(5e6);
    a.solids[0]
        .dissolution
        .reference
        .as_mut()
        .unwrap()
        .reference_pressure_pa = None;
    assert!(DeclaredProblem::new(one(4), a).is_err());
}

#[test]
fn activity_affinity_transfer_and_salt_bases() {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
    a.source_reference = Some(reference());
    let mut r = reaction(&[0., 1., 1., -1.], 2.);
    r.reference = Some(source());
    a.reactions.push(r);
    let c = compile(&m, one(4), a);
    let s = snapshot(&[0.93, 0.01, 0.01, 0.05]);
    let rows = reaction_activities(&c, &s).unwrap();
    let q = rows[0].log_quotient.unwrap();
    let force = reaction_affinity(&c, &s, 0).unwrap();
    close(force.reduced.unwrap(), 2f64.ln() - q);
    close(
        force.j_per_mol.unwrap(),
        R * s.temperature * force.reduced.unwrap(),
    );
    let d = &c.reference_diagnostics()[0];
    close(
        rows[0].log_pressure_quotient.unwrap(),
        q + d.partial(0, 0).unwrap() + 0.018f64.ln() + (R * s.temperature / s.pressure).ln(),
    );
    assert_eq!(rows[0].log_pressure_quotient_actions.len(), 6);
    let other = snapshot(&[0.9, 0.02, 0.02, 0.06]);
    let transfer = |a, b| {
        phase_transfer_driving_force(&c, a, b, &[0., 1., 1., 0.])
            .unwrap()
            .reduced
            .unwrap()
    };
    close(transfer(&s, &other), -transfer(&other, &s));
    assert_eq!(
        phase_transfer_driving_force(&c, &s, &other, &[0., 1., 0., 0.])
            .unwrap()
            .status,
        DrivingForceStatus::GaugeDependent
    );
    let salt = SaltMolality {
        name: "salt".into(),
        formula: vec![(1, 1), (2, 1)],
        molality_mol_per_kg: 0.3,
    };
    let molalities = salt_solute_molalities(&m, 0, &[salt.clone(), salt]).unwrap();
    assert_eq!(molalities, [0., 0.6, 0.6, 0.]);
    assert!(
        salt_solute_molalities(
            &m,
            0,
            &[SaltMolality {
                name: "salt".into(),
                formula: vec![(1, 1)],
                molality_mol_per_kg: 1.
            }]
        )
        .is_err()
    );
}

#[test]
fn caloric_volume_loading_and_critical_cells() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 3.]);
    a.specification.temperature = Intensive::Free(Some(280.));
    a.specification
        .targets
        .push((TargetKind::Enthalpy, TargetValue::Molar(-250.)));
    let c = compile(&m, one(2), a.clone());
    assert_eq!(c.molar_targets(), &[(TargetKind::Enthalpy, -250.)]);
    assert_eq!(
        c.inputs().specification.targets[0].1,
        TargetValue::Extensive(-1000.)
    );
    assert!(c.layout().feasibility());
    a.specification.pressure = Intensive::Free(None);
    a.specification.targets = vec![
        (TargetKind::Volume, TargetValue::Molar(0.003)),
        (TargetKind::InternalEnergy, TargetValue::Extensive(-1.)),
    ];
    let uv = compile(&m, vle(2, Free), a.clone());
    close(uv.seed_pressure(), R * 280. / 0.003);
    assert_eq!(
        uv.layout().rows().last().unwrap().kind,
        RowKind::InternalEnergy
    );
    a.specification.targets.clear();
    let condition = Condition::Critical {
        density_guess: 5000.,
        mode_guess: vec![],
    };
    let c = compile_special(
        &CompiledModel::Helmholtz(m.clone()),
        &one(2),
        &a,
        &condition,
    )
    .unwrap();
    let k = c.layout().column(Coordinate::Mode(1)).unwrap();
    close(c.generic_point().unwrap()[k], 1.29 / 3.);
    assert_eq!(
        c.layout().rows().last().unwrap().kind,
        RowKind::CriticalCubic
    );
    a.specification.temperature = Intensive::Fixed(280.);
    a.loading = Some(AffineLoading {
        initial: vec![1., 1.],
        direction: vec![0., 1.],
        lower: 0.5,
        upper: 3.,
        seed: 2.,
        pressure_pa: 5e6,
    });
    let l = compile(&m, vle(2, Pinned(0.)), a);
    assert_eq!(
        l.layout().rows().last().unwrap().kind,
        RowKind::SaturationPressure
    );
    assert_eq!(
        l.generic_point().unwrap()[l.layout().column(Coordinate::Loading).unwrap()],
        2.
    );
}

#[test]
fn ideal_molarity_requires_absolute_volume_and_present_solvent() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 3.]);
    a.model = ModelKind::IdealMolarity;
    a.reactions.push(reaction(&[-1., 1.], 2.));
    let p = DeclaredProblem::new(one(2), a).unwrap();
    let model = |v| CompiledModel::IdealMolarity {
        solution_volume_m3: v,
        solvent_index: Some(0),
    };
    assert!(compile_declared(&model(0.), &p).is_err());
    let c = compile_declared(&model(0.002), &p).unwrap();
    let s = snapshot(&[0.25, 0.75]);
    let rows = reaction_activities(&c, &s).unwrap();
    close(rows[0].log_quotient.unwrap(), 0.75f64.ln());
    assert_eq!(rows[0].species.activities[0], Some(1.));
    close(
        reaction_affinity(&c, &s, 0).unwrap().reduced.unwrap(),
        (2. / 0.75f64).ln(),
    );
    assert_eq!(c.layout().unknown_count(), 2);
    assert_eq!(c.layout().rows()[0].kind, RowKind::ReactionMolarity);
}

// Read the retained nine-species bubble fixture directly. No duplicated
// parameter table or dependency on a C++ build.
const MEA: &str = include_str!("../../../../tests/native/fixtures/mea-313-bubble.inc");
fn field(name: &str) -> &'static str {
    MEA.lines()
        .find_map(|s| s.strip_prefix(name)?.strip_prefix('='))
        .unwrap()
        .trim_end_matches(';')
        .trim_matches('"')
}
fn numbers(name: &str) -> Vec<f64> {
    field(name)
        .trim_matches(['{', '}'])
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect()
}
fn mea() -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: field("d.component_ids")
            .trim_matches(['{', '}'])
            .split(',')
            .map(|s| s.trim_matches('"').to_owned())
            .collect(),
        site_component: numbers("d.site_component")
            .iter()
            .map(|v| *v as i32)
            .collect(),
        site_multiplicity: numbers("d.site_multiplicity")
            .iter()
            .map(|v| *v as i32)
            .collect(),
        base_choice: field("d.base_choice").into(),
        association_choice: field("d.association_choice").into(),
        electrolyte_choice: field("d.electrolyte_choice").into(),
        ionic_dispersion_choice: field("d.ionic_dispersion_choice").into(),
        permittivity_choice: field("d.permittivity_choice").into(),
        polar_choice: field("d.polar_choice").into(),
        ..Default::default()
    };
    for line in MEA
        .lines()
        .filter_map(|s| s.strip_prefix("d.entries.push_back({"))
    {
        let (labels, rest) = line.split_once(",{").unwrap();
        let (id, field) = labels.split_once("\",\"").unwrap();
        let (indices, values) = rest.split_once("},").unwrap();
        let (value, unit) = values.split_once(",\"").unwrap();
        d.entries.push(ParameterEntry {
            identity: id.trim_start_matches('"').into(),
            field: field.trim_end_matches('"').into(),
            index: indices
                .split(',')
                .filter(|s| !s.is_empty())
                .map(|s| s.parse().unwrap())
                .collect(),
            magnitude: value.parse().unwrap(),
            unit: unit.strip_suffix("\"});").unwrap().into(),
        });
    }
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}

#[test]
fn mea_bubble_standards_transfer_once_on_both_source_bases() {
    let m = mea();
    let mut a = inputs(&m, numbers("v8.values"));
    let t = 313.15;
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Free(Some(1734000.));
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(2),
        solute_molality_ratios: numbers("v24.solute_molality_ratios"),
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    for i in [9, 12, 15, 18, 21] {
        let law = |name: &str| field(&format!("v{}.{name}", i + 1)).parse::<f64>().unwrap();
        let common = matches!(i, 12 | 18 | 21);
        a.reactions.push(ReactionSpec {
            name: field(&format!("v{i}.name")).into(),
            stoichiometry: numbers(&format!("v{i}.stoichiometry")),
            law: ReactionLaw::Correlation(ReactionLogPolynomial {
                coefficients: [law("a"), law("b"), law("c"), law("d"), 0., 0.],
                reference_temperature: law("reference_temperature"),
                temperature_min: law("temperature_min"),
                temperature_max: law("temperature_max"),
                standard_state_id: field(&format!("v{}.standard_state_id", i + 1)).into(),
            }),
            reference: Some(ReactionReference {
                reference_pressure_pa: (i >= 18).then_some(1e5),
                source_basis: if common {
                    ReferenceSourceBasis::CommonMolalityInfiniteDilution
                } else {
                    ReferenceSourceBasis::RawMoleFractionInfiniteDilution
                },
            }),
        });
    }
    let topology = DeclaredTopology::new(
        phase(Liquid, Free, &[0, 1, 2, 3, 4, 5, 6, 7, 8]),
        vec![phase(Vapor, Pinned(0.), &[0, 1, 2])],
    )
    .unwrap();
    let c = compile(&m, topology, a);
    assert_eq!(c.rank(), 4);
    assert_eq!(c.reference_diagnostics().len(), 5);
    assert!(c.removed_species().is_empty());
    for d in c.reference_diagnostics() {
        let r = &c.inputs().reactions[d.reaction_index];
        let ReactionLaw::Correlation(l) = &r.law else {
            unreachable!()
        };
        let [a, b, _, s, _, _] = l.coefficients;
        let expected = a + b / t + s * t + d.partial(0, 0).unwrap() + d.reference.log_scale;
        let observed = -r
            .stoichiometry
            .iter()
            .zip(c.standard_gibbs())
            .map(|(v, g)| v * g)
            .sum::<f64>()
            / (R * t);
        close(observed, expected);
        assert_eq!(
            d.reference.reference_pressure_pa,
            r.reference
                .unwrap()
                .reference_pressure_pa
                .unwrap_or(1734000.)
        );
    }
}

#[test]
fn formation_record_converts_pressure_to_density_through_cubic_order() {
    use epcsaft_props::{
        ThermochemistryRecord,
        ideal::{Anchor, Correlation, Form, Interval},
    };
    let params = model(&[0, 0]).parameters().clone();
    let t = 300.;
    let interval = Interval {
        lower: 250.,
        upper: 350.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![35.],
                Anchor {
                    t,
                    h: 1000.,
                    s: 40.,
                },
            ),
        },
    };
    let record = ThermochemistryRecord {
        standard_pressure: 1e5,
        component_intervals: vec![vec![interval]; 2],
        formation_references: vec![],
    };
    let m = HelmholtzModel::with_options(params, vec![], Some(record), Default::default()).unwrap();
    let mut a = inputs(&m, vec![1., 0.]);
    a.specification.temperature = Intensive::Fixed(t);
    let mut r = reaction(&[-1., 2.], 1.);
    r.law = ReactionLaw::SpeciesThermochemistry;
    a.reactions.push(r);
    let c = compile(&m, one(2), a.clone());
    let series = reaction_standard_series(c.model(), &a, t, 5e6, 3).unwrap();
    let g = 1000. - t * 40. + R * t * (R * t / 1e5).ln();
    for (k, expected) in [
        g,
        (g - 1000. + R * t) / t,
        -(35. - R) / t,
        (35. - R) / (t * t),
    ]
    .into_iter()
    .enumerate()
    {
        close(series.targets[k][0], expected);
        close(series.gibbs[k][1], 2. * expected / 5.);
    }
    a.reactions[0].law = ReactionLaw::EquilibriumConstant(1.);
    assert!(
        matches!(compile_declared(c.model(),&DeclaredProblem::new(one(2),a).unwrap()),Err(DeclaredError::InvalidInput(s)) if s.contains("inconsistent with species"))
    );
}

#[test]
fn reference_pressure_and_thermal_columns_use_the_same_species_gauge() {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
    a.source_reference = Some(reference());
    let mut r = reaction(&[0., 1., 1., -1.], 2.);
    r.reference = Some(ReactionReference {
        reference_pressure_pa: None,
        ..source()
    });
    a.reactions.push(r);
    let model = CompiledModel::Helmholtz(m);
    let s = reaction_standard_series(&model, &a, 280., 5e6, 3)
        .unwrap()
        .standard;
    let d = &s.reference_diagnostics[0];
    let check = |v: &[f64], t, p| close(v[1] + v[2] - v[3], -d.partial(t, p).unwrap());
    for k in 1..=3 {
        check(&s.derivative[k], k, 0);
    }
    check(&s.pressure_derivative, 0, 1);
    check(&s.pressure_second_derivative, 0, 2);
    assert_eq!(s.mixed.len(), 4);
    for (k, p, v) in &s.mixed {
        check(v, *k, *p);
    }
    a.source_reference.as_mut().unwrap().species_reference = vec![
        SpeciesReference::PureLiquid,
        SpeciesReference::InfiniteDilution,
        SpeciesReference::InfiniteDilution,
        SpeciesReference::PureGas,
    ];
    assert!(matches!(
        compile_declared(&model, &DeclaredProblem::new(one(4), a).unwrap()),
        Err(DeclaredError::RefusedOperation {
            operation: RefusedOperation::SourceRecovery,
            ..
        })
    ));
}

#[test]
fn prescribed_liquids_keep_unit_basis_and_no_inventory() {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![]);
    a.specification.pressure = Intensive::Free(None);
    a.prescribed_liquid_composition = Some(vec![0.8, 0.1, 0.1, 0.]);
    let first = phase(Liquid, Free, &[0, 1, 2]);
    let mut second = first.clone();
    second.name = "conjugate".into();
    second.composition_guess = vec![0.9, 0.05, 0.05, 0.];
    let top = DeclaredTopology::new(first, vec![second]).unwrap();
    let c = compile(&m, top, a);
    assert!(c.n_feed().is_empty() && c.balance().is_empty());
    assert_eq!(c.feed_total(), 1.);
    assert_eq!(c.rank(), 3);
    assert_eq!(c.phases()[0].composition_guess, [0.8, 0.1, 0.1]);
    assert_eq!(c.phases()[1].composition_guess, [0.9, 0.05, 0.05]);
    assert_eq!(c.layout().free_amounts().count(), 0);
    assert_eq!(
        c.layout()
            .rows()
            .iter()
            .filter(|r| r.kind == RowKind::PrescribedComposition)
            .count(),
        3
    );
}

#[test]
fn gas_density_coordinate_and_charge_domain() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 2.]);
    a.model = ModelKind::IdealGas;
    let top = DeclaredTopology::new(phase(Vapor, Free, &[1, 0]), vec![]).unwrap();
    let p = DeclaredProblem::new(top, a).unwrap();
    let gas = compile_declared(&CompiledModel::IdealGas, &p).unwrap();
    assert_eq!(gas.phases()[0].support, [0, 1]);
    let j = gas.layout().column(Coordinate::LogDensity(0)).unwrap();
    close(gas.generic_point().unwrap()[j], (5e6 / (R * 280.)).ln());
    assert!(compile_declared(&CompiledModel::Helmholtz(m), &p).is_err());
    let ionic = mea();
    let mut a = inputs(&ionic, vec![1., 1., 8., 0.1, 0.1, 0., 0., 0., 0.]);
    a.specification.pressure = Intensive::Free(None);
    let c = compile(&ionic, vle(5, Pinned(0.)), a);
    let (row, phase) = c.log_charge_rows()[0];
    assert_eq!(phase, 1);
    assert_eq!(c.layout().rows()[row].kind, RowKind::Electro);
    assert_eq!(c.charge_row(), [None, Some(0)]);
}
