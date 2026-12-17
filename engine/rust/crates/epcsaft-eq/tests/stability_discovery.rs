//! Live finite-search and discovery checks on the driver reference mixtures.
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::stability::*;
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::*,
    nlp::*,
    problem::*,
};
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
use std::{cell::RefCell, rc::Rc};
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
// cases use methane and ethane from epcsaft-props/tests/density.rs.
fn model(z: &[i32]) -> HelmholtzModel {
    mixture(z, 0.)
}
fn mixture(z: &[i32], kij: f64) -> HelmholtzModel {
    let ions = z.iter().any(|&v| v != 0);
    let charged_vapor = z == [0, 1, -1];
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
        permittivity_choice: if charged_vapor {
            "solvent-density-temperature"
        } else if ions {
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
        add(
            "segment_count",
            if ions { 1.5 } else { [1., 1.6069, 1.6069][i] },
            "dimensionless",
        );
        add(
            "sigma_constant",
            if ions {
                3.1
            } else {
                [3.7039, 3.5206, 3.5206][i]
            },
            "angstrom",
        );
        add(
            "dispersion_energy_over_k",
            if ions {
                if i == 3 { 320. } else { 340. }
            } else {
                [150.03, 191.42, 191.42][i]
            },
            "kelvin",
        );
        if q == 0 {
            add("molar_mass", 18., "gram / mole");
            if charged_vapor {
                add("dielectric_volume", 0.036, "liter / mole");
                add("dielectric_temperature", 500., "kelvin");
            } else if ions {
                add("relative_permittivity", 78., "dimensionless");
            }
        } else {
            add("packing_diameter", 2.6, "angstrom");
            add("debye_huckel_diameter", 2.7, "angstrom");
            if !charged_vapor {
                add("ion_suppression_coefficient", 1.7, "dimensionless");
            }
        }
        for j in 0..i {
            d.entries.push(ParameterEntry {
                field: "k_ij".into(),
                index: vec![i, j],
                identity: format!("k{i},{j}"),
                magnitude: kij,
                unit: "dimensionless".into(),
            });
        }
    }
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
fn compile(m: &HelmholtzModel, topology: DeclaredTopology, a: DeclaredInputs) -> CompiledSystem {
    compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::new(topology, a).unwrap(),
    )
    .unwrap()
}
fn binary() -> (HelmholtzModel, DeclaredInputs) {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![2., 2.]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Fixed(1e6);
    (m, a)
}
fn solved(c: &CompiledSystem) -> EquilibriumResult {
    let r = solve_compiled(c).unwrap();
    assert!(r.success, "{:?} residual {}", r.failure, r.residual_norm);
    r
}
fn search(m: &HelmholtzModel, a: &DeclaredInputs, o: &StabilityOptions) -> DiscoveryResult {
    discover_phases(&mut PounceBackend, m, a, o, &mut DriverLimits::default()).unwrap()
}
fn declared_vle(m: &HelmholtzModel, a: &DeclaredInputs) -> (CompiledSystem, EquilibriumResult) {
    let explicit = compile(m, vle(2, Free), a.clone());
    let mut y = vec![
        0.18f64.ln(),
        0.82f64.ln(),
        2.,
        0.39f64.ln(),
        0.82f64.ln(),
        0.18f64.ln(),
        2.,
        0.012f64.ln(),
    ];
    y.resize(explicit.layout().unknown_count(), 0.);
    let reference = try_solve_compiled(
        &explicit,
        &StartPoint::coordinates(y),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(reference.success);
    (explicit, reference)
}
#[test]
fn methane_ethane_conserving_vle() {
    let (m, a) = binary();
    let c = compile(&m, one(2), a.clone());
    let parent = solved(&c);
    let r = stability_test(
        &mut PounceBackend,
        &c,
        &parent,
        &Default::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    let witness = r.witnesses().next().unwrap_or_else(|| {
        panic!(
            "{:?}",
            r.trials
                .iter()
                .map(|t| (
                    &t.seed,
                    &t.message,
                    &t.evidence,
                    t.quantities.get("tpd_over_rt")
                ))
                .collect::<Vec<_>>()
        )
    });
    assert!(
        witness.quantities["donor_slope_over_rt"]
            < -witness.quantities["descent_error_estimate_over_rt"]
    );
    assert!(
        witness.quantities["split_delta_g_over_rt"]
            < -witness.quantities["split_error_estimate_over_rt"]
    );
    assert!(witness.split_checks.last().unwrap()["component_error_mol"] <= 4e-12);
    eprintln!(
        "TPD {} slope {} beta {} dG {}",
        witness.quantities["tpd_over_rt"],
        witness.quantities["donor_slope_over_rt"],
        witness.quantities["split_beta_mol"],
        witness.quantities["split_delta_g_over_rt"]
    );
    let measure = stability_measure(
        &mut PounceBackend,
        &c,
        &parent,
        &ObservationTrials::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(
        measure.available && measure.value == measure.raw_minimum && measure.value.unwrap() < -0.7
    );
    assert!(!measure.minima.is_empty() && measure.uncertainty.unwrap() < 1e-10);
    let (explicit, reference) = declared_vle(&m, &a);
    let tied = stability_measure(
        &mut PounceBackend,
        &explicit,
        &reference,
        &Default::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(tied.value, Some(0.));
    assert!(
        tied.event.contains("distinct stationary minima"),
        "{tied:?}"
    );
    for options in [
        StabilityOptions::default(),
        StabilityOptions {
            declaration_budget: Some(4),
            ..Default::default()
        },
    ] {
        let d = search(&m, &a, &options);
        assert_eq!(d.termination, DiscoveryTermination::AdmittedSplit);
        let request = d.declaration().unwrap();
        let replay =
            solved(&compile_declared(&CompiledModel::Helmholtz(m.clone()), &request).unwrap());
        let best = d.candidate.unwrap();
        assert!((replay.objective - best.objective).abs() < 1e-10);
        let at = best.state.unwrap();
        assert_eq!(at.phases.len(), 2);
        for (k, f) in at.phases.iter().enumerate() {
            let j = usize::from(best.compiled.phases()[k].kind == Vapor);
            let other = &reference.state.as_ref().unwrap().phases[j];
            eprintln!(
                "VLE {:?} n={} x={:?} v={} dx={}",
                best.compiled.phases()[k].kind,
                f.amount,
                f.composition,
                f.volume,
                (f.composition[0] - other.composition[0]).abs()
            );
            assert!((f.amount - other.amount).abs() < 1e-10);
            assert!((f.volume / other.volume - 1.).abs() < 1e-10);
            for i in 0..2 {
                assert!((f.composition[i] - other.composition[i]).abs() < 1e-10);
            }
        }
        for i in 0..2 {
            assert!(
                (at.phases
                    .iter()
                    .map(|f| f.amount * f.composition[i])
                    .sum::<f64>()
                    - 2.)
                    .abs()
                    < 4e-12
            );
        }
    }
}
#[test]
fn two_liquids() {
    let m = mixture(&[0, 0], 0.5);
    let mut a = inputs(&m, vec![1., 1.]);
    a.specification.temperature = Intensive::Fixed(135.);
    let d = search(&m, &a, &Default::default());
    assert_eq!(d.termination, DiscoveryTermination::AdmittedSplit);
    let s = d.candidate.unwrap();
    assert!(s.compiled.phases().iter().all(|p| p.kind == Liquid));
    let at = s.state.unwrap();
    assert_eq!(at.phases.len(), 2);
    eprintln!(
        "LLE {:?}",
        at.phases
            .iter()
            .map(|f| (f.amount, &f.composition))
            .collect::<Vec<_>>()
    );
    assert!((at.phases[0].composition[0] - at.phases[1].composition[0]).abs() > 0.8);
}
#[test]
fn stable_measure_and_bank() {
    let m = model(&[0, 0]);
    let mut a = inputs(&m, vec![1., 1.]);
    a.specification.temperature = Intensive::Fixed(350.);
    let c = compile(&m, one(2), a.clone());
    let s = solved(&c);
    let measure = stability_measure(
        &mut PounceBackend,
        &c,
        &s,
        &Default::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "measure {:?} raw {:?} error {:?} {} {:?}",
        measure.value,
        measure.raw_minimum,
        measure.uncertainty,
        measure.cause,
        measure.report.undecided()
    );
    assert_eq!(measure.report.descent(), StabilityDescent::NoWitness);
    assert_eq!(measure.value, Some(0.));
    let mut p = phase(Liquid, Free, &[0, 1]);
    p.composition_guess = vec![0.3, 0.7];
    let bank = prepare_supplied_trials(&m, 350., &[p.clone(), p.clone()]).unwrap();
    let (r, ok) = supplied_trial_measure(&c, &s, &bank, &[]).unwrap();
    assert!(ok && r.trials.len() == 2 && r.trials[0].quantities["tpd_over_rt"] > 0.);
    assert!(!r.supplied_available(1) && !r.supplied_available(3));
    let other = compile(&model(&[0, 0]), one(2), a);
    assert!(supplied_trial_measure(&other, &solved(&other), &bank, &[]).is_err());
    p.composition_guess.clear();
    let invalid = prepare_supplied_trials(&m, 350., &[p]).unwrap();
    assert!(!supplied_trial_measure(&c, &s, &invalid, &[]).unwrap().1);
    assert!(prepare_supplied_trials(&m, 350., &[]).is_err());
}
struct Fault(usize);
impl NlpBackend for Fault {
    fn solve(
        &mut self,
        _: Rc<RefCell<dyn NlpProblem>>,
        _: &Start,
        _: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        self.0 += 1;
        Err(DriverDefect {
            cause: Cause::MissingSlack(2),
            evidence: Box::default(),
        })
    }
}
#[test]
fn bounded_search_and_first_defect() {
    let (m, a) = binary();
    let d = search(
        &m,
        &a,
        &StabilityOptions {
            trial_budget: Some(1),
            ..Default::default()
        },
    );
    assert!(!d.completed() && d.candidate.is_some() && d.trial_invocations == 1);
    assert!(d.declaration().is_err());
    let mut f = Fault(0);
    let mut work = DriverLimits::default();
    // Neutral single-phase discovery can converge without invoking the
    // backend. Ionic discovery must still propagate its first defect.
    let ions = model(&[0, 1, -1]);
    let charged = inputs(&ions, vec![2., 0.1, 0.1]);
    assert!(matches!(
        discover_phases(&mut f, &ions, &charged, &Default::default(), &mut work),
        Err(DeclaredError::DriverDefect(_))
    ));
    assert_eq!(f.0, 1);
    let c = compile(&m, one(2), a);
    let s = solved(&c);
    let mut f = Fault(0);
    assert!(matches!(
        stability_test(
            &mut f,
            &c,
            &s,
            &StabilityOptions {
                mode: StabilitySearchMode::Refine,
                ..Default::default()
            },
            &mut DriverLimits::default()
        ),
        Err(DeclaredError::DriverDefect(_))
    ));
    assert_eq!(f.0, 1);
}

#[test]
fn ionic_optimized_support_and_charge() {
    let m = model(&[0, 1, -1]);
    let a = inputs(&m, vec![2., 0.1, 0.1]);
    let c = compile(&m, one(3), a);
    let s = solved(&c);
    let r = stability_test(
        &mut PounceBackend,
        &c,
        &s,
        &StabilityOptions {
            trials: Some(c.phases().to_vec()),
            ..Default::default()
        },
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(
        r.trials
            .iter()
            .any(|t| t.seed == "dominant-charge-pair-midpoint")
    );
    let t = r
        .trials
        .iter()
        .find(|t| t.quantities.contains_key("tpd_over_rt"))
        .unwrap();
    assert!(t.optimizer.is_some() && t.basis.len() == 2);
    assert!((t.composition[1] - t.composition[2]).abs() < 1e-12);
}
#[test]
fn grid_and_refinement_are_separate() {
    let (m, a) = binary();
    let c = compile(&m, one(2), a);
    let s = solved(&c);
    let r = stability_test(
        &mut PounceBackend,
        &c,
        &s,
        &StabilityOptions {
            grid: Some(GridOptions {
                denominator: 4,
                ceiling: 10,
                refine: true,
            }),
            ..Default::default()
        },
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(r.grid_rows.len(), 2);
    assert!(!r.refinements.is_empty());
    assert!(
        r.refinements
            .iter()
            .any(|&(i, j)| r.trials[j].optimizer.is_some()
                && r.trials[i].optimizer.is_none()
                && r.trials[j].resolved_descent)
    );
}

#[test]
fn solid_inventory_is_retained_outside_fluid_donations() {
    let m = model(&[0, 1, -1, 0]);
    let mut a = inputs(&m, vec![2., 0.1, 0.1, 1.]);
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0., 1., 1., 1.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    a.solids.push(SolidSpec {
        dissolution: ReactionSpec {
            name: "salt".into(),
            stoichiometry: vec![0., 1., 1., 0.],
            law: ReactionLaw::EquilibriumConstant(0.01),
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(5e6),
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
            }),
        },
        amount: Free,
        molar_volume_m3_per_mol: 2.7e-5,
        pressure_min_pa: Some(1e5),
        pressure_max_pa: Some(6e6),
    });
    let o = StabilityOptions {
        trials: Some(vec![phase(Liquid, Free, &[0])]),
        ..Default::default()
    };
    let d = search(&m, &a, &o);
    let best = d.candidate.unwrap();
    let n = best.solid_candidate.as_ref().unwrap().rows[0].amount_mol;
    assert!(n > 0. && n < 0.1);
    let f = &best.state.as_ref().unwrap().phases[0];
    assert!((f.amount * f.composition[1] + n - 0.1).abs() < 1e-12);
    assert!(d.rounds[0].present_phases[0]["correction_l1_mol"] < 1e-10);
    a.solids[0].amount = AmountKind::Pinned(0.);
    let pinned = search(&m, &a, &o);
    assert_eq!(pinned.rounds[0].prevented_precipitation, [0]);
    assert_eq!(pinned.termination, DiscoveryTermination::Constrained);
}

#[test]
fn reacting_vapor_split_matches_conserved_binary() {
    // Split ethane into two identical labels in equilibrium at K=1.
    // Their conserved sum has the same phase partition as ordinary ethane.
    let m = model(&[0, 0, 0]);
    let mut a = inputs(&m, vec![2., 1., 1.]);
    a.specification.temperature = Intensive::Fixed(180.);
    a.specification.pressure = Intensive::Fixed(1e6);
    a.reactions.push(ReactionSpec {
        name: "B=C".into(),
        stoichiometry: vec![0., -1., 1.],
        law: ReactionLaw::EquilibriumConstant(1.),
        reference: None,
    });
    let c = compile(&m, one(3), a);
    let parent = solved(&c);
    let r = stability_test(
        &mut PounceBackend,
        &c,
        &parent,
        &StabilityOptions {
            trials: Some(vec![phase(Vapor, Free, &[0, 1, 2])]),
            ..Default::default()
        },
        &mut DriverLimits::default(),
    )
    .unwrap();
    let w = r.witnesses().next().unwrap();
    assert_eq!(w.quantities["reaction_relaxed"], 1.);
    let (binary_model, mut inputs) = binary();
    inputs.specification.temperature = Intensive::Fixed(180.);
    let (_, reference) = declared_vle(&binary_model, &inputs);
    let vapor = &reference.state.as_ref().unwrap().phases[1];
    assert!((w.quantities["split_beta_mol"] - vapor.amount).abs() < 1e-10);
    assert!((w.split_coordinates[5].exp() - vapor.composition[0]).abs() < 1e-10);
    let check = &w.split_checks[0];
    assert!(check["quadrature_panels"] <= 128.);
    assert!(
        (check["gibbs_change_over_rt_mol"] - check["endpoint_gibbs_change_over_rt_mol"]).abs()
            <= check["complete_error_over_rt_mol"] + check["endpoint_error_over_rt_mol"]
    );
    assert!(check["gibbs_change_over_rt_mol"] < -check["complete_error_over_rt_mol"]);
}

#[test]
fn pure_phase_replacement_at_rank() {
    let m = model(&[0]);
    let mut a = inputs(&m, vec![1.]);
    a.specification.temperature = Intensive::Fixed(150.);
    a.specification.pressure = Intensive::Fixed(1e5);
    let c = compile(&m, one(1), a);
    let s = solved(&c);
    let d = discover_from(
        &mut PounceBackend,
        &c,
        Some(&s),
        &Default::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(
        d.completed(),
        "{} {:?} {:?}",
        d.message,
        d.failures,
        d.rounds
    );
    let v = d.candidate.unwrap();
    assert_eq!(d.declaration_roles, ["replacement"]);
    assert_eq!(v.compiled.phases()[0].kind, Vapor);
    assert!(v.objective < s.objective);
    assert!((v.state.unwrap().phases[0].amount - 1.).abs() < 1e-12);
}

#[test]
fn collective_transfer_from_disjoint_supports() {
    let (m, mut a) = binary();
    a.specification.temperature = Intensive::Fixed(180.);
    let topology =
        DeclaredTopology::new(phase(Liquid, Free, &[1]), vec![phase(Vapor, Free, &[0])]).unwrap();
    let c = compile(&m, topology, a);
    let s = solved(&c);
    let r = stability_test(
        &mut PounceBackend,
        &c,
        &s,
        &Default::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    let t = r
        .witnesses()
        .find(|t| t.donor.is_none())
        .unwrap_or_else(|| {
            panic!(
                "{:?}",
                r.trials
                    .iter()
                    .map(|t| (&t.evidence, &t.message))
                    .collect::<Vec<_>>()
            )
        });
    assert!(
        t.quantities["donor_0_withdrawal_mol"] > 0. && t.quantities["donor_1_withdrawal_mol"] > 0.
    );
    assert!(t.split_checks.last().unwrap()["component_error_mol"] < 4e-12);
    assert!(t.quantities["split_delta_g_over_rt"] < -t.quantities["split_error_estimate_over_rt"]);
}
