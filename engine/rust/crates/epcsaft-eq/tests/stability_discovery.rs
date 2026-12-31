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
                if z == [0, 0, 1, -1] && i == 1 {
                    100.
                } else if i == 3 {
                    320.
                } else {
                    340.
                }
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
        cage: None,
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
fn vapor_displaces_a_present_solid_at_rank() {
    let (m, mut a) = binary();
    a.specification.temperature = Intensive::Fixed(180.);
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(1),
        solute_molality_ratios: vec![1., 0.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    a.solids.push(SolidSpec {
        cage: None,
        dissolution: ReactionSpec {
            name: "manufactured".into(),
            stoichiometry: vec![1., 0.],
            law: ReactionLaw::EquilibriumConstant(1.),
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(1e6),
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
            }),
        },
        amount: AmountKind::Pinned(0.),
        molar_volume_m3_per_mol: 2.7e-5,
        pressure_min_pa: None,
        pressure_max_pa: None,
    });
    // Set ln K to the activity in a liquid with x_0 = 0.4. Add one
    // mole of the volatile solid to make the parent saturate at rank.
    a.feed.values = vec![2., 3.];
    let probe = solved(&compile(&m, one(2), a.clone()));
    let log_k = probe.solid_candidate.unwrap().rows[0].affinity;
    a.solids[0].dissolution.law = ReactionLaw::EquilibriumConstant(log_k.exp());
    a.solids[0].amount = Free;
    a.feed.values[0] += 1.;
    let c = compile(&m, one(2), a);
    let parent = solved(&c);
    assert_eq!(parent.active_solids, [true]);
    assert_eq!(c.layout().amount_rank(), 2);
    assert!((parent.solid_candidate.as_ref().unwrap().rows[0].amount_mol - 1.).abs() < 1e-10);
    let d = discover_from(
        &mut PounceBackend,
        &c,
        Some(&parent),
        &Default::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    let s = assert_checked(&d);
    assert_eq!(d.declaration_roles, ["replacement"]);
    // The replacement LP must release the solid before the correction.
    let column = s
        .compiled
        .layout()
        .column(epcsaft_eq::layout::Coordinate::SolidAmount(0))
        .unwrap();
    assert_eq!(d.declaration_attempt_coordinates[0][column], 0.);
    assert_eq!(s.compiled.phases()[1].kind, Vapor);
    assert_eq!(s.active_solids, [false]);
    assert_eq!(s.solid_candidate.as_ref().unwrap().rows[0].amount_mol, 0.);
    assert!(s.objective < parent.objective);
    let f = &s.state.as_ref().unwrap().phases;
    assert_eq!(f.len(), 2);
    assert!(f.iter().all(|v| v.amount > 0.));
    // Here B is the identity. Check both species against the whole
    // inventory, including the mole initially bound in the crystal.
    for (i, &b) in c.n_feed().iter().enumerate() {
        let actual = f.iter().map(|p| p.amount * p.composition[i]).sum::<f64>();
        assert!((actual - b).abs() < 1e-10);
    }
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

fn thermal(m: &HelmholtzModel) -> HelmholtzModel {
    use epcsaft_props::ideal::{Anchor, Correlation, Form, Interval};
    let record = Interval {
        lower: 100.,
        upper: 500.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![35., 0.1],
                Anchor {
                    t: 300.,
                    h: 1000.,
                    s: 40.,
                },
            ),
        },
    };
    HelmholtzModel::with_options(
        m.parameters().clone(),
        vec![],
        Some(epcsaft_props::ThermochemistryRecord {
            standard_pressure: 1e5,
            component_intervals: vec![vec![record]; m.parameters().fixed.charge_number.len()],
            formation_references: vec![],
        }),
        Default::default(),
    )
    .unwrap()
}

fn total(s: &EquilibriumResult, k: TargetKind) -> f64 {
    use SolvedStateObservableKind::*;
    use epcsaft_eq::sensitivity::{
        QualifiedState, SolvedStateObservable, solved_state_observable_value,
    };
    let mut q = QualifiedState::new(&s.compiled, s.coordinates());
    q.active_solids.clone_from(&s.active_solids);
    let item = solved_state_observable_value(
        &q,
        SolvedStateObservable::new(match k {
            TargetKind::Volume => SystemVolume,
            TargetKind::Enthalpy => SystemEnthalpy,
            TargetKind::Entropy => SystemEntropy,
            TargetKind::InternalEnergy => SystemInternalEnergy,
        }),
    )
    .unwrap();
    item.value.unwrap_or_else(|| panic!("{item:?}"))
}
fn assert_checked(d: &DiscoveryResult) -> &EquilibriumResult {
    if !d.completed()
        && let Some(r) = d.rounds.last()
    {
        eprintln!(
            "witness {:?}",
            r.witnesses()
                .map(|t| (&t.quantities, &t.present_phase_comparisons))
                .collect::<Vec<_>>()
        );
    }
    assert!(
        d.completed(),
        "{} failures {:?}, attempts {:?}, rounds {:?}",
        d.message,
        d.failures,
        d.declaration_roles
            .iter()
            .zip(&d.declarations)
            .map(|(role, r)| (role, r.success, r.residual_norm))
            .collect::<Vec<_>>(),
        d.rounds
            .iter()
            .map(|r| (&r.message, &r.projection_failure, r.descent()))
            .collect::<Vec<_>>()
    );
    let s = d.candidate.as_ref().unwrap();
    assert!(s.success && s.residual_norm <= 1e-10);
    let last = d.rounds.last().unwrap();
    assert!(last.completed && last.descent() == StabilityDescent::NoWitness);
    assert_eq!(last.parent_coordinates, s.coordinates());
    assert_eq!(d.final_round, Some(d.rounds.len() - 1));
    s
}
#[test]
fn displaced_binary_ensemble_and_cumulative_limits() {
    use TargetKind::*;
    let (m, a) = binary();
    let m = thermal(&m);
    let (_, reference) = declared_vle(&m, &a);
    let v = total(&reference, Volume);
    assert!(
        (total(&reference, Enthalpy) - total(&reference, InternalEnergy) - 1e6 * v).abs()
            < 1e-10 * total(&reference, Enthalpy).abs()
    );
    for targets in [
        &[Volume][..],
        &[Enthalpy],
        &[Entropy],
        &[Volume, InternalEnergy],
    ] {
        let mut input = a.clone();
        for &k in targets {
            input
                .specification
                .targets
                .push((k, TargetValue::Extensive(total(&reference, k))));
        }
        if targets.contains(&Volume) {
            input.specification.pressure = Intensive::Free(Some(1.01e6));
        }
        if targets != [Volume] {
            input.specification.temperature = Intensive::Free(Some(199.));
        }
        let d = search(&m, &input, &Default::default());
        let s = assert_checked(&d);
        assert_eq!(
            s.compiled.inputs().specification.pair(),
            input.specification.pair()
        );
        let at = s.state.as_ref().unwrap();
        assert_eq!(at.phases.len(), 2);
        assert!(
            (at.temperature / 200. - 1.).abs() < 1e-10 && (at.pressure / 1e6 - 1.).abs() < 1e-10
        );
        for &k in targets {
            assert!((total(s, k) / total(&reference, k) - 1.).abs() < 1e-10);
        }
        if targets == [Volume] {
            for budget in [4, 10] {
                let d = search(
                    &m,
                    &input,
                    &StabilityOptions {
                        trial_budget: Some(budget),
                        ..Default::default()
                    },
                );
                assert!(!d.completed() && d.declaration().is_err());
                assert_eq!(d.trial_invocations, budget);
                assert_eq!(
                    d.trial_invocations,
                    d.rounds.iter().map(|r| r.trial_invocations).sum::<usize>()
                );
            }
        }
    }
}

#[test]
fn pure_quality_pins_and_displaced_uv() {
    let m = thermal(&model(&[0]));
    let mut a = inputs(&m, vec![2.]);
    let saturation = epcsaft_eq::pure_saturation::pure_saturation_pressure(
        &mut PounceBackend,
        &m,
        150.,
        &mut DriverLimits::default(),
    )
    .unwrap();
    a.specification.temperature = Intensive::Fixed(150.);
    a.specification.pressure = Intensive::Free(Some(saturation.pressure));
    for beta in [0., 0.1, 0.3, 0.8, 1.] {
        let d = discover_quality(
            &mut PounceBackend,
            &m,
            &a,
            beta,
            &Default::default(),
            &mut DriverLimits::default(),
        )
        .unwrap();
        let s = assert_checked(&d);
        let at = s.state.as_ref().unwrap();
        assert!((at.pressure / saturation.pressure - 1.).abs() < 1e-10);
        assert!((at.phases[1].amount - 2. * beta).abs() < 2e-12);
        if beta > 0. && beta < 1. {
            let mut uv = a.clone();
            uv.specification.temperature = Intensive::Free(Some(151.));
            uv.specification.pressure = Intensive::Free(Some(saturation.pressure * 1.01));
            for k in [TargetKind::Volume, TargetKind::InternalEnergy] {
                uv.specification
                    .targets
                    .push((k, TargetValue::Extensive(total(s, k))));
            }
            let result = search(&m, &uv, &Default::default());
            let u = assert_checked(&result).state.as_ref().unwrap();
            assert!((u.temperature / 150. - 1.).abs() < 1e-10);
            assert!((u.pressure / saturation.pressure - 1.).abs() < 1e-10);
            assert_eq!(u.phases.len(), 2);
            let vapor = u
                .phases
                .iter()
                .max_by(|a, b| a.volume.total_cmp(&b.volume))
                .unwrap();
            assert!((vapor.amount / (2. * beta) - 1.).abs() < 1e-10);
        }
    }
}

fn replay_free_temperature(
    m: &HelmholtzModel,
    reference: &EquilibriumResult,
    guess: f64,
    pressure_guess: Option<f64>,
    targets: &[TargetKind],
) -> DiscoveryResult {
    let mut a = reference.compiled.problem().unwrap().inputs().clone();
    a.specification.temperature = Intensive::Free(Some(guess));
    let at = reference.state.as_ref().unwrap();
    a.specification.pressure =
        pressure_guess.map_or(Intensive::Fixed(at.pressure), |p| Intensive::Free(Some(p)));
    a.specification.targets = targets
        .iter()
        .map(|&k| (k, TargetValue::Extensive(total(reference, k))))
        .collect();
    let d = search(m, &a, &Default::default());
    let s = assert_checked(&d);
    let recovered = s.state.as_ref().unwrap();
    assert_eq!(recovered.phases.len(), at.phases.len());
    assert!((recovered.temperature / at.temperature - 1.).abs() < 1e-10);
    assert!((recovered.pressure / at.pressure - 1.).abs() < 1e-10);
    d
}

#[test]
fn pure_caloric_crosses_saturation_in_both_directions() {
    let m = thermal(&model(&[0]));
    let mut a = inputs(&m, vec![1.]);
    a.specification.pressure = Intensive::Fixed(1e6);
    for (t, guess) in [(150., 144.), (144., 150.)] {
        a.specification.temperature = Intensive::Fixed(t);
        let tp = search(&m, &a, &Default::default());
        for k in [TargetKind::Enthalpy, TargetKind::Entropy] {
            let d = replay_free_temperature(&m, assert_checked(&tp), guess, None, &[k]);
            assert!(
                d.declaration_roles
                    .windows(3)
                    .any(|w| w == ["warm TP", "initial", "initial"])
            );
        }
    }
}

#[test]
fn uv_crosses_the_saturation_ridge() {
    let m = thermal(&model(&[0]));
    let mut a = inputs(&m, vec![1.]);
    let uv = [TargetKind::Volume, TargetKind::InternalEnergy];
    // The first Newton direction exits the pressure domain. The small
    // vapor fraction also tests slow progress under Hessian damping alone.
    for (t, beta, dt, dp) in [(120., 0.3, 0.99, 1.), (180., 0.02, 0.9, 1.2)] {
        let p = epcsaft_eq::pure_saturation::pure_saturation_pressure(
            &mut PounceBackend,
            &m,
            t,
            &mut DriverLimits::default(),
        )
        .unwrap()
        .pressure;
        a.specification.temperature = Intensive::Fixed(t);
        a.specification.pressure = Intensive::Free(Some(p));
        let quality = discover_quality(
            &mut PounceBackend,
            &m,
            &a,
            beta,
            &Default::default(),
            &mut DriverLimits::default(),
        )
        .unwrap();
        let d = replay_free_temperature(&m, assert_checked(&quality), dt * t, Some(dp * p), &uv);
        let at = assert_checked(&d).state.as_ref().unwrap();
        let vapor = at
            .phases
            .iter()
            .max_by(|a, b| a.volume.total_cmp(&b.volume))
            .unwrap();
        assert!((vapor.amount - beta).abs() < 1e-10);
        a.specification.pressure = Intensive::Fixed(p * 1.01);
        let liquid = search(&m, &a, &Default::default());
        replay_free_temperature(&m, assert_checked(&liquid), 1.01 * t, Some(p), &uv);
    }
}

#[test]
fn compressed_liquid_uv_removes_disappearing_vapor() {
    for (m, t, p, guess_t, guess_p) in [
        (thermal(&vlle::c4()), 298.15, 3000., 295.1685, 3030.),
        (thermal(&model(&[0, 0])), 230., 3e6, 246.1, 2.7e6),
    ] {
        let mut a = inputs(&m, vec![0.2, 0.8]);
        a.specification.temperature = Intensive::Fixed(t);
        a.specification.pressure = Intensive::Fixed(p);
        let tp = search(&m, &a, &Default::default());
        let d = replay_free_temperature(
            &m,
            assert_checked(&tp),
            guess_t,
            Some(guess_p),
            &[TargetKind::Volume, TargetKind::InternalEnergy],
        );
        let s = assert_checked(&d);
        assert!(d.outer_points.len() <= 2);
        assert_eq!(s.compiled.phases().len(), 1);
        assert_eq!(s.compiled.phases()[0].kind, Liquid);
        assert!(d.declaration_roles.contains(&"handoff removal"));
    }
}

#[test]
fn water_pentanol_uv_recovers_across_phase_appearance() {
    let m = thermal(&vlle::c4());
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(298.15);
    a.specification.pressure = Intensive::Fixed(3000.);
    let tp = search(&m, &a, &Default::default());
    let reference = assert_checked(&tp);
    let d = replay_free_temperature(
        &m,
        reference,
        0.99 * 298.15,
        Some(1.01 * 3000.),
        &[TargetKind::Volume, TargetKind::InternalEnergy],
    );
    assert!(d.declaration_roles.contains(&"union"));
}

#[test]
fn gross_methane_ethane_full_work() {
    let (m, mut a) = binary();
    a.specification.temperature = Intensive::Fixed(190.);
    a.feed.kind = FeedKind::MoleFractions;
    a.feed.values = vec![0.5; 2];
    let trace = std::sync::Arc::new(std::sync::Mutex::new(epcsaft_core::trace::Trace::default()));
    epcsaft_props::workspace::push_trace(std::sync::Arc::downgrade(&trace));
    let d = search(&m, &a, &Default::default());
    epcsaft_props::workspace::pop_trace(&trace);
    let trace = trace.lock().unwrap();
    let evaluations = trace
        .spans
        .iter()
        .filter(|s| {
            s.name == "pressure_series_residual"
                && s.parent
                    .is_some_and(|i| trace.spans[i as usize].name == "solve_density")
        })
        .count();
    eprintln!("S1 root work {evaluations} trials {}", d.trial_invocations);
    assert_checked(&d);
    assert!(d.declaration_roles.contains(&"k-seed"));
    assert!(evaluations > 0 && evaluations <= 596 && d.trial_invocations <= 7);
}

#[test]
fn reacting_and_ionic_tv_uv_recover_the_fixed_source_plane() {
    for charged in [false, true] {
        let (z, feed) = if charged {
            (vec![0, 1, -1, 0], vec![2., 0.1, 0.1, 1.])
        } else {
            (vec![0, 0, 0], vec![1., 1., 2.])
        };
        let m = thermal(&model(&z));
        let mut a = inputs(&m, feed);
        if !charged {
            a.reactions.push(ReactionSpec {
                name: "B=C".into(),
                stoichiometry: vec![0., -1., 1.],
                law: ReactionLaw::EquilibriumConstant(1.),
                reference: None,
            });
        }
        let c = compile(&m, one(z.len()), a.clone());
        let o = StabilityOptions {
            trials: Some(c.phases().to_vec()),
            ..Default::default()
        };
        // The nominal homogeneous reacting feed splits at this TP. Replay
        // the admitted branches instead of using a metastable volume.
        let tp = search(&m, &a, &o);
        let base = solved(
            &compile_declared(
                &CompiledModel::Helmholtz(m.clone()),
                &tp.declaration().unwrap(),
            )
            .unwrap(),
        );
        for uv in [false, true] {
            let mut input = a.clone();
            let spec = &mut input.specification;
            spec.pressure = Intensive::Free(Some(4.8e6));
            if uv {
                spec.temperature = Intensive::Free(Some(275.));
                let k = TargetKind::InternalEnergy;
                spec.targets
                    .push((k, TargetValue::Extensive(total(&base, k))));
            }
            let k = TargetKind::Volume;
            spec.targets
                .push((k, TargetValue::Extensive(total(&base, k))));
            let d = search(&m, &input, &o);
            let s = assert_checked(&d);
            let at = s.state.as_ref().unwrap();
            assert!((at.temperature / 280. - 1.).abs() < 1e-10);
            assert!(
                (at.pressure / 5e6 - 1.).abs() < 1e-10,
                "charged={charged} uv={uv} P={} residual={} rows={:?}",
                at.pressure,
                s.residual_norm,
                epcsaft_eq::rows::evaluate_at(&s.compiled, at)
                    .unwrap()
                    .values
            );
            let x = &at.phases[0].composition;
            assert!((x[1] - x[2]).abs() < 1e-12);
            assert!(!d.declaration_roles.contains(&"k-seed"));
        }
    }
}

#[allow(dead_code)]
#[path = "common/held.rs"]
mod held;

#[test]
fn held_three_crystal_inventory_and_onset() {
    use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
    let Some(m) = held::try_model() else { return };
    let mut a = inputs(&m, vec![1. / 0.01801528, 8., 4., 0.1, 12.2]);
    a.specification.temperature = Intensive::Fixed(298.15);
    a.specification.pressure = Intensive::Fixed(101325.);
    a.source_reference = Some(NeutralReference {
        solvent_index: Some(0),
        solute_molality_ratios: vec![0., 1., 1., 1., 4.],
        standard_molality_mol_per_kg: 1.,
        species_reference: vec![],
    });
    let salt = |name: &str, stoichiometry, law, volume| SolidSpec {
        cage: None,
        dissolution: ReactionSpec {
            name: name.into(),
            stoichiometry,
            law,
            reference: Some(ReactionReference {
                reference_pressure_pa: Some(101325.),
                source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
            }),
        },
        amount: Free,
        molar_volume_m3_per_mol: volume,
        pressure_min_pa: None,
        pressure_max_pa: None,
    };
    // NIST-JANAF halite v1 at T_ref and PHREEQC sylvite v1.
    a.solids.push(salt(
        "halite",
        vec![0., 1., 0., 0., 1.],
        ReactionLaw::EquilibriumConstant((9038.7 / (R * 298.15)).exp()),
        2.71e-5,
    ));
    a.solids.push(salt(
        "sylvite",
        vec![0., 0., 1., 0., 1.],
        ReactionLaw::Correlation(ReactionLogPolynomial {
            coefficients: [
                -116.4440307378019,
                30244.455196476792,
                0.,
                0.22752994596420664,
                -3166975.536904011,
                -0.00017023011592504983,
            ],
            reference_temperature: 298.15,
            temperature_min: 273.15,
            temperature_max: 373.15,
            standard_state_id: "molality-infinite-dilution".into(),
        }),
        3.75e-5,
    ));
    // Probe the MgCl2 ion activity product in the same liquid gauge.
    let mut third = salt(
        "manufactured",
        vec![0., 0., 0., 1., 2.],
        ReactionLaw::EquilibriumConstant(1.),
        3.75e-5,
    );
    third.amount = AmountKind::Pinned(0.);
    a.solids.push(third);
    let base = solved(&compile(&m, one(5), a.clone()));
    let rows = &base.solid_candidate.as_ref().unwrap().rows;
    assert!(rows[0].amount_mol > 0. && rows[1].amount_mol > 0.);
    let log_k = rows[2].affinity;
    let o = StabilityOptions {
        trials: Some(vec![phase(Liquid, Free, &[0, 1, 2, 3, 4])]),
        ..Default::default()
    };
    let mut binary_salts = a.clone();
    binary_salts.solids.pop();
    let two = search(&m, &binary_salts, &o);
    let recovered = &assert_checked(&two).solid_candidate.as_ref().unwrap().rows;
    for (salt, reference) in recovered.iter().zip(rows) {
        assert!((salt.amount_mol / reference.amount_mol - 1.).abs() < 1e-10);
    }
    for shift in [0.01, -0.01, 0.] {
        let mut input = a.clone();
        input.solids[2].amount = Free;
        input.solids[2].dissolution.law = ReactionLaw::EquilibriumConstant((log_k + shift).exp());
        let excess = [0.2, 0.3, 0.1];
        if shift == 0. {
            for (salt, n) in input.solids.iter().zip(excess) {
                for (v, b) in input
                    .feed
                    .values
                    .iter_mut()
                    .zip(&salt.dissolution.stoichiometry)
                {
                    *v += n * b;
                }
            }
        }
        let d = search(&m, &input, &o);
        let s = assert_checked(&d);
        let recovered = &s.solid_candidate.as_ref().unwrap().rows;
        eprintln!(
            "Held shift={shift} residual={} solids={:?}",
            s.residual_norm,
            recovered
                .iter()
                .map(|r| (r.amount_mol, r.affinity))
                .collect::<Vec<_>>()
        );
        if shift > 0. {
            assert_eq!(recovered[2].amount_mol, 0.);
            assert!(
                (d.rounds.last().unwrap().saturation_indices[2] + shift / std::f64::consts::LN_10)
                    .abs()
                    < 1e-12
            );
        } else if shift < 0. {
            assert!(recovered[2].amount_mol > 0.);
        } else {
            assert_eq!(s.compiled.layout().amount_rank(), 4);
            for i in 0..3 {
                assert!(
                    (recovered[i].amount_mol - rows[i].amount_mol - excess[i]).abs()
                        < 1e-10 * excess[i]
                );
            }
            for (f, g) in s.state.as_ref().unwrap().phases[0]
                .composition
                .iter()
                .zip(&base.state.as_ref().unwrap().phases[0].composition)
            {
                assert!((f / g - 1.).abs() < 1e-10);
            }
        }
    }
}

#[test]
fn fast_single_phase_finishes_full_and_partial_descent_is_retained() {
    let (m, mut a) = binary();
    a.specification.temperature = Intensive::Fixed(350.);
    let fast = search(
        &m,
        &a,
        &StabilityOptions {
            mode: StabilitySearchMode::FastTested,
            ..Default::default()
        },
    );
    assert_checked(&fast);
    assert_eq!(fast.rounds.len(), 2);
    assert!(
        fast.failures
            .iter()
            .any(|e| e.contains("coincident parent roots"))
    );
    assert!(!fast.declaration_roles.contains(&"k-seed"));
    let full = search(&m, &a, &Default::default());
    assert_eq!(
        fast.rounds[1].trial_invocations,
        full.rounds.last().unwrap().trial_invocations
    );
    a.specification.temperature = Intensive::Fixed(190.);
    for limit in 2..=9 {
        let d = search(
            &m,
            &a,
            &StabilityOptions {
                trial_budget: Some(limit),
                ..Default::default()
            },
        );
        assert!(!d.completed() && d.declaration().is_err());
        assert_eq!(d.trial_invocations, limit);
        assert!(
            d.rounds.iter().any(|r| r.witnesses().next().is_some()),
            "limit={limit}"
        );
    }
}

#[test]
fn binary_quality_uses_feed_moles_and_retains_the_pin() {
    let (m, a) = binary();
    let (_, reference) = declared_vle(&m, &a);
    let reference = reference.state.as_ref().unwrap();
    let beta = reference.phases[1].amount / reference.feed_total;
    for fixed_t in [true, false] {
        let mut input = a.clone();
        if fixed_t {
            input.specification.pressure = Intensive::Free(Some(1.01e6));
        } else {
            input.specification.temperature = Intensive::Free(Some(201.));
        }
        let result = discover_quality(
            &mut PounceBackend,
            &m,
            &input,
            beta,
            &Default::default(),
            &mut DriverLimits::default(),
        )
        .unwrap();
        let s = assert_checked(&result);
        let at = s.state.as_ref().unwrap();
        assert_eq!(s.compiled.phases()[1].amount, AmountKind::Pinned(beta));
        assert!((at.phases[1].amount / reference.phases[1].amount - 1.).abs() < 1e-10);
        assert!((at.temperature / reference.temperature - 1.).abs() < 1e-10);
        assert!((at.pressure / reference.pressure - 1.).abs() < 1e-10);
    }
}

#[allow(dead_code)]
#[path = "common/vlle.rs"]
mod vlle;

#[test]
fn c4_vlle_declaration_and_interior_volume() {
    check_vlle(false)
}
#[test]
fn khudaida_vlle_declaration_and_interior_volume() {
    check_vlle(true)
}
fn check_vlle(ionic: bool) {
    let (model, feed, t, p, guesses) = if ionic {
        let Some(model) = vlle::try_khudaida() else {
            return;
        };
        (
            model,
            vec![
                0.646925133827633,
                0.07045345803743744,
                0.22564721508764596,
                0.028487096523641797,
                0.028487096523641797,
            ],
            293.15,
            3329.,
            [
                vec![0.8, 0.05, 0.05, 0.05, 0.05],
                vec![0.2, 0.1, 0.6998, 0.0001, 0.0001],
                vec![0.613, 0.225, 0.162],
            ],
        )
    } else {
        (
            vlle::c4(),
            vec![0.5, 0.5],
            298.15,
            3200.,
            [
                vec![0.99936, 0.00064],
                vec![0.31960, 0.68040],
                vec![0.98, 0.02],
            ],
        )
    };
    let mut a = inputs(&model, feed);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Free(Some(p));
    let [mut l1, mut l2, v] = std::array::from_fn(|i| {
        let mut ph = phase(
            if i == 2 { Vapor } else { Liquid },
            if i == 2 { AmountKind::Pinned(0.) } else { Free },
            &(0..guesses[i].len()).collect::<Vec<_>>(),
        );
        ph.name = format!("branch{i}");
        ph.composition_guess = guesses[i].clone();
        ph
    });
    if ionic {
        // Row 7 uses the independently declared 1 bar settler as a
        // liquid start. A cold bubble start loses the organic branch.
        let mut tp = a.clone();
        tp.specification.pressure = Intensive::Fixed(1e5);
        let liquids = solved(&compile(
            &model,
            DeclaredTopology::new(l1.clone(), vec![l2.clone()]).unwrap(),
            tp,
        ));
        for (ph, f) in [&mut l1, &mut l2]
            .into_iter()
            .zip(&liquids.state.as_ref().unwrap().phases)
        {
            ph.composition_guess = f.composition.clone();
            ph.packing_guess = Some(f.eta);
        }
    }
    let c = compile(
        &model,
        DeclaredTopology::new(l1, vec![l2, v]).unwrap(),
        a.clone(),
    );
    let seed = solved(&c);
    let at = seed.state.as_ref().unwrap();
    let f = &at.phases;
    assert_eq!(f[2].amount, 0.);
    assert!(f[0].amount > 0. && f[1].amount > 0.);
    let mu = |p: usize, i: usize| {
        (f[p].composition[i] / f[p].volume).ln() + f[p].derivative.gradient[i + 2]
    };
    for i in 0..guesses[2].len() {
        for j in 1..3 {
            assert!((mu(0, i) - mu(j, i)).abs() < 1e-10);
        }
    }
    if ionic {
        assert!((at.pressure / 3329.3547094350206 - 1.).abs() < 1e-10);
        assert_eq!(&f[2].composition[3..], &[0., 0.]);
        assert!((mu(0, 3) + mu(0, 4) - mu(1, 3) - mu(1, 4)).abs() < 1e-10);
        for l in &f[..2] {
            assert!((l.composition[3] - l.composition[4]).abs() < 1e-12);
        }
    }
    let amounts = [0.4, 0.4, 0.2];
    let mut volume = 0.;
    a.feed.values.fill(0.);
    for (ph, n) in f.iter().zip(amounts) {
        for (b, x) in a.feed.values.iter_mut().zip(&ph.composition) {
            *b += n * x;
        }
        volume += n * ph.volume;
    }
    a.specification.targets = vec![(TargetKind::Volume, TargetValue::Extensive(volume))];
    let mut phases = c.phases().to_vec();
    for (ph, r) in phases.iter_mut().zip(f) {
        ph.amount = Free;
        ph.composition_guess = ph.support.iter().map(|&i| r.composition[i]).collect();
        ph.packing_guess = Some(r.eta);
    }
    let topology = DeclaredTopology::new(phases.remove(0), phases).unwrap();
    let tv = compile(&model, topology, a.clone());
    let mut coords = vec![];
    for ((p, f), n) in tv.phases().iter().zip(f).zip(amounts) {
        coords.extend(p.support.iter().map(|&i| f.composition[i].ln()));
        coords.extend([n, f.eta.ln()]);
    }
    coords.push(at.pressure);
    coords.extend_from_slice(&at.point[c.layout().primal_size()..]);
    let reference = try_solve_compiled(
        &tv,
        &StartPoint::coordinates(coords),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(
        reference.success,
        "TV reference ionic={ionic} {:?} {}",
        reference.failure, reference.residual_norm
    );
    eprintln!(
        "VLLE ionic={ionic} bubble={} TV residual={}",
        at.pressure, reference.residual_norm
    );
    let d = search(&model, &a, &Default::default());
    let s = assert_checked(&d);
    let result = s.state.as_ref().unwrap();
    assert!((result.pressure / at.pressure - 1.).abs() < 1e-10);
    assert_eq!(result.phases.len(), 3);
    for (r, n) in f.iter().zip(amounts) {
        let found = result
            .phases
            .iter()
            .find(|q| (q.volume / r.volume - 1.).abs() < 1e-10)
            .unwrap();
        assert!((found.amount / n - 1.).abs() < 1e-10);
    }
    if !ionic {
        // F9.7. A manufactured A <=> B law makes the C4 plane stationary.
        // Only total moles remain conserved. U and V determine the other
        // two amounts. The second thermal reference follows from the law.
        use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
        use epcsaft_eq::{layout::RowKind, rows};
        let complete = thermal(&model);
        let mut record = complete.thermochemistry().unwrap().clone();
        record.component_intervals[1].clear();
        let reacting = HelmholtzModel::with_options(
            complete.parameters().clone(),
            vec![],
            Some(record),
            Default::default(),
        )
        .unwrap();
        let mut input = a.clone();
        input.reactions.push(ReactionSpec {
            name: "manufactured A=B".into(),
            stoichiometry: vec![-1., 1.],
            law: ReactionLaw::EquilibriumConstant((mu(0, 1) - mu(0, 0)).exp()),
            reference: None,
        });
        input.specification.temperature = Intensive::Free(Some(t));
        input.specification.pressure = Intensive::Free(Some(at.pressure));
        input
            .specification
            .targets
            .push((TargetKind::InternalEnergy, TargetValue::Extensive(0.)));
        let probe = compile(&reacting, tv.topology().clone(), input.clone());
        assert_eq!(probe.rank(), 1);
        let mut y = reference.coordinates()[..tv.layout().primal_size() - 1].to_vec();
        y.extend([t, at.pressure, 0.]);
        let eval = rows::evaluate(&probe, &y).unwrap();
        let k = probe
            .layout()
            .rows()
            .iter()
            .position(|r| r.kind == RowKind::InternalEnergy)
            .unwrap();
        let energy = eval.values[k] * probe.feed_total() * R * t;
        input.specification.targets[1].1 = TargetValue::Extensive(energy);
        let uv = compile(&reacting, tv.topology().clone(), input.clone());
        let inv = try_solve_compiled(
            &uv,
            &StartPoint::coordinates(y),
            &mut PounceBackend,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert!(
            inv.success,
            "invariant residual={} failure={:?} rows={:?}",
            inv.residual_norm, inv.failure, inv.raw_residuals
        );
        let recovered = inv.state.as_ref().unwrap();
        eprintln!(
            "isomerization rank={} T={} P={} residual={}",
            uv.rank(),
            recovered.temperature,
            recovered.pressure,
            inv.residual_norm
        );
        assert!((recovered.temperature / t - 1.).abs() < 1e-10);
        assert!((recovered.pressure / at.pressure - 1.).abs() < 1e-10);
        for (p, n) in recovered.phases.iter().zip(amounts) {
            assert!((p.amount / n - 1.).abs() < 1e-10);
        }
        let verified = discover_from(
            &mut PounceBackend,
            &uv,
            Some(&inv),
            &Default::default(),
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert_checked(&verified);
        input.specification.temperature = Intensive::Free(Some(t + 1.));
        input.specification.pressure = Intensive::Free(Some(at.pressure * 1.01));
        let outer = search(&reacting, &input, &Default::default());
        eprintln!(
            "F9 outer points {:?} failures {:?} roles {:?}",
            outer.outer_points, outer.failures, outer.declaration_roles
        );
        let found = assert_checked(&outer);
        let recovered = found.state.as_ref().unwrap();
        assert_eq!(recovered.phases.len(), 3);
        assert!((recovered.temperature / t - 1.).abs() < 1e-10);
        assert!((recovered.pressure / at.pressure - 1.).abs() < 1e-10);
        for (r, n) in f.iter().zip(amounts) {
            let q = recovered
                .phases
                .iter()
                .find(|q| (q.volume / r.volume - 1.).abs() < 1e-10)
                .unwrap();
            assert!((q.amount / n - 1.).abs() < 1e-10);
        }
        eprintln!(
            "F9 outer residual={} trials={}",
            found.residual_norm, outer.trial_invocations
        );
        let budget = outer.trial_invocations - 1;
        let stopped = search(
            &reacting,
            &input,
            &StabilityOptions {
                trial_budget: Some(budget),
                ..Default::default()
            },
        );
        assert_eq!(stopped.trial_invocations, budget);
        assert!(!stopped.completed() && stopped.declaration().is_err());
        assert!(!stopped.rounds.last().unwrap().completed);
        assert!(stopped.candidate.as_ref().unwrap().success);
    }
    if ionic {
        // Numerical precipitation check only. Set ln K to ln IAP on this
        // solved plane, then add a known salt excess to the same inventory.
        a.specification.pressure = Intensive::Fixed(at.pressure);
        a.specification.targets.clear();
        a.source_reference = Some(NeutralReference {
            solvent_index: Some(0),
            solute_molality_ratios: vec![0., 1., 1., 1., 1.],
            standard_molality_mol_per_kg: 1.,
            species_reference: vec![],
        });
        a.solids.push(SolidSpec {
            cage: None,
            dissolution: ReactionSpec {
                name: "manufactured".into(),
                stoichiometry: vec![0., 0., 0., 1., 1.],
                law: ReactionLaw::EquilibriumConstant(1.),
                reference: Some(ReactionReference {
                    reference_pressure_pa: Some(at.pressure),
                    source_basis: ReferenceSourceBasis::CommonMolalityInfiniteDilution,
                }),
            },
            amount: AmountKind::Pinned(0.),
            molar_volume_m3_per_mol: 2.71e-5,
            pressure_min_pa: None,
            pressure_max_pa: None,
        });
        let probe = compile(&model, tv.topology().clone(), a.clone());
        let mut y = reference.coordinates().to_vec();
        y.remove(tv.layout().primal_size() - 1);
        let center = try_solve_compiled(
            &probe,
            &StartPoint::coordinates(y.clone()),
            &mut PounceBackend,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert!(
            center.success,
            "probe {:?} {}",
            center.failure, center.residual_norm
        );
        let k = center.solid_candidate.unwrap().rows[0].affinity.exp();
        let excess = 0.01;
        a.feed.values[3] += excess;
        a.feed.values[4] += excess;
        a.solids[0].amount = Free;
        a.solids[0].dissolution.law = ReactionLaw::EquilibriumConstant(k);
        let joint = compile(&model, tv.topology().clone(), a.clone());
        y.insert(joint.solids()[0].column.unwrap(), excess);
        let independent = try_solve_compiled(
            &joint,
            &StartPoint::coordinates(y),
            &mut PounceBackend,
            &mut DriverLimits::default(),
        )
        .unwrap();
        assert!(
            independent.success,
            "joint reference {:?} {}",
            independent.failure, independent.residual_norm
        );
        let d = search(&model, &a, &Default::default());
        let found = assert_checked(&d);
        assert_eq!(found.compiled.phases().len(), 3);
        let n = found.solid_candidate.as_ref().unwrap().rows[0].amount_mol;
        eprintln!("joint salt={n} residual={}", found.residual_norm);
        // Drop one fluid at a time. Each reduced feed has its own declared
        // reference and the same salt law on the coexisting plane.
        for j in [1, 2] {
            let mut input = a.clone();
            for (i, b) in input.feed.values.iter_mut().enumerate() {
                *b = amounts[0] * f[0].composition[i]
                    + amounts[j] * f[j].composition[i]
                    + excess * input.solids[0].dissolution.stoichiometry[i];
            }
            let topology =
                DeclaredTopology::new(tv.phases()[0].clone(), vec![tv.phases()[j].clone()])
                    .unwrap();
            let cell = compile(&model, topology, input.clone());
            let mut point = vec![];
            for i in [0, j] {
                point.extend(
                    tv.phases()[i]
                        .support
                        .iter()
                        .map(|&k| f[i].composition[k].ln()),
                );
                point.extend([amounts[i], f[i].eta.ln()]);
            }
            point.push(excess);
            point.extend_from_slice(
                &independent.coordinates()[joint.layout().primal_size()..]
                    [..cell.layout().unknown_count() - cell.layout().primal_size()],
            );
            let declared = try_solve_compiled(
                &cell,
                &StartPoint::coordinates(point),
                &mut PounceBackend,
                &mut DriverLimits::default(),
            )
            .unwrap();
            assert!(
                declared.success,
                "subset {j} {:?} {} {:?}",
                declared.failure, declared.residual_norm, declared.raw_residuals
            );
            let discovered = search(&model, &input, &Default::default());
            let state = assert_checked(&discovered);
            eprintln!(
                "subset {j} residual={} salt={} phases={}",
                state.residual_norm,
                state.solid_candidate.as_ref().unwrap().rows[0].amount_mol,
                state.compiled.phases().len()
            );
            assert_eq!(state.compiled.phases().len(), 2);
            assert!(
                (state.solid_candidate.as_ref().unwrap().rows[0].amount_mol / excess - 1.).abs()
                    < 1e-10
            );
            for phase in &declared.state.as_ref().unwrap().phases {
                let q = state
                    .state
                    .as_ref()
                    .unwrap()
                    .phases
                    .iter()
                    .find(|q| (q.volume / phase.volume - 1.).abs() < 1e-10)
                    .unwrap();
                assert!((q.amount / phase.amount - 1.).abs() < 1e-10);
            }
        }
        assert!((n / excess - 1.).abs() < 1e-10);
        for (r, n) in f.iter().zip(amounts) {
            let q = found
                .state
                .as_ref()
                .unwrap()
                .phases
                .iter()
                .find(|q| (q.volume / r.volume - 1.).abs() < 1e-10)
                .unwrap();
            assert!((q.amount / n - 1.).abs() < 1e-10);
        }
    }
}
#[test]
fn unconfirmed_neutral_keeps_vapor_after_liquid_branch_refusal() {
    let (m, a) = light_electrolyte();
    let d = search(&m, &a, &Default::default());
    let r = &d.rounds[0];
    for kind in [Liquid, Vapor] {
        assert!(r.witnesses().any(|t| t.phase.kind == kind
            && t.phase.support == [0, 1]
            && t.quantities["density_side"] == 0.));
    }
    let failed = &d.declarations[1];
    assert_eq!(failed.compiled.phases()[1].name, "L2");
    assert!(
        matches!(&failed.failure, Some(DeclaredError::InvalidInput(reason))
            if reason == "density outside anchored branch" || reason.starts_with("liquid branch not admitted"))
    );
    assert!(
        d.completed(),
        "{:?}: {} {:?}",
        d.termination,
        d.message,
        failed.failure
    );
    assert_eq!(d.termination, DiscoveryTermination::AdmittedSplit);
    assert!(d.rounds[d.final_round.unwrap()].no_descent_in_trial_set);
    let best = d.candidate.unwrap();
    assert!(best.success);
    assert_eq!(best.compiled.phases()[1].name, "V2");
    let margin = r
        .witnesses()
        .find_map(|t| t.quantities.get("addition_gibbs_estimate_over_rt_mol"))
        .unwrap();
    assert!(best.objective < d.declarations[0].objective - margin);
    let phases = &best.state.unwrap().phases;
    for (i, n) in a.feed.values.iter().enumerate() {
        assert!(
            (phases
                .iter()
                .map(|p| p.amount * p.composition[i])
                .sum::<f64>()
                - n)
                .abs()
                < a.policy.tolerances.row
        );
    }
    let mut liquid = phase(Liquid, Free, &[0, 1, 2, 3]);
    liquid.name = "L1".into();
    let mut vapor = phase(Vapor, Free, &[0, 1]);
    vapor.name = "V2".into();
    let reference = solved(&compile(
        &m,
        DeclaredTopology::new(liquid, vec![vapor]).unwrap(),
        a,
    ));
    assert_eq!(phases.len(), 2);
    // As in the binary VLE replay, compare relative density and absolute mole fractions.
    for (p, q) in phases.iter().zip(&reference.state.unwrap().phases) {
        assert!((p.composition[2] - p.composition[3]).abs() < 1e-10);
        assert!((q.volume / p.volume - 1.).abs() < 1e-10);
        for (x, y) in p.composition.iter().zip(&q.composition) {
            assert!((x - y).abs() < 1e-10);
        }
    }
}

// The light neutral is supercritical at the trial endpoint. The split
// enriches the vapor in the condensing neutral, where branch admission matters.
fn light_electrolyte() -> (HelmholtzModel, DeclaredInputs) {
    let m = model(&[0, 0, 1, -1]);
    let mut a = inputs(&m, vec![1., 0.05, 0.01, 0.01]);
    a.specification.temperature = Intensive::Fixed(380.);
    a.specification.pressure = Intensive::Fixed(1e6);
    (m, a)
}
#[test]
fn neutral_addition_budget_and_charged_trial_refusals() {
    let (m, a) = light_electrolyte();
    let d = search(
        &m,
        &a,
        &StabilityOptions {
            declaration_budget: Some(2),
            ..Default::default()
        },
    );
    assert_eq!(d.declaration_invocations, 2);
    assert_eq!(d.declarations[1].compiled.phases()[1].name, "L2");
    assert!(!d.declarations[1].success);
    assert_eq!(d.termination, DiscoveryTermination::Incomplete);
    assert_eq!(
        d.message,
        "resolved descent with declaration budget or work allowance exhausted"
    );
    assert!(d.rounds[0].trials.iter().any(|t| t.phase.support.len() == 4
        && !t.resolved_descent
        && t.message == "sole stable start root outside the condensed domain"));
    let refused = discover_phases(
        &mut PounceBackend,
        &m,
        &a,
        &StabilityOptions {
            trials: Some(vec![phase(Vapor, Free, &[0, 1, 2, 3])]),
            ..Default::default()
        },
        &mut DriverLimits::default(),
    );
    assert!(
        matches!(refused, Err(DeclaredError::InvalidInput(reason)) if reason == "inadmissible charged trial")
    );
}
#[test]
fn resolved_vapor_side_needs_one_addition() {
    let (m, mut a) = light_electrolyte();
    a.feed.values[1] = 0.001;
    let d = search(&m, &a, &Default::default());
    for kind in [Liquid, Vapor] {
        assert!(d.rounds[0].witnesses().any(|t| t.phase.kind == kind
            && t.phase.support == [0, 1]
            && t.quantities["density_side"] == -1.));
    }
    assert_eq!(d.termination, DiscoveryTermination::AdmittedSplit);
    assert_eq!(d.declaration_invocations, 2);
    assert_eq!(d.declarations[1].compiled.phases()[1].kind, Vapor);
}
