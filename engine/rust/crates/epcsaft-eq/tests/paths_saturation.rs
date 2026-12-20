//! Gross methane/ethane and the native MEA bubble fixture.
use epcsaft_eq::{driver::*, nlp::*, pure_saturation::*};
use epcsaft_props::{
    HelmholtzModel,
    surface::{ParameterDocument, ParameterEntry, build_parameters},
};
fn fluid(n: usize) -> HelmholtzModel {
    let mut d = ParameterDocument {
        component_ids: (0..n).map(|i| format!("s{i}")).collect(),
        base_choice: "pc-saft".into(),
        association_choice: "none".into(),
        polar_choice: "none".into(),
        electrolyte_choice: "none".into(),
        permittivity_choice: "none".into(),
        ..Default::default()
    };
    for i in 0..n {
        let mut add = |field: &str, magnitude: f64, unit: &str| {
            d.entries.push(ParameterEntry {
                field: field.into(),
                identity: format!("{field}/{i}"),
                index: vec![i],
                magnitude,
                unit: unit.into(),
            })
        };

        add("charge_number", 0., "elementary-charge");
        add("segment_count", [1., 1.6069][i], "dimensionless");
        add("sigma_constant", [3.7039, 3.5206][i], "angstrom");
        add("dispersion_energy_over_k", [150.03, 191.42][i], "kelvin");
        add("molar_mass", [16.04, 30.07][i], "gram / mole");
    }
    if n == 2 {
        d.entries.push(ParameterEntry {
            field: "k_ij".into(),
            index: vec![1, 0],
            identity: "k10".into(),
            magnitude: 0.,
            unit: "dimensionless".into(),
        });
    }
    HelmholtzModel::new(build_parameters(&d).unwrap(), vec![]).unwrap()
}
#[test]
fn methane() {
    let m = fluid(1);
    let w = &mut DriverLimits::default();
    let b = &mut PounceBackend;
    let tc = pure_critical_temperature(b, &m, w).unwrap();
    eprintln!("tc={tc}");
    assert!((tc - 191.40058128833417).abs() < 1e-9);
    let s = pure_saturation_pressure(b, &m, 150., w).unwrap();
    eprintln!(
        "sat={} rho={},{} slope={} second={} condition={} norm={} correction={:?} floor={:?}",
        s.pressure,
        s.liquid_density,
        s.vapor_density,
        s.dp_dt(),
        s.d2p_dt2(),
        s.tangent_condition,
        s.central.residual_norm,
        s.central.correction,
        s.central.correction_floor
    );
    let c = &s.central.compiled;
    let state = epcsaft_eq::sensitivity::QualifiedState::new(c, s.central.coordinates());
    let estimates = epcsaft_eq::sensitivity::equilibrium_numerical_estimates(&state).unwrap();
    assert!(estimates.wider_residual_available);
    assert_ne!(estimates.residual, s.central.raw_residuals);
    assert!(
        estimates
            .residual
            .iter()
            .all(|x| x.abs() <= c.inputs().policy.tolerances.row)
    );
    let inv = pure_saturation_temperature(b, &m, s.pressure, w).unwrap();
    eprintln!("inv={}", inv.temperature);
    assert!((inv.temperature / 150. - 1.).abs() < 1e-11);
    assert!((s.dp_dt() / inv.dp_dt() - 1.).abs() < 1e-11);
    assert!((s.d2p_dt2() / inv.d2p_dt2() - 1.).abs() < 1e-10);
    let h = |rho| {
        m.state(150., rho, &[1.], true, Default::default())
            .unwrap()
            .caloric(epcsaft_props::PropertyObservable::ResidualEnthalpy)
            .unwrap()
    };
    let clap = (h(s.vapor_density) - h(s.liquid_density))
        / (150. * (1. / s.vapor_density - 1. / s.liquid_density));
    assert!((s.dp_dt() / clap - 1.).abs() < 1e-10);
}
#[test]
fn certification() {
    let m = fluid(1);
    let w = &mut DriverLimits::default();
    let b = &mut PounceBackend;
    let fit =
        epcsaft_eq::superancillary::build_superancillary(b, &m, 140., 165., 1e-10, w).unwrap();
    eprintln!(
        "intervals={} refs={} errors={:?}",
        fit.interval_count(),
        fit.reference_count,
        fit.combined
    );
    assert!(fit.combined.iter().all(|v| *v <= 1e-10));
    let s = pure_saturation_pressure(b, &m, 150., w).unwrap();
    let v = fit.at_temperature(150.).unwrap();
    assert!((s.pressure / v.pressure - 1.).abs() < 1e-10);
    assert!((s.liquid_density / v.liquid_density - 1.).abs() < 1e-10);
    assert!((s.vapor_density / v.vapor_density - 1.).abs() < 1e-10);
    assert!((fit.temperature_at_pressure(s.pressure).unwrap() / 150. - 1.).abs() < 1e-10);
    assert!(
        fit.at_temperature(139.).is_none()
            && fit.at_temperature(166.).is_none()
            && fit.temperature_at_pressure(0.).is_none()
    );
}
use AmountKind::{Free, Pinned};
use PhaseKind::{Liquid, Vapor};
use epcsaft_eq::{
    characteristic::{ContinuationOptions, ContinuationStop},
    compile::*,
    continuation::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    problem::*,
    source::*,
};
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
fn compile(m: &HelmholtzModel, topology: DeclaredTopology, a: DeclaredInputs) -> CompiledSystem {
    compile_declared(
        &CompiledModel::Helmholtz(m.clone()),
        &DeclaredProblem::new(topology, a).unwrap(),
    )
    .unwrap()
}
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
fn reactive() -> CompiledSystem {
    reactive_model(mea())
}
fn reactive_model(m: HelmholtzModel) -> CompiledSystem {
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
    let mut l = phase(Liquid, Free, &[0, 1, 2, 3, 4, 5, 6, 7, 8]);
    l.composition_guess = numbers("v2.composition_guess");
    let mut v = phase(Vapor, Pinned(0.), &[0, 1, 2]);
    v.composition_guess = numbers("v4.composition_guess");
    let topology = DeclaredTopology::new(l, vec![v]).unwrap();
    compile(&m, topology, a)
}
fn bubble(m: &HelmholtzModel, t: f64) -> CompiledSystem {
    let mut a = inputs(m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(t);
    a.specification.pressure = Intensive::Free(None);
    compile(m, vle(2, Pinned(0.)), a)
}
fn options() -> ContinuationOptions {
    ContinuationOptions {
        initial_step: 0.1,
        minimum_step: 1e-6,
        max_steps: 300,
        max_retries_per_step: 10,
        envelope_max_log_step: 0.05,
        envelope_straddle: 0.01,
    }
}
#[test]
fn paths() {
    let m = fluid(2);
    let c = bubble(&m, 180.);
    let r = continue_equilibrium(
        &mut PounceBackend,
        &c,
        &bubble(&m, 182.),
        &[],
        options(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "path {:?} {:?} steps {} pressures {:?}",
        r.stop,
        r.failure,
        r.states.len(),
        r.states
            .iter()
            .map(|r| r.state.as_ref().unwrap().pressure)
            .collect::<Vec<_>>()
    );
    assert_eq!(r.stop, ContinuationStop::ReachedTarget);
    let endpoint = r.states.last().unwrap().state.as_ref().unwrap();
    assert_eq!(endpoint.temperature, 182.);
    assert!(
        r.states
            .windows(2)
            .all(|p| p[0].state.as_ref().unwrap().pressure < p[1].state.as_ref().unwrap().pressure)
    );
    let m = HelmholtzModel::new(
        m.parameters().clone(),
        vec![epcsaft_props::ActiveParameter {
            family: epcsaft_props::ParameterFamily::DispersionEnergyOverK,
            indices: vec![0],
        }],
    )
    .unwrap();
    let c = bubble(&m, 180.);
    let r = continue_equilibrium(
        &mut PounceBackend,
        &c,
        &c,
        &[151.],
        options(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "parameter path {:?} {:?} steps {} pressures {:?}",
        r.stop,
        r.failure,
        r.states.len(),
        r.states
            .iter()
            .map(|r| r.state.as_ref().unwrap().pressure)
            .collect::<Vec<_>>()
    );
    assert!(r.success());
    let target = m.with_active_values(&[151.]).unwrap();
    let direct = bubble(&target, 180.);
    let point = epcsaft_eq::boundary::boundary_start(&direct).unwrap();
    let direct = continue_compiled(
        &direct,
        &point,
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(direct.success);
    assert!(
        (r.states.last().unwrap().state.as_ref().unwrap().pressure
            / direct.state.unwrap().pressure
            - 1.)
            .abs()
            < 1e-11
    );
}
#[test]
fn source() {
    let c = reactive();
    let w = &mut DriverLimits::default();
    let r = recover_from_source(&mut PounceBackend, &c, w)
        .unwrap()
        .unwrap();
    eprintln!(
        "recovery success={} work={:?} at={:?} failure={:?}",
        r.success,
        w.consumed,
        r.state.as_ref().map(|a| (a.temperature, a.pressure)),
        r.failure
    );
    assert!(r.success);
    assert!((r.state.unwrap().pressure - 6483.9064166368).abs() < 1e-5);
}
struct Fault(usize, usize);
impl NlpBackend for Fault {
    fn solve(
        &mut self,
        problem: std::rc::Rc<std::cell::RefCell<dyn NlpProblem>>,
        start: &Start,
        options: &Options,
    ) -> Result<SolveOutcome, DriverDefect> {
        self.0 += 1;
        if self.0 < self.1 {
            return PounceBackend.solve(problem, start, options);
        }
        Err(DriverDefect {
            cause: Cause::MissingSlack(2),
            evidence: Box::default(),
        })
    }
}
#[test]
fn first_defect() {
    let mut b = Fault(0, 1);
    let mut w = DriverLimits::default();
    assert!(matches!(
        pure_saturation_pressure(&mut b, &fluid(1), 150., &mut w),
        Err(DeclaredError::DriverDefect(_))
    ));
    assert_eq!(b.0, 1);
    let mut b = Fault(0, 1);
    let mut w = DriverLimits::default();
    assert!(matches!(
        recover_from_source(&mut b, &reactive(), &mut w),
        Err(DeclaredError::DriverDefect(_))
    ));
    assert_eq!(b.0, 1);
    let mut b = Fault(0, 2);
    let mut w = DriverLimits::default();
    assert!(matches!(
        recover_from_source(&mut b, &bubble(&fluid(2), 180.), &mut w),
        Err(DeclaredError::DriverDefect(_))
    ));
    assert_eq!((b.0, w.consumed.attempts), (2, 2));
}
#[test]
fn envelope() {
    use epcsaft_eq::layout::{Condition, EnvelopeCoordinate};
    let m = fluid(2);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Free(Some(180.));
    a.specification.pressure = Intensive::Free(Some(1.6e6));
    let c = compile_special(
        &CompiledModel::Helmholtz(m),
        &vle(2, Pinned(0.)),
        &a,
        &Condition::Envelope {
            coordinate: EnvelopeCoordinate::LogTemperature,
            target: 180_f64.ln(),
        },
    )
    .unwrap();
    let r = epcsaft_eq::envelope::trace_envelope(
        &mut PounceBackend,
        &c,
        options(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "envelope {:?} count={} attempts={} retries={} cause={:?} endpoint={:?} critical={:?} failure={:?}",
        r.stop,
        r.states.len(),
        r.attempts,
        r.retries,
        r.cause,
        r.states.last().map(|s| {
            let a = s.state.as_ref().unwrap();
            (a.temperature, a.pressure, s.compiled.condition())
        }),
        r.critical_points
            .iter()
            .map(|s| (
                s.success,
                s.state.as_ref().map(|s| (s.temperature, s.pressure)),
                s.failure.as_ref()
            ))
            .collect::<Vec<_>>(),
        r.failure
    );
    assert_eq!(r.stop, ContinuationStop::ReachedTarget);
    assert_eq!(r.critical_points.len(), 1);
    let crit = r.critical_points[0].state.as_ref().unwrap();
    assert!((crit.temperature - 265.9667440343549).abs() < 1e-8);
    assert!((crit.pressure - 6842019.677409215).abs() < 0.1);
    assert!(
        (r.states.last().unwrap().state.as_ref().unwrap().temperature - 232.31429972874673).abs()
            < 1e-8
    );
}
#[test]
fn association_gradient_replay_resolves_mea_loading() {
    use epcsaft_eq::loading::*;
    let c = reactive();
    let mut initial = c.n_feed().to_vec();
    initial[0] = 0.;
    let mut direction = vec![0.; initial.len()];
    direction[0] = 1.;
    let search = SaturationSearch {
        affine: AffineLoading {
            initial,
            direction,
            lower: 0.105,
            upper: 0.115,
            seed: 0.11,
            pressure_pa: 6483.9064166368,
        },
        grid: vec![0.105, 0.115],
        loading_cap: None,
    };
    let r = search_loading(
        &mut PounceBackend,
        &c,
        &search,
        &mut DriverLimits::default(),
    )
    .unwrap();

    assert!(r.complete && r.unresolved.is_empty() && r.rejected.is_empty());
    assert_eq!(r.nodes.len(), 2);
    assert!(r.nodes[0].mismatch < -r.nodes[0].pressure_error);
    assert!(r.nodes[1].mismatch > r.nodes[1].pressure_error);
    let candidate = &r.candidates[r.accepted.unwrap()];
    let j = candidate
        .state
        .compiled
        .layout()
        .column(epcsaft_eq::layout::Coordinate::Loading)
        .unwrap();
    assert!(candidate.admitted && candidate.radius[j].is_finite());
    assert!((candidate.loading - search.affine.seed).abs() <= candidate.radius[j]);
}
#[test]
fn unavailable_reference_action_keeps_mea_state() {
    use epcsaft_eq::sensitivity::*;
    let m = HelmholtzModel::new(
        mea().parameters().clone(),
        vec![epcsaft_props::ActiveParameter {
            family: epcsaft_props::ParameterFamily::DispersionEnergyOverK,
            indices: vec![0],
        }],
    )
    .unwrap();
    let c = reactive_model(m);
    let start = epcsaft_eq::boundary::boundary_start(&c).unwrap();
    let r =
        continue_compiled(&c, &start, &mut PounceBackend, &mut DriverLimits::default()).unwrap();
    assert!(r.success);
    let q = QualifiedState::new(&c, r.coordinates());
    let direction = SolvedStateActionDirection {
        active_parameters: vec![1.],
        ..Default::default()
    };
    let pressure = SolvedStateObservable::new(SolvedStateObservableKind::Pressure);
    // The infinite-dilution reference supplies at most two parameter actions.
    let result = solved_state_actions(&q, &[pressure], &vec![direction; 3]).unwrap();
    let value = &result.results[0];
    assert_eq!(value.status, SolvedStateActionStatus::ReferenceUnavailable);
    assert_eq!(value.value, Some(r.state.as_ref().unwrap().pressure));
    assert!(value.action.is_none());
}
#[test]
fn loading() {
    use epcsaft_eq::loading::*;
    let m = fluid(2);
    let mut a = inputs(&m, vec![1., 0.37]);
    a.specification.temperature = Intensive::Fixed(180.);
    a.specification.pressure = Intensive::Free(None);
    let c = compile(&m, vle(2, Pinned(0.)), a);
    let start = epcsaft_eq::boundary::boundary_start(&c).unwrap();
    let fixed =
        continue_compiled(&c, &start, &mut PounceBackend, &mut DriverLimits::default()).unwrap();
    assert!(fixed.success);
    let pressure_pa = fixed.state.as_ref().unwrap().pressure;
    let search = SaturationSearch {
        affine: AffineLoading {
            initial: vec![1., 0.],
            direction: vec![0., 1.],
            lower: 0.25,
            upper: 0.5,
            seed: 0.37,
            pressure_pa,
        },
        grid: vec![0.25, 0.30, 0.35, 0.40, 0.45, 0.5],
        loading_cap: None,
    };
    let r = search_loading(
        &mut PounceBackend,
        &c,
        &search,
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "loading nodes={:?} accepted={:?} P={pressure_pa} roots={:?} unresolved={:?}",
        r.nodes
            .iter()
            .map(|n| (n.loading, n.mismatch, n.slope))
            .collect::<Vec<_>>(),
        r.accepted,
        r.candidates.iter().map(|c| c.loading).collect::<Vec<_>>(),
        r.unresolved
    );
    assert_eq!(r.accepted, Some(0));
    assert!((r.candidates[0].loading - 0.37).abs() < 1e-10);
}

#[test]
fn pure_envelope() {
    use epcsaft_eq::layout::{Condition, EnvelopeCoordinate};
    let m = fluid(1);
    let mut a = inputs(&m, vec![1.]);
    a.specification.temperature = Intensive::Free(Some(180.));
    a.specification.pressure = Intensive::Free(Some(3e6));
    let c = compile_special(
        &CompiledModel::Helmholtz(m),
        &vle(1, Pinned(0.)),
        &a,
        &Condition::Envelope {
            coordinate: EnvelopeCoordinate::LogTemperature,
            target: 180_f64.ln(),
        },
    )
    .unwrap();
    let r = epcsaft_eq::envelope::trace_envelope(
        &mut PounceBackend,
        &c,
        options(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "pure envelope {:?} count={} last={:?} critical={:?} failure={:?}",
        r.stop,
        r.states.len(),
        r.states
            .last()
            .map(|p| p.state.as_ref().unwrap().temperature),
        r.critical_points
            .iter()
            .map(|s| (s.success, s.failure.as_ref()))
            .collect::<Vec<_>>(),
        r.failure
    );
    eprintln!(
        "last gap = {:?}",
        r.states.last().map(|s| {
            let a = s.state.as_ref().unwrap();
            (a.phases[1].volume / a.phases[0].volume).ln()
        })
    );
    assert_eq!(r.stop, ContinuationStop::CriticalEndpoint);
    let at = r.states.last().unwrap().state.as_ref().unwrap();
    let gap = (at.phases[1].volume / at.phases[0].volume).ln();
    let w = epcsaft_core::numerical_policy::DENSITY_ANCHOR_LOG_WINDOW.value;
    assert!(gap > 2. * w && gap <= 4. * w);
    assert!(
        (r.critical_points[0].state.as_ref().unwrap().temperature - 191.40058128833417).abs()
            < 1e-9
    );
}

#[test]
fn spinodal_path() {
    use epcsaft_eq::layout::{Condition, Coordinate};
    let m = fluid(2);
    let cell = |t| {
        let mut a = inputs(&m, vec![0.5, 0.5]);
        a.specification.temperature = Intensive::Fixed(t);
        a.specification.pressure = Intensive::Free(Some(4e6));
        compile_special(
            &CompiledModel::Helmholtz(m.clone()),
            &DeclaredTopology::new(phase(Liquid, Free, &[0, 1]), vec![]).unwrap(),
            &a,
            &Condition::Spinodal {
                density_guess: 4000.,
                mode_guess: vec![],
                density_nodes: (0..=80)
                    .map(|i| 100. * 200_f64.powf(i as f64 / 80.))
                    .collect(),
            },
        )
        .unwrap()
    };
    let c = cell(240.);
    let r = continue_equilibrium(
        &mut PounceBackend,
        &c,
        &cell(241.),
        &[],
        options(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    eprintln!(
        "spinodal {:?} count={} failure={:?}",
        r.stop,
        r.states.len(),
        r.failure
    );
    assert!(r.success());
    let at = r.states[0].state.as_ref().unwrap();
    assert!((1. / at.phases[0].volume - 4054.856203725969).abs() < 1e-7);
    let j = c.layout().column(Coordinate::Mode(0)).unwrap();
    assert!(r.states.windows(2).all(|p| {
        (j..j + 2)
            .map(|i| p[0].coordinates()[i] * p[1].coordinates()[i])
            .sum::<f64>()
            > 0.
    }));
}

#[test]
fn reactive_ph_survives_disappearance_in_the_tp_seed() {
    use epcsaft_props::{
        ThermochemistryRecord,
        ideal::{Anchor, Correlation, Form, Interval},
    };
    let tp = reactive();
    let interval = Interval {
        lower: 273.15,
        upper: 400.,
        lower_inclusive: true,
        upper_inclusive: true,
        correlation: Correlation {
            source_pressure: 1e5,
            form: Form::Polynomial(
                vec![40., 0.],
                Anchor {
                    t: 300.,
                    h: 0.,
                    s: 0.,
                },
            ),
        },
    };
    let mut thermal = ThermochemistryRecord {
        standard_pressure: 1e5,
        component_intervals: vec![vec![interval]; 3],
        formation_references: vec![],
    };
    thermal.component_intervals.resize(9, vec![]);
    let m = HelmholtzModel::with_options(
        mea().parameters().clone(),
        vec![],
        Some(thermal),
        Default::default(),
    )
    .unwrap();
    let mut a = tp.inputs().clone();
    // At 313.15 K the bubble pressure is only 6.48 kPa. The free-T
    // declaration must retain its two phase guesses even if TP loses V.
    a.specification.pressure = Intensive::Fixed(45000.);
    a.specification.temperature = Intensive::Free(Some(313.15));
    a.specification.targets = vec![(TargetKind::Enthalpy, TargetValue::Extensive(-1e5))];
    let mut v = tp.phases()[1].clone();
    v.amount = Free;
    let c = compile(
        &m,
        DeclaredTopology::new(tp.phases()[0].clone(), vec![v]).unwrap(),
        a,
    );
    let mut w = DriverLimits::default();
    let seed = epcsaft_eq::boundary::caloric_start(&mut PounceBackend, &c, &mut w).unwrap();
    assert!(w.consumed.attempts > 0);
    for f in c.layout().phases() {
        assert_eq!(seed.coordinates[f.amount.unwrap()], c.feed_total());
    }
}

#[test]
fn reactive_unavailable_parent_split_uses_feed_fugacities() {
    let tp = reactive();
    let mut a = tp.inputs().clone();
    a.specification.pressure = Intensive::Fixed(45000.);
    let topology = DeclaredTopology::new(
        phase(Liquid, Free, &(0..9).collect::<Vec<_>>()),
        vec![phase(Vapor, Free, &[0, 1, 2])],
    )
    .unwrap();
    let c = compile(&mea(), topology, a);
    let y = cold_start(&c).unwrap();
    let at = epcsaft_eq::rows::prepare_point(&c, &y, Default::default()).unwrap();
    assert_eq!(at.phases[1].amount, c.feed_total());
    // All six zero-feed products are seeded at 1/9 before normalization.
    assert!((at.phases[0].composition[3] - 1. / 15.).abs() < 1e-14);
    assert!((at.phases[1].composition.iter().sum::<f64>() - 1.).abs() < 1e-14);
}

#[test]
fn binary_tv_certifies_the_fixed_volume_lagrangian() {
    let m = fluid(2);
    let mut a = inputs(&m, vec![50., 50.]);
    a.specification.temperature = Intensive::Fixed(200.);
    a.specification.pressure = Intensive::Free(Some(2e6));
    // Volume of the C++ methane/ethane TP split at 200 K and 2 MPa.
    a.specification.targets = vec![(
        TargetKind::Volume,
        TargetValue::Extensive(0.021925941301811847),
    )];
    let mut l = phase(Liquid, Free, &[0, 1]);
    let mut v = phase(Vapor, Free, &[0, 1]);
    l.composition_guess = vec![0.3, 0.7];
    v.composition_guess = vec![0.88, 0.12];
    let c = compile(&m, DeclaredTopology::new(l, vec![v]).unwrap(), a);
    let r = solve_compiled(&c).unwrap();
    assert!(r.success && r.reduced_hessian_ok, "{:?}", r.failure);
    let at = r.state.unwrap();
    assert!((at.pressure / 2e6 - 1.).abs() < 1e-10);
    assert!((at.phases[1].amount - 26.19703063904784).abs() < 1e-8);
    assert!((r.reduced_hessian_minimum.unwrap() - 0.01568591462098343).abs() < 1e-10);
}

#[test]
fn volume_lever_and_ideal_speciation() {
    use epcsaft_eq::{
        boundary::{caloric_start, ideal_speciation},
        math::Matrix,
    };
    let x = ideal_speciation(
        &Matrix::new(1, 2, vec![1., 1.]).unwrap(),
        &[1.],
        &[0., 2_f64.ln()],
        &[0.5, 0.5],
    )
    .unwrap();
    assert!((x[0] / x[1] - 2.).abs() < 1e-6);
    assert!((x[0] + x[1] - 1.).abs() < 1e-6);
    let m = fluid(1);
    let sat = pure_saturation_pressure(&mut PounceBackend, &m, 150., &mut DriverLimits::default())
        .unwrap();
    let mut a = inputs(&m, vec![1.]);
    a.specification.temperature = Intensive::Fixed(150.);
    a.specification.pressure = Intensive::Free(Some(1e6));
    let volume = 0.65 / sat.liquid_density + 0.35 / sat.vapor_density;
    a.specification.targets = vec![(TargetKind::Volume, TargetValue::Extensive(volume))];
    let c = compile(&m, vle(1, Free), a);
    let start = caloric_start(&mut PounceBackend, &c, &mut DriverLimits::default()).unwrap();
    assert!((start.coordinates[c.layout().phases()[1].amount.unwrap()] - 0.35).abs() < 1e-11);
}

#[test]
fn single_feed_increment() {
    let m = fluid(2);
    let c = bubble(&m, 180.);
    let mut a = c.inputs().clone();
    a.feed.values[0] += 0.001;
    let target = compile(&m, vle(2, Pinned(0.)), a);
    let mut w = DriverLimits::default();
    let seed = continue_compiled(
        &c,
        &epcsaft_eq::boundary::boundary_start(&c).unwrap(),
        &mut PounceBackend,
        &mut w,
    )
    .unwrap();
    let corrected =
        epcsaft_eq::boundary::solve_from_feed_increment(&mut PounceBackend, &target, &seed, &mut w)
            .unwrap();
    assert!(corrected.result.success && corrected.branch_end.is_none());
    assert!(corrected.result.state.unwrap().pressure > seed.state.unwrap().pressure);
    assert_eq!(w.consumed.attempts, 2);
}

#[test]
fn api_ordered_saturation_starts() {
    let m = fluid(1);
    let mut a = inputs(&m, vec![1.]);
    a.specification.temperature = Intensive::Fixed(150.);
    a.specification.pressure = Intensive::Free(None);
    let c = compile(&m, vle(1, Pinned(0.)), a);
    let invalid = EquilibriumStart {
        temperature: Some(151.),
        ..Default::default()
    };
    let seeds = [
        invalid,
        EquilibriumStart::default(),
        EquilibriumStart::default(),
    ];
    let mut b = PounceBackend;
    let limited = solve_equilibrium_starts(
        &mut b,
        &c,
        &seeds,
        &EquilibriumWorkLimits {
            attempts: Some(1),
            ..Default::default()
        },
    )
    .unwrap();
    assert!(limited.budget_exhausted && limited.selected.is_none());
    assert_eq!(
        limited.causes[0],
        "initialization: invalid declared seed: temperature seed on a fixed temperature"
    );
    assert_eq!(limited.causes[1], "unattempted");
    let solved = solve_equilibrium_starts(&mut b, &c, &seeds, &Default::default()).unwrap();
    assert_eq!(solved.selected, Some(1), "{:?}", solved.causes);
    let r = solved.results[1].as_ref().unwrap();
    assert_eq!(r.attempts.len(), 1, "{:?}", r.attempts);
    assert_eq!(r.attempts[0].kind, AttemptKind::Newton);
    let reference =
        pure_saturation_pressure(&mut b, &m, 150., &mut DriverLimits::default()).unwrap();
    assert!((r.state.as_ref().unwrap().pressure / reference.pressure - 1.).abs() <= 1e-12);
    let warm = EquilibriumStart {
        previous: Some(r.clone()),
        ..Default::default()
    };
    assert!(
        solve_equilibrium_starts(
            &mut b,
            &c.at_temperature(151.).unwrap(),
            &[warm],
            &Default::default()
        )
        .is_err()
    );
    assert!(matches!(
        solve_equilibrium_starts(
            &mut Fault(0, 1),
            &bubble(&fluid(2), 180.),
            &[EquilibriumStart::default()],
            &Default::default()
        ),
        Err(DeclaredError::DriverDefect(_))
    ));
}

#[test]
fn api_pathology_scan() {
    use epcsaft_eq::density_pathology_report;
    let m = fluid(1);
    let run = |limits| {
        density_pathology_report(&m, &[190., 195.], 1e6, &Default::default(), &limits).unwrap()
    };
    let partial = run(EquilibriumWorkLimits {
        attempts: Some(0),
        ..Default::default()
    });
    assert_eq!(partial.stop, "partial");
    assert_eq!(
        partial.critical_candidates[0].cause,
        "critical work budget exhausted"
    );
    let report = run(Default::default());
    assert_eq!(report.critical_candidates.len(), 1);
    let cand = &report.critical_candidates[0];
    assert!(cand.confirmed, "{}", cand.cause);
    assert_eq!(report.stop, "completed_declared_scan");
    let at = cand.result.as_ref().unwrap().state.as_ref().unwrap();
    assert!((at.temperature - 191.40058128833417).abs() < 1e-9);
    assert!(!report.multiple_critical_points && !report.additional_dense_loop);
}

#[test]
fn api_cooling_dew() {
    let m = fluid(2);
    let mut b = PounceBackend;
    assert!(
        matches!(epcsaft_eq::cooling_onset(&mut b,&bubble(&m,180.)),Err(DeclaredError::InvalidInput(s)) if s=="cooling onset requires a neutral fixed-pressure dew declaration")
    );
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Free(Some(250.));
    a.specification.pressure = Intensive::Fixed(2035211.5677328);
    let c = compile(
        &m,
        DeclaredTopology::new(
            phase(Liquid, Pinned(0.), &[0, 1]),
            vec![phase(Vapor, Free, &[0, 1])],
        )
        .unwrap(),
        a,
    );
    let (r, reports) = epcsaft_eq::cooling_onset(&mut b, &c).unwrap();
    assert!(r.success, "{:?} reports {}", r.failure, reports.len());
    assert!(!reports.is_empty() && reports.last().unwrap().completed);
    assert!((r.state.unwrap().temperature / 239.370069623738 - 1.).abs() <= 1e-8);
}

#[test]
fn api_differences() {
    use epcsaft_eq::sensitivity::{
        SolvedStateActionDirection as D, SolvedStateObservable as O, solved_state_difference,
    };
    let m = fluid(2);
    let c = compile(
        &m,
        DeclaredTopology::new(phase(Vapor, Free, &[0, 1]), vec![]).unwrap(),
        inputs(&m, vec![0.5, 0.5]),
    );
    let r = solve_compiled(&c).unwrap();
    assert!(r.success, "{:?}", r.failure);
    let rows = c
        .jacobian_difference(r.coordinates(), 1e-5, 1e-6, 10.)
        .unwrap();
    assert_eq!(
        rows.len(),
        c.layout().rows().len() * c.layout().unknown_count()
    );
    assert!(rows.iter().any(|r| r.label.starts_with("pressure_equality")
        && r.status == "passed"
        && r.exact != 0.));
    let os = [O::new(SolvedStateObservableKind::PhaseMoleFraction)];
    let direction = D {
        feed_amounts_mol: vec![1., 0.],
        ..Default::default()
    };
    let check = solved_state_difference(&r, &os, &direction, 1e-5, 1e-6, 10.).unwrap();
    assert_eq!(check[0].status, "passed", "{:?}", check[0]);
    assert!((check[0].exact - 0.5).abs() < 1e-12);
    let pressure = D {
        pressure_pa: 1.,
        ..Default::default()
    };
    let moved = solved_state_difference(&r, &os, &pressure, 1e5, 1e-6, 10.).unwrap();
    assert_eq!(moved[0].status, "branch_changed");
    let unsupported = D {
        active_parameters: vec![1.],
        ..Default::default()
    };
    assert_eq!(
        solved_state_difference(&r, &os, &unsupported, 1e-5, 1e-6, 10.).unwrap()[0].status,
        "unsupported_direction"
    );
}

#[test]
fn api_secondary_loop() {
    let mut p = fluid(1).parameters().clone();
    p.segment_count[0] = 7.9849;
    p.sigma_constant[0] = 3.9869;
    p.dispersion_energy_over_k[0] = 257.75;
    std::sync::Arc::make_mut(&mut p.fixed).molar_mass_kg_per_mol[0] = 0.282553;
    let m = HelmholtzModel::new(p, vec![]).unwrap();
    let report = epcsaft_eq::density_pathology_report(
        &m,
        &[170., 180., 183., 780., 790.],
        139e6,
        &Default::default(),
        &Default::default(),
    )
    .unwrap();
    assert!(report.additional_dense_loop);
    assert_eq!(report.critical_candidates.len(), 2);
    for (candidate, tc) in report
        .critical_candidates
        .iter()
        .zip([181.498966, 785.027938])
    {
        assert!(
            candidate.confirmed,
            "{} {:?}",
            candidate.cause,
            candidate
                .result
                .as_ref()
                .map(|r| (r.residual_norm, r.state.as_ref().map(|s| s.temperature)))
        );
        assert!(
            (candidate
                .result
                .as_ref()
                .unwrap()
                .state
                .as_ref()
                .unwrap()
                .temperature
                - tc)
                .abs()
                < 5e-6
        )
    }
    assert!(report.multiple_critical_points && !report.partial);
}

#[test]
fn mixture_bubble_recovers_at_first_cooled_source() {
    let m = fluid(2);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(260.);
    a.specification.pressure = Intensive::Free(Some(1e5));
    let c = compile(&m, vle(2, Pinned(0.)), a);
    let r = try_solve_compiled(
        &c,
        &StartPoint::default(),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(r.success && r.requested_tolerance_met);
    // The first source (247 K) has a sole vapor root at 100 kPa. Its
    // loop witness admits a distinct bubble without a colder source.
    let mut sources = r
        .attempts
        .iter()
        .filter(|a| a.origin == SolveOrigin::Recovery);
    let first = sources.next().unwrap();
    assert_eq!(first.kind, AttemptKind::Newton);
    assert!(first.failure.is_none() && sources.next().is_none());
    let state = r.state.unwrap();
    assert!((state.pressure / 6_753_518.165_566_306 - 1.).abs() <= 1e-12);
    assert!(state.phases[0].volume < state.phases[1].volume);
}

#[test]
fn near_critical_bubble_recovers_from_low_pressure() {
    let m = fluid(2);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(265.95);
    a.specification.pressure = Intensive::Free(Some(1e5));
    let c = compile(&m, vle(2, Pinned(0.)), a);
    let start = epcsaft_eq::boundary::boundary_start(&c).unwrap();
    let r =
        try_solve_compiled(&c, &start, &mut PounceBackend, &mut DriverLimits::default()).unwrap();
    assert!((r.state.as_ref().unwrap().pressure / 6_842_279.877_428_355 - 1.).abs() <= 1e-12);
    assert!(r.success && r.requested_tolerance_met);
    assert!(r.estimate_failure.is_none());
    use epcsaft_eq::sensitivity::{QualifiedState, equilibrium_numerical_estimates};
    let e = equilibrium_numerical_estimates(&QualifiedState::new(&c, r.coordinates())).unwrap();
    assert!(e.coordinates.radius.iter().all(|v| v.is_finite()));
}

#[test]
fn wider_bubble_near_coalescence() {
    let m = fluid(2);
    let mut a = inputs(&m, vec![0.5, 0.5]);
    a.specification.temperature = Intensive::Fixed(265.88);
    a.specification.pressure = Intensive::Free(Some(6.5e6));
    let c = compile(&m, vle(2, Pinned(0.)), a);
    // At this start an inverse column fails its residual check even
    // though the projected Newton correction alone is below 1e-7.
    let ordinary = continue_compiled(
        &c,
        &StartPoint::default(),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    let r = solve_compiled(&c).unwrap();
    assert!(ordinary.success && r.success && r.requested_tolerance_met);
    assert!(r.estimate_failure.is_none(), "{:?}", r.estimate_failure);
    assert!(r.work_consumed.evaluations > ordinary.work_consumed.evaluations);
    let s = r.state.as_ref().unwrap();
    // C++ wider endpoint, in Pa, mol/m³ and vapor methane mole fraction.
    // The near-critical density and composition use the corpus state limit.
    assert!((s.pressure / 6_843_318.676_331_419_5 - 1.).abs() <= 1e-12);
    assert!((1. / s.phases[1].volume / 8_645.221_936_948_51 - 1.).abs() <= 1e-10);
    assert!((s.phases[1].composition[0] / 0.501_529_158_096_705_6 - 1.).abs() <= 1e-10);
}

#[test]
fn bubble_path_stops_at_identity_swap() {
    let m = fluid(2);
    // Follow the equimolar methane/ethane bubble through the critical region.
    let path = continue_equilibrium(
        &mut PounceBackend,
        &bubble(&m, 220.),
        &bubble(&m, 266.5),
        &[],
        ContinuationOptions {
            initial_step: 0.05,
            ..options()
        },
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert_eq!(path.stop, ContinuationStop::PhasesCoalesced);
    assert_eq!(path.cause, Some(path.stop));
    let before = path.states.last().unwrap().state.as_ref().unwrap();
    let candidate = path.rejected.last().unwrap();
    let after = candidate.state.as_ref().unwrap();
    assert!(before.phases[0].eta > before.phases[1].eta);
    assert!(after.phases[0].eta < after.phases[1].eta);
    assert_eq!(candidate.topology_event, TopologyEvent::Coalescence(0, 1));

    // Without the previous density anchors, the same state has invalid labels.
    let standalone = continue_compiled(
        &candidate.compiled,
        &StartPoint::coordinates(candidate.coordinates().to_vec()),
        &mut PounceBackend,
        &mut DriverLimits::default(),
    )
    .unwrap();
    assert!(!standalone.success);
    assert!(
        matches!(standalone.failure, Some(DeclaredError::InvalidInput(s)) if s.ends_with("swapped phase labels"))
    );
}
