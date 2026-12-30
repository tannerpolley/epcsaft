//! CO₂/n-tridecane folds, #473 low-temperature cases (validation 79b2aaf59).
use AmountKind::Free;
use PhaseKind::{Liquid, Vapor};
use epcsaft_core::numerical_policy::EQUILIBRIUM_ROW_RESIDUAL;
use epcsaft_eq::{
    compile::*,
    declared::{DeclaredInputs, DeclaredProblem, DeclaredTopology},
    driver::{
        DriverLimits, EquilibriumResult, EquilibriumStart, TopologyEvent, solve_compiled,
        solve_equilibrium_starts,
    },
    layout::{Coordinate, RowKind},
    nlp::{PounceBackend, Status},
    nlp_view::EquilibriumNlpView,
    problem::*,
    rows,
    stability::*,
};
use epcsaft_props::HelmholtzModel;
#[allow(dead_code)]
#[path = "common/gibbs.rs"]
mod gibbs;

fn case(id: usize) -> (HelmholtzModel, DeclaredInputs) {
    let (temp, mpa, z) = match id {
        1 => (100., 10., 0.5),
        2 => (100., 10., 0.8),
        4 => (100., 50., 0.5),
        10 => (110., 50., 0.5),
        14 => (110., 200., 0.8),
        17 => (120., 200., 0.8),
        _ => unreachable!(),
    };
    let mut p = gibbs::model(&[0, 0]).parameters().clone();
    p.segment_count = vec![2.0729, 5.6877];
    p.sigma_constant = vec![2.7852, 3.9143];
    p.dispersion_energy_over_k = vec![169.21, 249.78];
    std::sync::Arc::make_mut(&mut p.fixed).molar_mass_kg_per_mol = vec![0.04401, 0.184365];
    let m = HelmholtzModel::new(p, vec![]).unwrap();
    let mut a = gibbs::inputs(&m, vec![z, 1. - z]);
    a.specification.temperature = Intensive::Fixed(temp);
    a.specification.pressure = Intensive::Fixed(mpa * 1e6);
    (m, a)
}

fn parent(id: usize) -> EquilibriumResult {
    let (m, a) = case(id);
    // At 14 and 17 the sole dense root lies below the first negative-slope
    // sample. The Engine classifies that branch as vapor (#473).
    let kind = if matches!(id, 14 | 17) { Vapor } else { Liquid };
    let topology = DeclaredTopology::new(gibbs::phase(kind, Free, &[0, 1]), vec![]).unwrap();
    let r = solve_compiled(&gibbs::compile(&m, topology, a)).unwrap();
    assert!(r.success, "case {id}: {:?}", r.failure);
    r
}

fn full(r: &EquilibriumResult, o: &StabilityOptions) -> StabilityReport {
    stability_test(
        &mut PounceBackend,
        &r.compiled,
        r,
        o,
        &mut DriverLimits::default(),
    )
    .unwrap()
}

fn global(r: &EquilibriumResult) -> GlobalStabilityReport {
    stability_test_global(
        &mut PounceBackend,
        &r.compiled,
        r,
        &GlobalStabilityOptions {
            full: Default::default(),
            restarts: 8,
            iterations: 2048,
            evaluations: 4096,
        },
        &mut DriverLimits::default(),
    )
    .unwrap()
}

fn verified(id: usize, t: &StabilityTrial) {
    let q = &t.quantities;
    eprintln!(
        "case {id} x={:?} η={} TPD={} slope={} error={} residual={} splits={:?}",
        t.composition,
        q["packing_fraction"],
        q["tpd_over_rt"],
        q["donor_slope_over_rt"],
        q["descent_error_estimate_over_rt"],
        q["reconstructed_stationarity_residual"],
        t.split_checks
    );
    assert!(t.resolved_descent && q["tpd_over_rt"] < 0.);
    assert_eq!(q["retained_iterate"], 1.);
    assert_eq!(q["optimizer_success"], 0.);
    assert!(q["donor_slope_over_rt"] < -q["descent_error_estimate_over_rt"]);
    let last = t.split_checks.last().unwrap();
    assert_eq!(last["admitted"], 1.);
    assert!(last["delta_g_over_rt"] < -last["error_estimate_over_rt"]);
    assert_eq!(q["split_delta_g_over_rt"], last["delta_g_over_rt"]);
}

fn discover(id: usize, o: &StabilityOptions) -> DiscoveryResult {
    let (m, a) = case(id);
    discover_phases(&mut PounceBackend, &m, &a, o, &mut DriverLimits::default()).unwrap()
}

#[test]
fn descent_at_failed_start_is_not_an_equilibrium_split() {
    let report = full(&parent(17), &Default::default());
    assert_eq!(report.descent(), StabilityDescent::ResolvedDescent);
    let (i, t) = report
        .trials
        .iter()
        .enumerate()
        .find(|(_, t)| t.resolved_descent)
        .unwrap();
    verified(17, t);
    assert_eq!(t.composition, [0.5, 0.5]);
    assert!(t.quantities["reconstructed_stationarity_residual"] > EQUILIBRIUM_ROW_RESIDUAL.value);
    assert!(
        t.message.contains("ErrorInStepComputation"),
        "{}",
        t.message
    );
    assert!(report.optimizer(i).is_some() && !report.undecided().contains(&i));
    assert_eq!(t.split_checks.len(), 2);
    assert!(t.split_checks[0]["delta_g_over_rt"] > 0.);
    let d = discover(17, &Default::default());
    assert_eq!(d.termination, DiscoveryTermination::Incomplete);
    assert!(d.declaration().is_err());
    assert_eq!(
        d.message,
        "resolved descent without admitted lower-G declaration"
    );
    assert_eq!(d.rounds[0].descent(), StabilityDescent::ResolvedDescent);
}

#[test]
fn global_reports_descent_without_a_stationary_pole() {
    for id in [1, 10, 14] {
        let g = global(&parent(id));
        eprintln!(
            "case {id} Full={:?} restarts={} unresolved={} additional={}",
            g.full.descent(),
            g.restarts,
            g.unresolved,
            g.additional_witnesses.len()
        );
        assert_eq!(g.full.descent(), StabilityDescent::Undecided);
        assert!(!g.exhausted && g.unresolved > 0);
        if id == 1 {
            assert_eq!(g.unresolved, 2);
        }
        let reasons = g.full.unresolved_reasons();
        assert!(!reasons.contains_key(""));
        assert_eq!(reasons.values().sum::<usize>(), g.full.undecided().len());
        let count = |reason: &str| {
            reasons
                .iter()
                .filter(|(key, _)| key.contains(reason))
                .map(|(_, n)| n)
                .sum::<usize>()
        };
        assert_eq!(
            count("no stable density root"),
            if id == 14 { 4 } else { 2 }
        );
        assert_eq!(count("outside packing domain"), usize::from(id == 1));
        assert_eq!(g.additional_witnesses.len(), 1);
        for (i, t) in g.additional_witnesses.iter().enumerate() {
            let solve = g.additional_witness_optimizer(i).unwrap();
            let q = &t.quantities;
            assert_eq!(solve.raw_residuals, t.raw_residuals);
            assert_eq!(
                solve.residual_norm,
                solve
                    .classified_residuals
                    .iter()
                    .copied()
                    .map(f64::abs)
                    .fold(0., f64::max)
            );
            assert!(solve.residual_norm > q["reconstructed_stationarity_residual"]);
            assert!(!solve.success);
            assert!(solve.work_consumed.iterations > q["tangent_plane_iterations"] as usize);
            assert!(solve.work_consumed.evaluations > q["tangent_plane_evaluations"] as usize);
            assert_eq!(t.seed, "pole-deflated");
            verified(id, t);
        }
    }
}

fn no_retention(t: &StabilityTrial) {
    assert!(
        !t.quantities.keys().any(|k| k.starts_with("retained_")),
        "{t:?}"
    );
}

#[test]
fn off_pressure_and_stationary_controls() {
    let off = global(&parent(2));
    assert_eq!(off.full.descent(), StabilityDescent::Undecided);
    assert!(!off.full.unresolved_reasons().contains_key(""));
    assert!(off.additional_witnesses.is_empty());
    off.full.trials.iter().for_each(no_retention);
    let stationary = full(&parent(4), &Default::default());
    let t = stationary.witnesses().next().unwrap();
    no_retention(t);
    assert_eq!(t.quantities["optimizer_success"], 1.);
    assert!(t.quantities["reconstructed_stationarity_residual"] <= EQUILIBRIUM_ROW_RESIDUAL.value);
}

#[test]
fn uncertain_slope_and_failed_finite_splits_stay_undecided() {
    let r = parent(17);
    let base = full(&r, &Default::default());
    let slope = base.witnesses().next().unwrap().quantities["donor_slope_over_rt"];
    // Equal uncertainty on both sides contributes 2u. Keep the slope
    // resolved but leave less margin than even the ninth split needs.
    for (u, resolved) in [(0.1, false), (-slope * (1. - 1e-6) / 2., true)] {
        let o = StabilityOptions {
            standard_uncertainty_over_rt: vec![u; 2],
            ..Default::default()
        };
        let report = full(&r, &o);
        assert_eq!(report.descent(), StabilityDescent::Undecided);
        let (i, t) = report
            .trials
            .iter()
            .enumerate()
            .find(|(_, t)| t.quantities.contains_key("retained_donor_slope_over_rt"))
            .unwrap();
        eprintln!("case 17 u={u}: {:?} {}", t.quantities, t.message);
        assert!(report.undecided().contains(&i));
        assert_eq!(t.evidence, "unresolved");
        assert_eq!(
            t.quantities["retained_donor_slope_over_rt"]
                < -t.quantities["retained_descent_error_estimate_over_rt"],
            resolved
        );
        if resolved {
            assert!(
                t.message
                    .contains("no resolved decrease in 9 finite splits")
            );
            let d = discover(17, &o);
            assert_eq!(d.termination, DiscoveryTermination::NoAdmittedSplit);
            assert_eq!(d.rounds[0].descent(), StabilityDescent::Undecided);
            assert!(
                d.rounds[0]
                    .trials
                    .iter()
                    .any(|t| t.evidence == "unresolved" && t.message.contains("9 finite splits"))
            );
        }
    }
}

#[test]
fn fitting_fast_and_ionic_searches_do_not_retain() {
    let r = parent(17);
    let fitting = stability_measure(
        &mut PounceBackend,
        &r.compiled,
        &r,
        &Default::default(),
        &mut DriverLimits::default(),
    )
    .unwrap();
    let fast = full(
        &r,
        &StabilityOptions {
            mode: StabilitySearchMode::Fast,
            ..Default::default()
        },
    );
    for report in [&fitting.report, &fast] {
        assert!(!report.trials.is_empty() && report.witnesses().next().is_none());
        report.trials.iter().for_each(no_retention);
    }
    let m = gibbs::model(&[0, 0, 1, -1]);
    let a = gibbs::inputs(&m, vec![1., 1., 0.1, 0.1]);
    let r = solve_compiled(&gibbs::compile(&m, gibbs::one(4), a)).unwrap();
    assert!(r.success);
    let g = global(&r);
    assert!(
        g.full
            .trials
            .iter()
            .any(|t| t.quantities.contains_key("condensed_root_log_displacement"))
    );
    g.full.trials.iter().for_each(no_retention);
    for t in &g.additional_witnesses {
        no_retention(t);
        assert_eq!(t.quantities["optimizer_success"], 1.);
    }
}

#[test]
fn open_pressure_fold_brackets() {
    for (id, x) in [
        (1, 0.218595893),
        (10, 0.198870009),
        (14, 0.572272383),
        (4, 0.389663187),
    ] {
        let (m, a) = case(id);
        let t = a.specification.temperature.seed().unwrap();
        let p = a.specification.pressure.seed().unwrap();
        for (z, count) in [(x, 0), (x + 1e-9, 1)] {
            let d = m
                .density_diagnostics(t, p, &[z, 1. - z], &Default::default())
                .unwrap();
            // Local mechanical admissibility does not certify global branch screening.
            let roots: Vec<_> = d
                .pressure_roots
                .iter()
                .filter(|r| r.pressure_density_derivative > 0. && r.packing_fraction < 0.74)
                .collect();
            assert_eq!(
                roots.len(),
                count,
                "case {id} x={z}: {:?}",
                d.pressure_roots
            );
            if count == 0 {
                let peak = d
                    .spinodals
                    .iter()
                    .map(|s| s.pressure)
                    .reduce(f64::max)
                    .unwrap();
                assert!(peak < p, "case {id}: {peak}");
            } else {
                let root = roots[0];
                assert!((root.pressure - p).abs() / p <= 1e-10);
            }
        }
    }
}

fn packing_stop(r: &EquilibriumResult, start: &[f64]) {
    use epcsaft_core::physical_constants::GAS_CONSTANT_J_PER_MOL_K as R;
    assert!(matches!(r.failure, Some(DeclaredError::NumericalStop(_))));
    let outcome = r.optimizer_outcome.as_ref().unwrap();
    assert_eq!(outcome.status, Status::SolveSucceeded);
    let end = outcome.evidence.endpoint.as_ref().unwrap();
    let c = &r.compiled;
    let view = EquilibriumNlpView::new(c, start, false).unwrap();
    let mut point = view.physical_point(&end.x).unwrap();
    let bounds = view.physical_bounds();
    let active: Vec<_> = (0..2)
        .filter_map(|phase| {
            let j = c.layout().column(Coordinate::LogPacking(phase)).unwrap();
            ((point[j] - bounds[j].1).abs() <= 1e-12).then_some((phase, j))
        })
        .collect();
    assert_eq!(active.len(), 1);
    let (phase, j) = active[0];
    let dual = end.dual.z_u[j] / view.chart()[j];
    assert!(dual > 30.);
    // Chemical multipliers do not enter the pressure or balance rows.
    point.resize(c.layout().unknown_count(), 0.);
    let at = rows::prepare_point(c, &point, Default::default()).unwrap();
    let raw = rows::evaluate_at(c, &at).unwrap().values;
    let classified = rows::classified_residuals(c, &at, &raw);
    let mut pressure = None;
    for (row, v) in c.layout().rows().iter().zip(classified) {
        match row.kind {
            RowKind::Moiety | RowKind::Normalization => assert!(v.abs() <= 1e-10),
            RowKind::Pressure if row.phase == phase => pressure = Some(v),
            _ => {}
        }
    }
    let f = &at.phases[phase];
    assert!((f.eta - 0.74).abs() <= 1e-12);
    let state = c
        .model()
        .helmholtz()
        .unwrap()
        .state(
            at.temperature,
            f.molar_density(),
            &f.normalized_composition().unwrap(),
            false,
            Default::default(),
        )
        .unwrap();
    let slope = state.pressure_density_derivative / (R * at.temperature);
    assert!((pressure.unwrap() + dual).abs() <= 1e-9);
    assert!(state.pressure < -1e9 && slope < -2000.);
}

#[test]
fn witness_addition_does_not_admit_a_split() {
    for id in [1, 10, 14, 4] {
        let d = discover(id, &Default::default());
        let round = &d.rounds[0];
        let coordinates = if id == 4 {
            assert_eq!(d.termination, DiscoveryTermination::Incomplete);
            assert_eq!(
                d.message,
                "resolved descent without admitted lower-G declaration"
            );
            assert_eq!(round.descent(), StabilityDescent::ResolvedDescent);
            round.witnesses().next().unwrap().split_coordinates.clone()
        } else {
            assert_eq!(d.termination, DiscoveryTermination::NoAdmittedSplit);
            assert_eq!(round.descent(), StabilityDescent::Undecided);
            assert!(!round.undecided().is_empty());
            global(&parent(id)).additional_witnesses[0]
                .split_coordinates
                .clone()
        };
        assert_eq!(coordinates.len(), 8);
        let mut start = EquilibriumStart {
            coordinates,
            ..Default::default()
        };
        start.coordinates.extend([0.; 2]);
        let (m, a) = case(id);
        for (first, second) in [
            (Liquid, Liquid),
            (Liquid, Vapor),
            (Vapor, Liquid),
            (Vapor, Vapor),
        ] {
            let mut trial = gibbs::phase(second, Free, &[0, 1]);
            trial.name = "trial".into();
            let topology =
                DeclaredTopology::new(gibbs::phase(first, Free, &[0, 1]), vec![trial]).unwrap();
            let c = gibbs::compile(&m, topology, a.clone());
            let attempts = solve_equilibrium_starts(
                &mut PounceBackend,
                &c,
                std::slice::from_ref(&start),
                &Default::default(),
            )
            .unwrap();
            let r = attempts.results[0].as_ref().unwrap();
            assert!(!r.success, "case {id}: {first:?}/{second:?}");
            if id == 1 {
                assert_eq!(r.topology_event, TopologyEvent::Coalescence(0, 1));
                assert!(r.residual_norm <= EQUILIBRIUM_ROW_RESIDUAL.value);
            } else {
                packing_stop(r, &start.coordinates);
            }
        }
    }
}
