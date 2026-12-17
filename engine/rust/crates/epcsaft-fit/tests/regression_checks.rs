//! Frozen native case IDs and their owning integration suites.
mod support_a;
use std::collections::{BTreeMap, BTreeSet};
use support_a::*;

const CASES: &[(&str, &str, &str)] = &[
    (
        "native.regression.robust-location",
        "check_robust_location",
        "regression_loss_prior_checks",
    ),
    (
        "native.regression.robust-leverage",
        "check_robust_leverage",
        "regression_loss_prior_checks",
    ),
    (
        "native.regression.signed-information",
        "check_signed_information",
        "regression_loss_prior_checks",
    ),
    (
        "native.regression.gaussian-prior",
        "check_gaussian_prior",
        "regression_loss_prior_checks",
    ),
    (
        "native.regression.robust-replication",
        "check_robust_replication",
        "regression_loss_prior_checks",
    ),
    (
        "native.regression.robust-gradient-and-hold",
        "check_robust_gradient_and_hold",
        "regression_loss_prior_checks",
    ),
    (
        "native.regression.robust-prior-refusals",
        "check_robust_prior_refusals",
        "regression_loss_prior_checks",
    ),
    (
        "native.regression.bootstrap-location",
        "check_bootstrap_location",
        "regression_bootstrap_checks",
    ),
    (
        "native.regression.bootstrap-weighted-fit",
        "check_bootstrap_weighted_fit",
        "regression_bootstrap_checks",
    ),
    (
        "native.regression.bootstrap-starts",
        "check_bootstrap_starts",
        "regression_bootstrap_checks",
    ),
    (
        "native.regression.bootstrap-prediction-refusal",
        "check_bootstrap_prediction_refusal",
        "regression_bootstrap_checks",
    ),
    (
        "native.regression.bootstrap-ranges",
        "check_bootstrap_ranges",
        "regression_bootstrap_checks",
    ),
    (
        "native.regression.bootstrap-undecided",
        "check_bootstrap_undecided",
        "regression_bootstrap_checks",
    ),
    (
        "native.regression.bootstrap-draws",
        "check_bootstrap_draws",
        "regression_bootstrap_checks",
    ),
    (
        "native.regression.held-species-observations",
        "check_held_species_observations",
        "regression_stability_checks",
    ),
    (
        "native.regression.mdea-stability-acceptance",
        "check_mdea_stability_acceptance",
        "regression_stability_checks",
    ),
    (
        "native.regression.equilibrium-estimate-admission",
        "check_equilibrium_estimate_admission",
        "regression_stability_checks",
    ),
    (
        "native.regression.compiled-result-origin",
        "check_compiled_result_origin",
        "regression_stability_checks",
    ),
    (
        "native.regression.equilibrium-result-model",
        "check_equilibrium_result_model",
        "regression_stability_checks",
    ),
    (
        "native.regression.equilibrium-optimizer-point",
        "check_equilibrium_optimizer_point",
        "regression_stability_checks",
    ),
    (
        "native.regression.equilibrium-refresh-model",
        "check_equilibrium_refresh_model",
        "regression_stability_checks",
    ),
    (
        "native.regression.supplied-trial-model",
        "check_supplied_trial_model",
        "regression_stability_checks",
    ),
    (
        "native.regression.addition-endpoint-cache",
        "check_addition_endpoint_cache",
        "regression_reaction_checks",
    ),
    (
        "native.regression.addition-endpoint-admission",
        "check_addition_endpoint_admission",
        "regression_reaction_checks",
    ),
    (
        "native.regression.reactive-solvent-activity",
        "check_reactive_solvent_activity",
        "regression_reaction_checks",
    ),
    (
        "native.regression.stability-requirement",
        "check_stability_requirement",
        "regression_stability_checks",
    ),
    (
        "native.regression.nested-support-tangent-plane-action",
        "check_nested_support_tangent_plane_action",
        "regression_stability_checks",
    ),
    (
        "native.regression.measurement-columns",
        "check_measurement_columns",
        "regression_measurement_checks",
    ),
    (
        "native.regression.measurement-fit",
        "check_measurement_fit",
        "regression_measurement_checks",
    ),
    (
        "native.regression.measurement-reuse",
        "check_measurement_reuse",
        "regression_measurement_checks",
    ),
    (
        "native.regression.prediction-reaction-law",
        "check_prediction_reaction_law",
        "regression_measurement_checks",
    ),
    (
        "native.regression.measurement-admission",
        "check_measurement_admission",
        "regression_measurement_checks",
    ),
    (
        "native.regression.measurement-correlation",
        "check_measurement_correlation",
        "regression_measurement_checks",
    ),
    (
        "native.regression.inventory-boundary",
        "check_propane_inventory_boundary",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.inventory-face",
        "check_inventory_face",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.neutral-electrostatics",
        "check_neutral_electrostatics",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.affine-columns",
        "check_coupled_columns",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.affine-recovery",
        "check_coupled_recovery",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.hydration-failures",
        "check_hydration_failures",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.ionic-addition",
        "check_ionic_addition_enthalpy",
        "regression_reaction_checks",
    ),
    (
        "native.regression.reactive-caloric-F6-addition",
        "check_free_temperature_addition",
        "regression_reaction_checks",
    ),
    (
        "native.regression.addition-endpoint-model",
        "check_addition_endpoint_model",
        "regression_reaction_checks",
    ),
    (
        "native.regression.addition-endpoint-layout",
        "check_addition_endpoint_layout",
        "regression_reaction_checks",
    ),
    (
        "native.regression.addition-endpoint-retry",
        "check_addition_endpoint_retry",
        "regression_reaction_checks",
    ),
    (
        "native.regression.electrolyte-row-signed-zero",
        "check_electrolyte_row_signed_zero",
        "regression_reaction_checks",
    ),
    (
        "native.regression.electrolyte-prediction-origin",
        "check_electrolyte_prediction_origin",
        "regression_reaction_checks",
    ),
    (
        "native.regression.pressure-prediction-origin",
        "check_pressure_prediction_origin",
        "regression_reaction_checks",
    ),
    (
        "native.regression.addition-enthalpy",
        "check_addition_enthalpy",
        "regression_reaction_checks",
    ),
    (
        "native.regression.phase-bulk-relative-permittivity",
        "check_phase_bulk_relative_permittivity",
        "regression_capped_addition_checks",
    ),
    (
        "native.regression.merkley-saturation-loading",
        "check_merkley_saturation_loading",
        "regression_capped_addition_checks",
    ),
    (
        "native.regression.saturation-capped-addition",
        "check_saturation_capped_addition",
        "regression_capped_addition_checks",
    ),
    (
        "native.regression.addition-loading-cap-origin",
        "check_addition_loading_cap_origin",
        "regression_capped_addition_checks",
    ),
    (
        "native.regression.ln-k",
        "check_log_constant",
        "regression_reaction_checks",
    ),
    (
        "native.regression.r1-f1",
        "check_f1",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.r1-f2",
        "check_f2",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.r1-f3",
        "check_f3_f4",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.r1-f5",
        "check_f5_f6",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.r1-f7",
        "check_f7_f8",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.r1-f9",
        "check_f9_f10",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.d86",
        "check_d86",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.r2-j1",
        "check_j1",
        "regression_f1_j1_checks",
    ),
    (
        "native.regression.r2-j2",
        "check_j2",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.r2-minimax-consistency",
        "check_minimax_consistency",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.reaction-derivatives",
        "check_reaction_derivatives",
        "regression_reaction_checks",
    ),
    (
        "native.regression.reaction-recovery",
        "check_reaction_recovery",
        "regression_reaction_checks",
    ),
    (
        "native.regression.reaction-enthalpy-shift",
        "check_reaction_enthalpy_shift",
        "regression_reaction_checks",
    ),
    (
        "native.regression.reaction-rejections",
        "check_reaction_rejections",
        "regression_reaction_checks",
    ),
    (
        "native.regression.reactive-cp",
        "check_reactive_cp",
        "regression_reaction_checks",
    ),
    (
        "native.regression.cp-derivatives",
        "check_cp_derivatives",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.enthalpy-targets",
        "check_enthalpy_targets",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.cp-recovery",
        "check_cp_recovery",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.r3",
        "check_r3",
        "regression_j2_inventory_checks",
    ),
    (
        "native.regression.kim-pure-water",
        "kim_pure_water",
        "regression_association_site_checks",
    ),
    (
        "native.regression.association-site-temperature",
        "bubble_temperature",
        "regression_association_site_checks",
    ),
    (
        "native.regression.association-site-mapping",
        "pathway_mapping",
        "regression_association_site_checks",
    ),
    (
        "native.regression.association-site-reaction",
        "reacting_actions",
        "regression_association_site_checks",
    ),
    (
        "native.regression.association-site-declaration",
        "declaration_refusals",
        "regression_association_site_checks",
    ),
    (
        "native.regression.association-site-refusals",
        "boundary_refusals",
        "regression_association_site_checks",
    ),
    (
        "native.regression.association-site-fit-failure",
        "fit_failure_records",
        "regression_association_site_checks",
    ),
    (
        "native.regression.design-target",
        "check_target",
        "regression_design_checks",
    ),
    (
        "native.regression.design-information",
        "check_design",
        "regression_design_checks",
    ),
    (
        "native.regression.design-eos",
        "check_eos",
        "regression_design_checks",
    ),
    (
        "native.regression.global-samplers",
        "samplers",
        "regression_global_checks",
    ),
    (
        "native.regression.global-prefix",
        "sobol_prefix",
        "regression_global_checks",
    ),
    (
        "native.regression.global-generation-deadline",
        "generation_deadline",
        "regression_global_checks",
    ),
    (
        "native.regression.global-generation-interrupt",
        "generation_interrupt",
        "regression_global_checks",
    ),
    (
        "native.regression.global-de",
        "synchronous_generation",
        "regression_global_checks",
    ),
    (
        "native.regression.global-himmelblau",
        "himmelblau",
        "regression_global_checks",
    ),
    (
        "native.regression.global-budgets",
        "budgets_and_refusals",
        "regression_global_checks",
    ),
];
#[test]
fn check_case_registry() {
    let mut registered = BTreeMap::new();
    for source in [
        include_str!("../../../../tests/native/regression_checks.cpp"),
        include_str!("../../../../tests/native/regression_association_site_checks.cpp"),
        include_str!("../../../../tests/native/regression_global_checks.cpp"),
        include_str!("../../../../tests/native/regression_design_checks.cpp"),
    ] {
        for entry in source.split("{{\"").skip(1) {
            let (id, row) = entry.split_once('"').unwrap();
            let symbol = row
                .split_once("},")
                .unwrap()
                .1
                .trim_start()
                .split([',', '}'])
                .next()
                .unwrap();
            assert!(registered.insert(id, symbol).is_none(), "duplicate {id}");
        }
    }
    assert_eq!(registered.len(), CASES.len());
    let mut symbols = BTreeSet::new();
    let sources = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../../tests/native");
    for &(id, symbol, owner) in CASES {
        assert_eq!(registered.get(id), Some(&symbol), "{id}");
        assert!(symbols.insert(symbol));
        let mut cpp = std::fs::read_to_string(sources.join(format!("{owner}.cpp"))).unwrap();
        if cpp.contains("#include \"reactive_cp_regression_checks.hpp\"") {
            cpp.push_str(include_str!(
                "../../../../tests/native/reactive_cp_regression_checks.hpp"
            ));
        }
        assert_eq!(
            cpp.matches(&format!("void {symbol}() {{")).count(),
            1,
            "{id}"
        );
    }
}
#[test]
fn check_rust_entry_points() {
    let tests = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests");
    let suites = CASES.iter().map(|entry| entry.2).collect::<BTreeSet<_>>();
    let mut missing = Vec::new();
    let mut checked = 0;
    for suite in suites {
        let path = tests.join(format!("{suite}.rs"));
        let source = match std::fs::read_to_string(&path) {
            Ok(source) => source,
            Err(error) => {
                missing.push(format!("{suite}: {error}"));
                continue;
            }
        };
        let mut discovered = BTreeSet::new();
        let mut enabled = true;
        let mut test = false;
        for line in source.lines().map(str::trim) {
            if line.starts_with("#[ignore") || line.starts_with("#[cfg") {
                enabled = false;
            } else if line == "#[test]" {
                test = true;
            } else if let Some(name) = line.strip_prefix("fn ") {
                if test && enabled {
                    let (name, _) = name.split_once('(').unwrap();
                    assert!(discovered.insert(name), "duplicate test {suite}::{name}");
                }
                enabled = true;
                test = false;
            } else if !line.is_empty() && !line.starts_with("#[") && !line.starts_with("//") {
                enabled = true;
                test = false;
            }
        }
        assert!(!discovered.is_empty(), "empty test suite {suite}");
        for &(id, symbol, _) in CASES.iter().filter(|(_, _, owner)| *owner == suite) {
            if !discovered.contains(symbol) {
                missing.push(format!("{id}: {suite}::{symbol}"));
            } else {
                checked += 1;
            }
        }
    }
    assert!(
        missing.is_empty(),
        "missing or disabled native cases: {missing:?}"
    );
    assert_eq!(checked, CASES.len());
}
#[test]
fn check_regression_smoke() {
    let p = neutral(&NEUTRAL[1..2]);
    let o = density(200., 217800.6949469248, &[1.], DensityBranch::Liquid, false);
    let reference = value(&model(&p), &o);
    agree(reference, 17541.251290836917, 0., 1e-9);
    let r = request(
        vec![coordinate(
            F::DispersionEnergyOverK,
            &[0],
            191.42,
            1.,
            150.,
            250.,
        )],
        vec![Observation {
            observed: reference,
            ..o
        }],
    );
    let mut seed = p;
    seed.dispersion_energy_over_k[0] = 190.;
    let a = fit(&seed, &r, &[]).unwrap();
    assert!(a.usable && a.final_cost < a.initial_cost);
    assert_eq!(a.statuses, [Status::Available]);
    agree(a.physical[0], 191.42, 0., 1e-6);
    agree(a.predictions[0], reference, 0., 1e-9);
    assert_eq!(a.rank_records.last().unwrap().rank, 1);
}
