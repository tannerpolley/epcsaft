#include "recording_support.hpp"

// The case registry. Each case function is defined in one regression_*_checks.cpp unit.
namespace regression_checks {
void check_robust_location();
void check_robust_leverage();
void check_signed_information();
void check_gaussian_prior();
void check_robust_replication();
void check_robust_gradient_and_hold();
void check_robust_prior_refusals();
void check_bootstrap_location();
void check_bootstrap_weighted_fit();
void check_bootstrap_starts();
void initialize_bootstrap_worker(int argc, char** argv);
void check_bootstrap_prediction_refusal();
void check_bootstrap_ranges();
void check_bootstrap_undecided();
void check_bootstrap_draws();
void check_addition_endpoint_admission();
void check_addition_endpoint_cache();
void check_supplied_trial_model();
void check_equilibrium_refresh_model();
void check_equilibrium_optimizer_point();
void check_equilibrium_result_model();
void check_equilibrium_estimate_admission();
void check_compiled_result_origin();
void check_mdea_stability_acceptance();
void check_stability_requirement();
void check_nested_support_tangent_plane_action();
void check_reactive_solvent_activity();
void check_propane_inventory_boundary();
void check_inventory_face();
void check_neutral_electrostatics();
void check_coupled_columns();
void check_coupled_recovery();
void check_hydration_failures();
void check_ionic_addition_enthalpy();
void check_free_temperature_addition();
void check_addition_endpoint_model();
void check_addition_endpoint_layout();
void check_addition_endpoint_retry();
void check_electrolyte_row_signed_zero();
void check_electrolyte_prediction_origin();
void check_addition_enthalpy();
void check_saturation_capped_addition();
void check_addition_loading_cap_origin();
void check_pressure_prediction_origin();
void check_merkley_saturation_loading();
void check_phase_bulk_relative_permittivity();
void check_log_constant();
void check_f1();
void check_f2();
void check_f3_f4();
void check_f5_f6();
void check_f7_f8();
void check_f9_f10();
void check_d86();
void check_j1();
void check_j2();
void check_minimax_consistency();
void check_reaction_derivatives();
void check_reaction_recovery();
void check_reaction_rejections();
void check_reaction_enthalpy_shift();
void check_reactive_cp();
void check_cp_derivatives();
void check_cp_recovery();
void check_enthalpy_targets();
void check_r3();
void check_measurement_columns();
void check_measurement_fit();
void check_measurement_reuse();
void check_measurement_admission();
void check_prediction_reaction_law();
void check_measurement_correlation();
void check_held_species_observations();
}  // namespace regression_checks

int main(int argc, char** argv) {
    using namespace regression_checks;
    initialize_bootstrap_worker(argc, argv);
    return recording_support::run(argc, argv, {
        {{"native.regression.robust-location", "robust-location"}, check_robust_location, "loss-prior"},
        {{"native.regression.robust-leverage", "robust-leverage"}, check_robust_leverage, "loss-prior"},
        {{"native.regression.signed-information", "signed-information"}, check_signed_information, "loss-prior"},
        {{"native.regression.gaussian-prior", "gaussian-prior"}, check_gaussian_prior, "loss-prior"},
        {{"native.regression.robust-replication", "robust-replication"}, check_robust_replication, "loss-prior"},
        {{"native.regression.robust-gradient-and-hold", "robust-gradient-and-hold"}, check_robust_gradient_and_hold, "loss-prior"},
        {{"native.regression.robust-prior-refusals", "robust-prior-refusals"}, check_robust_prior_refusals, "loss-prior"},
        {{"native.regression.bootstrap-location", "bootstrap-location"}, check_bootstrap_location, "R2"},
        {{"native.regression.bootstrap-weighted-fit", "bootstrap-weighted-fit"}, check_bootstrap_weighted_fit, "R2"},
        {{"native.regression.bootstrap-starts", "bootstrap-starts"}, check_bootstrap_starts, "R2"},
        {{"native.regression.bootstrap-prediction-refusal", "bootstrap-prediction-refusal"}, check_bootstrap_prediction_refusal, "R2"},
        {{"native.regression.bootstrap-ranges", "bootstrap-ranges"}, check_bootstrap_ranges, "R2"},
        {{"native.regression.bootstrap-undecided", "bootstrap-undecided"}, check_bootstrap_undecided, "R2"},
        {{"native.regression.bootstrap-draws", "bootstrap-draws"}, check_bootstrap_draws, "R2"},
        {{"native.regression.held-species-observations", "held-species-observations"}, check_held_species_observations},
        {{"native.regression.mdea-stability-acceptance", "mdea-stability-acceptance"}, check_mdea_stability_acceptance, "mdea-stability-acceptance"},
        {{"native.regression.equilibrium-estimate-admission", "equilibrium-estimate-admission"}, check_equilibrium_estimate_admission},
        {{"native.regression.compiled-result-origin", "compiled-result-origin"}, check_compiled_result_origin},
        {{"native.regression.equilibrium-result-model", "equilibrium-result-model"}, check_equilibrium_result_model},
        {{"native.regression.equilibrium-optimizer-point", "equilibrium-optimizer-point"}, check_equilibrium_optimizer_point},
        {{"native.regression.equilibrium-refresh-model", "equilibrium-refresh-model"}, check_equilibrium_refresh_model},
        {{"native.regression.supplied-trial-model", "supplied-trial-model"}, check_supplied_trial_model},
        {{"native.regression.addition-endpoint-cache", "addition-endpoint-cache"}, check_addition_endpoint_cache},
        {{"native.regression.addition-endpoint-admission", "addition-endpoint-admission"}, check_addition_endpoint_admission},
        {{"native.regression.reactive-solvent-activity", "reactive-solvent-activity"}, check_reactive_solvent_activity, "R2"},
        {{"native.regression.stability-requirement", "stability-requirement"}, check_stability_requirement, "stability-requirement"},
        {{"native.regression.nested-support-tangent-plane-action", "nested-support-tangent-plane-action"},
            check_nested_support_tangent_plane_action, "nested-support-tangent-plane-action"},
        {{"native.regression.measurement-columns", "measurement-columns"}, check_measurement_columns, "R2"},
        {{"native.regression.measurement-fit", "measurement-fit"}, check_measurement_fit, "R2"},
        {{"native.regression.measurement-reuse", "measurement-reuse"}, check_measurement_reuse, "R2"},
        {{"native.regression.prediction-reaction-law", "prediction-reaction-law"}, check_prediction_reaction_law, "R2"},
        {{"native.regression.measurement-admission", "measurement-admission"}, check_measurement_admission, "R2"},
        {{"native.regression.measurement-correlation", "measurement-correlation"}, check_measurement_correlation, "R2"},
        {{"native.regression.inventory-boundary", "inventory-boundary"}, check_propane_inventory_boundary, "R1"},
        {{"native.regression.inventory-face", "inventory-face"}, check_inventory_face, "R1"},
        {{"native.regression.neutral-electrostatics", "neutral-electrostatics"}, check_neutral_electrostatics, "R1"},
        {{"native.regression.affine-columns", "affine-columns"}, check_coupled_columns, "R2"},
        {{"native.regression.affine-recovery", "affine-recovery"}, check_coupled_recovery, "R2"},
        {{"native.regression.hydration-failures", "hydration-failures"}, check_hydration_failures, "R1"},
        {{"native.regression.ionic-addition", "ionic-addition"}, check_ionic_addition_enthalpy, "R2"},
        {{"native.regression.reactive-caloric-F6-addition", "reactive-caloric-F6-addition"}, check_free_temperature_addition, "R2"},
        {{"native.regression.addition-endpoint-model", "addition-endpoint-model"}, check_addition_endpoint_model},
        {{"native.regression.addition-endpoint-layout", "addition-endpoint-layout"}, check_addition_endpoint_layout},
        {{"native.regression.addition-endpoint-retry", "addition-endpoint-retry"}, check_addition_endpoint_retry},
        {{"native.regression.electrolyte-row-signed-zero", "electrolyte-row-signed-zero"}, check_electrolyte_row_signed_zero},
        {{"native.regression.electrolyte-prediction-origin", "electrolyte-prediction-origin"}, check_electrolyte_prediction_origin},
        {{"native.regression.pressure-prediction-origin", "pressure-prediction-origin"}, check_pressure_prediction_origin, "R1"},
        {{"native.regression.addition-enthalpy", "addition-enthalpy"}, check_addition_enthalpy, "R2"},
        {{"native.regression.phase-bulk-relative-permittivity", "phase-bulk-relative-permittivity"}, check_phase_bulk_relative_permittivity, "R2"},
        {{"native.regression.merkley-saturation-loading", "merkley-saturation-loading"}, check_merkley_saturation_loading, "merkley-saturation-loading"},
        {{"native.regression.saturation-capped-addition", "saturation-capped-addition"}, check_saturation_capped_addition, "R1"},
        {{"native.regression.addition-loading-cap-origin", "addition-loading-cap-origin"}, check_addition_loading_cap_origin, "R1"},
        {{"native.regression.ln-k", "ln-k"}, check_log_constant, "R2"},
        {{"native.regression.r1-f1", "R1-F1"}, check_f1, "R1"},
        {{"native.regression.r1-f2", "R1-F2"}, check_f2, "R1"},
        {{"native.regression.r1-f3", "R1-F3"}, check_f3_f4, "R1"},
        {{"native.regression.r1-f5", "R1-F5"}, check_f5_f6, "R1"},
        {{"native.regression.r1-f7", "R1-F7"}, check_f7_f8, "R1"},
        {{"native.regression.r1-f9", "R1-F9"}, check_f9_f10, "R1"},
        {{"native.regression.d86", "D86"}, check_d86, "R1"},
        {{"native.regression.r2-j1", "R2-J1"}, check_j1, "R2"},
        {{"native.regression.r2-j2", "R2-J2"}, check_j2, "R2"},
        {{"native.regression.r2-minimax-consistency", "minimax-consistency"}, check_minimax_consistency, "R2"},
        {{"native.regression.reaction-derivatives", "reaction-derivatives"}, check_reaction_derivatives, "R2"},
        {{"native.regression.reaction-recovery", "reaction-recovery"}, check_reaction_recovery, "R2"},
        {{"native.regression.reaction-enthalpy-shift", "reaction-enthalpy-shift"}, check_reaction_enthalpy_shift, "R2"},
        {{"native.regression.reaction-rejections", "reaction-rejections"}, check_reaction_rejections, "R2"},
        {{"native.regression.reactive-cp", "reactive-cp"}, check_reactive_cp},
        {{"native.regression.cp-derivatives", "cp-derivatives"}, check_cp_derivatives, "R2"},
        {{"native.regression.enthalpy-targets", "enthalpy-targets"}, check_enthalpy_targets, "R2"},
        {{"native.regression.cp-recovery", "cp-recovery"}, check_cp_recovery, "R2"},
        {{"native.regression.r3", "R3"}, check_r3, "R2"},
    });
}
