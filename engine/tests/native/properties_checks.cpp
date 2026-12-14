#include "recording_support.hpp"

// The case registry. Each case function is defined in one properties_*_checks.cpp unit.
namespace properties_checks {
void electrolyte_reference_model();
void pressure_state_model();
void phase_hessian_producer();
void isothermal_phase_hessian();
void solvent_activity_state_model();
void reference_taylor_batch_model();
void thread_exit_hessian();
void residual_cv_temperature_extraction();
void born_parameter_columns();
void born_solvation_subset();
void reference_f8();
void reference_f9();
void reference_taylor_signed_zero();
void reference_limits();
void residual_properties_and_caloric_ladders();
void residual_internal_energy_identity_ladder();
void derivatives_and_limits();
void finite_difference_gradient();
void hessian_reference();
void hessian_fd_and_pressure_slope();
void same_sign_pair_is_inert();
void parameter_derivative_and_helpers();
void core_c2_parameter_coordinates();
void density_and_reference();
void properties_p2();
void properties_thermochemistry_p3();
void properties_p4();
void cache_invariance();
void modular_permittivity_actions();
void solvent_mixture_permittivity();
void primitive_msa();
void ion_pair();
void local_field();
void density_correlated_ion_suppression();
void pressure_closed_ion_suppression_fit();
void electrolyte_parameter_actions();
void energy_e5_ladder();
void energy_action_ladders();
void neutral_property_pressure_hessian();
void log_fugacity_actions();
void apparent_formula();
void henry_columns();
void mixing_properties();
void liquid_reference_branch_evidence();
void joule_thomson_identities();
void virial();
void multipole();
void temperature_laws();
void cation_mixing();
void ion_mixing();
void pathway_weight();
}  // namespace properties_checks

int main(int argc, char** argv) {
    using namespace properties_checks;
    return recording_support::run(argc, argv, {
        {{"native.properties.reference-taylor-batch-model", "reference-taylor-batch-model"}, reference_taylor_batch_model},
        {{"native.properties.pressure-state-model", "pressure-state-model"}, pressure_state_model},
        {{"native.properties.phase-hessian-producer", "phase-hessian-producer"}, phase_hessian_producer},
        {{"native.properties.isothermal-phase-hessian", "isothermal-phase-hessian"}, isothermal_phase_hessian},
        {{"native.properties.solvent-activity-state-model", "solvent-activity-state-model"}, solvent_activity_state_model},
        {{"native.properties.electrolyte-reference-model", "electrolyte-reference-model"}, electrolyte_reference_model},
        {{"native.properties.thread-exit", "ThreadExit"}, thread_exit_hessian},
        {{"native.properties.residual-cv-temperature-extraction", "ResidualCvTemperature"}, residual_cv_temperature_extraction},
        {{"native.properties.born-parameter", "BornParameter"}, born_parameter_columns},
        {{"native.properties.born-solvation", "BornSolvation"}, born_solvation_subset},
        {{"native.properties.reference-f8", "F8"}, reference_f8, "F8"},
        {{"native.properties.reference-f9", "F9"}, reference_f9, "F9"},
        {{"native.properties.reference-taylor-signed-zero", "reference-taylor-signed-zero"}, reference_taylor_signed_zero},
        {{"native.properties.reference-limits", "ReferenceLimits"}, reference_limits, "ReferenceLimits"},
        {{"native.properties.p1", "P1"}, residual_properties_and_caloric_ladders, "P1"},
        {{"native.properties.f1", "F1"}, residual_internal_energy_identity_ladder, "F1"},
        {{"native.properties.m2", "M2"}, derivatives_and_limits},
        {{"native.properties.m3", "M3"}, finite_difference_gradient},
        {{"native.properties.m4", "M4"}, hessian_reference},
        {{"native.properties.m5", "M5"}, hessian_fd_and_pressure_slope},
        {{"native.properties.m6", "M6"}, same_sign_pair_is_inert},
        {{"native.properties.m7", "M7"}, parameter_derivative_and_helpers},
        {{"native.properties.c2", "C2"}, core_c2_parameter_coordinates},
        {{"native.properties.m8", "M8"}, density_and_reference},
        {{"native.properties.p2", "P2"}, properties_p2, "P2"},
        {{"native.properties.p3", "P3"}, properties_thermochemistry_p3, "P3"},
        {{"native.properties.p4", "P4"}, properties_p4, "P4"},
        {{"native.properties.m9", "M9"}, cache_invariance},
        {{"native.properties.issue26", "Issue26"}, modular_permittivity_actions},
        {{"native.properties.local-field", "LocalField"}, local_field},
        {{"native.properties.ion-pair", "IonPair"}, ion_pair},
        {{"native.properties.primitive-msa", "PrimitiveMSA"}, primitive_msa},
        {{"native.properties.solvent-mixture-permittivity", "SolventMixturePermittivity"}, solvent_mixture_permittivity},
        {{"native.properties.density-correlated-ion-suppression", "DensityCorrelatedIonSuppression"}, density_correlated_ion_suppression},
        {{"native.properties.pressure-closed-ion-suppression-fit", "PressureClosedIonSuppressionFit"}, pressure_closed_ion_suppression_fit},
        {{"native.properties.electrolyte-coordinates", "ElectrolyteCoordinates"}, electrolyte_parameter_actions},
        {{"native.properties.e5-ladder", "C4"}, energy_e5_ladder},
        {{"native.properties.issue26e", "Issue26E"}, energy_action_ladders},
        {{"native.properties.issue10", "Issue10"}, neutral_property_pressure_hessian},
        {{"native.properties.log-fugacity", "LogFugacity"}, log_fugacity_actions},
        {{"native.properties.cation-mixing", "CationMixing"}, cation_mixing},
        {{"native.properties.ion-mixing", "IonMixing"}, ion_mixing},
        {{"native.properties.virial", "Virial"}, virial},
        {{"native.properties.multipole", "Multipole"}, multipole},
        {{"native.properties.temperature-laws", "TemperatureLaws"}, temperature_laws},
        {{"native.properties.pathway-weight", "PathwayWeight"}, pathway_weight},
        {{"native.properties.apparent", "Apparent"}, apparent_formula},
        {{"native.properties.henry", "Henry"}, henry_columns},
        {{"native.properties.mixing", "Mixing"}, mixing_properties},
        {{"native.properties.issue423", "Issue423"}, liquid_reference_branch_evidence},
        {{"native.properties.joule-thomson", "JouleThomson"}, joule_thomson_identities},
    });
}
