#include "recording_support.hpp"

namespace equilibrium_checks {
void check_s2();
void check_pure_saturation();
void check_e2_solve();
void check_species_thermochemistry();
void check_trial_refinement();
void check_fixed_state_plane_uncertainty();
void check_reference_parameter_coverage();
}
namespace reactive_caloric_checks {
void cheap(void (*)());
void isothermal_row_columns();
}
namespace caloric_specification_checks { void internal_energy_specification(); }

int main(int argc, char** argv) {
    using namespace equilibrium_checks;
    return recording_support::run(argc, argv, {
        {{"native.equilibrium.species-thermochemistry", "species-thermochemistry", "Automatic_fast"}, check_species_thermochemistry},
        {{"native.equilibrium.internal-energy-specification", "internal-energy-specification", "Automatic_fast"}, caloric_specification_checks::internal_energy_specification, "internal-energy-specification"},
        {{"native.equilibrium.reference-parameter-coverage", "reference-parameter-coverage", "Automatic_fast"}, check_reference_parameter_coverage},
        {{"native.equilibrium.fixed-state-plane-uncertainty", "fixed-state-plane-uncertainty", "Automatic_fast"}, check_fixed_state_plane_uncertainty},
        {{"native.equilibrium.trial-refinement", "trial-refinement", "Automatic_fast"}, check_trial_refinement},
        {{"native.equilibrium.reference-caloric-identities", "reference-caloric-identities", "Automatic_fast"}, [] { reactive_caloric_checks::cheap(reactive_caloric_checks::isothermal_row_columns); }, "S2"},
        {{"native.equilibrium.s2", "S2", "Automatic_fast"}, check_s2},
        {{"native.equilibrium.e2-solve", "E2-6", "Automatic_fast"}, [] { check_pure_saturation(); check_e2_solve(); }},
    });
}
