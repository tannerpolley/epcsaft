#include "reactive_caloric_shared.hpp"
#include "one_component_two_density_inputs.hpp"
#include "regression/observations.hpp"
#include "surface/parameter_builder.hpp"

namespace equilibrium_checks {
const epcsaft::NeutralReferenceReactionDiagnostic::Derivative& temperature_parameter_column(
    const epcsaft::NeutralReferenceReactionDiagnostic& diagnostic, std::size_t coordinate) {
    for (const auto& column : diagnostic.derivatives)
        if (column.temperature_order == 1 && column.pressure_order == 0 && column.parameter == coordinate) return column;
    throw std::logic_error("missing C_Ttheta column");
}

void check_s2() {
    epcsaft::HelmholtzModel model(properties_support::neutral_ternary());
    auto binary = equilibrium_support::flash(3);
    binary.phases = {equilibrium_support::phase("V", epcsaft::equilibrium::PhaseKind::Vapor),
                     equilibrium_support::phase("L", epcsaft::equilibrium::PhaseKind::Liquid)};
    binary.temperature.value = 180.0;
    binary.pressure.value = 1.0e5;
    const auto result = epcsaft::equilibrium::solve_equilibrium(model, binary);
    recording_support::compare("binary-success", "success", "bool", result.success ? 1.0 : 0.0, 1.0,
        recording_support::Rule::ReferenceOrOne, 0.0, 0.0, "stability",
        recording_support::fields({recording_support::field("T", binary.temperature.value),
                                   recording_support::field("P", binary.pressure.value),
                                   recording_support::field("feed", binary.feed.values)}));
    const bool binary_curvature_positive = std::isfinite(result.reduced_hessian_minimum)
        && result.reduced_hessian_minimum > 0.0;
    recording_support::compare_custom("binary-curvature", "reduced_hessian_minimum", "1",
        result.reduced_hessian_minimum, 0.0, "isfinite(model) && model > reference", binary_curvature_positive,
        "stability", recording_support::fields({recording_support::field("T", binary.temperature.value),
                                         recording_support::field("P", binary.pressure.value),
                                         recording_support::field("feed", binary.feed.values)}));
    CHECK(result.success && binary_curvature_positive);
    const auto reactive = epcsaft::equilibrium::solve_equilibrium(
        epcsaft::HelmholtzModel(equilibrium_support::synthetic_reactive_ternary()),
        equilibrium_support::synthetic_reactive_problem());
    recording_support::compare("reactive-success", "success", "bool", reactive.success ? 1.0 : 0.0, 1.0,
        recording_support::Rule::ReferenceOrOne, 0.0, 0.0, "stability",
        recording_support::fields({recording_support::field("T", 298.15),
                                   recording_support::field("P", 1.0e5),
                                   recording_support::field("feed", std::vector<double>{0.05, 0.475, 0.475})}));
    const bool reactive_curvature_positive = std::isfinite(reactive.reduced_hessian_minimum)
        && reactive.reduced_hessian_minimum > 0.0;
    recording_support::compare_custom("reactive-curvature", "reduced_hessian_minimum", "1",
        reactive.reduced_hessian_minimum, 0.0, "isfinite(model) && model > reference", reactive_curvature_positive,
        "stability", recording_support::fields({recording_support::field("T", 298.15),
                                         recording_support::field("P", 1.0e5),
                                         recording_support::field("feed", std::vector<double>{0.05, 0.475, 0.475})}));
    CHECK(reactive.success && reactive_curvature_positive);

    // #84: the native all-solute path must include the density factor, retain
    // the selected pressure, and reject a charged reaction before any solve.
    epcsaft::HelmholtzModel reference_model(properties_support::neutral_ternary());
    const auto ratios = [](std::vector<double> values) {
        epcsaft::NeutralReferenceDeclaration declaration;
        declaration.solvent_index = 0;
        declaration.standard_molality_mol_per_kg = 1.0;
        declaration.solute_molality_ratios = values;
        return declaration;
    };
    const std::vector<double> nu = {-1.0, 2.0, 0.0};
    const auto reference = epcsaft::ReactionReference{
        std::nullopt, epcsaft::ReferenceSourceBasis::RawMoleFractionInfiniteDilution};
    const auto first = epcsaft::reaction_reference(
        reference_model, 300.0, 1.0e5, ratios({0.0, 1.0, 1.0}), nu, reference);
    const auto second = epcsaft::reaction_reference(
        reference_model, 300.0, 1.0e5, ratios({0.0, 2.0, 1.0}), nu, reference);
    CHECK(first.status == epcsaft::NeutralReferenceStatus::Available
          && second.status == epcsaft::NeutralReferenceStatus::Available);
    CHECK(first.partial().has_value() && second.partial().has_value());
    const double path_gap = std::abs(*first.partial() - *second.partial());
    recording_support::compare_custom("neutral-reference/path-gap", "terminal_contraction_gap", "1", path_gap, 5.0e-5,
        "isfinite(model) && model <= reference", path_gap <= 5.0e-5, "independent-neutral-paths",
        recording_support::fields({recording_support::field("T", 300.0),
            recording_support::field("P", 1.0e5), recording_support::field("nu", nu)}));
    const double molality = 1.0e-14;
    const double solvent_moles = 1.0 / reference_model.parameters().molar_mass_kg_per_mol[0];
    const double total = solvent_moles + 2.0 * molality;
    const std::vector<double> terminal_x = {
        solvent_moles / total, molality / total, molality / total};
    const auto terminal = reference_model.state_at_pressure(
        300.0, 1.0e5, terminal_x, epcsaft::DensityBranch::Liquid);
    CHECK(terminal.log_fugacity_coefficient.has_value());
    double identity = 0.0;
    for (std::size_t i = 0; i < nu.size(); ++i)
        identity += nu[i] * ((*terminal.log_fugacity_coefficient)[i].value()
            + std::log(1.0e5 / (epcsaft::GAS_CONSTANT_J_PER_MOL_K * 300.0)));
    recording_support::compare("neutral-reference/lambda-identity", "terminal_contraction", "1",
        *first.partial(), identity, recording_support::Rule::ReferenceOrOne, 0.0, 1.0e-9,
        "fugacity-pressure-identity",
        recording_support::field("rho", terminal.molar_density));
    const auto fixed_pressure = epcsaft::reaction_reference(
        reference_model, 300.0, 2.0e5, ratios({0.0, 1.0, 1.0}), nu,
        epcsaft::ReactionReference{1.0e5, reference.source_basis});
    auto read_problem = equilibrium_support::flash(3);
    read_problem.temperature.value = 300; read_problem.pressure.value = 2e5;
    read_problem.source_reference = ratios({0, 1, 1});
    read_problem.reactions = {{"raw", nu, 1.0, {}, {}, epcsaft::ReactionReference{1e5, reference.source_basis}},
        {"density", nu, 1.0}};
    epcsaft::equilibrium::EquilibriumResult snapshot;
    snapshot.model_identity = reference_model.identity(); snapshot.declaration = std::make_shared<epcsaft::equilibrium::EquilibriumProblem>(read_problem);
    snapshot.phase_count = 1; snapshot.temperature = 300; snapshot.pressure = 2e5; snapshot.amounts = {0};
    snapshot.mole_fractions = {0.5, 0.3, 0.2};
    const auto finite = reference_model.state_at_pressure(300, 2e5, snapshot.mole_fractions, epcsaft::DensityBranch::Liquid);
    snapshot.molar_densities = {finite.molar_density};
    const auto read_rows = epcsaft::equilibrium::reaction_activities(reference_model, snapshot);
    double density_q = 0;
    for (std::size_t i = 0; i < 3; ++i) density_q += nu[i] * (std::log(snapshot.mole_fractions[i] * finite.molar_density)
        + epcsaft::require_component_property(finite.residual_chemical_potential_over_rt[i]));
    CHECK(read_rows.size() == 2 && read_rows[0].reference_pressure_pa == 1e5);
    CHECK(read_rows[0].log_quotient && read_rows[1].log_quotient);
    CHECK(std::abs(*read_rows[1].log_quotient - density_q) <= 1e-10);
    CHECK(std::abs(*read_rows[0].log_quotient - density_q + *fixed_pressure.partial()) <= 1e-10);
    std::printf("activity-source,lnQ=%.17g,densityQ=%.17g,C=%.17g,error=%.17g\n", *read_rows[0].log_quotient,
        density_q, *fixed_pressure.partial(), *read_rows[0].log_quotient - density_q + *fixed_pressure.partial());
    auto two_phases = std::make_shared<epcsaft::equilibrium::EquilibriumProblem>(read_problem);
    two_phases->phases.push_back(read_problem.phases[0]); snapshot.declaration = two_phases; snapshot.phase_count = 2;
    snapshot.amounts.push_back(1); snapshot.molar_densities.push_back(finite.molar_density);
    snapshot.mole_fractions = {0.5,0.3,0.2,0.5,0.3,0.2};
    const auto phased = epcsaft::equilibrium::reaction_activities(reference_model, snapshot);
    CHECK(phased.size() == 4 && phased[2].phase_index == 1 && phased[2].reaction_index == 0);
    CHECK(phased[2].log_quotient == read_rows[0].log_quotient && phased[3].log_quotient == read_rows[1].log_quotient);
    const auto system_pressure = epcsaft::reaction_reference(
        reference_model, 300.0, 2.0e5, ratios({0.0, 1.0, 1.0}), nu, reference);
    CHECK(fixed_pressure.status == epcsaft::NeutralReferenceStatus::Available
          && system_pressure.status == epcsaft::NeutralReferenceStatus::Available
          && fixed_pressure.reference_pressure_pa == 1.0e5
          && fixed_pressure.partial().has_value()
          && system_pressure.partial().has_value());
    CHECK(std::abs(*fixed_pressure.partial() - *first.partial()) <= 1.0e-12);
    const double pressure_gap = std::abs(
        *system_pressure.partial() - *fixed_pressure.partial());
    recording_support::compare_custom("neutral-reference/pressure-path", "pressure_contraction_gap", "1", pressure_gap,
        1.0e-6, "isfinite(model) && model > reference", pressure_gap > 1.0e-6, "source-pressure-selection",
        recording_support::fields({recording_support::field("system_pressure", 2.0e5),
            recording_support::field("reference_pressure", 1.0e5)}));
    CHECK(system_pressure.partial(0, 1).has_value()
          && system_pressure.partial(0, 2).has_value()
          && fixed_pressure.partial(0, 1).has_value()
          && fixed_pressure.partial(0, 2).has_value()
          && *fixed_pressure.partial(0, 1) == 0.0
          && *fixed_pressure.partial(0, 2) == 0.0);
    const double pressure_step = 100.0;
    const auto lower_pressure = epcsaft::reaction_reference(
        reference_model, 300.0, 2.0e5 - pressure_step, ratios({0.0, 1.0, 1.0}), nu, reference);
    const auto upper_pressure = epcsaft::reaction_reference(
        reference_model, 300.0, 2.0e5 + pressure_step, ratios({0.0, 1.0, 1.0}), nu, reference);
    CHECK(lower_pressure.partial().has_value()
          && upper_pressure.partial().has_value());
    const double centered_pressure_derivative =
        (*upper_pressure.partial() - *lower_pressure.partial())
        / (2.0 * pressure_step);
    const double centered_pressure_second_derivative =
        (*upper_pressure.partial()
            - 2.0 * *system_pressure.partial()
            + *lower_pressure.partial())
        / (pressure_step * pressure_step);
    const auto jet_close = [](double left, double right) {
        return std::abs(left - right) <= 1.0e-3
            * std::max({std::abs(left), std::abs(right), 1.0e-12});
    };
    CHECK(jet_close(*system_pressure.partial(0, 1),
                    centered_pressure_derivative)
          && jet_close(*system_pressure.partial(0, 2),
                       centered_pressure_second_derivative));

    // Identical EOS species provide a finite nonideal counterproof: the density
    // term and residual chemical potential do not separate into an ideal -1/P law.
    // 1e7 Pa keeps the ethane-like solvent on the liquid side (#423).
    auto identical_parameters = properties_support::parameters(2);
    identical_parameters.segment_count = {1.6069, 1.6069};
    identical_parameters.sigma_constant = {3.5206, 3.5206};
    identical_parameters.dispersion_energy_over_k = {191.42, 191.42};
    identical_parameters.molar_mass_kg_per_mol = {0.03007, 0.03007};
    epcsaft::HelmholtzModel identical_model(identical_parameters);
    const auto identical_declaration = ratios({0.0, 1.0});
    const std::vector<double> identical_nu = {-2.0, 1.0};
    const auto identical_reference = epcsaft::reaction_reference(
        identical_model, 300.0, 1.0e7, identical_declaration, identical_nu, reference);
    CHECK(identical_reference.status == epcsaft::NeutralReferenceStatus::Available
          && identical_reference.partial(0, 1).has_value()
          && identical_reference.partial(0, 2).has_value());
    const double identical_molality = 1.0e-14;
    const double identical_solvent_moles = 1.0 / identical_parameters.molar_mass_kg_per_mol[0];
    const double identical_total = identical_solvent_moles + identical_molality;
    const auto identical_terminal = identical_model.state_at_pressure(
        300.0, 1.0e7,
        {identical_solvent_moles / identical_total, identical_molality / identical_total},
        epcsaft::DensityBranch::Liquid);
    const double identical_cp = -1.0 / (
        identical_terminal.molar_density * epcsaft::GAS_CONSTANT_J_PER_MOL_K * 300.0);
    const double identical_cpp = 1.0 / (
        identical_terminal.molar_density * identical_terminal.molar_density
        * epcsaft::GAS_CONSTANT_J_PER_MOL_K * 300.0
        * identical_terminal.pressure_density_derivative);
    CHECK(jet_close(*identical_reference.partial(0, 1), identical_cp)
          && jet_close(*identical_reference.partial(0, 2),
                       identical_cpp));

    // #84 temperature slope, common native/Python case: aqueous NaCl with the formula
    // reaction H2O = Na+ + Cl- at the system pressure and at a fixed 2e5 Pa source.
    // dC/dT|_P against a centered same-branch terminal difference; floor: truncation
    // step^2 C^(3)/6 ~ (0.01/298)^2 |C'| and value roundoff/step are below 1e-7 relative.
    // The measured multiplier M = T|dD|/|dC| qualifies the observed slope criterion.
    {
        epcsaft::HelmholtzModel ionic(properties_support::aqueous_electrolyte());
        const auto declaration = ratios({0.0, 1.0, 1.0});
        const std::vector<std::vector<double>> rows = {{-1.0, 1.0, 1.0}, {-1.0, 1.0, 1.0}};
        const std::vector<epcsaft::ReactionReference> sources = {
            reference, epcsaft::ReactionReference{2.0e5, reference.source_basis}};
        const double temperature = 298.15, pressure = 1.0e5, step = 1.0e-2;
        const auto center = epcsaft::reaction_references(
            ionic, temperature, pressure, declaration, rows, sources, 0, std::nullopt, 2);
        const auto lower = epcsaft::reaction_references(
            ionic, temperature - step, pressure, declaration, rows, sources, 0, std::nullopt, 1);
        const auto upper = epcsaft::reaction_references(
            ionic, temperature + step, pressure, declaration, rows, sources, 0, std::nullopt, 1);
        // #138 calorics: water carries a manufactured ideal-gas record (cp 33.59 J/(mol K),
        // h = -241826 J/mol at 298.15 K); Na+ and Cl- have none and are reaction-completed.
        epcsaft::ThermochemistryRecord water_record;
        water_record.standard_pressure = 1.0e5;
        water_record.component_intervals = {{{200.0, 500.0, true, true, {epcsaft::IdealPolynomial{
            {33.59}, 298.15, -241826.0, 188.83}, 1.0e5}}}, {}, {}};
        epcsaft::HelmholtzModel ionic_thermal(properties_support::aqueous_electrolyte(), {}, water_record);
        for (std::size_t row = 0; row < rows.size(); ++row) {
            CHECK(center[row].partial(1).has_value()
                  && lower[row].partial().has_value()
                  && upper[row].partial().has_value());
            const double slope = *center[row].partial(1);
            const double centered = (*upper[row].partial()
                - *lower[row].partial()) / (2.0 * step);
            const std::string label = row == 0 ? "system-pressure" : "fixed-pressure";
            const auto inputs = recording_support::fields({
                recording_support::field("T", temperature), recording_support::field("P", pressure),
                recording_support::field("P_ref", sources[row].reference_pressure_pa.value_or(pressure)),
                recording_support::field("step", step)});
            recording_support::compare("neutral-reference/temperature-slope/" + label, "dC_dT", "1/K", slope, centered,
                recording_support::Rule::ReferenceScale, 0.0, 1.0e-6, "centered-terminal-difference", inputs);
            // The same manufactured formula-reaction solve as the Python test; its first-order
            // T and T/P actions of x_Na are the rows that the installed wheel must reproduce.
            auto problem = equilibrium_support::flash(3);
            problem.temperature = epcsaft::equilibrium::FreeValue::fixed(temperature);
            problem.pressure = epcsaft::equilibrium::FreeValue::fixed(pressure);
            problem.feed.values = {1.0, 1.0e-6, 1.0e-6};
            problem.source_reference = declaration;
            problem.reactions = {{"H2O=Na++Cl-", rows[row], std::nullopt, std::nullopt,
                epcsaft::ReactionLogPolynomial{std::log(1.0e-8), 0.0, 0.0, 0.0, 298.15, 250.0, 350.0,
                                               "analytic-source"}, sources[row]}};
            const auto solved = epcsaft::equilibrium::solve_equilibrium(ionic, problem);
            CHECK(solved.success);
            const auto compiled = epcsaft::equilibrium::compile_problem(ionic, problem);
            epcsaft::equilibrium::SolvedStateObservable sodium;
            sodium.kind = epcsaft::equilibrium::SolvedStateObservableKind::PhaseMoleFraction;
            sodium.component = 1;
            for (const auto& [name, direction] : std::vector<std::pair<std::string,
                     epcsaft::equilibrium::SolvedStateActionDirection>>{
                     {"T", {1.0, 0.0, {0.0, 0.0, 0.0}, {}}}, {"T+P", {1.0, 1.0e5, {0.0, 0.0, 0.0}, {}}}}) {
                const auto action = epcsaft::equilibrium::solved_state_actions(
                    compiled, solved, {{sodium}, {direction}}).results[0];
                CHECK(action.status == epcsaft::equilibrium::SolvedStateActionStatus::Available
                      && action.action.has_value());
                recording_support::observe("reference-temperature/ionic/" + std::string(row == 0 ? "system" : "fixed")
                     + "/dx_Na/" + name,
                    "dx_Na", "1/K", action.action.value_or(0.0), std::nullopt, "solved-state-first-action", inputs);
            }
            // Order two on the ionic ladder (Born, density and association third-derivative chains;
            // the sqrt(m) limit removes the Debye-Hueckel tail, so it is not tested here) against the
            // centered difference of the order-one slope; floor: step^2 |d4C/dT4|/6 and slope
            // roundoff/step, below 1e-7 relative. Admission is sized to cp: R T^2 max|dD2|.
            CHECK(center[row].partial(2).has_value()
                  && lower[row].partial(1).has_value()
                  && upper[row].partial(1).has_value());
            const double second = center[row].partial(2).value_or(0.0);
            const double second_centered = (upper[row].partial(1).value_or(0.0)
                - lower[row].partial(1).value_or(0.0)) / (2.0 * step);
            recording_support::compare("neutral-reference/temperature-second-slope/" + label, "d2C_dT2", "1/K^2",
                second, second_centered, recording_support::Rule::ReferenceScale, 0.0, 1.0e-6,
                "centered-slope-difference", inputs);
            const auto thermal_solved = epcsaft::equilibrium::solve_equilibrium(ionic_thermal, problem);
            CHECK(thermal_solved.success);
            epcsaft::equilibrium::SolvedStateObservable enthalpy, capacity;
            enthalpy.kind = capacity.kind = epcsaft::equilibrium::SolvedStateObservableKind::PhaseProperty;
            enthalpy.property = epcsaft::PropertyObservable::TotalEnthalpy;
            capacity.property = epcsaft::PropertyObservable::TotalIsobaricHeatCapacity;
            const auto calorics = epcsaft::equilibrium::solved_state_actions(
                epcsaft::equilibrium::compile_problem(ionic_thermal, problem), thermal_solved,
                {{enthalpy, capacity}, {{0.0, 0.0, {0.0, 0.0, 0.0}, {}}}}).results;
            for (std::size_t i = 0; i < 2; ++i) {
                CHECK(calorics[i].status == epcsaft::equilibrium::SolvedStateActionStatus::Available
                      && calorics[i].value.has_value());
                recording_support::observe("reference-calorics/ionic/" + std::string(row == 0 ? "system" : "fixed")
                     + (i == 0 ? "/h" : "/cp"),
                    i == 0 ? "h" : "cp", i == 0 ? "J/mol" : "J/(mol K)", calorics[i].value.value_or(0.0), std::nullopt,
                    "reference-species-calorics", inputs);
            }
        }
    }
    // #333 retains the low-permittivity reference on the same analytic solvent limit.
    {
        auto parameters = properties_support::aqueous_electrolyte();
        parameters.relative_permittivity[0] = 30.0;
        const auto low = epcsaft::reaction_reference(epcsaft::HelmholtzModel(parameters),
            298.15, 1.0e5, ratios({0.0, 1.0, 1.0}), {-1.0, 1.0, 1.0}, reference);
        CHECK(low.status == epcsaft::NeutralReferenceStatus::Available && low.partial());
    }
    // #138 order-two slope on the associating MEA-water fixture, solvent water, formula
    // reaction H2O = MEA: d2C/dT2|_P against the centered difference of dC/dT|_P; floor:
    // truncation step^2 |d4C/dT4|/6 and slope roundoff/step, both below 1e-7 relative.
    {
        epcsaft::HelmholtzModel associating(properties_support::associating_binary());
        epcsaft::NeutralReferenceDeclaration water;
        water.solvent_index = 1;
        water.solute_molality_ratios = {1.0, 0.0};
        water.standard_molality_mol_per_kg = 1.0;
        const std::vector<std::vector<double>> rows = {{1.0, -1.0}};
        const std::vector<epcsaft::ReactionReference> sources = {reference};
        const double temperature = 313.15, pressure = 1.0e5, step = 1.0e-2;
        const auto center = epcsaft::reaction_references(
            associating, temperature, pressure, water, rows, sources, 0, std::nullopt, 2);
        const auto lower = epcsaft::reaction_references(
            associating, temperature - step, pressure, water, rows, sources, 0, std::nullopt, 1);
        const auto upper = epcsaft::reaction_references(
            associating, temperature + step, pressure, water, rows, sources, 0, std::nullopt, 1);
        CHECK(center[0].partial(2).has_value()
              && lower[0].partial(1).has_value()
              && upper[0].partial(1).has_value());
        const double second = center[0].partial(2).value_or(0.0);
        const double centered = (upper[0].partial(1).value_or(0.0)
            - lower[0].partial(1).value_or(0.0)) / (2.0 * step);
        const auto inputs = recording_support::fields({
            recording_support::field("T", temperature), recording_support::field("P", pressure),
            recording_support::field("step", step)});
        recording_support::compare("neutral-reference/temperature-second-slope/associating", "d2C_dT2", "1/K^2",
            second, centered, recording_support::Rule::ReferenceScale, 0.0, 1.0e-6, "centered-slope-difference", inputs);

    }

    // #210 F1(i): identical ethane keeps the reference species identical, so the
    // mixed reference slope is the pure-fluid residual enthalpy parameter action.
    {
        constexpr double temperature = 260.0, pressure = 3.0e6;
        const std::vector<epcsaft::ActiveParameter> active = {
            {epcsaft::ParameterFamily::DispersionEnergyOverK, {0}},
            {epcsaft::ParameterFamily::DispersionEnergyOverK, {1}}};
        const epcsaft::HelmholtzModel pair(identical_parameters, active);
        const epcsaft::HelmholtzModel pure(
            properties_support::ethane(),
            {{epcsaft::ParameterFamily::DispersionEnergyOverK, {0}}});
        const std::vector<epcsaft::ReactionReference> sources = {
            reference, {5.0e6, reference.source_basis}};
        for (std::size_t source = 0; source < sources.size(); ++source) {
            const auto diagnostic = epcsaft::reaction_references(
                pair, temperature, pressure, identical_declaration, {identical_nu},
                {sources[source]}, 0, std::nullopt, 1, {0, 1}).front();
            const double mixed_s0 = diagnostic.partial(1, 0, 0).value_or(NAN);
            const double mixed_s1 = diagnostic.partial(1, 0, 1).value_or(NAN);
            const double mixed = mixed_s0 + mixed_s1;
            const double reference_pressure = sources[source].reference_pressure_pa.value_or(pressure);
            const auto pure_action = pure.pressure_actions(
                temperature, reference_pressure, {1.0}, epcsaft::DensityBranch::Liquid,
                {epcsaft::PropertyObservable::ResidualEnthalpy},
                {{0.0, 0.0, {0.0}, {{epcsaft::ParameterFamily::DispersionEnergyOverK, {0}, 1.0}}}});
            CHECK(diagnostic.status == epcsaft::NeutralReferenceStatus::Available
                  && std::isfinite(mixed) && pure_action.results.size() == 1
                  && pure_action.results[0].status == epcsaft::PropertyActionStatus::Available
                  && pure_action.results[0].action.has_value());
            const double scaled_mixed = epcsaft::GAS_CONSTANT_J_PER_MOL_K
                * temperature * temperature * mixed;
            const double pure_slope = pure_action.results.empty()
                ? std::numeric_limits<double>::quiet_NaN()
                : pure_action.results[0].action.value_or(std::numeric_limits<double>::quiet_NaN());
            const bool agrees = std::isfinite(scaled_mixed) && std::isfinite(pure_slope)
                && std::abs(scaled_mixed - pure_slope) <= 1.0e-9 * std::abs(pure_slope);
            const auto inputs = recording_support::fields({
                recording_support::field("case", "N"),
                recording_support::field("source", source == 0 ? "system" : "fixed"),
                recording_support::field("T_K", temperature),
                recording_support::field("P_Pa", pressure),
                recording_support::field("P_ref_Pa", reference_pressure),
                recording_support::field("epsilon_over_k_K", 191.42),
                recording_support::field("C_Ttheta_s0", mixed_s0),
                recording_support::field("C_Ttheta_s1", mixed_s1),
                recording_support::field("C_Ttheta", mixed),
                recording_support::field("C_Ttheta_site_residual_s0", temperature_parameter_column(diagnostic, 0).diagnostics.association_residual),
                recording_support::field("C_Ttheta_site_residual_s1", temperature_parameter_column(diagnostic, 1).diagnostics.association_residual),
                recording_support::field("R_T2_C_Ttheta_J_per_mol_K", scaled_mixed),
                recording_support::field("pure_pressure_action_J_per_mol_K", pure_slope)});
            const std::string id = std::string("neutral-reference/temperature-parameter/N/")
                + (source == 0 ? "system" : "fixed") + "/tied-epsilon/pure-identity";
            recording_support::compare_custom(id, "R_T2_C_Ttheta", "J/(mol K)", scaled_mixed, pure_slope,
                "abs(model-reference)<=1e-9*abs(reference)", agrees, "identical-species-gibbs-helmholtz", inputs);
        }
    }

    // #210 F1(ii): on aqueous NaCl, qualify both mixed-slope directions against
    // independent centered theta and T differences at h and 2h.
    {
        constexpr double temperature = 298.15, pressure = 1.0e5, temperature_step = 1.0e-2;
        const auto parameters = properties_support::aqueous_electrolyte();
        const epcsaft::NeutralReferenceDeclaration declaration = ratios({0.0, 1.0, 1.0});
        const std::vector<double> stoichiometry = {-1.0, 1.0, 1.0};
        const std::vector<epcsaft::ActiveParameter> active = {
            {epcsaft::ParameterFamily::DispersionEnergyOverK, {0}},
            {epcsaft::ParameterFamily::SigmaConstant, {1}}};
        const epcsaft::HelmholtzModel model(parameters, active);
        const std::vector<epcsaft::ReactionReference> sources = {
            reference, {2.0e5, reference.source_basis}};
        const double steps[] = {0.05, 5.0e-4};
        const char* names[] = {"water-epsilon", "sodium-sigma"};
        const char* units[] = {"K", "angstrom"};
        const auto shifted_parameters = [&](std::size_t coordinate, double shift) {
            auto shifted = properties_support::aqueous_electrolyte();
            if (coordinate == 0) shifted.dispersion_energy_over_k[0] += shift;
            else shifted.sigma_constant[1] += shift;
            return shifted;
        };
        const auto temperature_slope = [&](const epcsaft::HelmholtzModel& current,
                                           double at_temperature,
                                           const epcsaft::ReactionReference& source) {
            const auto diagnostic = epcsaft::reaction_references(
                current, at_temperature, pressure, declaration, {stoichiometry}, {source},
                0, std::nullopt, 1, {}).front();
            CHECK(diagnostic.status == epcsaft::NeutralReferenceStatus::Available
                  && diagnostic.partial(1).has_value());
            return diagnostic.partial(1).value_or(
                std::numeric_limits<double>::quiet_NaN());
        };
        const auto parameter_slope = [&](double at_temperature,
                                         const epcsaft::ReactionReference& source,
                                         std::size_t coordinate) {
            const auto diagnostic = epcsaft::reaction_references(
                model, at_temperature, pressure, declaration, {stoichiometry}, {source},
                0, std::nullopt, 0, {0, 1}).front();
            const auto slope = diagnostic.partial(0, 0, coordinate);
            CHECK(diagnostic.status == epcsaft::NeutralReferenceStatus::Available && slope);
            return slope.value_or(NAN);
        };
        for (std::size_t source = 0; source < sources.size(); ++source) {
            const auto exact_diagnostic = epcsaft::reaction_references(
                model, temperature, pressure, declaration, {stoichiometry}, {sources[source]},
                0, std::nullopt, 1, {0, 1}).front();
            CHECK(exact_diagnostic.status == epcsaft::NeutralReferenceStatus::Available);
            for (std::size_t coordinate = 0; coordinate < active.size(); ++coordinate) {
                const auto partial = exact_diagnostic.partial(1, 0, coordinate);
                CHECK(partial.has_value());
                const double exact = partial.value_or(NAN);
                const auto theta_difference = [&](double step) {
                    const epcsaft::HelmholtzModel plus(shifted_parameters(coordinate, step));
                    const epcsaft::HelmholtzModel minus(shifted_parameters(coordinate, -step));
                    return (temperature_slope(plus, temperature, sources[source])
                        - temperature_slope(minus, temperature, sources[source])) / (2.0 * step);
                };
                const auto temperature_difference = [&](double step) {
                    return (parameter_slope(temperature + step, sources[source], coordinate)
                        - parameter_slope(temperature - step, sources[source], coordinate)) / (2.0 * step);
                };
                const auto inputs = recording_support::fields({
                    recording_support::field("case", "I"),
                    recording_support::field("source", source == 0 ? "system" : "fixed"),
                    recording_support::field("parameter", names[coordinate]),
                    recording_support::field("parameter_unit", units[coordinate]),
                    recording_support::field("T_K", temperature),
                    recording_support::field("P_Pa", pressure),
                    recording_support::field("P_ref_Pa", sources[source].reference_pressure_pa.value_or(pressure)),
                    recording_support::field("C_Ttheta_site_residual", temperature_parameter_column(exact_diagnostic, coordinate).diagnostics.association_residual)});
                for (const auto& [route, coarse, fine] : std::array<std::tuple<const char*, double, double>, 2>{
                         std::tuple{"theta-difference", theta_difference(2.0 * steps[coordinate]),
                                    theta_difference(steps[coordinate])},
                         std::tuple{"temperature-difference", temperature_difference(2.0 * temperature_step),
                                    temperature_difference(temperature_step)}}) {
                    const double fine_error = std::abs(fine - exact);
                    const double coarse_error = std::abs(coarse - exact);
                    const bool agrees = std::isfinite(exact) && std::isfinite(coarse) && std::isfinite(fine)
                        && std::abs(exact) > 0.0 && fine_error <= 1.0e-6 * std::abs(exact)
                        && fine_error <= coarse_error / 2.0;
                    const std::string route_id = std::string("neutral-reference/temperature-parameter/I/")
                        + (source == 0 ? "system/" : "fixed/") + names[coordinate] + "/" + route;
                    const auto route_inputs = recording_support::fields({inputs,
                        recording_support::field("coarse_step", std::string(route) == "theta-difference"
                            ? 2.0 * steps[coordinate] : 2.0 * temperature_step),
                        recording_support::field("fine_step", std::string(route) == "theta-difference"
                            ? steps[coordinate] : temperature_step),
                        recording_support::field("coarse", coarse), recording_support::field("fine", fine),
                        recording_support::field("exact_C_Ttheta", exact),
                        recording_support::field("coarse_error", coarse_error),
                        recording_support::field("fine_error", fine_error)});
                    recording_support::compare_custom(route_id, "C_Ttheta",
                        coordinate == 0 ? "K^-2" : "K^-1 angstrom^-1", fine, exact,
                        "abs(fine-exact)<=1e-6*abs(exact) && abs(fine-exact)<=abs(coarse-exact)/2", agrees,
                        "centered-independent-difference", route_inputs);
                }
            }
        }
    }

    // #210 F2: extensive nH actions against centered re-solves. The omission
    // diagnostic is the independently assembled direct reference-species term.
    {
        using ActionDirection = epcsaft::equilibrium::SolvedStateActionDirection;
        struct Ladder final { double action, coarse, fine, richardson, direct; };
        const auto enthalpy = [] {
            epcsaft::equilibrium::SolvedStateObservable item;
            item.kind = epcsaft::equilibrium::SolvedStateObservableKind::PhaseProperty;
            item.property = epcsaft::PropertyObservable::TotalEnthalpy;
            return item;
        }();
        const auto amount = [] {
            epcsaft::equilibrium::SolvedStateObservable item;
            item.kind = epcsaft::equilibrium::SolvedStateObservableKind::PhaseAmount;
            return item;
        }();
        const auto extensive = [&](const epcsaft::HelmholtzModel& model,
                                   const epcsaft::equilibrium::EquilibriumProblem& problem) {
            const auto solved = epcsaft::equilibrium::solve_equilibrium(model, problem);
            CHECK(solved.success);
            const auto compiled = epcsaft::equilibrium::compile_problem(model, problem);
            ActionDirection zero;
            zero.feed_amounts_mol.assign(problem.feed.values.size(), 0.0);
            zero.active_parameters.assign(model.active_parameters().size(), 0.0);
            const auto values = epcsaft::equilibrium::solved_state_actions(
                compiled, solved, {{enthalpy, amount}, {zero}}).results;
            CHECK(values.size() == 2 && values[0].status == epcsaft::equilibrium::SolvedStateActionStatus::Available
                  && values[1].status == epcsaft::equilibrium::SolvedStateActionStatus::Available
                  && values[0].value.has_value() && values[1].value.has_value());
            if (values.size() != 2 || !values[0].value || !values[1].value)
                return std::numeric_limits<double>::quiet_NaN();
            return *values[0].value * *values[1].value;
        };
        const auto action_ladder = [&](const char* id, const epcsaft::HelmholtzModel& model,
                                       const epcsaft::equilibrium::EquilibriumProblem& problem,
                                       const ActionDirection& direction, double step,
                                       const auto& value_at_shift) {
            const auto solved = epcsaft::equilibrium::solve_equilibrium(model, problem);
            CHECK(solved.success);
            const auto compiled = epcsaft::equilibrium::compile_problem(model, problem);
            const auto batches = epcsaft::equilibrium::solved_state_first_actions(
                compiled, solved, {enthalpy, amount}, {direction});
            CHECK(solved.success && batches.size() == 1 && batches[0].results.size() == 2);
            const auto& h = batches[0].results[0];
            const auto& n = batches[0].results[1];
            CHECK(h.status == epcsaft::equilibrium::SolvedStateActionStatus::Available
                  && n.status == epcsaft::equilibrium::SolvedStateActionStatus::Available
                  && h.value.has_value() && h.action.has_value() && n.value.has_value() && n.action.has_value());
            const double exact = n.value.value_or(std::numeric_limits<double>::quiet_NaN())
                    * h.action.value_or(std::numeric_limits<double>::quiet_NaN())
                + h.value.value_or(std::numeric_limits<double>::quiet_NaN())
                    * n.action.value_or(std::numeric_limits<double>::quiet_NaN());
            const double coarse = (value_at_shift(2.0 * step) - value_at_shift(-2.0 * step)) / (4.0 * step);
            const double fine = (value_at_shift(step) - value_at_shift(-step)) / (2.0 * step);
            const double richardson = (4.0 * fine - coarse) / 3.0;
            epcsaft::equilibrium::ReferenceJets jets;
            jets.temperature_order = 2;
            jets.request_every_parameter(*compiled.model);
            const auto calorics = epcsaft::equilibrium::reference_calorics(
                compiled, problem.temperature.value, problem.pressure.value, jets);
            CHECK(calorics.status == epcsaft::equilibrium::SolvedStateActionStatus::Available);
            double direct = 0.0;
            for (std::size_t component = 0; component < solved.mole_fractions.size(); ++component) {
                double slope = 0.0;
                for (std::size_t a = 0; a < direction.active_parameters.size(); ++a)
                    if (direction.active_parameters[a] != 0.0)
                        slope += direction.active_parameters[a] * (
                            reactive_caloric_checks::gibbs_contraction(calorics, component, 0, 0, a) -
                            problem.temperature.value * reactive_caloric_checks::gibbs_contraction(calorics, component, 1, 0, a));
                if (!direction.reaction_coefficients.empty())
                    slope -= epcsaft::GAS_CONSTANT_J_PER_MOL_K * direction.reaction_coefficients.front()[1]
                        * calorics.reaction_map[0][component];
                direct += solved.amounts[0] * solved.mole_fractions[component] * slope;
            }
            const double tolerance = 1.0e-6 * std::abs(richardson);
            const bool agrees = std::isfinite(exact) && std::isfinite(coarse) && std::isfinite(fine)
                && std::isfinite(richardson) && std::isfinite(direct) && tolerance > 0.0
                && std::abs(richardson - exact) <= tolerance
                && std::abs(fine - exact) <= std::abs(coarse - exact) / 2.0;
            const auto inputs = recording_support::fields({
                recording_support::field("coarse_step", 2.0 * step),
                recording_support::field("fine_step", step),
                recording_support::field("coarse", coarse), recording_support::field("fine", fine),
                recording_support::field("action", exact), recording_support::field("richardson", richardson),
                recording_support::field("direct_reference_species_term", direct),
                recording_support::field("criterion", tolerance)});
            recording_support::compare_custom(id, "d(nH)/dtheta", "J per native parameter unit", richardson, exact,
                "abs(Richardson-action)<=1e-6*abs(Richardson) && abs(fine-action)<=abs(coarse-action)/2", agrees,
                "richardson-centered-resolve", inputs);
            return Ladder{exact, coarse, fine, richardson, direct};
        };
        const auto discrimination = [&](const std::string& id, const Ladder& row) {
            const double tolerance = 1.0e-6 * std::abs(row.richardson);
            const double threshold = 10.0 * tolerance;
            const bool separated = threshold > 0.0 && std::abs(row.direct) >= threshold;
            const auto inputs = recording_support::fields({
                recording_support::field("action", row.action),
                recording_support::field("richardson", row.richardson),
                recording_support::field("criterion", tolerance),
                recording_support::field("omitted_term", row.direct),
                recording_support::field("omission_over_criterion",
                    tolerance > 0.0 ? std::abs(row.direct) / tolerance : std::numeric_limits<double>::quiet_NaN())});
            const std::string comparison = id + "/omission-discrimination";
            recording_support::compare_custom(comparison, "omitted_direct_enthalpy_term",
                "J per native parameter unit", std::abs(row.direct), threshold,
                "abs(omitted_term)>=10*1e-6*abs(Richardson)", separated, "reference-species-parameter-chain", inputs);
        };

        // Case N reaction b at the system-pressure reference.
        epcsaft::ThermochemistryRecord neutral_record;
        neutral_record.standard_pressure = 1.0e5;
        neutral_record.component_intervals = {
            {{200.0, 400.0, true, true,
              {epcsaft::IdealPolynomial{{52.0, 0.12}, 300.0, 0.0, 0.0}, 1.0e5}}},
            {}};
        const epcsaft::HelmholtzModel neutral_model(identical_parameters, {}, neutral_record);
        const epcsaft::ReactionLogPolynomial neutral_law{
            std::log(0.3), 200.0, 3.0, -0.004, 300.0, 250.0, 350.0, "analytic-source"};
        const std::vector<epcsaft::ReactionReference> neutral_sources = {reference};
        for (std::size_t source = 0; source < neutral_sources.size(); ++source) {
            auto problem = equilibrium_support::flash(2);
            problem.temperature = epcsaft::equilibrium::FreeValue::fixed(260.0);
            problem.pressure = epcsaft::equilibrium::FreeValue::fixed(3.0e6);
            problem.feed.values = {2.0, 0.2};
            problem.source_reference = identical_declaration;
            problem.reactions = {{"2A=B", identical_nu, std::nullopt, std::nullopt,
                                  neutral_law, neutral_sources[source]}};
            ActionDirection b_direction;
            b_direction.feed_amounts_mol = {0.0, 0.0};
            b_direction.reaction_coefficients = {{{0.0, 1.0, 0.0, 0.0}}};
            const auto value_at_shift = [&](double shift) {
                auto shifted = problem;
                shifted.reactions[0].correlation->b += shift;
                return extensive(neutral_model, shifted);
            };
            const std::string id = std::string("reference-calorics/enthalpy-reaction/N/")
                + (source == 0 ? "system" : "fixed") + "/reaction-b/resolve";
            const auto row = action_ladder(id.c_str(), neutral_model, problem, b_direction, 1.0, value_at_shift);
            (void)row;
            // At Tref, phi_c=0 but phi_c'=1/T: a mixed chemical action cannot be an available zero.
            auto centered = problem;
            centered.reactions[0].correlation->reference_temperature = 260.0;
            const auto center = epcsaft::equilibrium::solve_equilibrium(neutral_model, centered);
            const auto compiled = epcsaft::equilibrium::compile_problem(neutral_model, centered);
            epcsaft::equilibrium::SolvedStateObservable fraction;
            fraction.kind = epcsaft::equilibrium::SolvedStateObservableKind::PhaseMoleFraction;
            fraction.component = 1;
            ActionDirection c_direction;
            c_direction.feed_amounts_mol = {0.0, 0.0};
            c_direction.reaction_coefficients = {{{0.0, 0.0, 1.0, 0.0}}};
            const ActionDirection temperature{1.0, 0.0, {0.0, 0.0}, {}};
            const auto higher = epcsaft::equilibrium::solved_state_actions(
                compiled, center, {{fraction}, {temperature, c_direction}});
            CHECK(higher.results[0].status == epcsaft::equilibrium::SolvedStateActionStatus::Available
                  && higher.results[0].action.has_value());
            const auto x_at = [&](double t, double c) {
                auto changed = centered;
                changed.temperature.value += t;
                changed.reactions[0].correlation->c += c;
                const auto state = epcsaft::equilibrium::solve_equilibrium(neutral_model, changed, center);
                CHECK(state.has_state());
                return state.mole_fractions[1];
            };
            const auto difference = [&](double step) {
                return (x_at(step, step)-x_at(step,-step)-x_at(-step,step)+x_at(-step,-step))/(4*step*step);
            };
            const double exact=*higher.results[0].action;
            const reactive_caloric_checks::Quantity quantity{"d2x_dTdc", "1", 1e-11, fraction};
            CHECK(reactive_caloric_checks::scalar_ladder(
                "reference-calorics/parameter/reaction-c-at-Tref/mixed-action", quantity, exact, 0.2,
                recording_support::fields({recording_support::field("Tref_K",260.0),
                    recording_support::field("temperature_increment_K",1.0),recording_support::field("coefficient_c_increment",1.0)}),
                1e-6, difference));
        }

        // Case I water epsilon/k and reaction b, both system- and fixed-pressure references.
        constexpr double ionic_temperature = 298.15, ionic_pressure = 1.0e5;
        const auto ionic_parameters = properties_support::aqueous_electrolyte();
        const std::vector<epcsaft::ActiveParameter> ionic_active = {
            {epcsaft::ParameterFamily::DispersionEnergyOverK, {0}}};
        epcsaft::ThermochemistryRecord water_record;
        water_record.standard_pressure = 1.0e5;
        water_record.component_intervals = {
            {{200.0, 500.0, true, true,
              {epcsaft::IdealPolynomial{{33.59}, 298.15, -241826.0, 188.83}, 1.0e5}}},
            {}, {}};
        const epcsaft::HelmholtzModel ionic_model(ionic_parameters, ionic_active, water_record);
        const std::vector<epcsaft::ReactionReference> ionic_sources = {
            reference, {2.0e5, reference.source_basis}};
        for (std::size_t source = 0; source < ionic_sources.size(); ++source) {
            auto problem = equilibrium_support::flash(3);
            problem.temperature = epcsaft::equilibrium::FreeValue::fixed(ionic_temperature);
            problem.pressure = epcsaft::equilibrium::FreeValue::fixed(ionic_pressure);
            problem.feed.values = {1.0, 1.0e-6, 1.0e-6};
            problem.source_reference = ratios({0.0, 1.0, 1.0});
            problem.reactions = {{"H2O=Na++Cl-", {-1.0, 1.0, 1.0}, std::nullopt, std::nullopt,
                epcsaft::ReactionLogPolynomial{std::log(1.0e-8) + 2000.0 / ionic_temperature, -2000.0, 0.0, 0.0,
                 ionic_temperature, 250.0, 350.0, "analytic-source"}, ionic_sources[source]}};
            const ActionDirection epsilon_direction{
                0.0, 0.0, {0.0, 0.0, 0.0}, {1.0}, {}};
            const auto epsilon_value = [&](double shift) {
                auto shifted = ionic_parameters;
                shifted.dispersion_energy_over_k[0] += shift;
                const epcsaft::HelmholtzModel changed(shifted, ionic_active, water_record);
                return extensive(changed, problem);
            };
            const std::string epsilon_id = std::string("reference-calorics/enthalpy-parameter/I/")
                + (source == 0 ? "system" : "fixed") + "/water-epsilon/resolve";
            const auto epsilon_row = action_ladder(
                epsilon_id.c_str(), ionic_model, problem, epsilon_direction, 0.05, epsilon_value);
            discrimination(epsilon_id, epsilon_row);

            ActionDirection b_direction;
            b_direction.feed_amounts_mol = {0.0, 0.0, 0.0};
            b_direction.active_parameters = {0.0};
            b_direction.reaction_coefficients = {{{0.0, 1.0, 0.0, 0.0}}};
            const auto b_value = [&](double shift) {
                auto changed = problem;
                changed.reactions[0].correlation->b += shift;
                return extensive(ionic_model, changed);
            };
            const std::string b_id = std::string("reference-calorics/enthalpy-reaction/I/")
                + (source == 0 ? "system" : "fixed") + "/reaction-b/resolve";
            // Re-solved nH (-2.9e5 J) scatters ~1e-15 relative, 1e-7 of this action at step 1; step 2 resolves h^2 (#353).
            const auto b_row = action_ladder(b_id.c_str(), ionic_model, problem, b_direction, 2.0, b_value);
            discrimination(b_id, b_row);
        }
    }


    const auto charged = epcsaft::reaction_reference(
        epcsaft::HelmholtzModel(properties_support::aqueous_electrolyte()), 298.15, 1.0e5,
        ratios({0.0, 1.0, 1.0}), {-1.0, 1.0, 0.0}, reference);
    CHECK(charged.status == epcsaft::NeutralReferenceStatus::NonNeutralDeclaration);
    auto referenced = equilibrium_support::flash(3);
    referenced.feed.values = {2.0, 0.2, 0.2};
    referenced.source_reference = ratios({0.0, 1.0, 1.0});
    const auto law = epcsaft::ReactionLogPolynomial{
        std::log(0.3), 0.0, 0.0, 0.0, 300.0, 250.0, 350.0, "native-reference-source"};
    referenced.reactions = {{"A=2B", {-1.0, 2.0, 0.0}, std::nullopt, std::nullopt,
                             law, reference}};
    auto free_pressure_reference = referenced;
    free_pressure_reference.phases = {
        equilibrium_support::phase("L", epcsaft::equilibrium::PhaseKind::Liquid),
        equilibrium_support::phase("V", epcsaft::equilibrium::PhaseKind::Vapor,
            epcsaft::equilibrium::AmountSpec::pinned(0.0)),
    };
    free_pressure_reference.pressure = epcsaft::equilibrium::FreeValue::variable(1.0e5);
    const auto free_pressure_compiled = epcsaft::equilibrium::compile_problem(
        reference_model, free_pressure_reference);
    const auto free_pressure_point = free_pressure_compiled.generic_point();
    const auto free_pressure_prepared = free_pressure_compiled.prepare(free_pressure_point);
    CHECK(std::all_of(free_pressure_prepared.standard.pressure_derivative.begin(),
                      free_pressure_prepared.standard.pressure_derivative.end(),
                      [](double value) { return std::isfinite(value); }));
    const std::size_t control_width = 2 + reference_model.parameters().component_count();
    std::vector<double> pressure_control(control_width, 0.0);
    pressure_control[1] = 1.0;
    std::vector<std::vector<double>> pressure_state(3,
        std::vector<double>(free_pressure_prepared.point.size(), 0.0));
    pressure_state[0] = free_pressure_prepared.point;
    pressure_state[1][free_pressure_compiled.primal_size - 1] = 1.0;
    const auto pressure_series = free_pressure_compiled.row_series(
        free_pressure_prepared,
        pressure_state,
        pressure_control, 2);
    CHECK(pressure_series.energy == epcsaft::PropertyActionStatus::Available);
    const auto chemical = std::find_if(
        free_pressure_compiled.rows.begin(), free_pressure_compiled.rows.end(),
        [](const auto& row) { return row.kind == epcsaft::equilibrium::RowKind::Chemical; });
    CHECK(chemical != free_pressure_compiled.rows.end());
    if (chemical != free_pressure_compiled.rows.end()) {
        const std::size_t row = static_cast<std::size_t>(
            std::distance(free_pressure_compiled.rows.begin(), chemical));
        const double pressure_step = 100.0;
        auto plus = free_pressure_prepared.point;
        auto minus = free_pressure_prepared.point;
        plus[free_pressure_compiled.primal_size - 1] += pressure_step;
        minus[free_pressure_compiled.primal_size - 1] -= pressure_step;
        const auto plus_rows = free_pressure_compiled.evaluate(plus).values;
        const auto minus_rows = free_pressure_compiled.evaluate(minus).values;
        const auto central_rows = free_pressure_compiled.evaluate(free_pressure_point).values;
        const double centered_first = (plus_rows[row] - minus_rows[row])
            / (2.0 * pressure_step);
        const double centered_second_coefficient = (plus_rows[row]
            - 2.0 * central_rows[row] + minus_rows[row])
            / (2.0 * pressure_step * pressure_step);
        const auto close_pressure_jet = [](double actual, double expected) {
            return std::isfinite(actual) && std::isfinite(expected)
                && std::abs(actual - expected) <= 2.0e-3
                    * std::max({std::abs(actual), std::abs(expected), 1.0e-12});
        };
        CHECK(close_pressure_jet(pressure_series.rows[1][row], centered_first)
              && close_pressure_jet(pressure_series.rows[2][row], centered_second_coefficient));
    }
    const auto fixed_pressure_compiled = epcsaft::equilibrium::compile_problem(reference_model, referenced);
    const auto fixed_pressure_prepared = fixed_pressure_compiled.prepare(fixed_pressure_compiled.generic_point());
    // With phase coordinates fixed, nu contracts the pressure response of the chemical
    // rows to -C_PPP. The pressure chart includes d³ln(P/RT)[P,P,P] = 2 per component.
    const epcsaft::PressureActionDirection dp{0, 1e5, {0, 0, 0}, {}};
    const auto phi = reference_model.pressure_actions(300, 1e5, {1, 0, 0}, epcsaft::DensityBranch::Liquid,
        {epcsaft::PropertyObservable::LogFugacityCoefficient}, {dp, dp, dp});
    double forcing = 0;
    for (std::size_t i = 0; i < nu.size(); ++i) forcing -= nu[i] * (phi.results[i].action.value() + 2);
    const auto check_cubic = [&](const auto& system, const auto& center) {
        std::vector<std::vector<double>> state(4, std::vector<double>(center.point.size()));
        state[0] = center.point;
        if (system.problem.pressure.free) state[1][system.primal_size - 1] = dp.pressure;
        pressure_control[1] = system.problem.pressure.free ? 0 : dp.pressure;
        const auto series = system.row_series(center, state, pressure_control, 3);
        CHECK(series.energy == epcsaft::PropertyActionStatus::Available);
        double contraction = 0;
        for (std::size_t i = 0; i < system.rows.size(); ++i) {
            const auto& row = system.rows[i];
            if (row.kind == epcsaft::equilibrium::RowKind::Chemical && row.phase == 0)
                contraction += nu[row.index] * 6 * series.rows[3][i];
        }
        CHECK(std::abs(forcing) > 1e-12 && std::abs(contraction - forcing) <= 1e-12 + 1e-10 * std::abs(forcing));
    };
    check_cubic(free_pressure_compiled, free_pressure_prepared);
    check_cubic(fixed_pressure_compiled, fixed_pressure_prepared);
    std::fill(pressure_control.begin(), pressure_control.end(), 0.0);
    pressure_control[2] = 1.0;
    const auto fixed_feed_series = fixed_pressure_compiled.row_series(
        fixed_pressure_prepared,
        {fixed_pressure_prepared.point,
         std::vector<double>(fixed_pressure_prepared.point.size(), 0.0),
         std::vector<double>(fixed_pressure_prepared.point.size(), 0.0),
         std::vector<double>(fixed_pressure_prepared.point.size(), 0.0)},
        pressure_control, 3);
    CHECK(fixed_feed_series.energy == epcsaft::PropertyActionStatus::Available);
    epcsaft::ThermochemistryRecord thermal_record;
    thermal_record.standard_pressure = 1.0e5;
    for (std::size_t i = 0; i < 3; ++i)
        thermal_record.component_intervals.push_back(
            properties_support::p3_record(properties_support::p3_forms()[0].second)
                .component_intervals.front());
    epcsaft::HelmholtzModel thermal_reference_model(
        properties_support::neutral_ternary(), {}, thermal_record);
    const auto referenced_result = epcsaft::equilibrium::solve_equilibrium(
        thermal_reference_model, referenced);
    CHECK(referenced_result.success
          && referenced_result.reference_diagnostics.size() == 1
          && referenced_result.reference_diagnostics[0].partial().has_value());
    const auto compiled_reference = epcsaft::equilibrium::compile_problem(
        thermal_reference_model, referenced);
    epcsaft::equilibrium::SolvedStateActionRequest action_request;
    epcsaft::equilibrium::SolvedStateObservable composition_observable;
    composition_observable.kind = epcsaft::equilibrium::SolvedStateObservableKind::PhaseMoleFraction;
    composition_observable.component = 1;
    action_request.observables = {composition_observable};
    action_request.directions = {{1.0, 0.0, {0.0, 0.0, 0.0}, {}}};
    const auto temperature_action = epcsaft::equilibrium::solved_state_actions(
        compiled_reference, referenced_result, action_request);
    CHECK(temperature_action.results[0].status
              == epcsaft::equilibrium::SolvedStateActionStatus::Available
          && temperature_action.results[0].action.has_value());
    composition_observable.kind = epcsaft::equilibrium::SolvedStateObservableKind::PhaseProperty;
    composition_observable.property = epcsaft::PropertyObservable::IdealEnthalpy;
    const auto total_observable = [&] {
        auto result = composition_observable;
        result.property = epcsaft::PropertyObservable::TotalEnthalpy;
        return result;
    }();
    const auto residual_observable = [&] {
        auto result = composition_observable;
        result.property = epcsaft::PropertyObservable::ResidualEnthalpy;
        return result;
    }();
    action_request.observables = {composition_observable, total_observable, residual_observable};
    action_request.directions = {{0.0, 0.0, {0.0, 0.0, 0.0}, {}}};
    const auto caloric = epcsaft::equilibrium::solved_state_actions(
        compiled_reference, referenced_result, action_request);
    const std::vector<double> central_x(
        referenced_result.mole_fractions.begin(), referenced_result.mole_fractions.begin() + 3);
    const auto central_state = thermal_reference_model.state(
        *referenced_result.temperature, referenced_result.molar_densities[0], central_x);
    CHECK(central_state.caloric(epcsaft::PropertyObservable::IdealEnthalpy).has_value() && central_state.caloric(epcsaft::PropertyObservable::TotalEnthalpy).has_value()
          && std::isfinite(central_state.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value()));
    CHECK(caloric.results.size() == 3
          && caloric.results[0].status
                 == epcsaft::equilibrium::SolvedStateActionStatus::ReferenceUnavailable
          && !caloric.results[0].value.has_value() && !caloric.results[0].action.has_value()
          && caloric.results[1].status
                 == epcsaft::equilibrium::SolvedStateActionStatus::ReferenceUnavailable
          && !caloric.results[1].value.has_value() && !caloric.results[1].action.has_value()
          && caloric.results[2].status
                 == epcsaft::equilibrium::SolvedStateActionStatus::Available
          && caloric.results[2].value.has_value()
          && close_with_tolerance(*caloric.results[2].value, central_state.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value(), 1.0e-9));
    const std::vector<epcsaft::equilibrium::SolvedStateObservable> source_observables = {
        temperature_action.results[0].observable, composition_observable};
    const std::vector<epcsaft::equilibrium::SolvedStateActionDirection> source_directions = {
        {1.0, 0.0, {0.0, 0.0, 0.0}, {}}, {0.0, 0.0, {0.01, 0.0, 0.0}, {}}};
    const auto source_batches = epcsaft::equilibrium::solved_state_first_actions(
        compiled_reference, referenced_result, source_observables, source_directions);
    bool source_match = source_batches.size() == source_directions.size();
    double source_worst = 0.0;
    for (std::size_t j = 0; j < source_batches.size() && source_match; ++j) {
        const auto separate = epcsaft::equilibrium::solved_state_actions(
            compiled_reference, referenced_result, {source_observables, {source_directions[j]}});
        source_match = source_batches[j].results.size() == separate.results.size();
        for (std::size_t i = 0; i < separate.results.size() && source_match; ++i) {
            const auto& actual = source_batches[j].results[i];
            const auto& expected = separate.results[i];
            source_match = actual.order == expected.order && actual.unit == expected.unit
                && actual.status == expected.status && actual.diagnostic_message == expected.diagnostic_message
                && actual.value.has_value() == expected.value.has_value()
                && actual.action.has_value() == expected.action.has_value();
            if (actual.value && expected.value)
                source_worst = std::max(source_worst, std::abs(*actual.value - *expected.value) / std::max(1.0, std::abs(*expected.value)));
            if (actual.action && expected.action)
                source_worst = std::max(source_worst, std::abs(*actual.action - *expected.action) / std::max(1.0, std::abs(*expected.action)));
        }
    }
    CHECK(source_match && source_worst <= 2.0e-12
          && source_batches[0].results[0].status == epcsaft::equilibrium::SolvedStateActionStatus::Available
          && source_batches[0].results[0].value.has_value() && source_batches[0].results[0].action.has_value()
          && source_batches[1].results[0].status == epcsaft::equilibrium::SolvedStateActionStatus::Available
          && source_batches[1].results[0].value.has_value() && source_batches[1].results[0].action.has_value()
          && source_batches[1].results[1].status == epcsaft::equilibrium::SolvedStateActionStatus::ReferenceUnavailable
          && source_batches[1].results[1].diagnostic_message.has_value());
}

void check_pure_saturation() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    {
        // A quarter-ulp pressure displacement vanishes if the internal point is narrowed.
        const HelmholtzModel model(properties_support::neutral_binary());
        const auto c = compile_problem(model, equilibrium_support::bubble_at(180.0));
        auto result = solve_compiled(c);
        CHECK(result.has_state() && result.prepared_endpoint);
        std::vector<WiderScalar> internal(result.coordinates.begin(), result.coordinates.end());
        const auto exported = equilibrium_numerical_estimates(c, result, internal);
        const auto rows = c.evaluate_at(c.prepare_values(internal, false)).values;
        CHECK(exported.residuals.size() == rows.size());
        for (std::size_t i = 0; i < rows.size(); ++i) CHECK(exported.residuals[i] == double(rows[i]));
        const double p = *result.pressure, dp = (std::nextafter(p, INFINITY) - p) / 4;
        internal[c.primal_size - 1] += dp;
        constexpr double dlog = 0x1p-20;
        internal[c.shape[1].volume] += dlog;
        const auto moved = equilibrium_numerical_estimates(c, result, internal);
        CHECK(exported.cause.empty() && moved.cause.empty());
        CHECK(moved.precision_bits == std::numeric_limits<WiderScalar>::digits);
        CHECK(exported.pressure.absolute >= p * std::numeric_limits<double>::epsilon());
        CHECK(moved.residuals == exported.residuals && moved.physical_radius > exported.physical_radius);
        recording_support::compare("wide-export/P", "pressure radius increment", "Pa",
            moved.pressure.absolute - exported.pressure.absolute, dp, recording_support::Rule::SymmetricClose,
            0, 1e-10, "internal pressure displacement");
        recording_support::compare("wide-export/rho", "log density radius increment", "1",
            moved.densities.at(1).chart - exported.densities.at(1).chart, dlog, recording_support::Rule::SymmetricClose,
            0, 1e-10, "log packing displacement at fixed composition and temperature");
        result.numerical_estimates = moved;
        const auto observed = equilibrium_numerical_estimates(model, result);
        CHECK(observed.precision_bits == moved.precision_bits && observed.pressure.absolute == moved.pressure.absolute
            && observed.physical_radius == moved.physical_radius && observed.residuals == moved.residuals);
        const auto replayed = equilibrium_numerical_estimates(c, result, nullptr, false, false, {}, true);
        CHECK(replayed.precision_bits == std::numeric_limits<double>::digits && replayed.residuals == c.evaluate(result.coordinates).values);

        auto singular = c;
        singular.rows.back() = singular.rows.front();
        const auto rank = equilibrium_numerical_estimates(singular, result, internal);
        CHECK(rank.cause == "defining_jacobian_rank" && rank.rank < rank.dimension && !std::isfinite(rank.physical_radius));
        internal.front() = std::numeric_limits<WiderScalar>::quiet_NaN();
        const auto invalid = equilibrium_numerical_estimates(c, result, internal);
        CHECK(invalid.cause == "nonfinite_internal_coordinates" && !std::isfinite(invalid.physical_radius));
        std::printf("wide-export,bits=%zu,radius=%.17g,moved=%.17g,observed=%.17g,rank=%zu/%zu,%s,%s\n",
            moved.precision_bits, exported.physical_radius, moved.physical_radius, observed.physical_radius,
            rank.rank, rank.dimension, rank.cause.c_str(), invalid.cause.c_str());
        result.coordinates[c.primal_size - 1] = NAN;
        CHECK(equilibrium_numerical_estimates(c, result).cause == "nonpositive_or_nonfinite_pressure");
    }
    const HelmholtzModel propane(caloric_specification_checks::propane_parameters());
    for (const auto& [temperature, observed_move] : std::vector<std::pair<double, double>>{{300, 0}, {375.13, 1.8e-10}, {375.139, 9.5e-9}}) {
        auto problem = equilibrium_support::bubble_at(temperature); problem.feed.values = {1};
        const auto result = solve_equilibrium(propane, problem);
        CHECK(result.success && result.linear_solve_diagnostics);
        const auto record = std::find_if(result.rank_records.begin(), result.rank_records.end(),
            [](const auto& r) { return r.basis == "log_density"; });
        CHECK(record != result.rank_records.end());
        CHECK(record->observation.available && record->observation.point_kind == "endpoint");
        CHECK(bool(record->first_conditioning_warning) == (observed_move > 0));
        if (observed_move > 0) {
            const auto& warning = *record->first_conditioning_warning;
            CHECK(warning.precision_bits == 53 && warning.error >= observed_move);
            CHECK(warning.point_kind == "last_linearization");
            CHECK(warning.criterion_value == policy::TWO_DENSITY_FORWARD_ERROR.value);
            CHECK(warning.coordinates.size() == 2 && !warning.controls.empty() && warning.controls.front() == temperature);
            CHECK(result.linear_solve_diagnostics->precision_bits > 53);
            CHECK(result.linear_solve_diagnostics->forward_error_estimate < warning.criterion_value);
        }
        std::printf("propane_conditioning,%.17g,%zu,%.17g,%.17g\n", temperature, record->observation.precision_bits,
            record->observation.error, record->first_conditioning_warning ? record->first_conditioning_warning->error : 0);
    }

    const auto compare = [](const std::string& id, double actual, double reference, double scale) {
        const double error = std::abs(actual - reference) / std::max({scale, std::abs(actual), std::abs(reference)});
        recording_support::compare_custom(id, "pure_saturation_identity", "scaled", actual, reference,
            "quantity scale", std::isfinite(error) && error <= 1e-10, "pure_isothermal_projection",
            recording_support::fields({recording_support::field("scale", scale), recording_support::field("error", error)}));
    };
    {
        // Ascani et al. (2022), SI Table S1; matched Clapeyron 0.6.29 saturation at this T.
        auto butanol = pure_saturation_checks::methanol();
        butanol.segment_count = {2.751}; butanol.sigma_constant = {3.6139}; butanol.dispersion_energy_over_k = {259.59};
        butanol.molar_mass_kg_per_mol = {0.0741216};
        butanol.association_energy_over_k = {0, 2544.56, 2544.56, 0}; butanol.association_volume = {0, 0.00669, 0.00669, 0};
        HelmholtzModel alcohol(butanol);
        constexpr double t = 573.9371778776721;
        auto declaration = pure_saturation_checks::saturation(t);
        declaration.solver_options.values[policy::row] = policy::EQUILIBRIUM_ROW_RESIDUAL.value;
        const auto recovery = compile_problem(alcohol, declaration);
        for (const auto& r : {solve_equilibrium(alcohol, declaration), solve_saturation(recovery)}) {
            if (!r.has_state()) throw std::runtime_error("1-butanol saturation: " + r.message);
            CHECK(r.success && r.requested_tolerance_met.value_or(false));
            CHECK(r.molar_densities.size() == 2 && r.molar_densities[0] > r.molar_densities[1]);
            const std::array<double, 3> actual{*r.pressure, r.molar_densities[0], r.molar_densities[1]};
            const std::array<double, 3> reference{5141286.808530884, 4799.7850551117945, 2489.9985972941704};
            for (std::size_t i = 0; i < actual.size(); ++i) CHECK(std::abs(actual[i] / reference[i] - 1) <= 1e-8);
            for (double rho : r.molar_densities) CHECK(alcohol.pure_isothermal(t, 1 / rho).pressure_density_derivative > 0);
            const auto e = equilibrium_numerical_estimates(alcohol, r);
            CHECK(e.pressure.available && e.densities[0].available && e.densities[1].available);
        }
    }
    {
        // Esper et al. (2023) packet; matched Clapeyron 0.6.29, 256-bit saturation reference.
        auto acid = pure_saturation_checks::methanol();
        acid.segment_count = {5.73449}; acid.sigma_constant = {2.85689}; acid.dispersion_energy_over_k = {96.27318};
        acid.molar_mass_kg_per_mol = {0.130099};
        acid.association_energy_over_k = {0, 4687.23659, 4687.23659, 0}; acid.association_volume = {0, 0.53373, 0.53373, 0};
        HelmholtzModel acid_model(acid);
        constexpr double t = 155.05124503036768;
        auto declaration = pure_saturation_checks::saturation(t);
        declaration.solver_options.values[policy::row] = policy::EQUILIBRIUM_ROW_RESIDUAL.value;
        const auto recovery = compile_problem(acid_model, declaration);
        for (const auto& r : {solve_equilibrium(acid_model, declaration), solve_saturation(recovery)}) {
            if (!r.has_state()) throw std::runtime_error("2-methylhexanoic acid saturation: " + r.message);
            CHECK(r.success && r.requested_tolerance_met.value_or(false));
            CHECK(r.molar_densities.size() == 2 && r.molar_densities[0] > r.molar_densities[1]);
            const std::array<double, 3> actual{*r.pressure, r.molar_densities[0], r.molar_densities[1]};
            const std::array<double, 3> reference{2.788175874050514e-9, 9794.137519856534, 2.1632435484788945e-12};
            for (std::size_t i = 0; i < actual.size(); ++i) CHECK(std::abs(actual[i] / reference[i] - 1) <= 1e-8);
            for (double rho : r.molar_densities) CHECK(acid_model.pure_isothermal(t, 1 / rho).pressure_density_derivative > 0);
            const auto e = equilibrium_numerical_estimates(acid_model, r);
            CHECK(e.pressure.available && e.densities[0].available && e.densities[1].available);
            CHECK(e.pressure.resolved && e.densities[0].resolved && e.densities[1].resolved);
        }
    }
    for (const auto& [name, parameters, temperature] : std::vector<std::tuple<std::string, Parameters, double>>{
        {"propane", caloric_specification_checks::propane_parameters(), 300},
        {"propane-low-pressure", caloric_specification_checks::propane_parameters(), 110},
        {"propane-packing-conversion", caloric_specification_checks::propane_parameters(), 216.4},
        {"acetone", pure_saturation_checks::acetone(), 300}, {"methanol", pure_saturation_checks::methanol(), 300}}) {
        HelmholtzModel model(parameters);
        const auto p = pure_saturation_checks::saturation(temperature);
        const auto c = compile_problem(model, p); const auto result = solve_compiled(c);
        const auto dedicated = solve_saturation(c);
        CHECK(dedicated.success && dedicated.requested_tolerance_met.value_or(false));
        CHECK(dedicated.residuals == result.residuals && dedicated.molar_densities == result.molar_densities);
        CHECK(dedicated.pressure == result.pressure && dedicated.phase_pressures.size() == 2);
        CHECK(dedicated.phase_pressure_closures.size() == 2);
        for (std::size_t i = 0; i < 2; ++i) {
            const double density = dedicated.molar_densities[i];
            const auto replay = model.state(temperature, density, {1.0});
            const auto reduced = model.pure_isothermal(temperature, 1 / density);
            const double radius = policy::DENSITY_STRUCTURE_ROUNDOFF.value * GAS_CONSTANT_J_PER_MOL_K * temperature *
                (density + std::abs(reduced.derivative.gradient[1]));
            CHECK(dedicated.phase_pressures[i] == dedicated.phase_pressure_closures[i].achieved_pressure_pa);
            CHECK(std::abs(dedicated.phase_pressures[i] - replay.pressure) <= radius);
        }
        if (!result.has_state()) throw std::runtime_error(name + ": " + result.message);
        for (double shift : {0.0, -0.01}) {
            const std::vector<double> u{std::log(result.molar_densities[0]) + shift, std::log(result.molar_densities[1]) - shift};
            const auto reduced = one_component_two_density_point(c, u); const auto& limited = reduced.phase;
            const auto repeated = one_component_two_density_point(c, u, nullptr, &limited,
                std::log(model.packing_fraction_coefficient(temperature, {1.0})));
            CHECK(repeated.phase.point == limited.point && repeated.rows == reduced.rows);
            const auto full = c.prepare(limited.point); const auto rows = c.evaluate_at(full).values;
            const auto jacobian = c.jacobian_at(full), limited_jacobian = c.jacobian_at(limited);
            const std::string id = name + "/" + std::to_string(shift);
            for (std::size_t phase = 0; phase < 2; ++phase) {
                for (double amount : {1.0, 100.0}) {
                    const double volume = amount * full.volume[phase];
                    const auto a = model.pure_isothermal(temperature, volume, amount).derivative;
                    const auto b = model.evaluate(temperature, volume, {amount}, DerivativeOrder::Hessian); const auto width = a.gradient.size();
                    const std::string key = id + "/" + std::to_string(phase) + "/" + std::to_string(amount);
                    compare(key + "/energy", a.value, b.value, amount);
                    for (std::size_t i : {1U, 2U}) {
                        const double si = i == 1 ? volume : amount;
                        compare(key + "/gradient" + std::to_string(i), a.gradient[i] * si, b.gradient[i] * si, amount);
                        for (std::size_t j : {1U, 2U}) {
                            const double sj = j == 1 ? volume : amount;
                            compare(key + "/hessian" + std::to_string(i) + std::to_string(j), a.hessian[i * width + j] * si * sj,
                                b.hessian[i * width + j] * si * sj, amount);
                        }
                    }
                    CHECK(a.gradient_floor >= 0 && std::isfinite(a.gradient_floor));
                    CHECK(a.site_fractions.size() == b.site_fractions.size());
                }
            }
            for (std::size_t i = 0; i < jacobian.size(); ++i) compare(id + "/full-J" + std::to_string(i), limited_jacobian[i], jacobian[i], 1);
            Eigen::MatrixXd lift = Eigen::MatrixXd::Zero(c.unknown_count(), 2);
            const auto offsets = c.phase_offsets();
            for (std::size_t phase = 0; phase < 2; ++phase) lift(offsets[phase] + 1 + (p.phases[phase].is_free() ? 1 : 0), phase) = 1;
            const auto& vapor = limited.pure[1]; const double kv = vapor.pressure_density_derivative / (GAS_CONSTANT_J_PER_MOL_K * temperature);
            lift(c.primal_size - 1, 1) = vapor.pressure_density_derivative / limited.volume[1]; lift(c.primal_size, 1) = kv;
            const auto n = static_cast<Eigen::Index>(c.unknown_count());
            const Eigen::MatrixXd projected = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(jacobian.data(), n, n) * lift;
            for (std::size_t row = 0; row < c.rows.size(); ++row) {
                const auto kind = c.rows[row].kind; const auto phase = c.rows[row].phase;
                const int equation = phase == 0 && kind == RowKind::Pressure ? 0 : phase == 0 && kind == RowKind::Chemical ? 1 : -1;
                compare(id + "/row" + std::to_string(row), equation < 0 ? 0 : reduced.rows[equation], rows[row], 1);
                for (std::size_t col = 0; col < 2; ++col)
                    compare(id + "/J" + std::to_string(row) + std::to_string(col), equation < 0 ? 0 : reduced.jacobian[2 * equation + col], projected(row, col), 1);
            }
        }
        auto changed = p; std::reverse(changed.phases.begin(), changed.phases.end());
        changed.phases[0].amount = AmountSpec::free(); changed.phases[1].amount = AmountSpec::pinned(0);
        changed.phases[0].name = "gas"; changed.phases[1].name = "condensed"; changed.feed.values = {100};
        const auto lifted = solve_saturation(compile_problem(model, changed));
        if (!lifted.has_state()) throw std::runtime_error(name + " reversed: " + lifted.message);
        compare(name + "/feed-pressure", *lifted.pressure, *result.pressure, *result.pressure);
        compare(name + "/extensive-objective", lifted.objective, 100 * result.objective, 100);
        for (std::size_t phase = 0; phase < 2; ++phase) compare(name + "/phase-order" + std::to_string(phase), lifted.molar_densities[phase], result.molar_densities[1 - phase], result.molar_densities[1 - phase]);
        compare(name + "/free-amount", lifted.amounts[0], 100, 100);
    }
}

void check_species_thermochemistry() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    Parameters p; p.ideal_gas = true; p.molar_mass_kg_per_mol = {0.092011, 0.0460055}; p.charge_number = {0, 0};
    // NIST WebBook C10544726/C10102440, Gas Phase Heat Capacity (Shomate Equation), A-H rows.
    ThermochemistryRecord r{100000, {{{500,1000,true,true, {IdealShomate{{34.05274,191.9845,-151.0575,44.39350,-0.158949,-8.893428,293.7724,9.078988},9078.988},100000}}},
        {{298,1200,true,true, {IdealShomate{{16.10857,75.89525,-54.38740,14.30777,0.239423,26.17464,240.5386,33.09502},33095.02},100000}}}}};
    const std::vector<double> nu = {-1,2};
    auto problem = equilibrium_support::flash(2); problem.phases = {equilibrium_support::phase("V",PhaseKind::Vapor)};
    problem.temperature = FreeValue::fixed(500); problem.pressure = FreeValue::fixed(100000); problem.feed.values = {1,0};
    problem.reactions = {{"N2O4=2NO2",nu,{},{},{},{}}}; problem.solver_options.values[policy::row] = 1e-10;
    HelmholtzModel model(p,{},r); const auto c = compile_problem(model,problem); const auto solved = solve_equilibrium(model,problem);
    CHECK(solved.success); CHECK(!solved.residuals.empty());
    const std::vector<std::string> species{"N2O4", "NO2"};
    const auto retained = compile_problem(model, problem, species);
    auto warmer = problem;
    warmer.temperature = FreeValue::fixed(510.0);
    const auto fresh = solve_equilibrium(model, warmer, {}, species);
    const auto refreshed = solve_equilibrium(model, warmer, {}, species, retained);
    CHECK(fresh.success && refreshed.success);
    CHECK(fresh.mole_fractions[1] != solved.mole_fractions[1]);
    CHECK(refreshed.mole_fractions == fresh.mole_fractions);
    CHECK(refreshed.classified_residuals == fresh.classified_residuals);
    for(auto v:solved.residuals) CHECK(std::abs(v)<=1e-10);
    CHECK(std::abs(solved.amounts[0]*solved.mole_fractions[0]-0.0013392705057121423)<=2e-9);
    CHECK(std::abs(solved.amounts[0]*solved.mole_fractions[1]-1.9973214589885757)<=2e-9);
    const auto source = reaction_thermochemistry_density(r,nu,500);
    CHECK(source.status==ThermochemistryStatus::Available);
    CHECK(std::abs(source.pressure_gibbs+30375.9201906513)<=1e-6);
    CHECK(source.k_pressure && std::abs(*source.k_pressure/1490.3509615073785-1)<=1e-10);
    std::printf("species-target,T=500,G_P=%.17g,K_P=%.17g,G_rho=%.17g,n_N2O4=%.17g,n_NO2=%.17g,cause=%s\n",
        source.pressure_gibbs,*source.k_pressure,source.gibbs,solved.amounts[0]*solved.mole_fractions[0],solved.amounts[0]*solved.mole_fractions[1],solved.message.c_str());
    const auto read = reaction_activities(model, solved)[0];
    CHECK(read.log_quotient && std::abs(*read.log_quotient - source.ln_k_density) <= 1e-10);
    const double pressure_q = *read.log_quotient + std::log(GAS_CONSTANT_J_PER_MOL_K * 500 / 100000);
    CHECK(std::abs(pressure_q - source.ln_k_pressure) <= 1e-10);
    CHECK(read.log_pressure_quotient && std::abs(*read.log_pressure_quotient - source.ln_k_pressure) <= 1e-10 && read.standard_pressure_pa == 100000);
    for (const auto& v : model.state(500, solved.molar_densities[0], solved.mole_fractions).residual_chemical_potential_over_rt) CHECK(v && *v == 0);
    auto candidate = solved;
    const auto snapshot_point = c.prepare(solved.coordinates);
    candidate.coordinates[snapshot_point.shape[0].volume] += 0.01;
    candidate.molar_densities[0] *= std::exp(0.01);
    const auto shifted = reaction_activities(model, candidate)[0];
    CHECK(shifted.log_quotient && std::abs(*shifted.log_quotient - *read.log_quotient - 0.01) <= 1e-10);
    for (std::size_t i = 0; i < 2; ++i)
        CHECK(std::abs(*shifted.species.log_activities[i] - *read.species.log_activities[i] - 0.01) <= 1e-10);
    check_activity_defect(model, c, candidate, source.ln_k_density);
    candidate = solved;
    const double extent = 1e-4, total = solved.amounts[0] + extent;
    for (std::size_t i = 0; i < 2; ++i) {
        candidate.mole_fractions[i] = (solved.amounts[0] * solved.mole_fractions[i] + nu[i] * extent) / total;
        candidate.coordinates[snapshot_point.shape[0].x[i]] = std::log(candidate.mole_fractions[i]);
    }
    candidate.amounts[0] = total; candidate.coordinates[*snapshot_point.shape[0].amount] = total;
    check_activity_defect(model, c, candidate, source.ln_k_density);
    std::printf("activity-gas,lnQ=%.17g,lnK=%.17g,pressureQ=%.17g,pressureK=%.17g,densityShift=%.17g\n",
        *read.log_quotient, source.ln_k_density, pressure_q, source.ln_k_pressure, *shifted.log_quotient - *read.log_quotient);
    for(bool missing:{false,true}) {
        auto unavailable = r; if(missing) unavailable.component_intervals[0].clear();
        const double T = missing?500:499;
        const auto value = reaction_thermochemistry_density(unavailable,nu,T);
        CHECK(value.status==(missing?ThermochemistryStatus::MissingRecord:ThermochemistryStatus::OutsideInterval));
        CHECK(!value.cause.empty()); CHECK(!value.k_pressure);
        HelmholtzModel absent(p,{},unavailable); auto request = problem; request.temperature = FreeValue::fixed(T);
        const auto cause=recording_support::refusal([&]{compile_problem(absent,request);});
        CHECK(cause.find(value.cause)!=std::string::npos&&cause.find("N2O4=2NO2")!=std::string::npos); std::printf("unavailable,%s\n",value.cause.c_str());
    }
    ReferenceJets fourth_order, second_order; fourth_order.temperature_order=4; second_order.temperature_order=2;
    const auto fourth=reference_calorics(c,500,100000,fourth_order), caloric_source=reference_calorics(c,500,100000,second_order);
    CHECK(fourth.status==SolvedStateActionStatus::EnergyOrderUnavailable);
    CHECK(caloric_source.status==SolvedStateActionStatus::ReferenceUnavailable);
    std::printf("refusal,reference-calorics,order=4,T=500,P=100000,cause=%s\n",fourth.message.c_str());
    std::printf("refusal,reference-calorics,order=2,T=500,P=100000,cause=%s\n",caloric_source.message.c_str());
    for(auto kind:{SolvedStateObservableKind::SystemEnthalpy,SolvedStateObservableKind::EquilibriumIsobaricHeatCapacity,SolvedStateObservableKind::PhaseGibbsMolarVolume}) {
        SolvedStateActionRequest request{{{kind}},{{1,0,{0,0},{}}}};
        const auto action = solved_state_actions(c,solved,request);
        CHECK(action.results.size()==1&&action.results[0].status==SolvedStateActionStatus::EnergyOrderUnavailable);
        std::printf("refusal,caloric,kind=%d,T=500,P=100000,cause=%s\n",int(kind),action.results[0].diagnostic_message.value_or("").c_str());
    }
    for(std::size_t family:{std::size_t(0),std::size_t(2)}) for(std::size_t kind=0;kind<5;++kind) {
        SolvedStateObservable o; o.kind=SolvedStateObservableKind::PhaseProperty; o.property=property_observable(family,kind);
        const SolvedStateActionRequest request{{o},{{1,0,{0,0},{}}}};
        const auto action=solved_state_actions(c,solved,request);
        CHECK(action.results[0].status==SolvedStateActionStatus::EnergyOrderUnavailable);
        std::printf("refusal,phase-property,kind=%zu,T=500,P=100000,cause=%s\n",5*family+kind,action.results[0].diagnostic_message.value_or("").c_str());
    }
    for(bool trial:{false,true}) {
        std::vector<std::vector<double>> basis;
        const auto cause=recording_support::refusal([&]{if(trial)compile_stability_trial(model,500,100000,problem.phases[0],c.n_feed,c.standard_gibbs,basis);else cooling_onset(c);});
        std::printf("refusal,phase-search,trial=%d,T=500,P=100000,cause=%s\n",trial,cause.c_str());
        CHECK(cause.find("ideal-gas")!=std::string::npos);
    }
    for(std::size_t excluded=0;excluded<11;++excluded) {
        auto declaration=problem;
        if(excluded==0) declaration.temperature=FreeValue::variable(500);
        if(excluded==1) declaration.pressure=FreeValue::variable(100000);
        if(excluded==2) declaration.enthalpy_j=0;
        if(excluded==3) declaration.entropy_j_per_k=0;
        if(excluded==4) declaration.solids.push_back({});
        if(excluded==5) declaration.source_reference=NeutralReferenceDeclaration{};
        if(excluded==6) declaration.critical=CriticalDeclaration{};
        if(excluded==7) declaration.envelope=EnvelopeCondition{};
        if(excluded==8) declaration.azeotrope=true;
        if(excluded==9) declaration.phases.push_back(declaration.phases[0]);
        if(excluded==10) declaration.phases[0].kind=PhaseKind::Liquid;
        const auto cause=recording_support::refusal([&]{compile_problem(model,declaration);});
        std::printf("refusal,compiler,selection=%zu,T=500,P=100000,cause=%s\n",excluded,cause.c_str());
        CHECK(cause.find("ideal-gas")!=std::string::npos);
    }
    HelmholtzModel nonideal(properties_support::neutral_binary(),{},r);
    const auto nonideal_compiled=compile_problem(nonideal,problem);
    CHECK(reference_calorics(nonideal_compiled,500,100000,second_order).status==SolvedStateActionStatus::ReferenceUnavailable);
    const auto nonideal_solved=solve_equilibrium(nonideal,problem); CHECK(nonideal_solved.success);
    const auto deferred=solved_state_actions(nonideal_compiled,nonideal_solved,
        {{{SolvedStateObservableKind::EquilibriumIsobaricHeatCapacity}},{{1,0,{0,0},{}}}});
    CHECK(deferred.results[0].status==SolvedStateActionStatus::ReferenceUnavailable);
    CHECK(!deferred.results[0].value && !deferred.results[0].action && !deferred.results[0].numerical_error);
    std::printf("refusal,nonideal-species-caloric,T=500,P=100000,cause=%s\n",deferred.results[0].diagnostic_message.value_or("").c_str());
    for(bool entropy:{false,true}) {
        auto caloric=problem;if(entropy)caloric.entropy_j_per_k=0;else caloric.enthalpy_j=0;
        CHECK(recording_support::refusal([&]{compile_problem(nonideal,caloric);}).find("species-derived")!=std::string::npos);
    }
    // Manufactured linear-Cp reference, independently integrated and differentiated.
    ThermochemistryRecord linear{100000,{}};
    linear.component_intervals={{{400,1000,true,true,{IdealPolynomial{{30,0.01},600,1000,10},100000}}},
                               {{400,1000,true,true,{IdealPolynomial{{40,0.03},600,5000,30},100000}}}};
    const double T=750,R=GAS_CONSTANT_J_PER_MOL_K,dt=T-600,L=std::log(R*T/100000);
    const double h=9000+50*dt+0.025*dt*dt,s=50+20*std::log(T/600)+0.05*dt,cp=50+0.05*dt;
    const std::array<double,4> expected={h-T*s+R*T*L,-s+R*(L+1),-cp/T+R/T,cp/(T*T)-0.05/T-R/(T*T)};
    const auto actual=reaction_thermochemistry_density(linear,nu,T);
    const auto targets=reaction_target_series(T,problem.reactions,3,&linear);
    HelmholtzModel manufactured(p,{},linear);auto request=problem;request.temperature=FreeValue::fixed(T);
    const auto compiled=compile_problem(manufactured,request); const auto point=compiled.generic_point(); const auto prepared=compiled.prepare(point);
    std::vector<std::vector<double>> fixed(4,std::vector<double>(point.size(),0.0)); fixed[0]=point;
    std::vector<double> thermal_control(compiled.control_width(),0.0); thermal_control[0]=1;
    const auto reduced=compiled.row_series(prepared,fixed,thermal_control,3);
    const std::array<double,4> reference_reduced={expected[0]/(R*T),expected[1]/(R*T)-expected[0]/(R*T*T),
        expected[2]/(R*T)-2*expected[1]/(R*T*T)+2*expected[0]/(R*T*T*T),
        expected[3]/(R*T)-3*expected[2]/(R*T*T)+6*expected[1]/(R*T*T*T)-6*expected[0]/(R*T*T*T*T)};
    for(std::size_t k=0;k<4;++k) {
        const double scale=std::pow(T,k)/(R*T);
        CHECK(close_with_tolerance(scale*actual.gibbs_derivatives[k],scale*expected[k],1e-10));
        CHECK(close_with_tolerance(scale*targets[k][0],scale*expected[k],1e-10));
        double mapped=0; const double factorial=k<2?1:k==2?2:6;
        for(std::size_t row=0;row<compiled.rows.size();++row) if(compiled.rows[row].kind==RowKind::Chemical)
            mapped+=nu[compiled.rows[row].index]*factorial*reduced.rows[k][row];
        if(k==0) for(std::size_t i=0;i<nu.size();++i) mapped-=nu[i]*std::log(prepared.composition[0][i]/prepared.volume[0]);
        CHECK(close_with_tolerance(std::pow(T,k)*mapped,std::pow(T,k)*reference_reduced[k],1e-10));
        std::printf("thermal-derivative,%zu,actual=%.17g,reference=%.17g,scaled_error=%.17g,reduced=%.17g,reduced_reference=%.17g,reduced_scaled_error=%.17g\n",k,actual.gibbs_derivatives[k],expected[k],scale*(actual.gibbs_derivatives[k]-expected[k]),mapped,reference_reduced[k],std::pow(T,k)*(mapped-reference_reduced[k]));
    }
}

void check_trial_refinement() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto source = properties_support::nine_species();
    auto p = properties_support::parameters(4);
    const std::vector<std::size_t> kept{0, 3, 4, 6};
    const auto take = [&](const auto& values) {
        auto result = values; result.clear();
        for (auto i : kept) result.push_back(values.at(i));
        return result;
    };
    p.segment_count = take(source.segment_count); p.sigma_constant = take(source.sigma_constant);
    p.sigma_term_component = {0, 0}; p.sigma_term_amplitude = source.sigma_term_amplitude;
    p.sigma_term_exponent = source.sigma_term_exponent;
    p.dispersion_energy_over_k = take(source.dispersion_energy_over_k);
    p.molar_mass_kg_per_mol = take(source.molar_mass_kg_per_mol); p.charge_number = take(source.charge_number);
    p.packing_diameter_angstrom = take(source.packing_diameter_angstrom);
    p.debye_huckel_diameter_angstrom = take(source.debye_huckel_diameter_angstrom);
    p.born_diameter_angstrom = take(source.born_diameter_angstrom); p.solvation_factor = take(source.solvation_factor);
    p.relative_permittivity = take(source.relative_permittivity);
    p.ion_suppression_coefficient = take(source.ion_suppression_coefficient); p.electrolyte_form = source.electrolyte_form;
    p.ionic_dispersion = source.ionic_dispersion; p.ionic_region_relative_permittivity = source.ionic_region_relative_permittivity;
    for (std::size_t i = 0; i < 4; ++i) for (std::size_t j = 0; j < 4; ++j)
        p.k_ij[i * 4 + j] = source.k_ij[kept[i] * 9 + kept[j]];
    p.site_component = {0, 0}; p.site_multiplicity = {1, 1}; p.association_active = {0, 1, 1, 0};
    p.association_energy_over_k = {0, 2425.7, 2425.7, 0}; p.association_volume = {0, .04509, .04509, 0};
    p.permittivity_form = PermittivityForm::DensityTemperature;
    p.dielectric_volume_m3_per_mol = {3.777e-4, 0.0, 0.0, 0.0};
    p.dielectric_temperature_k = {1403.0, 0.0, 0.0, 0.0};
    const HelmholtzModel model(p);
    const double temperature = 298.15, pressure = 1000.0, a = 1e-30, b = 1e-230;
    const std::vector<double> target{1.0 - 2.0 * a - 3.0 * b, a + 2.0 * b, a, b}, seed{.99, .006, .002, .002};
    auto phase = equilibrium_support::phase("V", PhaseKind::Vapor); phase.support = {0, 1, 2, 3};
    const auto root = solve_density(model, temperature, pressure, target, DensityBranch::Vapor, std::nullopt);
    const auto derivative = model.evaluate(temperature, 1.0 / root.molar_density, target, DerivativeOrder::IsothermalPhaseHessian);
    std::vector<double> shift(4);
    for (std::size_t i = 0; i < 4; ++i) shift[i] = -std::log(target[i] * root.molar_density) - derivative.gradient[2 + i];
    std::vector<std::vector<double>> transform;
    const auto trial = compile_stability_trial(model, temperature, pressure, phase, seed, shift, transform);
    const auto start = solve_density(model, temperature, pressure, seed, DensityBranch::Vapor, std::nullopt);
    auto point = trial.generic_point();
    for (std::size_t i = 0; i < 4; ++i) point[i] = std::log(seed[i]);
    point[4] = 1.0; point[5] = std::log(model.packing_fraction_coefficient(temperature, seed) * start.molar_density);
    std::fill(point.begin() + trial.primal_size, point.end(), 0.0);
    core::Capture capture(true); core::Scope scope("trial-refinement");
    std::vector<double> attempt;
    const auto result = run_driver(trial, point, structural_result(trial, scope), scope, &attempt, nullptr, Attempt::Cold, {}, false, true);
    const auto raw = trial.prepare(attempt, true);
    const auto composition = reconstruct_trial_composition(raw.composition[0], phase.support, p.charge_number, phase.kind);
    const auto inputs = recording_support::fields({recording_support::field("composition", composition),
        recording_support::field("target", target), recording_support::field("raw_coordinates", attempt),
        recording_support::field("raw_rows", trial.evaluate_at(raw).values),
        recording_support::field("numerical_rows", trial.numerical_rows(raw, trial.evaluate_at(raw).values)),
        recording_support::field("cause", result.message),
        recording_support::field("iterations", result.iterations), recording_support::field("evaluations", result.evaluations)});
    tpd_compare("trial-refinement/stationarity", result.convergence.residual, 0.0, 1e-10, inputs);
    tpd_compare("trial-refinement/charge", std::inner_product(composition.begin(), composition.end(), p.charge_number.begin(), 0.0), 0.0, 1e-12, inputs);
    tpd_compare("trial-refinement/normalization", std::accumulate(composition.begin(), composition.end(), 0.0), 1.0, 1e-12, inputs);
    for (std::size_t i = 1; i < target.size(); ++i)
        tpd_compare("trial-refinement/log-fraction/" + std::to_string(i), std::log(composition[i]), std::log(target[i]), 1e-7, inputs);
    for (double x : composition) CHECK(std::isfinite(x) && x > 0.0);
    CHECK(result.success);
}

void check_fixed_state_plane_uncertainty() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    using detail::ParameterFamily;
    // Gross–Sadowski (2002), Figure 6, with the stored #101 fitted values.
    auto parameters = properties_support::parameters(2);
    parameters.segment_count = {2.7515, 2.3316};
    parameters.sigma_constant = {3.6139, 3.7086};
    parameters.dispersion_energy_over_k = {259.59, 222.88};
    parameters.molar_mass_kg_per_mol = {0.074123, 0.058123};
    parameters.k_ij = {0.0, 0.013315296093037322, 0.013315296093037322, 0.0};
    parameters.site_component = {0, 0};
    parameters.site_multiplicity = {1, 1};
    parameters.association_active = {0, 1, 1, 0};
    parameters.association_energy_over_k = {0.0, 2544.6, 2544.6, 0.0};
    parameters.association_volume = {0.0, 0.010066190041574602, 0.010066190041574602, 0.0};
    const HelmholtzModel empty(parameters), fitted(parameters,
        {{ParameterFamily::Kij, {1, 2}}, {ParameterFamily::AssociationVolume, {1, 2}}});

    for (const auto& [pressure, x_butane, reacting] : {std::tuple{1e5, 0.34, false},
            std::tuple{1e3, 0.02, false}, std::tuple{1e5, 0.34, true}}) {
        auto problem = equilibrium_support::flash(2);
        problem.temperature = FreeValue::fixed(333.15);
        problem.pressure = FreeValue::fixed(pressure);
        problem.feed.values = {1.0 - x_butane, x_butane};
        problem.phases = {equilibrium_support::phase("V", PhaseKind::Vapor)};
        if (reacting) {
            ReactionSpec reaction{"1-butanol to butane", {-1.0, 1.0}};
            reaction.correlation = ReactionLogPolynomial{-1.25, 0.0, 0.0, 0.0, 333.15, 330.0, 340.0, "manufactured-reference"};
            reaction.reference = ReactionReference{1e5, ReferenceSourceBasis::RawMoleFractionInfiniteDilution};
            problem.reactions = {reaction};
            problem.source_reference = NeutralReferenceDeclaration{0, {0.0, 1.0}, 1.0, {}};
        }
        const auto empty_compiled = compile_problem(empty, problem);
        const auto fitted_compiled = compile_problem(fitted, problem);
        EquilibriumResult empty_parent;
        StabilityMeasure empty_measure;
        double empty_floor = 0.0;
        for (const auto* compiled : {&empty_compiled, &fitted_compiled}) for (bool detailed : {false, true}) {
            core::Capture capture(detailed);
            const auto solved = solve_equilibrium(*compiled->model, problem);
            CHECK(solved.success && solved.has_state() && solved.convergence.floor);
            auto parent = solved;
            if (compiled == &fitted_compiled) {
                // Hold the state fixed across charts. Independent cold solves can round the phase amount differently.
                parent = empty_parent;
                parent.model_identity = solved.model_identity;
                parent.prepared_endpoint.reset();
                parent.numerical_estimates.reset();
            }
            const auto measure = stability_measure(*compiled, parent);
            const double floor = compiled->evaluate(parent.coordinates).floor;
            std::printf("P=%.17g reacting=%d fitted=%d capture=%d residual=%.17g floor=%.17g point_floor=%.17g "
                "minimum=%.17g uncertainty=%.17g cause=%s\n",
                pressure, reacting, compiled == &fitted_compiled, detailed, solved.convergence.residual,
                *solved.convergence.floor, floor, measure.raw_minimum.value_or(NAN),
                measure.uncertainty.value_or(NAN), measure.cause.c_str());
            CHECK(measure.available && measure.uncertainty && std::isfinite(*measure.uncertainty));
            CHECK(std::isfinite(floor) && std::isfinite(*solved.convergence.floor));
            if (compiled == &empty_compiled && !detailed) {
                empty_parent = parent; empty_measure = measure; empty_floor = floor;
                continue;
            }
            CHECK(parent.coordinates == empty_parent.coordinates);
            CHECK(measure.report.trials.size() == empty_measure.report.trials.size());
            for (std::size_t i = 0; i < measure.report.trials.size(); ++i) {
                const auto& trial = measure.report.trials[i];
                const auto& baseline = empty_measure.report.trials[i];
                CHECK(trial.seed == baseline.seed && trial.composition == baseline.composition);
                CHECK(trial.quantities.at("volume_m3_per_mol") == baseline.quantities.at("volume_m3_per_mol"));
            }
            CHECK(solved.convergence.floor == empty_parent.convergence.floor && floor == empty_floor);
            CHECK(measure.uncertainty == empty_measure.uncertainty);
            CHECK(measure.minima == empty_measure.minima && measure.event == empty_measure.event);
            CHECK(measure.report.no_descent_in_trial_set == empty_measure.report.no_descent_in_trial_set);
            for (std::size_t i = 0; i < measure.report.trials.size(); ++i) {
                const auto& trial = measure.report.trials[i];
                const auto& baseline = empty_measure.report.trials[i];
                const double error = trial.quantities.at("plane_value_error_estimate_over_rt");
                CHECK(std::isfinite(error) && error == baseline.quantities.at("plane_value_error_estimate_over_rt"));
                CHECK(trial.resolved_descent == baseline.resolved_descent);
            }
        }

        // Explicit defining-row floors at the consumed reference state. Project them onto
        // each retained trial plane using the same linear error propagation.
        empty_parent.numerical_estimates.reset();
        empty_parent.prepared_endpoint.reset();
        const auto estimates = equilibrium_numerical_estimates(empty_compiled, empty_parent);
        const auto& point = empty_parent.coordinates;
        const auto at = empty_compiled.prepare(point);
        const auto n = point.size();
        CHECK(estimates.row_floor.size() == n);
        const auto entries = empty_compiled.jacobian(point);
        const Eigen::MatrixXd jacobian = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(entries.data(), n, n);
        const auto power = [](double x) { return x > 0.0 ? std::exp2(-std::round(std::log2(x))) : 1.0; };
        const Eigen::VectorXd column = jacobian.cwiseAbs().colwise().maxCoeff().transpose().unaryExpr(power);
        const Eigen::VectorXd row = (jacobian * column.asDiagonal()).cwiseAbs().rowwise().maxCoeff().unaryExpr(power);
        Eigen::MatrixXd plane(2, n);
        const std::vector<double> controls(empty_compiled.extended_control_width());
        for (std::size_t j = 0; j < n; ++j) {
            std::vector<double> unit(n); unit[j] = 1.0;
            const auto series = empty_compiled.row_series(at, {point, unit}, controls, 1, true);
            for (std::size_t i = 0; i < 2; ++i) plane(i, j) = series.standard_minus_plane[i][1];
        }
        const Eigen::Map<const Eigen::VectorXd> residual(empty_parent.residuals.data(), n), floor(estimates.row_floor.data(), n);
        const auto error = core::linear_error(jacobian, residual, plane, floor, row, column);
        CHECK(error.cause.empty());
        for (const auto& trial : empty_measure.report.trials) {
            const auto& q = trial.quantities;
            double explicit_error = q.at("association_energy_estimate_over_rt") + q.at("euler_defect_over_rt") + q.at("summation_estimate_over_rt");
            for (std::size_t i = 0; i < 2; ++i)
                explicit_error += trial.composition[i] * (error.radius[i]
                    + std::numeric_limits<double>::epsilon() * std::abs(empty_measure.report.plane_over_rt[i]));
            for (const auto* term : {"donor_correction_over_rt", "feasibility_error_estimate_over_rt"})
                if (q.count(term)) explicit_error += std::abs(q.at(term));
            CHECK(explicit_error == q.at("plane_value_error_estimate_over_rt"));
        }
    }
}

void check_reference_parameter_coverage() {
#include "fixtures/mea_capped_addition.inc"
    const HelmholtzModel model(parameters, coordinates.active_parameters(), thermal);
    auto problem = row.problem;
    problem.temperature = FreeValue::fixed(323.15);
    problem.pressure = FreeValue::fixed(101325);
    problem.feed.values[0] = 0.4;
    const auto compiled = compile_problem(model, problem);
    const auto solved = solve_compiled(compiled);
    CHECK(solved.has_state() && solved.residual_norm() <= 1e-10);

    const std::vector<std::vector<double>> state{solved.coordinates, std::vector<double>(solved.coordinates.size())};
    const auto slope = [&](const PhasePoint& point, std::size_t position, const std::vector<std::size_t>& coverage) {
        std::vector<double> control(compiled.control_width());
        control[2 + compiled.n_feed.size() + position] = 1.0;
        return compiled.row_series(point, state, control, 1, false, false, coverage).rows[1];
    };
    const auto prepare = [&] { return compiled.prepare(solved.coordinates, false, nullptr, {}, {}, true); };
    const auto first = slope(prepare(), 0, {0});
    const auto second = slope(prepare(), 1, {0, 1});
    const auto narrow_first = prepare();
    CHECK(slope(narrow_first, 0, {0}) == first);
    CHECK(slope(narrow_first, 1, {0, 1}) == second);
    const auto wide_first = prepare();
    CHECK(slope(wide_first, 1, {0, 1}) == second);
    CHECK(slope(wide_first, 0, {0}) == first);
}

} // namespace equilibrium_checks
