#include "equilibrium_support.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "equilibrium/one_component_two_density.hpp"
#include "one_component_two_density_inputs.hpp"

#include <cstring>
#include <tuple>

namespace {

void check_saturation_at_temperature() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto saturation = [](double temperature) {
        auto request = pure_saturation_checks::saturation(temperature);
        // Match Pure::saturation and the model's default row policy.
        request.solver_options = {};
        return request;
    };
    constexpr double rank_loss_temperature = 330.0089567467356;
    const auto propane = caloric_specification_checks::propane_parameters();  // gross-2001-propane/4
    const HelmholtzModel model(propane);
    // Water uses the same two-site declaration as the low-pressure density witness.
    auto water = properties_support::parameters(1);
    water.segment_count = {1.2047}; water.sigma_constant = {2.7927}; water.dispersion_energy_over_k = {353.95};
    water.molar_mass_kg_per_mol = {0.0180153}; water.site_component = {0, 0}; water.site_multiplicity = {1, 1};
    water.association_active = {0, 1, 1, 0}; water.association_energy_over_k = {0, 2425.7, 2425.7, 0};
    water.association_volume = {0, 0.04509, 0.04509, 0};
    struct Case {
        std::string name;
        const Parameters& parameters;
        double t;
    };
    const Case cases[] = {{"propane", propane, 300.}, {"water", water, 400.}};
    for (const auto& item : cases) {
        const HelmholtzModel fluid(item.parameters);
        const auto compare = [&](const char* quantity, const char* unit, double got, double expected, double rel = 1e-10) {
            recording_support::compare(item.name + "/" + quantity, quantity, unit, got, expected,
                recording_support::Rule::SymmetricClose, 0, rel, "pure saturation");
        };
        const auto at = pure_saturation_pressure(fluid, item.t, 2);
        if (!at.available()) throw std::runtime_error(item.name + ": " + at.message);
        const auto direct = solve_equilibrium(fluid, saturation(item.t));
        CHECK(direct.has_state());
        compare("pressure", "Pa", at.pressure_pa, *direct.pressure);
        const double l = at.liquid_density_mol_per_m3, v = at.vapor_density_mol_per_m3;
        const auto enthalpy = [&](double rho) {
            return fluid.state(item.t, rho, {1}).caloric(PropertyObservable::ResidualEnthalpy).value();
        };
        compare("Clapeyron", "Pa/K", at.first_derivative.value(), (enthalpy(v) - enthalpy(l)) / (item.t * (1/v - 1/l)));
        const auto inverse = pure_saturation_temperature(fluid, at.pressure_pa, 2);
        if (!inverse.available()) throw std::runtime_error(item.name + " inverse: " + inverse.message);
        compare("temperature", "K", inverse.temperature_k, item.t);
        compare("round-trip", "Pa", pure_saturation_pressure(fluid, inverse.temperature_k).pressure_pa, at.pressure_pa);
        compare("inverse-slope", "K/Pa", inverse.first_derivative.value(), 1 / *at.first_derivative);
        compare("inverse-curvature", "K/Pa^2", inverse.second_derivative.value(),
                -*at.second_derivative / std::pow(*at.first_derivative, 3));
        constexpr double h = 0.001;
        const auto slope = [&](double x) { return pure_saturation_pressure(fluid, x, 1).first_derivative.value(); };
        compare("curvature", "Pa/K^2", *at.second_derivative, (slope(item.t+h) - slope(item.t-h)) / (2*h), 1e-7);
    }
    const HelmholtzModel active(propane, {{ParameterFamily::DispersionEnergyOverK, {0}}});
    const auto derivatives = pure_saturation_pressure(active, 300, 2);
    CHECK(derivatives.available() && derivatives.gradient.size() == 2 && derivatives.hessian.size() == 3);
    const auto shift = [&](double step) {
        auto p = propane;
        p.dispersion_energy_over_k[0] += step;
        return pure_saturation_pressure(HelmholtzModel(p), 300, 1);
    };
    const auto plus = shift(0.001), minus = shift(-0.001);
    recording_support::compare("propane/energy", "parameter derivative", "Pa/K", derivatives.gradient[1],
        (plus.pressure_pa - minus.pressure_pa) / 0.002, recording_support::Rule::SymmetricClose, 0, 1e-7, "centered");
    recording_support::compare("propane/mixed", "mixed derivative", "Pa/K^2", derivatives.hessian[1],
        (plus.first_derivative.value() - minus.first_derivative.value()) / 0.002,
        recording_support::Rule::SymmetricClose, 0, 1e-7, "centered");
    const auto critical = pure_critical_temperature(model);
    CHECK(critical && *critical > 360 && *critical < 400);
    CHECK(!pure_saturation_pressure(model, 400).available());
    CHECK(!pure_saturation_pressure(model, *critical).available());
    try {
        const HelmholtzModel brine(properties_support::aqueous_electrolyte());
        (void)pure_saturation_pressure(brine, 300);
        throw std::runtime_error("charged saturation was accepted");
    } catch (const std::invalid_argument& e) {
        CHECK(std::string_view(e.what()).find("neutral component") != std::string_view::npos);
    }
    const auto bit_equal = [](double a, double b) { return std::memcmp(&a, &b, sizeof(double)) == 0; };
    const auto same_rows = [](const auto& a, const auto& b) {
        const auto fields = [](const Row& row) { return std::tie(row.kind, row.phase, row.index, row.held_column); };
        return std::equal(a.begin(), a.end(), b.begin(), b.end(), [&](const Row& x, const Row& y) { return fields(x) == fields(y); });
    };
    const auto compare_results = [&](const char* fluid, const char* path, double temperature,
                                     const EquilibriumResult& actual, const EquilibriumResult& fresh, bool has_state) {
        std::printf("%s,%s,%.17g,%s,%.17g,%.17g,%.17g,%.17g,%zu,%s\n", fluid, path, temperature,
            actual.solver_status.c_str(), actual.pressure.value_or(NAN),
            actual.molar_densities.empty() ? NAN : actual.molar_densities.front(),
            actual.molar_densities.empty() ? NAN : actual.molar_densities.back(),
            actual.convergence.residual, actual.jacobian_rank, actual.message.c_str());
        CHECK(actual.has_state() == has_state && fresh.has_state() == has_state);
        CHECK(actual.success == fresh.success && actual.solver_status == fresh.solver_status && actual.message == fresh.message);
        CHECK(actual.convergence.stop == fresh.convergence.stop && actual.convergence.cause == fresh.convergence.cause);
        CHECK(bit_equal(actual.convergence.residual, fresh.convergence.residual));
        CHECK(actual.requested_tolerance_met == fresh.requested_tolerance_met);
        CHECK(actual.jacobian_rank == fresh.jacobian_rank && actual.generic_nullity == fresh.generic_nullity);
        CHECK(same_rows(actual.rows, fresh.rows));
        CHECK(actual.temperature.has_value() == fresh.temperature.has_value());
        CHECK(actual.pressure.has_value() == fresh.pressure.has_value());
        if (actual.temperature) CHECK(bit_equal(*actual.temperature, *fresh.temperature));
        if (actual.pressure) CHECK(bit_equal(*actual.pressure, *fresh.pressure));
        CHECK(bit_equal(actual.objective, fresh.objective));
        for (const auto field : {&EquilibriumResult::molar_densities, &EquilibriumResult::phase_pressures,
             &EquilibriumResult::mole_fractions, &EquilibriumResult::amounts, &EquilibriumResult::packing_fractions,
             &EquilibriumResult::multipliers, &EquilibriumResult::constraint_multipliers, &EquilibriumResult::coordinates,
             &EquilibriumResult::residuals, &EquilibriumResult::classified_residuals}) {
            const auto& a = actual.*field;
            const auto& b = fresh.*field;
            CHECK(std::equal(a.begin(), a.end(), b.begin(), b.end(), bit_equal));
        }
    };

    std::puts("fluid,path,temperature_K,status,pressure_Pa,liquid_mol_m3,vapor_mol_m3,residual,rank,message");
    for (const auto source_temperature : {300.0, rank_loss_temperature}) {
        const double target = source_temperature == 300.0 ? rank_loss_temperature : 300.0;
        const auto source = compile_problem(model, saturation(source_temperature), {"propane"});
        CHECK(source.original);
        const auto retargeted = source.at_temperature(target);
        const auto fresh = compile_problem(model, saturation(target));
        CHECK(!retargeted.original && source.original && source.problem.temperature.value == source_temperature);
        CHECK(same_problem_state(retargeted.problem, fresh.problem));
        CHECK(same_rows(retargeted.rows, fresh.rows));
        const auto fields = [](const CompiledSystem& c) {
            return std::tie(c.rank, c.primal_size, c.jacobian_rank, c.generic_nullity, c.feasible,
                            c.standard_gibbs, c.inventory_upper_bounds, c.n_feed, c.B);
        };
        CHECK(fields(retargeted) == fields(fresh));
        CHECK(retargeted.last_rank && fresh.last_rank);
        const auto rank_fields = [](const core::NumericalRank& r) {
            return std::tie(r.basis, r.dimension, r.rank, r.threshold, r.observation.point_kind, r.first_conditioning_warning);
        };
        CHECK(rank_fields(*retargeted.last_rank) == rank_fields(*fresh.last_rank));
        const bool full_rank = target == 300.0;
        CHECK(source.jacobian_rank == (full_rank ? 6 : 7));
        CHECK(retargeted.last_rank->dimension == 7 && retargeted.jacobian_rank == (full_rank ? 7 : 6));
        CHECK(retargeted.feasible == full_rank);
        compare_results("propane", "retarget/general", target, solve_compiled(retargeted), solve_compiled(fresh), full_rank);
        compare_results("propane", "retarget/saturation", target, solve_saturation(retargeted), solve_saturation(fresh), true);
    }

    for (const auto& [name, parameters, temperatures] : std::vector<std::tuple<const char*, Parameters, std::vector<double>>>{
            {"propane", propane, {110, 216.4, 300, rank_loss_temperature, 360, 400}},
            {"acetone", pure_saturation_checks::acetone(), {300, 400}},
            {"methanol", pure_saturation_checks::methanol(), {300, 400}},
            {"1-butanol", pure_saturation_checks::butanol_parameters(), {573.94}}, {"2-methylhexanoic-acid", pure_saturation_checks::acid_parameters(), {155.05}}}) {
        const HelmholtzModel reused_model(parameters);
        const auto source = compile_problem(reused_model, saturation(250.0), {name});
        for (const bool ascending : {true, false}) {
            for (std::size_t i = 0; i < temperatures.size(); ++i) {
                const double t = temperatures[ascending ? i : temperatures.size() - 1 - i];
                const HelmholtzModel fresh_model(parameters);
                const bool supercritical = std::strcmp(name, "propane") == 0 && t == 400.0;
                const auto result = solve_saturation(source.at_temperature(t));
                compare_results(name, ascending ? "ascending" : "descending", t, result,
                                solve_saturation(compile_problem(fresh_model, saturation(t))), !supercritical);
                if (supercritical) CHECK(!result.pressure && result.molar_densities.empty());
            }
        }
    }

    const auto refuses = [](const CompiledSystem& compiled, double t, const char* message) {
        try {
            (void)compiled.at_temperature(t);
        } catch (const std::invalid_argument& e) {
            CHECK(std::string(e.what()).find(message) != std::string::npos);
            std::printf("refused,%.17g,%s\n", t, e.what());
            return;
        }
        throw std::runtime_error("at_temperature accepted a refused declaration or temperature");
    };
    const auto source = compile_problem(model, saturation(300.0));
    const auto retargeted = source.at_temperature(330.0);
    CHECK(retargeted.source_compiled_as(retargeted.declaration()) && !retargeted.source_compiled_as(source.declaration()));
    for (double invalid : {0.0, -1.0, double(NAN), double(INFINITY)}) refuses(source, invalid, "temperature");
    const char* unsupported = "requires one-component liquid-vapor saturation";
    auto mutated = source;
    mutated.n_feed = {2.0};
    refuses(mutated, 310.0, unsupported);
    refuses(compile_problem(model, equilibrium_support::flash(1)), 310.0, unsupported);
    auto fixed_pressure = saturation(300.0);
    fixed_pressure.pressure = FreeValue::fixed(1e5);
    fixed_pressure.temperature = FreeValue::variable(300.0);
    refuses(compile_problem(model, fixed_pressure), 310.0, unsupported);
    auto loading = saturation(300.0);
    loading.loading = AffineLoading{{0.5}, {1.0}, 0.25, 0.75, 0.5, 1e6};
    const auto affine = compile_problem(model, loading);
    CHECK(one_component_two_density_eligible(affine));  // The independent loading exclusion must be exercised.
    refuses(affine, 310.0, unsupported);
    const HelmholtzModel binary(properties_support::neutral_binary());
    refuses(compile_problem(binary, equilibrium_support::bubble_at(300.0)), 310.0, unsupported);
}

}  // namespace

int main(int argc, char** argv) {
    return recording_support::run(argc, argv, {
        {{"native.equilibrium.saturation-at-temperature", "saturation-at-temperature"}, check_saturation_at_temperature},
    });
}
