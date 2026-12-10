#include "regression_checks_shared.hpp"
#include "caloric_specification_inputs.hpp"
#include "core/bitwise_equal.hpp"

namespace regression_checks {
namespace {
using O = ObservationKind;
using Kind = equilibrium::SolvedStateObservableKind;

FitRequest propane_request() {
    FitRequest request;
    request.parameters = caloric_specification_checks::propane_parameters();
    request.controls = budgeted_controls();
    request.coordinates.coordinates = {
        {{{ParameterFamily::DispersionEnergyOverK, {0}}}, 208.11, 10.0, 188.11, 228.11},
        {{{ParameterFamily::SigmaConstant, {0}}}, 3.6184, 0.1, 3.4184, 3.8184}};
    return request;
}

void verify_columns(const std::string& id, const FitRequest& request, const ObservationEvaluation& at) {
    constexpr double step = 5e-3;
    const std::size_t columns = request.coordinates.coordinates.size();
    for (std::size_t r = 0; r < request.observations.size(); ++r) {
        for (std::size_t k = 0; k < columns; ++k) {
            const auto value = [&](double h) {
                std::vector<double> u(columns, 0.0);
                u[k] = h;
                const auto prediction = predict(HelmholtzModel(request.coordinates.apply(request.parameters, u), {}, request.thermochemistry),
                                                request.observations[r]);
                CHECK(prediction.status == ObservationStatus::Available && prediction.value);
                return *prediction.value;
            };
            const auto [coarse, fine] = ladder(value, step);
            const double richardson = (4.0 * fine - coarse) / 3.0;
            // Propagate unit rounding at the central value scale through both stencils.
            const double roundoff = 3.0 * EPS * std::abs(at.predictions[r]) / step;
            const double exact = at.optimizer_gradient[r * columns + k];
            CHECK(agree(id + "/" + std::to_string(r) + "/" + std::to_string(k), "dy/du", "native", exact, richardson,
                16.0 * roundoff + 1e-7 * std::abs(exact), 0.0,
                fields({field("coarse", coarse), field("fine", fine), field("step", step), field("roundoff", roundoff)})));
        }
    }
}

void recover(const std::string& id, FitRequest request, const std::vector<double>& start) {
    const std::vector<double> truth(start.size(), 0.0);
    request.observations = observations_at(request, truth, std::vector<double>(request.observations.size(), 0.0));
    const auto result = fit_from_start(request, start);
    CHECK(result.status == "converged" && result.usable);
    CHECK(result.rank_records.front().rank == start.size());
    for (std::size_t k = 0; k < start.size(); ++k) {
        const auto& coordinate = request.coordinates.coordinates[k];
        CHECK(agree(id + "/recovery/" + std::to_string(k), "coordinate", "native",
            coordinate.origin + coordinate.scale * result.optimizer[k], coordinate.origin, 0.0, 1e-6,
            fields({field("optimizer", result.optimizer[k]), field("cost", result.final_cost)})));
    }
}
}

void check_critical_observations() {
    auto request = propane_request();
    auto problem = equilibrium_support::flash(1);
    problem.temperature = FreeValue::variable(375.0);
    problem.pressure = FreeValue::variable(1e6);
    problem.critical = equilibrium::CriticalDeclaration{5000.0, {}};
    problem.solver_options.values[policy::row] = 1e-11;
    request.observations = {solved(O::EquilibriumTemperature, problem), solved(O::EquilibriumPressure, problem), solved(O::PhaseDensity, problem)};

    const HelmholtzModel model(request.parameters);
    const auto state = equilibrium::solve_equilibrium(model, problem);
    CHECK(state.success && state.critical);
    const auto at = evaluated_columns(request, {0.0, 0.0});
    CHECK(core::bitwise_equal(at.predictions, std::vector{*state.temperature, *state.pressure, state.molar_densities[0]}));
    const auto& g = at.gradient;
    const double eps = request.parameters.dispersion_energy_over_k[0], sigma = request.parameters.sigma_constant[0];
    for (const auto& [k, expected] : std::vector<std::pair<std::size_t, double>>{
        {0, *state.temperature / eps}, {1, 0.0}, {2, *state.pressure / eps}, {3, -3.0 * *state.pressure / sigma},
        {5, -3.0 * state.molar_densities[0] / sigma}}) {
        CHECK(agree("critical/scaling/" + std::to_string(k), "dy/dtheta", "native", g[k], expected,
            1e-12, 1e-10, fields({field("state", at.predictions)})));
    }
    verify_columns("critical/jacobian", request, at);
    recover("critical", request, {0.2, -0.3});
}

void check_caloric_observation_kinds() {
    auto request = propane_request();
    const auto problem = pure_saturation(290.0, 8e5);
    auto vaporization = solved(O::EnthalpyOfVaporization, problem, 1);
    vaporization.denominator_phase = 0;
    request.observations = {vaporization};
    const HelmholtzModel model(request.parameters);
    const auto state = equilibrium::solve_equilibrium(model, problem);
    CHECK(state.success && state.topology_event == equilibrium::TopologyEvent::None);
    const auto h = [&](std::size_t phase) {
        return *model.state(*state.temperature, state.molar_densities[phase], {1.0}).caloric(PropertyObservable::ResidualEnthalpy);
    };
    const auto at = evaluated_columns(request, {0.0, 0.0});
    const double latent_heat = at.predictions[0];
    CHECK(agree("vaporization/enthalpy", "delta_h", "J/mol", latent_heat, h(1) - h(0), 1e-12, 1e-10, ""));
    const auto action = equilibrium::solved_state_actions(equilibrium::compile_problem(model, problem), state,
        {{{Kind::Pressure}}, {{1.0, 0.0, {0.0}, {}}}}).results[0];
    CHECK(action.action);
    const double delta_v = 1.0 / state.molar_densities[1] - 1.0 / state.molar_densities[0];
    CHECK(agree("vaporization/clapeyron", "dP/dT", "Pa/K", *action.action, latent_heat / (*state.temperature * delta_v), 0.0, 1e-7, ""));
    verify_columns("vaporization/jacobian", request, at);
    request.coordinates.coordinates.resize(1);
    recover("vaporization", request, {0.2});

    auto cv = density(290.0, 1e6, {1.0}, DensityBranch::Liquid);
    cv.kind = O::IsochoricHeatCapacity;
    CHECK(predict(model, cv).status == ObservationStatus::ThermochemistryUnavailable);
    request = propane_request();
    request.thermochemistry = caloric_specification_checks::records(true);
    request.observations = {cv};
    const HelmholtzModel thermal_model(request.parameters, {}, request.thermochemistry);
    const auto physical = thermal_model.state_at_pressure(cv.temperature, cv.pressure, cv.composition, cv.branch);
    const auto evaluation = evaluated_columns(request, {0.0, 0.0});
    CHECK(agree("isochoric/state", "cv", "J/(mol K)", evaluation.predictions[0],
        *physical.caloric(PropertyObservable::TotalIsochoricHeatCapacity), 1e-12, 1e-10, ""));
    verify_columns("isochoric/jacobian", request, evaluation);
    request.coordinates.coordinates.resize(1);
    recover("isochoric", request, {0.2});
}
}

int main(int argc, char** argv) {
    using namespace regression_checks;
    return recording_support::run(argc, argv, {
        {{"native.regression.critical-observations", "critical"}, check_critical_observations},
        {{"native.regression.caloric-observation-kinds", "caloric"}, check_caloric_observation_kinds},
    });
}
