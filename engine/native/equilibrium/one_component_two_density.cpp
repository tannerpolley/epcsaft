#include "equilibrium/one_component_two_density.hpp"
#include "equilibrium/gibbs_minimizer.hpp"

namespace epcsaft::equilibrium {

EquilibriumProblem saturation_request(double temperature) {
    EquilibriumProblem request;
    request.temperature = FreeValue::fixed(temperature);
    request.pressure = FreeValue::variable();
    request.feed.values = {1.0};
    request.phases.resize(2);
    request.phases[0].name = "L";
    request.phases[1].name = "V";
    request.phases[1].kind = PhaseKind::Vapor;
    request.phases[1].amount = AmountSpec::pinned(0);
    return request;
}

namespace {
using Status = SolvedStateActionStatus;

void require_pure(const HelmholtzModel& model) {
    const auto& p = model.parameters();
    if (p.component_count() != 1 || p.charge_number.front() != 0 || p.ideal_gas)
        throw std::invalid_argument("saturation requires one neutral component with a residual EOS");
}

EquilibriumResult critical_point(const HelmholtzModel& model) {
    require_pure(model);
    auto request = saturation_request(0);
    request.phases.resize(1);
    // The pure critical driver's segment-energy and packing seed (critical_seed_scales).
    const auto& p = model.parameters();
    const double t = p.dispersion_energy_over_k.front() * (1 + 0.35 * p.segment_count.front());
    request.temperature = FreeValue::variable(t);
    request.critical = CriticalDeclaration{0.12 / model.packing_fraction_coefficient(t, {1}), {}};
    return solve_equilibrium(model, request);
}

bool qualified(const EquilibriumResult& point) {
    return point.has_state() && point.requested_tolerance_met.value_or(false)
        && *point.temperature > 0 && std::isfinite(*point.temperature)
        && *point.pressure > 0 && std::isfinite(*point.pressure);
}

// A fixed-P boundary start needs two stable density roots at the seed T.
// Locate the two-root interval only. The equilibrium driver solves for T.
double boiling_seed(const HelmholtzModel& model, double pressure) {
    const auto critical = critical_point(model);
    if (!qualified(critical) || !critical.critical)
        throw std::domain_error("critical declaration: " + critical.message);
    if (pressure >= *critical.pressure) throw std::domain_error("pressure at or above the pure critical pressure");
    double lower = 0, upper = *critical.temperature;
    for (;;) {
        const double t = lower + (upper - lower) / 2;
        if (!(lower < t && t < upper)) throw std::domain_error("no distinct stable liquid and vapor roots at fixed pressure");
        const auto root = solve_density(model, t, pressure, {1}, DensityBranch::Liquid, {});
        if (root.stable_root_count.value_or(0) >= 2) return t;
        if (root.density_side() == properties::DensitySide::Liquid) lower = t;
        else upper = t;
    }
}

PureSaturationResult query(const HelmholtzModel& model, double x, bool solve_temperature, int order) {
    if (order < 0 || order > 2) throw std::invalid_argument("saturation derivative order must be 0, 1 or 2");
    PureSaturationState state(model, x, solve_temperature);
    auto& result = state.result;
    if (!result.available() || !order) return std::move(result);
    const auto append = [&](auto& values, const SolvedStateActionResult& item) {
        if (item.status != Status::Available) {
            result.status = item.status;
            result.message = item.diagnostic_message.value_or(solved_state_status_name(item.status));
            return false;
        }
        values.push_back(*item.action);
        return true;
    };
    const auto n = 1 + model.active_parameters().size();
    for (std::size_t i = 0; i < n; ++i)
        if (!append(result.gradient, state.action(i))) return std::move(result);
    result.first_derivative = result.gradient.front();
    if (order == 2) {
        for (std::size_t j = 0; j < n; ++j)
            for (std::size_t i = 0; i <= j; ++i)
                if (!append(result.hessian, state.action(i, j))) return std::move(result);
        result.second_derivative = result.hessian.front();
    }
    return std::move(result);
}
}  // namespace

std::optional<double> pure_critical_temperature(const HelmholtzModel& model) {
    const auto point = critical_point(model);
    return qualified(point) && point.critical ? point.temperature : std::nullopt;
}

PureSaturationState::PureSaturationState(const HelmholtzModel& model, double fixed, bool solve_temperature) {
    require_pure(model);
    if (!(fixed > 0 && std::isfinite(fixed))) throw std::invalid_argument("saturation requires finite positive T or P");
    auto request = saturation_request(fixed);
    try {
        if (solve_temperature) {
            request.temperature = FreeValue::variable(boiling_seed(model, fixed));
            request.pressure = FreeValue::fixed(fixed);
        }
        central = solve_equilibrium_retaining_compiled(model, request, compiled);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        result.message = error.what();
        return;
    }
    result.message = central.message;
    if (central.topology_event == TopologyEvent::PhasesCoalesced) result.status = Status::NonuniqueCoalescedPhases;
    else if (central.topology_event != TopologyEvent::None) result.status = Status::PhaseBoundaryNotDifferentiable;
    else if (qualified(central) && central.molar_densities.size() == 2) {
        const auto l = central.molar_densities[0], v = central.molar_densities[1];
        if (!(std::isfinite(l) && v > 0 && std::log(l / v) > policy::PHASE_COINCIDENCE_DISTANCE.value)) {
            result.status = Status::NonuniqueCoalescedPhases;
            result.message = "no distinct, ordered liquid and vapor densities";
            return;
        }
        result.temperature_k = *central.temperature;
        result.pressure_pa = *central.pressure;
        result.liquid_density_mol_per_m3 = l;
        result.vapor_density_mol_per_m3 = v;
        result.status = Status::Available;
    }
}

const SolvedStateActionResult& PureSaturationState::action(std::size_t i, std::optional<std::size_t> j) {
    const auto key = std::make_pair(i, j);
    if (const auto found = actions.find(key); found != actions.end()) return found->second;
    const bool boiling = compiled->problem.temperature.free;
    SolvedStateActionRequest request;
    request.observables.push_back({boiling ? SolvedStateObservableKind::Temperature : SolvedStateObservableKind::Pressure});
    for (const auto column : {std::optional{i}, j}) if (column) {
        auto& d = request.directions.emplace_back();
        d.feed_amounts_mol = {0};
        d.active_parameters.resize(compiled->model->active_parameters().size());
        if (*column) d.active_parameters.at(*column - 1) = 1;
        else (boiling ? d.pressure_pa : d.temperature_k) = 1;
    }
    auto batch = solved_state_actions_prepared(*compiled, central, request, workspace);
    auto& item = batch.results.at(0);
    if (item.status == Status::Available && (!item.action || !std::isfinite(*item.action))) item.status = Status::Nonfinite;
    return actions.emplace(key, std::move(item)).first->second;
}

PureSaturationResult pure_saturation_pressure(const HelmholtzModel& model, double t, int order) {
    return query(model, t, false, order);
}

PureSaturationResult pure_saturation_temperature(const HelmholtzModel& model, double p, int order) {
    return query(model, p, true, order);
}

}  // namespace epcsaft::equilibrium
