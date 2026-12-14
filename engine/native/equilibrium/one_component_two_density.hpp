#pragma once

#include "equilibrium/problem.hpp"

namespace epcsaft::equilibrium {

struct PureSaturationResult final {
    SolvedStateActionStatus status = SolvedStateActionStatus::CentralSolveUnavailable;
    bool available() const { return status == SolvedStateActionStatus::Available; }
    std::string message;
    double temperature_k = NAN, pressure_pa = NAN;
    double liquid_density_mol_per_m3 = NAN, vapor_density_mol_per_m3 = NAN;
    std::optional<double> first_derivative, second_derivative;
    // (fixed intensive, active parameters), upper triangle packed by column.
    std::vector<double> gradient, hessian;
};

EPC_API PureSaturationResult pure_saturation_pressure(const HelmholtzModel&, double temperature_k, int derivative_order = 0);
EPC_API PureSaturationResult pure_saturation_temperature(const HelmholtzModel&, double pressure_pa, int derivative_order = 0);
EPC_API std::optional<double> pure_critical_temperature(const HelmholtzModel&);

EquilibriumProblem saturation_request(double temperature);

// The producing model must outlive this center. ASL requests only the live columns.
struct PureSaturationState final {
    PureSaturationState(const HelmholtzModel&, double fixed, bool solve_temperature);
    const SolvedStateActionResult& action(std::size_t i, std::optional<std::size_t> j = {});
    PureSaturationResult result;
private:
    std::optional<CompiledSystem> compiled;
    EquilibriumResult central;
    std::shared_ptr<SolvedStateActionWorkspace> workspace;
    std::map<std::pair<std::size_t, std::optional<std::size_t>>, SolvedStateActionResult> actions;
};

}  // namespace epcsaft::equilibrium
