#pragma once

#include "core/bitwise_equal.hpp"
#include "equilibrium/problem.hpp"

#include <algorithm>
#include <set>
#include <utility>

namespace epcsaft::equilibrium {

// Explicit fixed-T/P discovery can start with an accepted declaration and its first stability round.
EquilibriumResult discover_from(const HelmholtzModel&, EquilibriumProblem, const StabilityOptions&,
    const EquilibriumResult* initial = nullptr, std::optional<StabilityReport> first_round = std::nullopt);
std::vector<double> replacement_seed(const CompiledSystem&, const StabilityReport&, StabilityTrial&,
    EquilibriumProblem&, const PhaseSpec&, double uncertainty);

std::pair<double,double> solid_gibbs_change(const CompiledSystem&, const PhasePoint&, const PhasePoint&,
    const std::vector<double>& cost_errors);

struct PhaseAddition final {
    PhaseKind kind;
    std::vector<std::size_t> support;
    const std::vector<double>* seed;
    std::set<std::size_t> omitted_species;

    bool operator==(const PhaseAddition& other) const {
        return kind == other.kind && support == other.support && omitted_species == other.omitted_species
            && core::bitwise_equal(*seed, *other.seed);
    }
};

// Preserve each donor's physical transfers when the added amount shrinks by share.
inline void retain_transfers(std::vector<std::vector<double>>& takes,
    const std::vector<std::size_t>& omitted, double share) {
    for (auto& take : takes) if (!take.empty()) {
        for (auto i : omitted) take[i] = 0;
        for (auto& value : take) value /= share;
        if (std::all_of(take.begin(), take.end(), [](double value) { return value == 0; })) take.clear();
    }
}

// Any refusal of a reduced declaration leaves the same witness next in line.
inline auto phase_addition_attempts(const StabilityReport& report, const std::vector<std::size_t>& witnesses) {
    std::vector<std::pair<std::size_t, PhaseAddition>> attempts;
    for (auto i : witnesses) {
        const auto& trial = report.trials[i];
        PhaseAddition full{trial.phase.kind, trial.phase.support, &trial.split_coordinates, {}};
        if (!trial.reduced_split_coordinates.empty()) {
            auto reduced = full;
            reduced.seed = &trial.reduced_split_coordinates;
            reduced.omitted_species.insert(trial.optimizer.bound_species.begin(), trial.optimizer.bound_species.end());
            auto& support = reduced.support;
            support.erase(std::remove_if(support.begin(), support.end(),
                [&](auto j) { return reduced.omitted_species.count(j); }), support.end());
            attempts.emplace_back(i, std::move(reduced));
        }
        attempts.emplace_back(i, std::move(full));
    }
    return attempts;
}

inline bool remember_phase_addition(std::vector<PhaseAddition>& attempted, PhaseAddition addition) {
    if (std::find(attempted.begin(), attempted.end(), addition) != attempted.end()) return false;
    attempted.push_back(std::move(addition));
    return true;
}

}  // namespace epcsaft::equilibrium
