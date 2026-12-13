#pragma once

#include "equilibrium/problem.hpp"

namespace epcsaft::equilibrium {

struct BoundaryLocation final {
    std::string coordinate;
    BoundaryPath lambda, theta;
    BoundaryIndicator denominator, numerator;
    std::optional<double> action;
    std::string cause;
};

// Selectors use boundary ordinals, including the vanishing phase. Path actions
// are per oriented unit arclength, location derivatives per named control unit.
struct BoundaryActions final {
    BoundaryEvent event;
    std::optional<BoundaryLocation> location;
};

EPC_API BoundaryActions boundary_actions(const CompiledSystem&, BoundaryEvent, const std::vector<SolvedStateObservable>&,
                                         std::optional<BoundaryLocation> = {});

}  // namespace epcsaft::equilibrium
