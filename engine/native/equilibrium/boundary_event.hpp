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


// Eq. 3.63. All slopes use the forward external coordinate. Multiply an
// action by path_rate for its oriented unit-arclength counterpart.
struct SolidBoundaryBranch {
    std::vector<std::size_t> entering;
    std::vector<std::string> entering_names;
    std::vector<double> amount_slopes, dual_slopes, slope_errors;
    std::size_t rank = 0;
    double backward_error = 0;
    bool degenerate = false;
    std::optional<double> path_rate;
    std::optional<SolvedStateActionBatch> actions;
    std::string cause;
};

struct SolidSolutionFamily {
    std::vector<std::size_t> vertices;
    // The nonnegative part of the affine hull. Each invariant row dotted
    // into the normalized amount slopes equals its corresponding total.
    std::vector<std::vector<double>> null_space, invariants;
    std::vector<double> totals;
};

struct SolidBoundarySide {
    std::vector<SolidBoundaryBranch> branches;
    std::vector<SolidSolutionFamily> families;
    bool complete = true, degenerate = false, nonunique = false;
    std::string cause;
};

struct SolidBoundaryActions {
    EquilibriumResult boundary;
    std::vector<std::string> weak_solid_names;
    std::vector<double> forcing_h;
    std::vector<std::vector<double>> reduced_matrix_m;
    double feed_scale = 0;
    std::string slope_basis = "dn_s = N_feed * du_s; d_s = -ln(10) * SI_s; forward external coordinate";
    std::optional<BoundaryControls> center_radii;
    SolidBoundarySide before, after;
    BoundaryStatus status = BoundaryStatus::Unavailable;
    std::string cause;
};

EPC_API SolidBoundarySide solid_lcp(const std::vector<double>& h, const std::vector<std::vector<double>>& m);
EPC_API SolidBoundaryActions solid_boundary_actions(const CompiledSystem&, const EquilibriumResult&,
    const std::vector<std::string>& weak, const BoundaryPath&, std::vector<SolvedStateObservable>,
    const std::vector<BoundaryControls>& locators, const std::optional<BoundaryControls>& locator_radii);

}  // namespace epcsaft::equilibrium
