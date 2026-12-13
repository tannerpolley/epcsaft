#pragma once

#include "regression/fit.hpp"
#include <variant>

namespace epcsaft::regression {

using ObjectiveGroups = std::vector<std::vector<std::size_t>>;
struct EpsilonConstraint final {
    std::size_t primary;
    std::vector<double> levels;
};
struct AugmentedChebyshev final {
    std::vector<std::vector<double>> weights;
    double augmentation;
};
using ParetoMethod = std::variant<EpsilonConstraint, AugmentedChebyshev>;

enum class ParetoStatus { NotRun, Solved, Stopped, Unavailable };
enum class ParetoStop { None, Time, Iterations, AnchorFailure, NoTradeoff };

struct ParetoPoint final {
    ParetoStatus status = ParetoStatus::NotRun;
    std::string message, solver_status, application_status;
    std::size_t iterations = 0;
    std::vector<TrialFailure> failures;
    std::optional<core::Convergence> first_numerical_failure;
    std::vector<double> start, optimizer, physical, f, normalized;
    std::optional<double> primal, stationarity, dual_sign, complementarity;
    bool feasible = false, stationary = false, usable = false;
    bool dominated = false, ideal_improved = false;
    std::optional<std::size_t> duplicate_of;
    bool nondominated() const { return usable && !dominated; }
};

struct ParetoResult final {
    std::vector<FitResult> anchors;
    std::vector<std::vector<double>> payoff;
    std::vector<double> ideal_estimate, nadir_estimate, scales;
    std::vector<std::size_t> no_tradeoff;
    std::vector<ParetoPoint> points;
    ParetoStop stop = ParetoStop::None;
};

EPC_API ParetoResult pareto(FitRequest request, const ObjectiveGroups& objectives, const ParetoMethod& method,
    double tolerance, int shared_iterations, double shared_seconds);

// Internal numerical steps, also exercised independently of the Ipopt solve.
void classify_pareto(std::vector<ParetoPoint>& points, double tolerance);
struct ParetoScalarization final {
    const ObjectiveGroups& groups;
    const ParetoMethod& method;
    const std::vector<double>& ideal;
    const std::vector<double>& scales;
    std::size_t index;
    std::vector<double> f{}, normalized{}, gradient{};
    double objective = 0.0;

    bool assemble(const FitRequest&, const ObservationEvaluation&, const double* x, bool columns, MinimaxResult&);
};

}  // namespace epcsaft::regression
