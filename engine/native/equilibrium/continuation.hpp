#pragma once
#include "equilibrium/gibbs_minimizer.hpp"

namespace epcsaft::equilibrium {

enum class ContinuationStop {
    reached_target, initial_failure, invalid_path, singular_jacobian, branch_lost,
    phase_disappeared, phases_coalesced, left_domain, infeasible, nonfinite, stalled,
    step_too_small, budget_exhausted, critical_endpoint, turning_point, held_species
};

EPC_API const char* continuation_stop_name(ContinuationStop stop) noexcept;

struct ContinuationOptions final {
    double initial_step = 0.0;
    double minimum_step = 0.0;
    std::size_t max_steps = 0;
    std::size_t max_retries_per_step = 0;
    // Envelope mode: largest |delta s| of the local coordinate and the near-critical |ln K| straddle threshold.
    double envelope_max_log_step = 0.0;
    double envelope_straddle = 0.0;
};

struct ContinuationRequest final {
    EquilibriumProblem start_problem;
    EquilibriumProblem target_problem;
    std::optional<EquilibriumResult> start_result;
    ContinuationOptions options;
    std::vector<double> parameter_targets;  // Physical endpoints in model.active_parameters() order.
};

struct ContinuationResult final {
    StageWork observations;
    bool success = false;
    std::string message;
    ContinuationStop stop = ContinuationStop::initial_failure;
    std::vector<double> path_values;
    std::vector<std::vector<double>> parameter_values;
    std::vector<EquilibriumResult> states;
    double reached_path = 0.0;
    std::optional<double> attempted_path;
    std::optional<std::size_t> event_phase;
    std::optional<std::pair<std::size_t, std::size_t>> event_pair;
    std::size_t attempts = 0;
    std::size_t accepted_steps = 0;
    std::size_t retries = 0;
    std::optional<EquilibriumResult> last_result;
    std::optional<ContinuationStop> cause_stop;
    std::optional<core::Convergence> cause_convergence;
    std::optional<std::string> cause_message;
    std::vector<EnvelopeCondition> conditions;        // envelope: the selected condition at each accepted state
    std::vector<EquilibriumResult> critical_points;   // envelope: critical-equation candidates in trace order
    std::vector<std::vector<double>> critical_seeds;  // their seeds: ln(T/1 K), ln(P/1 Pa), ln(rho/(1 mol/m^3))
};

// Declared-branch continuation along a straight path in fixed intensives and resolved feed
// amounts, with a tangent predictor and the one Ipopt driver as corrector. A start problem with an
// envelope condition traces that envelope instead (ALG-EQUILIBRIUM); its target problem is unused.
EPC_API ContinuationResult continue_equilibrium(
    const HelmholtzModel& model, const ContinuationRequest& request
);

namespace continuation_detail {

struct Step {
    double from, to;
    double delta() const { return to - from; }
    double half() const { return delta() / 2; }
    auto predict(const std::vector<double>& center, const std::vector<double>& tangent) const {
        return shifted_coordinates(center, tangent, delta());
    }
};

std::string layout_difference(const CompiledSystem& a, const CompiledSystem& b);
double chart_density(const HelmholtzModel& model, const PhasePoint& prepared, std::size_t phase);
bool inside_domain(const CompiledSystem& c, std::vector<double>& point, bool project = true);
std::optional<std::pair<std::size_t, std::size_t>> swapped_pair(
    const CompiledSystem& compiled, const std::vector<double>& before, const std::vector<double>& after
);
const PhasePoint* published_point(const CompiledSystem& compiled, const EquilibriumResult& result);
std::vector<double> tangent(const CompiledSystem& c, const PhasePoint& at,
    const std::vector<double>& controls, std::optional<core::Convergence>& failure,
    const std::vector<double>& orientation = {});
bool admit(const CompiledSystem& c, EquilibriumResult& state, const std::vector<double>& anchors,
    bool supplied, core::Scope& scope, const DriverLimits* limits, SpinodalWorkspace* spinodal = nullptr);
EquilibriumResult correct(const CompiledSystem& c, std::vector<double> point,
    const DriverLimits* limits, StageWork& work, const EquilibriumResult* previous = nullptr, SpinodalWorkspace* spinodal = nullptr);

// `limits` (recovery, #565) also caps attempted steps at max_steps; a supplied start with `anchors` is admitted on them.
ContinuationResult trace_path(const HelmholtzModel& model, const ContinuationRequest& request,
    const DriverLimits* limits = nullptr, const std::vector<double>& initial_anchors = {});

} // namespace continuation_detail

} // namespace epcsaft::equilibrium
