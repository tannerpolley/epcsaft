#include "regression/profile.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace epcsaft::regression {
namespace {

void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}

ProfileLimit interval_limit(const std::vector<ProfilePoint>& points, const std::vector<std::size_t>& side,
    double threshold, double base_q, double bound) {
    double q = base_q, delta = 0.0;
    for (const auto index : side) {
        const auto& point = points[index];
        if (!point.delta) return {};
        if (*point.delta >= threshold) {
            const double weight = (threshold - delta) / (*point.delta - delta);
            return {ProfileLimitKind::Crossed, std::array{q, point.q_k}, (1.0 - weight) * q + weight * point.q_k};
        }
        q = point.q_k;
        delta = *point.delta;
    }
    return {q == bound ? ProfileLimitKind::OpenAtBound : ProfileLimitKind::OpenAtGridEnd, {}, {}};
}

}  // namespace

ProfileResult profile_likelihood(const FitRequest& request, const FitResult& base, std::size_t coordinate,
    const std::vector<double>& grid, const std::vector<double>& thresholds, ProfileNoiseScale noise_scale,
    double seconds, const std::vector<int>& point_iterations) {
    require(!request.minimax && !base.minimax, "profile does not support minimax");
    require(coordinate < request.coordinates.coordinates.size(),
        "profile coordinate must be a declared base coordinate, excluding measured inputs and dependent holds");
    require(base.usable && base.status == "converged" && std::isfinite(base.final_cost),
        "profile needs a usable converged base fit");
    const auto width = request.coordinates.coordinates.size();
    require(base.optimizer.size() == width, "profile base optimizer width");
    require(request.coordinates.within_bounds(base.optimizer), "profile base coordinates outside bounds");
    const auto& axis = request.coordinates.coordinates[coordinate];
    require(!grid.empty() && std::all_of(grid.begin(), grid.end(), [&](double q) {
        return std::isfinite(q) && q >= axis.lower && q <= axis.upper && std::isfinite(axis.affine().encode(q));
    }), "profile grid must contain finite values inside the coordinate bounds");
    require(!thresholds.empty() && std::all_of(thresholds.begin(), thresholds.end(), [](double threshold) {
        return std::isfinite(threshold) && threshold > 0.0;
    }), "profile thresholds must be positive and finite");
    require(std::isfinite(seconds) && seconds > 0.0, "profile run time must be positive and finite");
    require(point_iterations.empty() || (point_iterations.size() == grid.size()
        && std::all_of(point_iterations.begin(), point_iterations.end(), [](int count) { return count > 0; })),
        "profile needs one positive iteration budget per grid point");
    validate_fit_request(request);

    std::vector<std::size_t> order(grid.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return grid[a] < grid[b]; });
    require(std::adjacent_find(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return grid[a] == grid[b]; }) == order.end(),
        "profile grid values must be distinct");

    ProfileResult result;
    result.base_q = std::clamp(axis.affine().decode(base.optimizer[coordinate]), axis.lower, axis.upper);
    result.points.resize(grid.size());
    std::vector<std::size_t> lower, upper;
    std::optional<std::size_t> center;
    for (const auto index : order) {
        auto& point = result.points[index];
        point.q_k = grid[index];
        point.status = "not_run";
        if (grid[index] == result.base_q) center = index;
        else (grid[index] < result.base_q ? lower : upper).push_back(index);
    }
    std::reverse(lower.begin(), lower.end());

    auto base_start = base.optimizer;
    if (base.reconciliation) {
        const auto& corrections = base.reconciliation->corrections;
        base_start.insert(base_start.end(), corrections.begin(), corrections.end());
    }
    const auto deadline = fit_deadline_after(seconds);
    bool active_stability = base.stability_cost != 0.0;
    const double function_tolerance = request.controls.solver_options.value(policy::function);
    const auto run_point = [&](std::size_t index, std::vector<double>& start) {
        auto& point = result.points[index];
        if (std::chrono::steady_clock::now() >= deadline) return;
        auto trial = request;
        trial.controls.workers = 1;
        auto& held = trial.coordinates.coordinates[coordinate];
        held.lower = held.upper = point.q_k;
        start[coordinate] = held.affine().encode(point.q_k);
        if (!point_iterations.empty()) trial.controls.maximum_iterations = point_iterations[index];
        const auto cutoff = std::min(deadline, fit_deadline_after(trial.controls.maximum_elapsed_time_seconds));
        trial.evaluation_deadline = cutoff;
        auto fit = fit_from_start(std::move(trial), &start, cutoff);
        point.status = std::move(fit.status);
        point.termination = std::move(fit.termination);
        point.message = std::move(fit.message);
        point.usable = fit.usable;
        point.iterations = fit.iterations;
        point.trial_failures = fit.trial_failures;
        point.optimizer = std::move(fit.optimizer);
        if (fit.reconciliation) {
            const auto& corrections = fit.reconciliation->corrections;
            point.optimizer.insert(point.optimizer.end(), corrections.begin(), corrections.end());
        }
        point.physical = std::move(fit.physical);
        point.stability_cost = fit.stability_cost;
        point.stability_penalty_active = point.stability_cost != 0.0;
        if (!fit.predictions.empty()) point.cost = fit.final_cost;
        if (!(point.usable && point.status == "converged")) return;
        start = point.optimizer;
        if (point.stability_penalty_active || base.stability_cost != 0.0) return;
        point.delta = 2.0 * (fit.final_cost - base.final_cost);
        if (base.covariance.variance_factor && *base.covariance.variance_factor > 0.0)
            point.delta_scaled = *point.delta / *base.covariance.variance_factor;
    };

    if (center) {
        auto start = base_start;
        run_point(*center, start);
    }
    const std::array sides{&lower, &upper};
    run_fit_candidates(FitBatch::Profile, sides.size(), request.controls.workers, deadline, [&](std::size_t side) {
        auto start = base_start;
        for (const auto index : *sides[side]) run_point(index, start);
    });

    result.time_limit_reached = std::chrono::steady_clock::now() >= deadline;
    const auto summarize = [&](std::size_t index) {
        auto& point = result.points[index];
        if (point.status == "not_run") {
            point.termination = "time_limit";
            point.message = "profile run time exhausted before the point started";
            return;
        }
        active_stability = active_stability || point.stability_penalty_active;
        if (point.usable && point.status == "converged" && point.cost
            && base.final_cost - *point.cost > function_tolerance * std::abs(base.final_cost)
            && (!result.lower_minimum_point || *point.cost < *result.points[*result.lower_minimum_point].cost))
            result.lower_minimum_point = index;
        if (point.delta && (!result.largest_delta || *point.delta > *result.largest_delta)) result.largest_delta = point.delta;
    };
    if (center) summarize(*center);
    for (const auto* side : sides)
        for (const auto index : *side) summarize(index);
    const bool anchor_available = base.stability_cost == 0.0 && (!center || result.points[*center].delta);
    for (const double threshold : thresholds) {
        auto& interval = result.intervals.emplace_back(ProfileInterval{threshold, {}, {}});
        if (!anchor_available) continue;
        interval.lower = interval_limit(result.points, lower, threshold, result.base_q, axis.lower);
        interval.upper = interval_limit(result.points, upper, threshold, result.base_q, axis.upper);
    }
    if (!request.priors.empty()) result.kind = ProfileKind::Penalized;
    else if (request.controls.loss.kind != LossKind::None)
        result.kind = base.target_kind == "robust_score" ? ProfileKind::RobustScore : ProfileKind::NonGaussianLikelihood;
    else if (!active_stability && noise_scale == ProfileNoiseScale::Known) result.kind = ProfileKind::Likelihood;
    result.chi_square_calibrated = result.kind == ProfileKind::Likelihood && base.covariance.active_bounds.empty()
        && base.covariance.data_rank == base_start.size();
    return result;
}

}  // namespace epcsaft::regression
