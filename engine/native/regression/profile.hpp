#pragma once

#include "regression/fit.hpp"

#include <array>
#include <optional>

namespace epcsaft::regression {

enum class ProfileNoiseScale { Known, Estimated };
enum class ProfileKind { Likelihood, NonGaussianLikelihood, RobustScore, Penalized, Objective };
enum class ProfileLimitKind { Crossed, OpenAtGridEnd, OpenAtBound, Unresolved };

struct ProfilePoint final {
    double q_k = 0.0;
    std::optional<double> cost, delta, delta_scaled;
    std::vector<double> optimizer, physical;
    std::string status, termination, message;
    bool usable = false, stability_penalty_active = false;
    std::size_t iterations = 0, trial_failures = 0;
    double stability_cost = 0.0;
};

struct ProfileLimit final {
    ProfileLimitKind kind = ProfileLimitKind::Unresolved;
    std::optional<std::array<double, 2>> bracket;
    std::optional<double> interpolated;
};

struct ProfileInterval final {
    double threshold;
    ProfileLimit lower, upper;
};

struct ProfileResult final {
    ProfileKind kind = ProfileKind::Objective;
    bool chi_square_calibrated = false, time_limit_reached = false;
    double base_q = 0.0;
    std::vector<ProfilePoint> points;  // supplied grid order
    std::vector<ProfileInterval> intervals;  // supplied threshold order
    std::optional<double> largest_delta;
    std::optional<std::size_t> lower_minimum_point;  // index into points
};

EPC_API ProfileResult profile_likelihood(const FitRequest& request, const FitResult& base, std::size_t coordinate,
    const std::vector<double>& grid, const std::vector<double>& thresholds, ProfileNoiseScale noise_scale,
    double seconds, const std::vector<int>& point_iterations = {});

}  // namespace epcsaft::regression
