#pragma once

#include "regression/fit.hpp"

namespace epcsaft::regression {

using Multiplicities = std::vector<std::vector<std::size_t>>;
enum class RefitClass { NoCandidate, RankDeficient, Unusable, NegativeCurvature, Limit, Estimate };
inline const char* refit_class(RefitClass kind) noexcept {
    return std::array{"no_candidate", "rank_deficient", "unusable", "negative_curvature", "limit", "estimate"}[std::size_t(kind)];
}

struct RefitStart final {
    std::string status, termination, message;
    bool usable = false;
    double cost = 0.0, seconds = 0.0, projected_gradient_norm = 0.0;
    std::size_t rank = 0, iterations = 0, residual_evaluations = 0, jacobian_evaluations = 0;
    std::vector<double> optimizer, physical;
    std::vector<std::size_t> active_lower, active_upper;
    std::optional<TrialFailure> first_failure;
    std::vector<std::pair<std::size_t, double>> stability_weighted_residuals;
    FitCovarianceStatus covariance_outcome = FitCovarianceStatus::NotEvaluated;
    std::optional<double> information_margin;
    bool negative_curvature = false;  // resolved in the exact objective Hessian
};
struct BootstrapRecord final {
    std::size_t index = 0;
    unsigned long process_id = 0;
    RefitClass outcome = RefitClass::NoCandidate;
    std::string message;
    std::vector<std::size_t> multiplicities;
    std::vector<RefitStart> starts;
    std::optional<std::size_t> selected_start;
    std::vector<PredictionUncertainty> predictions;
};
struct RefitRange final {
    double level, missing_cutoff;
    std::optional<std::pair<double, double>> refit, outer;
};
struct RefitStatistics final {
    std::size_t missing;
    std::optional<double> mean, standard_deviation, bias;
    std::vector<RefitRange> ranges;
};
struct BootstrapResult final {
    std::string start_rule;
    std::size_t missing = 0;
    std::vector<std::size_t> group_labels;
    std::size_t group_count() const noexcept { return group_labels.size(); }
    std::vector<BootstrapRecord> records;
    std::vector<std::size_t> selected_counts;
    std::vector<double> lower_mass, upper_mass;
    std::vector<RefitStatistics> physical, predictions;
    std::vector<double> physical_covariance, prediction_covariance;
    std::size_t complete_predictions = 0;
    std::vector<PredictionUncertainty> base_predictions;
};

EPC_API Multiplicities bootstrap_multiplicities(std::size_t groups, std::size_t draws, std::uint64_t seed);
EPC_API RefitStatistics refit_statistics(std::vector<double> estimates, std::size_t total, std::optional<double> reference,
    const std::vector<double>& levels);
EPC_API BootstrapResult bootstrap_fit(FitRequest request, const FitResult& base, const Multiplicities& draws,
    const std::vector<double>& levels, const std::optional<std::vector<std::vector<double>>>& starts = {},
    const std::vector<Observation>& prediction_rows = {});
EPC_API BootstrapResult summarize_bootstrap(BootstrapResult result, const FitResult& base, const std::vector<double>& levels);
EPC_API void classify_refit(BootstrapRecord& record, std::size_t dimension);

}  // namespace epcsaft::regression
