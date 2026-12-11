#pragma once

#include "regression/fit.hpp"

namespace epcsaft::regression {

enum class DesignStatus {
    Available, OutsideBounds, EvaluationFailed, CandidateNotIndependent, SingularBaseInformation
};
EPC_API const char* design_status_name(DesignStatus status, const std::optional<TrialFailure>& failure) noexcept;

enum class TargetColumnRole { Coordinate, MeasuredInput };
struct LogTargetResult final {
    DesignStatus outcome = DesignStatus::Available;
    std::optional<TrialFailure> failure;
    std::string target_kind;
    std::optional<double> data_term, prior_term, log_target;
    std::vector<TargetColumnRole> column_roles;
    std::vector<double> gradient, base_gradient;
};

class LogTargetEvaluator final {
public:
    EPC_API explicit LogTargetEvaluator(FitRequest request);
    EPC_API ~LogTargetEvaluator();
    EPC_API LogTargetResult evaluate(const std::vector<double>& point);

private:
    FitPointEvaluator evaluator_;
    std::string target_kind_;
    std::vector<double> scales_;
    std::vector<TargetColumnRole> roles_;
};

struct DesignCandidate final {
    Observation observation;
    double weight = 1.0;
    std::optional<std::size_t> measurement_row;  // row of the request's uncertainty declaration, if shared
};

struct DesignScore final {
    DesignStatus outcome = DesignStatus::Available;
    std::optional<TrialFailure> failure;
    std::vector<double> row;
    std::optional<double> delta_d, lambda_min, g;
};

struct DesignStep final {
    std::size_t candidate = 0;
    double log_determinant = 0.0, lambda_min = 0.0;
    std::optional<double> g;
};

struct DesignResult final {
    DesignStatus outcome = DesignStatus::Available;
    std::optional<TrialFailure> failure;
    std::size_t rank = 0;
    std::optional<double> log_determinant, lambda_min, g;
    std::vector<DesignScore> candidates, predictions;
    std::vector<DesignStep> greedy;
};

EPC_API DesignResult score_design(FitRequest request, const std::vector<double>& point,
    const std::vector<DesignCandidate>& candidates, const std::optional<std::vector<DesignCandidate>>& prediction_set = {},
    std::size_t greedy_count = 0);

}  // namespace epcsaft::regression
