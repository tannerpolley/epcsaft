#include "regression/design.hpp"

#include <Eigen/QR>
#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <stdexcept>

extern template class Eigen::JacobiSVD<Eigen::MatrixXd>;

namespace epcsaft::regression {
namespace {

using Status = DesignStatus;
using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

DesignStatus point_status(const FitPoint& point) {
    if (point.outside_bounds) return Status::OutsideBounds;
    return point.failure ? Status::EvaluationFailed : Status::Available;
}

Eigen::MatrixXd parameter_rows(const FitPointEvaluator& evaluator, Eigen::Index parameters) {
    const auto [width, rows] = evaluator.information_rows();
    const Eigen::Map<const RowMatrix> joint(rows.data(), rows.size() / width, width);
    const auto inputs = joint.cols() - parameters;
    if (!inputs) return joint;
    // The input penalties supply a full-rank latent block before joint whitening.
    // Its orthogonal complement gives a square root of the profiled information.
    const Eigen::HouseholderQR<Eigen::MatrixXd> qr(joint.rightCols(inputs));
    const Eigen::MatrixXd rotated = qr.householderQ().adjoint() * joint.leftCols(parameters);
    return rotated.bottomRows(joint.rows() - inputs);
}

struct Information {
    Eigen::JacobiSVD<Eigen::MatrixXd> svd;
    std::size_t rank = 0;
    double lambda_min = 0.0;

    explicit Information(const Eigen::MatrixXd& rows) {
        if (!rows.rows()) return;
        svd.compute(rows, Eigen::ComputeThinV);
        const auto& singular = svd.singularValues();
        rank = fit_jacobian_rank(singular.data(), singular.size());
        if (rank == static_cast<std::size_t>(rows.cols()))
            lambda_min = std::pow(singular[singular.size() - 1], 2);
    }

    Eigen::VectorXd inverse_root_action(const std::vector<double>& row) const {
        const Eigen::Map<const Eigen::VectorXd> a(row.data(), row.size());
        return (svd.matrixV().transpose() * a).cwiseQuotient(svd.singularValues());
    }

    double log_determinant() const { return 2.0 * svd.singularValues().array().log().sum(); }
};

Eigen::MatrixXd append_row(const Eigen::MatrixXd& rows, const std::vector<double>& row) {
    Eigen::MatrixXd augmented(rows.rows() + 1, rows.cols());
    augmented.topRows(rows.rows()) = rows;
    augmented.bottomRows(1) = Eigen::Map<const Eigen::RowVectorXd>(row.data(), row.size());
    return augmented;
}

DesignScore evaluate_row(const FitPointEvaluator& evaluator, const DesignCandidate& candidate,
    const std::vector<double>& point) {
    DesignScore result;
    if (candidate.measurement_row && !evaluator.independent_measurement(*candidate.measurement_row)) {
        result.outcome = Status::CandidateNotIndependent;
        return result;
    }
    auto row = evaluator.design_row(candidate.observation, candidate.weight, point);
    result.outcome = point_status(row);
    result.failure = std::move(row.failure);
    result.row = std::move(row.gradient);
    return result;
}

std::vector<Eigen::VectorXd> prediction_actions(const Information& base, const std::vector<DesignScore>& predictions) {
    std::vector<Eigen::VectorXd> actions;
    for (const auto& prediction : predictions)
        if (prediction.outcome == Status::Available) actions.push_back(base.inverse_root_action(prediction.row));
    return actions;
}

// EqID: regression_design_information
std::optional<double> maximum_variance(const std::vector<Eigen::VectorXd>& actions, const Eigen::VectorXd* update = nullptr) {
    if (actions.empty()) return {};
    double result = 0.0;
    const auto norm = update ? update->stableNorm() : 0.0;
    for (const auto& action : actions) {
        double variance = action.squaredNorm();
        if (norm > 0.0) {
            // Use the orthogonal and parallel contributions instead of subtracting two large variances.
            const Eigen::VectorXd direction = *update / norm;
            const auto parallel = direction.dot(action);
            variance = (action - parallel * direction).squaredNorm() + std::pow(parallel / std::hypot(1.0, norm), 2);
        }
        result = std::max(result, variance);
    }
    return result;
}

}  // namespace

const char* design_status_name(DesignStatus status, const std::optional<TrialFailure>& failure) noexcept {
    if (failure) return observation_status_name(failure->status);
    return std::array{"available", "outside_bounds", "evaluation_failed", "candidate_not_independent",
        "singular_base_information"}[static_cast<std::size_t>(status)];
}

LogTargetEvaluator::LogTargetEvaluator(FitRequest request)
    : evaluator_(request), target_kind_(evaluator_.target_kind()), scales_(evaluator_.scales()),
      roles_(scales_.size(), TargetColumnRole::MeasuredInput) {
    std::fill_n(roles_.begin(), request.coordinates.coordinates.size(), TargetColumnRole::Coordinate);
}

LogTargetEvaluator::~LogTargetEvaluator() = default;

// EqID: regression_log_target
LogTargetResult LogTargetEvaluator::evaluate(const std::vector<double>& point) {
    auto evaluated = evaluator_.evaluate(point, true);
    LogTargetResult result;
    result.outcome = point_status(evaluated);
    result.failure = std::move(evaluated.failure);
    result.target_kind = target_kind_;
    result.column_roles = roles_;
    if (result.outcome != Status::Available) return result;
    result.data_term = -evaluated.data_cost;
    result.prior_term = -evaluated.prior_cost;
    result.log_target = -evaluated.cost;
    result.gradient = std::move(evaluated.gradient);
    result.base_gradient.resize(scales_.size());
    for (std::size_t i = 0; i < scales_.size(); ++i) {
        result.gradient[i] = -result.gradient[i];
        result.base_gradient[i] = result.gradient[i] / scales_[i];
        if (!std::isfinite(result.base_gradient[i])) {
            return {Status::EvaluationFailed, TrialFailure{0, 0, point, ObservationStatus::Nonfinite,
                "base-value gradient not finite", true, {}, {}}, target_kind_, {}, {}, {}, roles_, {}, {}};
        }
    }
    return result;
}

DesignResult score_design(FitRequest request, const std::vector<double>& point,
    const std::vector<DesignCandidate>& candidates, const std::optional<std::vector<DesignCandidate>>& prediction_set,
    std::size_t greedy_count) {
    const auto parameters = request.coordinates.coordinates.size();
    std::vector<Observation> sources;
    if (request.observations.empty()) {
        for (const auto& candidate : candidates) sources.push_back(candidate.observation);
        if (prediction_set) for (const auto& prediction : *prediction_set) sources.push_back(prediction.observation);
    }
    request.controls.loss = {};
    if (!request.multiplicities.empty()) {
        if (request.weights.empty()) request.weights.resize(request.observations.size(), 1.0);
        if (request.multiplicities.size() != request.observations.size() || request.weights.size() != request.observations.size())
            throw std::invalid_argument("design multiplicity or weight width");
        for (std::size_t i = 0; i < request.weights.size(); ++i) request.weights[i] *= request.multiplicities[i];
        request.multiplicities.clear();
    }
    FitPointEvaluator evaluator(std::move(request), true, sources.empty() ? nullptr : &sources);
    auto evaluated = evaluator.evaluate(point, false);
    DesignResult result;
    result.outcome = point_status(evaluated);
    result.failure = std::move(evaluated.failure);
    if (result.outcome != Status::Available) return result;
    Eigen::MatrixXd rows = parameter_rows(evaluator, static_cast<Eigen::Index>(parameters));
    Information base(rows);
    result.rank = base.rank;
    result.lambda_min = base.lambda_min;
    if (base.rank < parameters) result.outcome = Status::SingularBaseInformation;
    for (const auto& candidate : candidates) {
        auto& score = result.candidates.emplace_back(evaluate_row(evaluator, candidate, point));
        if (score.outcome != Status::Available) continue;
        score.lambda_min = Information(append_row(rows, score.row)).lambda_min;
        score.outcome = result.outcome;
    }
    if (prediction_set)
        for (const auto& prediction : *prediction_set) result.predictions.push_back(evaluate_row(evaluator, prediction, point));
    if (result.outcome != Status::Available) return result;

    const auto& predictions = prediction_set ? result.predictions : result.candidates;
    const bool prediction_set_available = !prediction_set || std::all_of(predictions.begin(), predictions.end(),
        [](const auto& prediction) { return prediction.outcome == Status::Available; });
    const auto actions = prediction_set_available ? prediction_actions(base, predictions) : std::vector<Eigen::VectorXd>{};
    result.log_determinant = base.log_determinant();
    result.g = maximum_variance(actions);
    for (auto& score : result.candidates) if (score.outcome == Status::Available) {
        const auto action = base.inverse_root_action(score.row);
        score.delta_d = std::log1p(action.squaredNorm());
        score.g = maximum_variance(actions, &action);
    }

    for (std::size_t step = 0; step < greedy_count; ++step) {
        std::optional<std::size_t> best;
        double gain = 0.0;
        for (std::size_t i = 0; i < result.candidates.size(); ++i) {
            const auto& score = result.candidates[i];
            if (score.outcome != Status::Available) continue;
            const double candidate_gain = std::log1p(base.inverse_root_action(score.row).squaredNorm());
            if (!best || candidate_gain > gain) {
                best = i;
                gain = candidate_gain;
            }
        }
        if (!best) break;
        rows = append_row(rows, result.candidates[*best].row);
        base = Information(rows);
        result.greedy.push_back({*best, base.log_determinant(), base.lambda_min,
            prediction_set_available ? maximum_variance(prediction_actions(base, predictions)) : std::nullopt});
    }
    return result;
}

}  // namespace epcsaft::regression
