#include "regression_checks_shared.hpp"
#include "regression/design.hpp"
#include "caloric_specification_inputs.hpp"

#include <Eigen/Cholesky>

namespace regression_checks {
namespace {

FitRequest design_law(const std::vector<double>& temperatures, const std::vector<double>& values) {
    auto request = intercept_request(temperatures, values, {});
    request.uncertainty.reset();
    request.controls.workers = 1;
    for (auto& row : request.observations) {
        auto& law = *row.problem.reactions.front().correlation;
        law.d = 0.0;
        law.temperature_min = 140;
        law.temperature_max = 610;
    }
    Coordinate slope;
    slope.reaction = ReactionCoordinate{"reaction_a", ReactionCoefficient::C};
    slope.scale = 1 / std::log(2.0);
    request.coordinates.coordinates.push_back(slope);
    return request;
}

void check_target() {
    auto request = design_law({150, 600}, {0.5, 0.25});
    request.priors = {{{0}, {0.0}, {2.0}}};
    const std::vector<double> point{0.25, 0.125};
    LogTargetEvaluator evaluator(request);
    const auto result = evaluator.evaluate(point);
    CHECK(result.outcome == DesignStatus::Available && result.target_kind == "posterior");
    CHECK(result.column_roles == std::vector<TargetColumnRole>(2, TargetColumnRole::Coordinate));
    CHECK(result.data_term && result.prior_term && result.log_target);
    CHECK(*result.log_target == *result.data_term + *result.prior_term);
    CHECK(agree("design/log-target", "target", "1", *result.log_target, -0.09375, 1e-14, 0.0, "two affine observations and Gaussian prior"));
    CHECK(agree("design/log-gradient-a", "gradient a", "1", result.gradient[0], 0.125, 1e-14, 0.0, "analytic gradient"));
    CHECK(agree("design/log-gradient-c", "gradient c", "1", result.gradient[1], -0.5, 1e-14, 0.0, "analytic gradient"));
    CHECK(result.base_gradient[1] == result.gradient[1] / request.coordinates.coordinates[1].scale);
    request.controls.workers = 2;
    const auto parallel = LogTargetEvaluator(request).evaluate(point);
    CHECK(parallel.log_target == result.log_target && parallel.gradient == result.gradient);
    const auto outside = evaluator.evaluate({2.0, 0.0});
    CHECK(outside.outcome == DesignStatus::OutsideBounds && !outside.log_target && outside.gradient.empty());
    const auto fit_result = fit(request);
    CHECK(fit_result.usable && evaluator.evaluate(fit_result.optimizer).log_target == -fit_result.final_cost);
}

void check_design() {
    auto request = design_law({150, 600}, {0, 0});
    const auto candidates = design_law({150, 300, 600}, {0, 0, 0}).observations;
    const std::vector<DesignCandidate> proposed{{candidates[0], 1.0, {}}, {candidates[1], 1.0, {}}, {candidates[2], 1.0, {}}};
    const auto result = score_design(request, {0.0, 0.0}, proposed, {}, 4);
    CHECK(result.outcome == DesignStatus::Available && result.rank == 2 && result.g && result.lambda_min);
    CHECK(agree("design/endpoints-g", "N G", "1", 2.0 * *result.g, 2.0, 1e-14, 0.0, "equal endpoint design"));
    CHECK(agree("design/endpoints-e", "lambda_min", "1", *result.lambda_min, 2.0, 1e-14, 0.0, "equal endpoint design"));
    CHECK(result.greedy.size() == 4);
    for (std::size_t i = 0; i < result.greedy.size(); ++i) CHECK(result.greedy[i].candidate == (i % 2) * 2);
    const Eigen::Matrix2d base = 2.0 * Eigen::Matrix2d::Identity();
    for (const auto& score : result.candidates) {
        CHECK(score.delta_d);
        const Eigen::Map<const Eigen::Vector2d> a(score.row.data());
        const Eigen::LLT<Eigen::Matrix2d> direct(base + a * a.transpose());
        const double gain = 2 * direct.matrixLLT().diagonal().array().log().sum() - std::log(4.0);
        CHECK(agree("design/determinant-lemma", "D gain", "1", *score.delta_d, gain, 1e-14, 0.0, "direct Cholesky of augmented information"));
    }
    const double ratio = std::sqrt(2.0);
    request = design_law({300 / ratio, 300 * ratio}, {0, 0});
    const auto interior = score_design(request, {0.0, 0.0}, proposed);
    CHECK(interior.g && agree("design/interior-g", "N G", "1", 2.0 * *interior.g, 5.0, 1e-13, 0.0, "base regressors +/- 0.5"));

    request.observations.clear();
    const auto empty = score_design(request, {0.0, 0.0}, {proposed[1]}, {}, 3);
    CHECK(empty.outcome == DesignStatus::SingularBaseInformation && empty.rank == 0);
    CHECK(empty.lambda_min == 0.0 && empty.candidates.front().lambda_min == 0.0);
    CHECK((empty.candidates.front().row == std::vector<double>{1.0, 0.0}));
    CHECK(!empty.candidates.front().delta_d && !empty.g && empty.greedy.empty());
}

void check_eos() {
    FitRequest request;
    request.parameters = caloric_specification_checks::propane_parameters();
    request.controls = budgeted_controls();
    request.controls.workers = 1;
    request.coordinates.coordinates = {
        {{{ParameterFamily::SigmaConstant, {0}}}, 3.6184, 0.1, 3.4184, 3.8184, std::nullopt}};
    for (const auto& [temperature, guess] : {std::pair{260.0, 3e5}, {290.0, 8e5}}) {
        auto row = solved(ObservationKind::EquilibriumPressure, pure_saturation(temperature, guess));
        row.form = ResidualForm::Difference;
        row.scale = 1e4;
        request.observations.push_back(row);
    }
    request.observations = observations_at(request, {0.0}, {1000.0, -1500.0});
    LogTargetEvaluator evaluator(request);
    const auto result = evaluator.evaluate({0.0});
    CHECK(result.log_target && agree("design/eos-cost", "target", "1", *result.log_target, -0.01625, 1e-12, 0.0, "manufactured pressure differences"));
    constexpr double h = 1e-5;
    const auto lower = evaluator.evaluate({-h});
    const auto upper = evaluator.evaluate({h});
    CHECK(lower.log_target && upper.log_target);
    CHECK(agree("design/eos-gradient", "gradient", "1", result.gradient.front(),
        (*upper.log_target - *lower.log_target) / (2 * h), 1e-7, 1e-7, "central EOS finite difference"));
    auto& coordinate = request.coordinates.coordinates.front();
    coordinate.lower = coordinate.upper = coordinate.origin;
    const auto fit_result = fit(request);
    CHECK(fit_result.usable && result.log_target == -fit_result.final_cost);
}

}  // namespace
}  // namespace regression_checks

int main(int argc, char** argv) {
    using namespace regression_checks;
    return recording_support::run(argc, argv, {
        {{"native.regression.design-target", "target"}, check_target},
        {{"native.regression.design-information", "information"}, check_design},
        {{"native.regression.design-eos", "eos"}, check_eos},
    });
}
