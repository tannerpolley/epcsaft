#include "regression_checks_shared.hpp"
#include "regression_clock.hpp"
#include "caloric_specification_inputs.hpp"
#include "regression/profile.hpp"
#include "regression/global_search.hpp"
#include "water_isobutanol.hpp"

namespace regression_checks {
namespace {

using N = ProfileNoiseScale;
using L = ProfileLimitKind;
constexpr double budget = 30.0;
constexpr double chi95 = 3.841459;

FitResult settled(const FitRequest& request) {
    auto result = fit(request);
    if (!result.usable || result.status != "converged") std::cerr << result.status << ": " << result.message << '\n';
    CHECK(result.usable && result.status == "converged");
    return result;
}

FitRequest law_request(const std::vector<double>& temperature, const std::vector<double>& observed) {
    auto request = intercept_request(temperature, observed, {});
    request.uncertainty.reset();
    request.controls.workers = 1;
    request.controls.solver_options.values[policy::parameter] = 1e-15;
    request.coordinates.coordinates.front().lower = -20.0;
    request.coordinates.coordinates.front().upper = 20.0;
    for (auto& row : request.observations) row.problem.reactions[0].correlation->d = 0.0;
    return request;
}

void check_linear() {
    constexpr double a = 0.25, b = -30.0, sigma = 0.2;
    const std::vector<double> temperature{250, 250, 300, 300, 375, 375};
    std::vector<double> observed;
    double sx = 0.0, sxx = 0.0;
    for (std::size_t i = 0; i < temperature.size(); ++i) {
        const double x = 1 / temperature[i];
        sx += x;
        sxx += x * x;
        observed.push_back(a + b * x + (i % 2 ? 0.01 : -0.01));
    }
    const double det = temperature.size() * sxx - sx * sx;
    const double caa = sigma * sigma * sxx / det, cab = -sigma * sigma * sx / det;
    auto request = law_request(temperature, observed);
    for (auto& row : request.observations) {
        row.scale = sigma;
        row.problem.reactions[0].correlation->a = a;
        row.problem.reactions[0].correlation->b = b;
    }
    Coordinate slope;
    slope.reaction = ReactionCoordinate{"reaction_a", ReactionCoefficient::B};
    slope.scale = 300.0;
    request.coordinates.coordinates.push_back(slope);
    const auto base = settled(request);
    const auto sd = std::sqrt(caa);
    const std::vector<double> grid{a + 3 * sd, a - sd, a, a - 3 * sd, a + sd};
    const auto profile = profile_likelihood(request, base, 0, grid, {chi95}, N::Known, budget);
    CHECK(profile.kind == ProfileKind::Likelihood && profile.chi_square_calibrated);
    CHECK(!profile.lower_minimum_point && !profile.time_limit_reached);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        const auto& point = profile.points[i];
        CHECK(point.usable && point.status == "converged" && point.q_k == grid[i] && point.cost && point.delta);
        const double difference = grid[i] - a;
        const double expected = difference * difference / caa, nuisance = b + cab / caa * difference;
        CHECK(agree("profile/linear-delta/" + std::to_string(i), "delta", "1", *point.delta, expected,
            1e-10 * std::max(1.0, *point.cost), 0.0, "#475 known absolute sigma"));
        // The nuisance error is resolved only to the square root of the cost rounding scale.
        const double resolution = sigma * std::sqrt(32 * EPS * *point.cost / sxx);
        CHECK(agree("profile/linear-nuisance/" + std::to_string(i), "b", "K", point.physical.at(1), nuisance,
            resolution, 0.0, fields({field("cost", *point.cost), field("cost_gap",
                0.5 * sxx * std::pow((point.physical.at(1) - nuisance) / sigma, 2))})));
    }
    const auto& limits = profile.intervals.front();
    for (const auto* limit : {&limits.lower, &limits.upper}) {
        CHECK(limit->kind == L::Crossed && limit->bracket && limit->interpolated);
        const auto [near, far] = *limit->bracket;
        const double actual = 1.959964 * sd;
        CHECK(std::abs(near - a) < actual && actual < std::abs(far - a));
        CHECK(agree("profile/interpolated", "q", "1", *limit->interpolated,
            near + (far - near) * (chi95 - 1) / 8, 1e-12, 1e-10, "linear interpolation between delta=1 and delta=9"));
    }
    const auto estimated = profile_likelihood(request, base, 0, grid, {chi95}, N::Estimated, budget);
    CHECK(estimated.kind == ProfileKind::Objective && !estimated.chi_square_calibrated);
    CHECK(base.covariance.variance_factor && estimated.points.front().delta_scaled);
    CHECK(agree("profile/scaled", "delta_scaled", "1", *estimated.points.front().delta_scaled,
        9.0 / *base.covariance.variance_factor, 1e-12, 1e-10, "divide by the fitted variance factor"));

    const auto gaps = profile_likelihood(request, base, 0, grid, {chi95, 10000}, N::Known, budget, {100, 1, 100, 100, 100});
    CHECK(gaps.points[1].iterations == 1 && gaps.points[1].status == "limit_reached");
    CHECK(gaps.points[1].cost && !gaps.points[1].delta && gaps.points[3].delta);
    CHECK(gaps.intervals.front().lower.kind == L::Unresolved && !gaps.intervals.front().lower.bracket);
    CHECK(gaps.intervals.front().upper.kind == L::Crossed);
    const auto stopped = profile_likelihood(request, base, 0, grid, {chi95}, N::Known, 1e-30);
    CHECK(stopped.time_limit_reached && stopped.points.size() == grid.size());
    for (const auto& point : stopped.points)
        CHECK(point.termination == "time_limit" && !point.usable && !point.delta && point.iterations == 0);
    CHECK(stopped.intervals.front().lower.kind == L::Unresolved && stopped.intervals.front().upper.kind == L::Unresolved);

    const auto at_bound = profile_likelihood(request, base, 0, {-20.0, 20.0}, {10000}, N::Known, budget);
    CHECK(at_bound.intervals.front().lower.kind == L::OpenAtBound && at_bound.intervals.front().upper.kind == L::OpenAtBound);
}

void check_flat_and_labels() {
    auto request = law_request({300, 320}, {-0.2, 0.2});
    Coordinate shift;
    shift.reaction = ReactionCoordinate{"", ReactionCoefficient::LogShift, 0.0, {{"reaction_a", 1.0}, {"reaction_b", 1.0}}};
    request.coordinates.coordinates.push_back(shift);
    const auto flat = settled(request);
    CHECK(flat.covariance.data_rank == 1 && flat.covariance.active_bounds.empty());
    const auto scan = profile_likelihood(request, flat, 1, {-0.5, 0.0, 0.5}, {chi95}, N::Known, budget);
    CHECK(scan.kind == ProfileKind::Likelihood && !scan.chi_square_calibrated);
    CHECK(scan.intervals.front().lower.kind == L::OpenAtGridEnd && scan.intervals.front().upper.kind == L::OpenAtGridEnd);
    for (const auto& point : scan.points) {
        CHECK(point.delta && point.physical.at(1) == point.q_k);
        CHECK(agree("profile/flat", "delta", "1", *point.delta, 0.0, 1e-10, 0.0, "coefficient and shift enter only as a sum"));
    }
    request.coordinates.coordinates.pop_back();
    request.coordinates.coordinates.front().lower = 0.0;
    const auto bound = settled(request);
    const auto bounded = profile_likelihood(request, bound, 0, {0.0, 0.5}, {chi95}, N::Known, budget);
    CHECK(bounded.kind == ProfileKind::Likelihood && !bounded.chi_square_calibrated);
    CHECK(bound.covariance.active_bounds == std::vector<std::size_t>{0} && bound.covariance.data_rank == 1);
    request.coordinates.coordinates.front().lower = -20.0;
    for (const auto& [loss, scale, kind] : std::vector<std::tuple<LossKind, double, ProfileKind>>{
        {LossKind::Huber, 1, ProfileKind::NonGaussianLikelihood},
        {LossKind::SoftLOne, 1, ProfileKind::NonGaussianLikelihood},
        {LossKind::Cauchy, 1.25, ProfileKind::NonGaussianLikelihood},
        {LossKind::Cauchy, 1, ProfileKind::RobustScore},
        {LossKind::Cauchy, 0.9, ProfileKind::RobustScore},
        {LossKind::Arctan, 1, ProfileKind::RobustScore}}) {
        request.controls.loss = {loss, scale};
        const auto result = profile_likelihood(request, settled(request), 0, {-0.5, 0.5}, {chi95}, N::Known, budget);
        CHECK(result.kind == kind && !result.chi_square_calibrated);
        CHECK(result.points.front().delta && result.points.back().delta);
    }
    request.priors = {{{0}, {0.0}, {1.0}}};
    for (const auto& loss : {FitLoss{}, FitLoss{LossKind::Huber, 1}, FitLoss{LossKind::Cauchy, 1}}) {
        request.controls.loss = loss;
        const auto penalized = profile_likelihood(request, settled(request), 0, {-0.5, 0.5}, {chi95}, N::Known, budget);
        CHECK(penalized.kind == ProfileKind::Penalized && !penalized.chi_square_calibrated);
    }

    auto multimodal = law_request({300, 320}, {-std::sqrt(3.0), std::sqrt(3.0)});
    multimodal.controls.loss = {LossKind::Cauchy, 1};
    const auto stationary = settled(multimodal);
    const auto lower = profile_likelihood(multimodal, stationary, 0, {std::sqrt(2.0)}, {chi95}, N::Known, budget);
    CHECK(lower.lower_minimum_point == 0 && lower.points.front().delta && *lower.points.front().delta < 0.0);
}

void check_stability_profile() {
    FitRequest request;
    request.parameters = water_isobutanol();
    request.controls = budgeted_controls();
    request.controls.workers = 1;
    const auto k = request.parameters.k_ij[1];
    request.coordinates.coordinates = {{{{ParameterFamily::Kij, {1, 2}}}, k, 1.0, k - 0.01, k + 0.01, std::nullopt}};
    Observation stability;
    stability.kind = ObservationKind::Stability;
    stability.scale = 0.1;
    auto& problem = stability.problem;
    problem.temperature = FreeValue::fixed(293.15);
    problem.pressure = FreeValue::fixed(1e5);
    problem.feed.values = {.6, .4};
    auto liquid = equilibrium_support::phase("L", PhaseKind::Liquid, AmountSpec::free());
    liquid.support = {0, 1};
    liquid.support_declared = true;
    liquid.composition_guess = {.6, .4};
    problem.phases = {liquid};
    auto density = stability;
    density.kind = ObservationKind::PhaseDensity;
    density.scale = 1000.0;
    request.observations = {density, stability};
    request.weights = {1.0, 1e-4};
    static thread_local std::size_t objective_roots;
    const auto at = [&] {
        core::CalculationWork initial;
        auto value = evaluated_columns(request, {0.0});
        objective_roots = initial.counts().root_calls;
        return value;
    }();
    // Choose the density target so its cost slope cancels the active stability slope at the start.
    request.observations[0].observed = at.predictions[0]
        + density.scale * request.weights[1] * at.weighted[1]
        * at.residual_optimizer_gradient[1] / at.residual_optimizer_gradient[0];
    const auto base = settled(request);
    if (!(base.stability_cost > 0.0 && base.covariance.data_rank == 1 && base.covariance.active_bounds.empty())) {
        std::cerr << "stability cost " << base.stability_cost << ", rank " << base.covariance.data_rank
                  << ", active bounds " << base.covariance.active_bounds.size() << ", point " << base.optimizer.at(0)
                  << ", density derivative " << at.optimizer_gradient[0] << ", stability derivative " << at.optimizer_gradient[1]
                  << ", initial penalty residual " << at.weighted[1] << '\n';
    }
    CHECK(base.stability_cost > 0.0 && base.covariance.data_rank == 1 && base.covariance.active_bounds.empty());
    const auto scan = profile_likelihood(request, base, 0, {k}, {chi95}, N::Known, budget);
    CHECK(scan.kind == ProfileKind::Objective && !scan.chi_square_calibrated);
    const auto& point = scan.points.front();
    CHECK(point.usable && point.status == "converged" && point.stability_penalty_active && point.cost && !point.delta);
    CHECK(scan.intervals.front().lower.kind == L::Unresolved && scan.intervals.front().upper.kind == L::Unresolved);
    // A held point needs just its objective and columns before the fresh Full search.
    request.coordinates.coordinates.front().lower = request.coordinates.coordinates.front().upper = k;
    CHECK(objective_roots > 0);
    {
        core::CalculationWork work;
        const auto previous = set_fit_interrupt_poll([] {
            const auto* active = core::CalculationWork::current();
            return active && active->counts().root_calls >= objective_roots;
        });
        bool interrupted = false;
        try {
            (void)global_fit(request, {GlobalSampler::Sobol, 0, 42, {}, 0, 0.0, 0, 1, budget});
        } catch (const FitInterrupted&) {
            interrupted = true;
        }
        set_fit_interrupt_poll(previous);
        recording_support::observe("profile/stability-interrupt", "density searches", "1",
            work.counts().root_calls, objective_roots, "regression", fields({field("interrupted", interrupted)}));
        CHECK(interrupted && work.counts().root_calls == objective_roots);
    }
#if defined(__linux__) && defined(__GLIBCXX__)
    core::CalculationWork work;
    test_clock = [&] {
        return Clock::time_point{} + std::chrono::seconds(work.counts().root_calls >= objective_roots ? 1 : 0);
    };
    const auto partial = global_fit(request, {GlobalSampler::Sobol, 0, 42, {}, 0, 0.0, 0, 1, 1});
    test_clock = nullptr;
    CHECK(partial.budget_stop == GlobalBudgetStop::Time && partial.polished.size() == 1);
    const auto& stopped = partial.polished.front().fit;
    recording_support::observe("profile/stability-deadline", "density searches", "1",
        work.counts().root_calls, objective_roots, "regression",
        fields({field("acceptance", stopped.acceptance), field("cost", stopped.final_cost),
            field("energy_evaluations", work.counts().energy_evaluations)}));
    CHECK(work.counts().root_calls == objective_roots);
    CHECK(!stopped.usable && stopped.acceptance == "unavailable" && stopped.final_cost == *point.cost);
    CHECK(!partial.best && !partial.declared_start_guarantee_established);
    CHECK(stopped.optimizer == point.optimizer && stopped.stability_cost == point.stability_cost);
    CHECK(stopped.stability_predictions.at(1) && stopped.stability_predictions[1]->value == at.predictions[1]);
#endif
    recording_support::observe("profile/stability-cost", "cost", "1", point.stability_cost, {}, "regression");
}

void check_propane() {
    FitRequest request;
    request.parameters = caloric_specification_checks::propane_parameters();
    request.controls = budgeted_controls();
    request.controls.workers = 1;
    request.coordinates.coordinates = {
        {{{ParameterFamily::SigmaConstant, {0}}}, 3.6184, 0.1, 3.4184, 3.8184, std::nullopt},
        {{{ParameterFamily::DispersionEnergyOverK, {0}}}, 208.11, 10.0, 188.11, 228.11, std::nullopt}};
    for (const auto& [temperature, guess] : {std::pair{260.0, 3e5}, {290.0, 8e5}, {320.0, 1.6e6}}) {
        auto row = solved(ObservationKind::EquilibriumPressure, pure_saturation(temperature, guess));
        row.scale = 1e4;
        request.observations.push_back(row);
    }
    request.observations = observations_at(request, {0.0, 0.0}, {0.0, 0.0, 0.0});
    const auto base = settled(request);
    CHECK(base.covariance.data_rank == 2 && base.covariance.active_bounds.empty());
    constexpr double truth = 3.6184, h = 0.001;
    const auto scan = profile_likelihood(request, base, 0, {truth - h, truth, truth + h}, {chi95}, N::Known, budget);
    CHECK(scan.chi_square_calibrated);
    for (const auto& point : scan.points) CHECK(point.delta && *point.delta >= 0.0);
    CHECK(*scan.points[1].delta == 0.0 && *scan.points[0].delta > 0.0 && *scan.points[2].delta > 0.0);
    const double curvature = (*scan.points[0].delta + *scan.points[2].delta) / (h * h);
    recording_support::observe("profile/propane-curvature", "d2(delta)/d(sigma)^2", "angstrom^-2",
        curvature, 2.0 / base.covariance.physical.at(0), "regression",
        fields({field("delta_minus", *scan.points[0].delta), field("delta_center", *scan.points[1].delta),
                field("delta_plus", *scan.points[2].delta)}));
}

}  // namespace
}  // namespace regression_checks

int main(int argc, char** argv) {
    using namespace regression_checks;
    return recording_support::run(argc, argv, {
        {{"native.regression.profile-linear", "linear"}, check_linear},
        {{"native.regression.profile-labels", "labels"}, check_flat_and_labels},
        {{"native.regression.profile-stability", "stability"}, check_stability_profile},
        {{"native.regression.profile-propane", "propane"}, check_propane},
    });
}
