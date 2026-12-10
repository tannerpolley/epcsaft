#include "regression_checks_shared.hpp"
#include "regression/bootstrap.hpp"
#include "water_isobutanol.hpp"

namespace regression_checks {
namespace {

using C = FitCovarianceStatus;
constexpr double SAME = 1e-10;

FitRequest laws(const std::vector<double>& observed, const std::vector<double>& x = {}) {
    std::vector<double> temperatures(observed.size(), 300.0);
    for (std::size_t i = 0; i < x.size(); ++i) temperatures[i] /= 1.0 - x[i] / 16.0;
    auto request = intercept_request(temperatures, observed, {});
    request.uncertainty.reset();
    request.controls.workers = 1;
    request.controls.solver_options.values[policy::function] = 1e-16;
    request.controls.solver_options.values[policy::parameter] = 1e-15;
    request.coordinates.coordinates[0].lower = -20.0;
    request.coordinates.coordinates[0].upper = 20.0;
    for (auto& row : request.observations) row.problem.reactions[0].correlation->d = 0.0;
    if (!x.empty()) {
        Coordinate slope;
        slope.reaction = ReactionCoordinate{"reaction_a", ReactionCoefficient::EnthalpyShift, 300.0};
        slope.scale = 16.0 * GAS_CONSTANT_J_PER_MOL_K * 300.0;
        request.coordinates.coordinates.push_back(slope);
    }
    return request;
}

void close(const char* label, double actual, double expected) {
    CHECK(agree(label, "value", "1", actual, expected, 1e-12, SAME, "#475 R1 closed-form fixture"));
}

struct LossComparisons {
    std::size_t failures = 0;
    void close(const char* label, double actual, double expected) {
        try {
            regression_checks::close(label, actual, expected);
        } catch (const recording_support::Failure&) {
            ++failures;
        }
    }
    void finish() const { CHECK(failures == 0); }
};

FitResult settled(const FitRequest& request) {
    auto result = fit(request);
    if (!result.usable || result.status != "converged") std::cerr << result.status << ": " << result.message << '\n';
    CHECK(result.usable && result.status == "converged");
    return result;
}

double psi(LossKind kind, double z) {
    const double s = z * z;
    switch (kind) {
        case LossKind::Huber: return std::clamp(z, -1.0, 1.0);
        case LossKind::SoftLOne: return z / std::sqrt(1.0 + s);
        case LossKind::Cauchy: return z / (1.0 + s);
        case LossKind::Arctan: return z / (1.0 + s*s);
        default: return z;
    }
}

double rho(LossKind kind, double z) {
    const double s = z * z;
    switch (kind) {
        case LossKind::Huber: return s <= 1 ? s : 2 * std::abs(z) - 1;
        case LossKind::SoftLOne: return 2.0 * (std::sqrt(1.0 + s) - 1.0);
        case LossKind::Cauchy: return std::log1p(s);
        case LossKind::Arctan: return std::atan(s);
        default: return s;
    }
}

}  // namespace

void check_robust_location() {
    auto request = laws({0, 0, 0, 0, 10});
    LossComparisons recovery;
    for (const auto kind : {LossKind::Huber, LossKind::SoftLOne, LossKind::Cauchy, LossKind::Arctan}) {
        request.controls.loss = {kind, 1.0};
        const auto result = settled(request);
        CHECK(result.covariance.outcome == C::Available);
        CHECK(!result.covariance.variance_factor && result.weighted_residuals.size() == 5 && result.robust_weights.size() == 5);
        double expected_cost = 0;
        for (std::size_t i = 0; i < result.weighted_residuals.size(); ++i) {
            const double z = result.weighted_residuals[i];
            expected_cost += 0.5 * rho(kind, z);
            if (z != 0.0) close("row influence", result.robust_weights[i], psi(kind, z) / z);
        }
        close("complete robust cost", result.final_cost, expected_cost);
        close("robust data cost", result.data_cost, expected_cost);
        if (kind == LossKind::Huber) {
            recovery.close("Huber location", result.optimizer[0], 0.25);
            close("Huber inverse information", result.covariance.optimizer[0], 0.25);
            recovery.close("Huber sandwich", result.covariance.sandwich_optimizer[0], 0.078125);
            recovery.close("Huber sandwich-to-model SE ratio",
                result.covariance.sandwich_se_ratio.at(0).value_or(NAN), std::sqrt(0.078125 / 0.25));
            close("Huber outlier weight", result.robust_weights.back(), 1 / 9.75);
        }
        if (kind == LossKind::Cauchy || kind == LossKind::Arctan) {
            double lo = 0, hi = 0.25;
            for (int i = 0; i < 52; ++i) {
                const double mid = 0.5 * (lo + hi);
                if (4 * psi(kind, mid) + psi(kind, mid - 10) > 0) hi = mid;
                else lo = mid;
            }
            recovery.close(kind == LossKind::Cauchy ? "Cauchy location" : "Arctan location", result.optimizer[0], 0.5 * (lo + hi));
        }
    }

    request.weights = {1, 1, 1, 1, 4};
    request.controls.loss = {LossKind::Huber, 1.0};
    const auto weighted = settled(request);
    recovery.close("weight inside the loss", weighted.optimizer[0], 0.5);
    recovery.close("standardized outlier", weighted.weighted_residuals.back(), -19.0);
    close("weighted robust objective", weighted.final_cost, 19.0);

    request = laws({0.1, 0.2, 0.5, 0.3});
    // Start the unpenalized reference close enough to resolve its location before cost roundoff.
    const auto ordinary = fit_from_start(request, {0.274});
    CHECK(ordinary.usable && ordinary.status == "converged");
    close("ordinary location", ordinary.optimizer[0], 0.275);
    for (const auto kind : {LossKind::Huber, LossKind::SoftLOne, LossKind::Cauchy, LossKind::Arctan}) {
        request.controls.loss = {kind, 1e8};
        const auto broad = settled(request);
        close("large-scale location limit", broad.optimizer[0], ordinary.optimizer[0]);
        close("large-scale cost limit", broad.final_cost, ordinary.final_cost);
    }
    recovery.finish();
}

void check_robust_leverage() {
    const std::vector<double> x{-2, -1, 0, 0, 1, 2};
    LossComparisons recovery;
    for (const std::size_t outlier : {5, 2}) {
        std::vector<double> y(x.size(), 0.0);
        y[outlier] = 10.0;
        auto request = laws(y, x);
        // The squared residual floor can hide the last Ceres step from the zero start.
        const auto ls = fit_from_start(request, {1.666667, x[outlier] * 1.0000001});
        CHECK(ls.usable && ls.status == "converged");
        close("ordinary intercept", ls.optimizer[0], 5.0 / 3.0);
        close("ordinary slope", ls.optimizer[1], x[outlier]);
        request.controls.loss = {LossKind::Huber, 1.0};
        const auto result = settled(request);
        recovery.close("Huber intercept", result.optimizer[0], outlier == 5 ? 5.0 / 13.0 : 1.0 / 5.0);
        recovery.close("Huber slope", result.optimizer[1], outlier == 5 ? 6.0 / 13.0 : 0.0);
        recovery.close("Huber attenuation", result.optimizer[0] / ls.optimizer[0], outlier == 5 ? 3.0 / 13.0 : 3.0 / 25.0);
        for (const auto kind : {LossKind::SoftLOne, LossKind::Cauchy, LossKind::Arctan}) {
            request.controls.loss.kind = kind;
            const auto fit = settled(request);
            double intercept = 0.0, slope = 0.0;
            for (std::size_t i = 0; i < x.size(); ++i) {
                const double score = psi(kind, fit.weighted_residuals[i]);
                intercept += score;
                slope += score * x[i];
            }
            recovery.close("intercept estimating equation", intercept, 0.0);
            recovery.close("slope estimating equation", slope, 0.0);
        }
    }
    recovery.finish();
}

void check_signed_information() {
    const double z = std::sqrt(3.0);
    auto request = laws({-z, z});
    request.controls.loss = {LossKind::Cauchy, 1};
    const auto saddle = settled(request);
    CHECK(saddle.optimizer == std::vector{0.0} && saddle.covariance.rank == 1);
    CHECK(saddle.covariance.outcome == C::IndefiniteInformation);
    CHECK(saddle.covariance.optimizer.empty() && saddle.covariance.physical.empty() && saddle.covariance.sandwich_optimizer.empty());

    request.priors = {{{0}, {0}, {1}}};
    const auto rescued = settled(request);
    CHECK(rescued.covariance.outcome == C::Available && rescued.target_kind == "generalized_posterior");
    close("Cauchy prior variance ratio exceeds one", rescued.covariance.prior_variance_ratio[0][0], 4.0 / 3.0);
    close("signed scaled curvature margin", *rescued.covariance.information_margin, 0.75);

    // The second law has no observation. The two negative-curvature rows have
    // the same Gram matrix as N=(2,0), and the unit prior gives G=(1,0).
    request.observations = laws({-z / 4, z / 4}).observations;
    for (auto& row : request.observations) row.scale = 0.25;
    auto unused = request.coordinates.coordinates[0];
    unused.reaction->name = "reaction_b";
    request.coordinates.coordinates.push_back(unused);
    const auto retained = settled(request);
    CHECK(retained.covariance.outcome == C::IndefiniteInformation && retained.covariance.rank == 1);
    CHECK(retained.covariance.optimizer.empty() && retained.covariance.physical.empty());
    CHECK(retained.covariance.sandwich_optimizer.empty() && retained.covariance.sandwich_physical.empty());
    close("diag(-3,0) positive singular value", retained.covariance.information_singular_values.at(0), 1.0);
    close("diag(-3,0) retained margin", *retained.covariance.information_margin, -3.0);

    request.priors[0].covariance = {0.2};
    const auto with_null = settled(request);
    CHECK(with_null.covariance.outcome == C::SingularInformation && with_null.covariance.optimizer.empty());

    request = laws({-2, 2});
    request.controls.loss = {LossKind::Huber, 1};
    const auto flat = settled(request);
    CHECK(flat.covariance.outcome == C::SingularInformation && flat.covariance.rank == 1 && flat.covariance.optimizer.empty());

    request = laws({0, 0}, {-1, 1});
    request.coordinates.coordinates[1].scale *= 1e-8;
    const auto weak = settled(request);
    CHECK(weak.covariance.outcome == C::Available && weak.covariance.rank == 2);
    close("small Jacobian singular-value ratio",
        weak.covariance.information_singular_values[1] / weak.covariance.information_singular_values[0], 1e-8);
    close("small positive curvature inverse", weak.covariance.optimizer[3], 5e15);

    request = laws({-z, z});
    request.controls.loss = {LossKind::Cauchy, 1};
    const auto minimum = fit_from_start(request, {0.1});
    CHECK(minimum.usable && minimum.status == "converged" && minimum.covariance.outcome == C::Available);
    LossComparisons recovery;
    recovery.close("positive-curvature inverse information", minimum.covariance.optimizer[0], 1.5);
    recovery.close("positive-curvature Cauchy location", minimum.optimizer[0], std::sqrt(2.0));
    recovery.finish();
}

void check_gaussian_prior() {
    auto request = laws({0.25, 0.5, 0.75});
    request.weights = {4, 4, 4};
    request.priors = {{{0}, {0.1}, {0.25}}};
    const auto posterior = settled(request);
    CHECK(posterior.target_kind == "posterior" && posterior.covariance.outcome == C::Available);
    close("Gaussian posterior mean", posterior.optimizer[0], 6.4 / 16);
    close("Gaussian posterior variance", posterior.covariance.physical[0], 1.0 / 16);
    close("Gaussian prior penalty", posterior.prior_cost, 0.18);
    close("complete posterior cost", posterior.final_cost, posterior.data_cost + posterior.prior_cost);
    CHECK(!posterior.covariance.variance_factor);

    auto second = request.coordinates.coordinates[0];
    second.reaction->name = "reaction_b";
    second.origin = -1.0;
    second.scale = 3.0;
    request.coordinates.coordinates[0].origin = 0.25;
    request.coordinates.coordinates[0].scale = 2.0;
    request.coordinates.coordinates.push_back(second);
    request.weights = {0, 0, 0};
    request.priors = {{{1, 0}, {0.25, 0.75}, {4.0, 0.5, 0.5, 2.0}, {{1, -2}}}};
    const auto prior_only = settled(request);
    CHECK(prior_only.covariance.rank == 2 && prior_only.covariance.data_rank == 0);
    CHECK(prior_only.weighted_residuals == std::vector<double>(3, 0.0));
    CHECK(prior_only.optimizer_jacobian == std::vector<double>(6, 0.0));
    close("prior-only first physical mean", prior_only.physical[0], 0.75);
    close("prior-only second physical mean", prior_only.physical[1], 0.25);
    close("prior-only first variance", prior_only.covariance.physical.at(0), 2.0);
    close("prior-only cross covariance", prior_only.covariance.physical.at(1), 0.5);
    close("prior-only second variance", prior_only.covariance.physical.at(3), 4.0);
    close("prior-only contrast", prior_only.covariance.prior_contrast_variance_ratio[0][0], 1.0);

    request = laws({0.25, 0.25, 0.25, 0.25});
    Coordinate shift;
    shift.reaction = ReactionCoordinate{"", ReactionCoefficient::LogShift, 0.0, {{"reaction_a", 1}, {"reaction_b", 1}}};
    request.coordinates.coordinates.push_back(shift);
    CHECK(settled(request).covariance.outcome == C::RankDeficient);
    request.priors = {{{0, 1}, {0, 0}, {1, 0, 0, 1}, {{1, -1}, {1, 1}}}};
    const auto identified = settled(request);
    CHECK(identified.covariance.outcome == C::Available && identified.covariance.rank == 2 && identified.covariance.data_rank == 1);
    close("null contrast variance ratio", identified.covariance.prior_contrast_variance_ratio[0][0], 1.0);
    close("informed contrast variance ratio", identified.covariance.prior_contrast_variance_ratio[0][1], 1.0 / 9);
    for (const auto ratio : identified.covariance.prior_variance_ratio[0]) close("individual variance ratio", ratio, 5.0 / 9);
}

void check_robust_replication() {
    auto request = laws({0, 0, 0, 0, 10});
    request.controls.loss = {LossKind::Huber, 1};
    request.priors = {{{0}, {0}, {1}}};
    request.groups = {0, 1, 2, 3, 4};
    const auto base = settled(request);
    const Multiplicities draws{{1, 1, 1, 1, 2}};
    const std::vector<std::vector<double>> start{{0.4}};
    const auto bootstrap = bootstrap_fit(request, base, draws, {0.9}, start);
    auto duplicate = request;
    duplicate.observations.push_back(duplicate.observations.back());
    duplicate.groups.push_back(5);
    const auto independent = fit_from_start(duplicate, start.front());
    CHECK(independent.usable && independent.status == "converged");
    const auto& refit = bootstrap.records[0].starts[0];
    CHECK(refit.usable && refit.status == "converged");
    close("bootstrap replication location", refit.optimizer[0], independent.optimizer[0]);
    close("bootstrap replication cost", refit.cost, independent.final_cost);
    request.groups.clear();
    request.multiplicities = draws.front();
    const auto replicated = fit_from_start(request, start.front());
    CHECK(replicated.usable && replicated.status == "converged");
    close("bootstrap inverse information", replicated.covariance.optimizer[0], independent.covariance.optimizer[0]);
    CHECK(replicated.covariance.sandwich_optimizer.empty());
    duplicate.groups.back() = 4;
    const auto grouped = fit_from_start(duplicate, start.front());
    CHECK(grouped.usable && grouped.status == "converged");
    close("group cross-score term", grouped.covariance.sandwich_optimizer[0] - independent.covariance.sandwich_optimizer[0],
        2 * std::pow(independent.covariance.optimizer[0], 2));
}

void check_robust_gradient_and_hold() {
    // At the point the complete cost has three nonzero gradient contributions.
    FitRequest request;
    request.parameters = water_isobutanol();
    request.controls = budgeted_controls();
    request.controls.workers = 1;
    request.controls.loss = {LossKind::Cauchy, 1};
    const auto k = request.parameters.k_ij[1];
    request.coordinates.coordinates = {{{{ParameterFamily::Kij, {1, 2}}}, k, 1.0, k, k, std::nullopt}};
    Observation stability;
    stability.kind = ObservationKind::Stability;
    stability.scale = 0.1;
    auto& p = stability.problem;
    p.temperature = FreeValue::fixed(293.15);
    p.pressure = FreeValue::fixed(1e5);
    p.feed.values = {.6, .4};
    auto liquid = equilibrium_support::phase("L", PhaseKind::Liquid, AmountSpec::free());
    liquid.support = {0, 1};
    liquid.support_declared = true;
    liquid.composition_guess = {.6, .4};
    p.phases = {liquid};
    auto density = stability;
    density.kind = ObservationKind::PhaseDensity;
    density.scale = 1000.0;
    const auto predicted = predict(HelmholtzModel(request.parameters), density);
    CHECK(predicted.value);
    density.observed = *predicted.value + 1500.0;
    request.observations = {density, stability};
    request.weights = {1, 2};
    request.priors = {{{0}, {k + 0.01}, {0.25}}};
    const auto cost = [&](double delta) {
        auto point = request;
        point.parameters.k_ij[1] = point.parameters.k_ij[2] = k + delta;
        point.coordinates.coordinates[0].lower = point.coordinates.coordinates[0].upper = k + delta;
        return settled(point);
    };
    const auto center = cost(0.0);
    CHECK(center.stability_cost > 0 && center.prior_cost > 0 && center.data_cost > 0);
    const double h = 1e-4;
    const double coarse = (cost(h).final_cost - cost(-h).final_cost) / (2 * h);
    const auto plus = cost(h/2), minus = cost(-h/2);
    const double fine = (plus.final_cost - minus.final_cost) / h;
    const double richardson = (4 * fine - coarse) / 3;
    CHECK(std::abs(plus.stability_cost - minus.stability_cost) > 1e-8);
    CHECK(agree("robust stability and prior gradient", "gradient", "1", center.objective_gradient.at(0), richardson,
        16 * EPS * (plus.final_cost + minus.final_cost) / h, 1e-7, "#475 R1 difference of complete cost"));

    request = laws({-1, 1}, {1, 2});
    request.coordinates.coordinates[0].lower = request.coordinates.coordinates[0].upper = 0;
    const auto held = settled(request);
    CHECK(held.optimizer[0] == 0.0 && held.covariance.active_bounds == std::vector<std::size_t>{0});
    close("held nuisance optimum", held.optimizer[1], 1.0 / 5);
    close("held analytic objective", held.final_cost, 0.9);
    // The first LM step is the one-column step. A free intercept would couple
    // into it even if the box then clamped the intercept to zero.
    const double first_step = 0.2 / (1.0 + 1e-4);
    close("first round respects equal bound", held.iteration_costs.at(1), 1.0 - first_step + 2.5 * first_step * first_step);
}

void check_robust_prior_refusals() {
    const auto base = laws({0.25, 0.5});
    const auto refuse = [](const FitRequest& request, std::string_view cause) {
        const auto result = fit(request);
        CHECK(!result.usable && result.status == "invalid_setup" && result.message.find(cause) != std::string::npos);
    };
    auto request = base;
    request.controls.loss = {LossKind::Huber, 0};
    refuse(request, "positive finite scale");
    request.controls.loss.scale = NAN;
    refuse(request, "positive finite scale");
    request.controls.loss.scale = 1;
    request.uncertainty.emplace();
    refuse(request, "robust loss with measurement uncertainty");
    request.uncertainty.reset();
    request.minimax.emplace();
    refuse(request, "with minimax");
    request.controls.loss = {};
    request.priors = {{{0}, {0}, {1}}};
    refuse(request, "with minimax");
    request.minimax.reset();
    request.priors.push_back(request.priors.front());
    refuse(request, "listed twice");
    request.priors.pop_back();
    request.priors[0].covariance = {-1};
    refuse(request, "positive definite");
    request.priors[0] = {{1}, {0}, {1}};
    request.uncertainty.emplace();
    request.uncertainty->output_sigma = {1, 1};
    request.uncertainty->groups = {{{0}, {{MeasuredInputKind::Temperature, 0, 0.1, 290, 310, "K"}}, {}, 0.0}};
    refuse(request, "declared base coordinate");
}

}  // namespace regression_checks
