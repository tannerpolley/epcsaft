#include "regression_checks_shared.hpp"
#include "regression/bootstrap.hpp"
#include "core/bitwise_equal.hpp"

#include <filesystem>

epcsaft::Parameters water_isobutanol();

namespace regression_checks {
namespace {

const char* worker_executable;

struct BootstrapWorker {
    BootstrapWorker() {
        const auto executable = std::filesystem::absolute(worker_executable).u8string();
        set_fit_host({{executable, "--bootstrap-worker"}}, &worker_executable);
    }
    ~BootstrapWorker() { set_fit_host({}, &worker_executable); }
};

FitRequest location(const std::vector<double>& y) {
    auto request = intercept_request(std::vector<double>(y.size(), 300.0), y, {});
    request.uncertainty.reset();
    for (auto& row : request.observations) row.problem.reactions[0].correlation->d = 0.0;
    request.groups.resize(y.size());
    std::iota(request.groups.begin(), request.groups.end(), 0);
    request.controls.workers = 1;
    request.controls.solver_options.values[policy::parameter] = policy::FIT_PARAMETER_TOLERANCE.value;
    return request;
}

const Multiplicities location_draws{
    {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1},
    // These draws shift the mean by less than 0.02. Two damped steps can resolve the
    // declared optimizer tolerance before the change in irreducible cost rounds to zero.
    {1, 0, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1},
    {1, 0, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1},
    {1, 1, 1, 2, 0, 1, 1, 1, 1, 1, 1, 1},
    {1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 2, 1}};

FitRequest weighted_location() {
    auto request = location({-.62, -.41, -.35, -.18, -.09, -.02, .05, .16, .28, .35, .51, .76});
    request.weights = {4, 1, 2, 3, 1, 2, 2, 1, 4, 1, 3, 2};
    return request;
}

FitRequest density_fit() {
    FitRequest request;
    request.parameters = properties_support::neutral_binary();
    request.controls = budgeted_controls();
    request.controls.workers = 1;
    const double sigma = request.parameters.sigma_constant[0];
    request.coordinates.coordinates = {{{{ParameterFamily::SigmaConstant, {0}}}, sigma, 0.1, sigma - 0.4, sigma + 0.4}};
    request.observations = {
        density(270.0, 8.0e5, {0.5, 0.5}, DensityBranch::Vapor),
        density(300.0, 1.2e6, {0.7, 0.3}, DensityBranch::Vapor)};
    const HelmholtzModel truth(request.coordinates.apply(request.parameters, {2.0}));
    for (auto& row : request.observations) {
        const auto prediction = predict(truth, row);
        CHECK(prediction.value);
        row.observed = *prediction.value;
    }
    request.groups = {0, 1};
    return request;
}

void same_fit(const RefitStart& actual, const FitResult& expected) {
    CHECK(!actual.optimizer.empty() && actual.optimizer.size() == expected.optimizer.size());
    for (std::size_t i = 0; i < actual.optimizer.size(); ++i) CHECK(core::bitwise_equal(actual.optimizer[i], expected.optimizer[i]));
    CHECK(core::bitwise_equal(actual.cost, expected.final_cost));
    CHECK(actual.iterations == expected.iterations);
    std::cout << std::setprecision(17) << "point " << actual.optimizer.front() << " cost " << actual.cost
        << " iterations " << actual.iterations << '\n';
}
}

void initialize_bootstrap_worker(int argc, char** argv) {
    if (argc >= 2 && std::string_view(argv[1]) == "--bootstrap-worker") {
#ifdef _WIN32
        if (argc != 7) std::exit(2);
        serve_fit(static_cast<std::uintptr_t>(std::stoull(argv[2])));
#else
        serve_fit(0);
#endif
    }
    worker_executable = argv[0];
}

void check_bootstrap_location() {
    const auto request = weighted_location();
    const auto base = fit(request, {request.observations.front()});
    CHECK(base.status == "converged" && base.usable && base.covariance.outcome == FitCovarianceStatus::Available);
    const auto reference = [&](const std::vector<std::size_t>& multiplicities) {
        double numerator = 0.0, denominator = 0.0;
        for (std::size_t i = 0; i < multiplicities.size(); ++i) {
            const auto w = multiplicities[i] * request.weights[i];
            numerator += w * request.observations[i].observed;
            denominator += w;
        }
        return numerator / denominator;
    };
    const auto result = bootstrap_fit(request, base, location_draws, {0.5}, {}, {request.observations.front()});
    const double expected_base = reference(location_draws.front());
    const double tol = request.controls.solver_options.value(policy::parameter);
    CHECK(agree("bootstrap/location/base", "weighted mean", "1", base.optimizer.front(), expected_base, tol, 0, "300 K"));
    double meat = 0.0;
    for (std::size_t i = 0; i < request.weights.size(); ++i) {
        const double score = request.weights[i] * (request.observations[i].observed - expected_base);
        meat += score * score;
    }
    const double sum_w = std::accumulate(request.weights.begin(), request.weights.end(), 0.0);
    const double expected_variance = meat / (sum_w * sum_w);
    CHECK(agree("bootstrap/location/sandwich", "sandwich variance", "1", base.covariance.sandwich_optimizer.at(0),
        expected_variance, 0.0, 32 * EPS, "12 groups at 300 K"));
    CHECK(agree("bootstrap/location/prediction-variance", "sandwich prediction variance", "1",
        *base.prediction_uncertainty.at(0).sandwich_variance, expected_variance, 0.0, 32 * EPS, "ln K at 300 K"));
    auto grouped = location({1, 1, -1, -1});
    grouped.groups = {0, 0, 1, 1};
    const auto grouped_fit = fit(grouped);
    CHECK(agree("bootstrap/location/multirow", "sandwich variance", "1", grouped_fit.covariance.sandwich_optimizer.at(0),
        0.5, 0.0, 32 * EPS, "two groups (1,1) and (-1,-1)"));
    CHECK(result.records.size() == location_draws.size() && result.missing == 0);
    for (const auto& record : result.records) {
        const auto& start = record.starts.front();
        std::cout << std::setprecision(17) << "draw " << record.index << " point " << start.optimizer.front()
            << " reference " << reference(location_draws.at(record.index)) << " cost " << start.cost
            << " projected gradient " << start.projected_gradient_norm << " iterations " << start.iterations
            << " declared parameter tolerance " << tol << " Ceres " << start.message << '\n';
    }
    std::vector<double> estimates;
    for (const auto& record : result.records) {
        const auto expected = reference(location_draws.at(record.index));
        CHECK(record.outcome == RefitClass::Estimate && record.selected_start == 0);
        CHECK(agree("bootstrap/location/refit/" + std::to_string(record.index), "weighted mean", "1",
            record.starts[0].optimizer.front(), expected, tol, 0.0, "300 K"));
        CHECK(agree("bootstrap/location/prediction/" + std::to_string(record.index), "ln K", "1",
            *record.predictions.at(0).value, expected, tol, 0.0, "300 K"));
        estimates.push_back(expected);
    }
    const double mean = std::accumulate(estimates.begin(), estimates.end(), 0.0) / estimates.size();
    double ss = 0.0;
    for (double x : estimates) ss += (x - mean) * (x - mean);
    std::sort(estimates.begin(), estimates.end());
    const auto& stats = result.physical.front();
    CHECK(agree("bootstrap/location/mean", "refit mean", "1", *stats.mean, mean, tol, 0.0, "five draws"));
    CHECK(agree("bootstrap/location/sd", "refit SD", "1", *stats.standard_deviation, std::sqrt(ss / 4), tol, 0.0, "five draws"));
    const auto& range = stats.ranges.front();
    CHECK(agree("bootstrap/location/lower", "refit lower", "1", range.refit->first, estimates[1], tol, 0.0, "level 0.5"));
    CHECK(agree("bootstrap/location/upper", "refit upper", "1", range.refit->second, estimates[3], tol, 0.0, "level 0.5"));
    CHECK(range.refit == range.outer);
}

void check_bootstrap_weighted_fit() {
    auto request = weighted_location();
    const auto base = fit(request);
    const auto start = base.optimizer;
    const auto& draw = location_draws[1];
    const auto estimate = bootstrap_fit(request, base, {draw}, {.5});
    for (std::size_t i = 0; i < draw.size(); ++i) request.weights[i] *= draw[i];
    same_fit(estimate.records[0].starts[0], fit_sequence(request, {start}, 100, 1200)[0]);
    request.uncertainty.emplace();
    CHECK(recording_support::refusal([&] { (void)bootstrap_fit(request, base, {draw}, {.5}); }).find("measurement uncertainty") != std::string::npos);
    request.uncertainty.reset();
    request.minimax.emplace();
    CHECK(recording_support::refusal([&] { (void)bootstrap_fit(request, base, {draw}, {.5}); }).find("minimax") != std::string::npos);

    using namespace epcsaft::equilibrium;
    auto with_stability = location({.2, -.3});
    with_stability.parameters = water_isobutanol();
    Observation stability;
    stability.kind = ObservationKind::Stability;
    stability.scale = .1;
    auto& p = stability.problem;
    p.temperature = FreeValue::fixed(293.15); p.pressure = FreeValue::fixed(1e5);
    p.feed.kind = FeedKind::Amounts; p.feed.values = {.6, .4};
    PhaseSpec liquid; liquid.name = "L"; liquid.kind = PhaseKind::Liquid;
    liquid.support = {0, 1}; liquid.support_declared = true; liquid.composition_guess = {.6, .4};
    p.phases = {liquid};
    const HelmholtzModel model(with_stability.parameters);
    const auto witness = predict(model, stability);
    CHECK(witness.value && *witness.value < 0.0);
    for (auto& row : with_stability.observations) {
        auto reaction = row.problem.reactions[0];
        reaction.stoichiometry = {-1.0, 1.0};
        row.problem = p;
        row.problem.reactions = {reaction};
    }
    with_stability.observations.push_back(stability);
    with_stability.weights = {2.0, 1.0, 4.0};
    with_stability.groups = {0, 1, 2};
    const auto bounded = fit(with_stability);
    CHECK(bounded.usable && bounded.status == "converged");
    const auto retained = bootstrap_fit(with_stability, bounded, {{2, 0}}, {.5});
    CHECK(retained.group_count() == 2 && retained.records[0].selected_start == 0);
    const auto [row, weight_residual] = retained.records[0].starts[0].stability_weighted_residuals.at(0);
    CHECK(row == 2);
    CHECK(agree("bootstrap/stability/weighted-residual", "sqrt(w) times tpd/scale", "1", weight_residual,
        2.0 * *witness.value / stability.scale, witness.stability->uncertainty.value() * 2.0 / stability.scale,
        0.0, "water + isobutanol, w=4"));

    auto prepared = stability;
    prepared.stability_options.prepared_trials = prepare_supplied_trials(model, 293.15, {liquid});
    CHECK(prepared.stability_options.prepared_trials);
    BootstrapWorker worker;
    const auto prediction = bootstrap_fit(with_stability, bounded, {{2, 0}}, {.5}, {}, {prepared});
    const auto& draw_record = prediction.records.at(0);
    CHECK(draw_record.process_id != retained.records.at(0).process_id && draw_record.outcome == RefitClass::Estimate);
    const auto& host = prediction.base_predictions.at(0);
    const auto& refit = draw_record.predictions.at(0);
    std::cout << "prepared stability, worker " << draw_record.process_id << ", base " << host.message
        << ", refit " << refit.message << ", refit value " << std::setprecision(17) << refit.value.value_or(NAN) << '\n';
    CHECK(host.observation_status == ObservationStatus::InadmissibleTrial && !host.value);
    CHECK(host.message.find("Full optimized stability trials") != std::string::npos);
    CHECK(refit.observation_status == host.observation_status && refit.message == host.message && !refit.value);
    CHECK(prediction.predictions.at(0).missing == 1 && !prediction.predictions.at(0).ranges.at(0).refit);
}

void check_bootstrap_starts() {
    auto request = density_fit();
    const auto base = fit(request);
    CHECK(base.usable && base.status == "converged");
    const std::vector<double> displaced{-3};
    const std::vector<std::vector<double>> starts{displaced, displaced};
    const auto result = bootstrap_fit(request, base, {{2, 0}}, {.5}, starts);
    CHECK(result.records[0].outcome == RefitClass::Estimate && result.records[0].selected_start == 0);
    CHECK(result.records[0].starts.size() == 2);
    request.weights = {2, 0};
    const auto expected = fit_sequence(request, {displaced}, 100, 1200)[0];
    const auto original = fit(request);
    CHECK(expected.iterations != original.iterations || expected.optimizer != original.optimizer);
    for (const auto& actual : result.records[0].starts) same_fit(actual, expected);
}

void check_bootstrap_ranges() {
    const auto finite = refit_statistics({1, 2, 3, 4}, 5, 2.0, {.5});
    CHECK((finite.ranges[0].refit == std::pair{1.75, 3.25}));
    CHECK((finite.ranges[0].outer == std::pair{1.0, 4.0}));
    const auto one = refit_statistics({1, 2, 3, 4, 5, 6}, 7, {}, {.4});
    const auto two = refit_statistics({1, 2, 3, 4, 5}, 7, {}, {.4});
    CHECK(one.ranges[0].outer && !two.ranges[0].outer && two.ranges[0].refit);
    std::vector<double> twenty(20);
    std::iota(twenty.begin(), twenty.end(), 1.0);
    const auto boundary = refit_statistics(twenty, 21, {}, {.9, std::nextafter(.9, 1.0)});
    std::cout << std::setprecision(17) << "level 0.9, 21 draws, one missing, cutoff "
        << boundary.ranges[0].missing_cutoff << ", outer "
        << (boundary.ranges[0].outer ? "available" : "withheld") << '\n';
    CHECK((boundary.ranges[0].outer == std::pair{1.0, 20.0}));
    CHECK(!boundary.ranges[1].outer);
    BootstrapResult lost;
    lost.records.resize(7);
    FitResult base;
    base.physical = {0};
    const auto all = summarize_bootstrap(std::move(lost), base, {.4});
    CHECK(all.records.size() == 7 && all.missing == 7);
    const auto& summary = all.physical[0];
    CHECK(!summary.mean && !summary.standard_deviation && !summary.bias && !summary.ranges[0].outer && !summary.ranges[0].refit);
    std::cout << "refit 1.75 3.25 outer 1 4; cutoff " << one.ranges[0].missing_cutoff
        << " one missing " << one.ranges[0].outer->first << ' ' << one.ranges[0].outer->second
        << "; two withheld; seven retained without estimates\n";
}

void check_bootstrap_prediction_refusal() {
    auto request = density_fit();
    const auto base = fit(request);
    CHECK(base.status == "converged" && base.usable);
    EquilibriumProblem problem;
    problem.temperature = FreeValue::fixed(270.0);
    problem.pressure = FreeValue::fixed(8.0e5);
    problem.feed.kind = equilibrium::FeedKind::Amounts;
    problem.feed.values = {.5, .5};
    problem.phases = {equilibrium_support::phase("V", PhaseKind::Vapor, AmountSpec::free())};
    problem.phases[0].composition_guess = {.5, .5};
    auto declared = solved(ObservationKind::PhaseDensity, problem);
    auto discovered = declared;
    discovered.problem.discovery.emplace();
    auto spinodal = declared;
    spinodal.problem.spinodal.emplace();
    const std::vector<Observation> predictions{declared, discovered, spinodal};
    const auto serial = bootstrap_fit(request, base, {{1, 1}}, {.5}, {}, predictions);
    BootstrapWorker worker;
    const auto result = bootstrap_fit(request, base, {{1, 1}}, {.5}, {}, predictions);
    const auto& record = result.records.at(0);
    CHECK(record.process_id != 0 && record.outcome == RefitClass::Estimate);
    CHECK(record.process_id != serial.records.at(0).process_id);
    CHECK(result.base_predictions.at(0).observation_status == ObservationStatus::Available);
    CHECK(record.predictions.at(0).observation_status == ObservationStatus::Available);
    for (const auto& [row, cause] : {std::pair{1, "declared phases"}, {2, "without spinodal conditions"}}) {
        const auto& host = result.base_predictions.at(row);
        const auto& worker = record.predictions.at(row);
        std::cout << "row " << row << ", worker " << record.process_id << ", base " << host.message
            << ", refit " << worker.message << ", refit molar density " << std::setprecision(17)
            << worker.value.value_or(NAN) << '\n';
        CHECK(host.observation_status == ObservationStatus::InadmissibleTrial && !host.value);
        CHECK(host.message.find(cause) != std::string::npos);
        CHECK(worker.observation_status == host.observation_status && worker.message == host.message && !worker.value);
        CHECK(result.predictions.at(row).missing == 1 && !result.predictions.at(row).ranges.at(0).refit);
    }
}

void check_bootstrap_undecided() {
    auto request = location({.2, -.3, .4});
    for (std::size_t i : {1, 2}) {
        request.observations[i].reaction = "reaction_b";
        request.observations[i].problem.reactions[1].equilibrium_constant = 1.0;
    }
    const auto base = fit(request);
    const Multiplicities draws{{1, 1, 1}, {0, 3, 0}, {2, 1, 0}, {0, 1, 2}};
    const auto result = bootstrap_fit(request, base, draws, {.5});
    CHECK(result.missing == 2);
    for (const auto& row : result.records) CHECK((row.outcome == RefitClass::RankDeficient) == (draws[row.index][0] == 0));

    request = density_fit();
    const auto density_base = fit(request);
    const std::vector<std::vector<double>> starts{{-3}};
    const auto normal = bootstrap_fit(request, density_base, {{2, 0}}, {.5}, starts);
    CHECK(normal.records[0].outcome == RefitClass::Estimate && normal.records[0].starts[0].iterations >= 2);
    request.controls.maximum_iterations = 1;
    const auto short_run = bootstrap_fit(request, density_base, {{2, 0}}, {.5}, starts);
    const auto& record = short_run.records[0];
    CHECK(record.outcome == RefitClass::Limit && short_run.missing == 1 && !record.starts[0].optimizer.empty());

    BootstrapRecord unusable;
    unusable.starts.resize(2);
    unusable.starts[0].status = "initial_evaluation_failed";
    unusable.starts[1].status = "converged";
    unusable.starts[1].optimizer = {.25};
    unusable.starts[1].message = "stability replay unavailable";
    classify_refit(unusable, 1);
    CHECK(unusable.outcome == RefitClass::Unusable && !unusable.selected_start);
    CHECK(unusable.starts[1].optimizer[0] == .25 && unusable.starts[1].message == "stability replay unavailable");
    unusable.starts[0].status = "limit_reached";
    classify_refit(unusable, 1);
    CHECK(unusable.outcome == RefitClass::Limit && !unusable.selected_start);
    std::cout << "rank deficient 2/4; normal iterations " << normal.records[0].starts[0].iterations
        << "; one-iteration point " << record.starts[0].optimizer[0] << "; unusable cause retained and limit takes precedence\n";
}

void check_bootstrap_draws() {
    const auto draws = bootstrap_multiplicities(12, 20, 356);
    CHECK(draws == bootstrap_multiplicities(12, 20, 356));
    CHECK(draws != bootstrap_multiplicities(12, 20, 357));
    for (const auto& row : draws) CHECK(std::accumulate(row.begin(), row.end(), std::size_t{0}) == 12);
    std::cout << "20 rows of 12 draws; same seed replays and second seed differs\n";
}

}  // namespace regression_checks
