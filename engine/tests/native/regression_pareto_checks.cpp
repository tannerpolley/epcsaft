#include "regression_checks_shared.hpp"
#include "regression/pareto.hpp"
#include "regression/global_search.hpp"
#include "regression/profile.hpp"
#include <atomic>
#include <condition_variable>
#include <map>
#include <mutex>
#include <thread>

#if defined(__linux__) && defined(__GLIBCXX__)
// Advance the private archive's clock during the first unweighted density check.
using Clock = std::chrono::steady_clock;
static std::atomic<bool> expired{false};
static const epcsaft::core::CalculationWork* timed_work = nullptr;
extern "C" Clock::time_point __real__ZNSt6chrono3_V212steady_clock3nowEv();
extern "C" Clock::time_point __wrap__ZNSt6chrono3_V212steady_clock3nowEv() {
    if (expired.load()) return __real__ZNSt6chrono3_V212steady_clock3nowEv() + std::chrono::minutes(1);
    if (!timed_work) return __real__ZNSt6chrono3_V212steady_clock3nowEv();
    return Clock::time_point{} + std::chrono::seconds(timed_work->counts().root_calls ? 1 : 0);
}
#endif

namespace regression_checks {
namespace {

constexpr double tolerance = 1e-7;  // Declared scaled tolerance for these sweeps (#475).
const ObjectiveGroups groups{{0}, {1}};

FitRequest law() {
    auto request = intercept_request({300.0, 350.0}, {0.0, 1.0}, {});
    request.uncertainty.reset();
    for (auto& row : request.observations) row.problem.reactions.front().correlation->d = 0.0;
    request.coordinates.coordinates.front().upper = 2.0;
    request.controls.workers = 1;
    return request;
}

void check_candidates() {
    const auto request = law();
    const auto base = fit(request);
    const GlobalFitControls search{GlobalSampler::Sobol, 7, 42, DifferentialEvolution{4, 1, 0.8, 0.9},
        3, 0.0, 12, 100, 30};
    const std::vector<double> grid{-0.5, 0.25, 0.75, 1.25};
    struct Rendezvous {
        std::size_t calls = 0;
        std::map<std::size_t, std::thread::id> arrivals;
        bool overlap = false;
    };
    static std::mutex mutex;
    static std::condition_variable ready;
    static std::map<FitBatch, Rendezvous> batches;
    static int expected;
    for (int workers : {1, 2, 4}) {
        batches.clear();
        expected = workers;
        auto trial = request;
        trial.controls.workers = workers;
        candidate_probe = [](FitBatch batch, std::size_t index, int inner) {
            std::unique_lock lock(mutex);
            CHECK(inner == 1);
            auto& state = batches[batch];
            ++state.calls;
            if (batch == FitBatch::Screen && state.calls == 1) return;  // Dedicated sample zero.
            state.arrivals.emplace(index, std::this_thread::get_id());
            if (expected == 1 || state.overlap) return;
            if (state.arrivals.size() == 2) {
                state.overlap = state.arrivals.begin()->second != state.arrivals.rbegin()->second;
                ready.notify_all();
            }
            CHECK(ready.wait_for(lock, std::chrono::seconds(5), [&] { return state.overlap; }));
        };
        const auto global = global_fit(trial, search);
        const auto scan = profile_likelihood(trial, base, 0, grid, {1.0}, ProfileNoiseScale::Known, 30);
        const auto front = pareto(trial, groups, EpsilonConstraint{0, {0.25}}, tolerance, 100, 30);
        candidate_probe = nullptr;
        CHECK(global.polished.size() == 4 && global.generations.size() == 1);
        CHECK(!scan.time_limit_reached && front.stop == ParetoStop::None);
        CHECK(batches.size() == 5);
        for (const auto& [batch, state] : batches) {
            CHECK(state.arrivals.size() >= 2 && state.overlap == (workers > 1));
            if (workers == 1)
                for (const auto& entry : state.arrivals) CHECK(entry.second == std::this_thread::get_id());
        }
    }
#if defined(__linux__) && defined(__GLIBCXX__)
    // Advance the clock inside the first attempted candidate, before admitting the next.
    candidate_probe = [](FitBatch batch, std::size_t, int) {
        if (batch != FitBatch::Screen) expired = true;
    };
    const auto partial = global_fit(request, search);
    expired = false;
    const auto stopped = profile_likelihood(request, base, 0, grid, {1.0}, ProfileNoiseScale::Known, 30);
    expired = false;
    candidate_probe = nullptr;
    CHECK(partial.budget_stop == GlobalBudgetStop::Time && partial.de_status == GlobalDeStatus::Stopped);
    CHECK(partial.samples.size() == 9 && partial.samples.back().stage == GlobalSampleStage::Evolved);
    CHECK(partial.generations.empty() && partial.polished.empty() && !partial.declared_start_guarantee_established);
    CHECK(stopped.time_limit_reached && stopped.points[1].status != "not_run");
    for (auto i : {0, 2, 3}) CHECK(stopped.points[i].status == "not_run" && stopped.points[i].termination == "time_limit");
#endif
}

void check_front() {
    const auto request = law();
    const auto check = [&](const ParetoMethod& method, const std::vector<double>& expected, const std::string& name) {
        const auto result = pareto(request, groups, method, tolerance, 300, 30);
        CHECK(result.stop == ParetoStop::None && result.points.size() == expected.size());
        for (std::size_t i = 0; i < expected.size(); ++i) {
            const auto& p = result.points[i];
            CHECK(p.nondominated() && p.feasible && p.stationary && !p.ideal_improved);
            CHECK(agree("pareto/" + name + "/" + std::to_string(i), "a", "1", p.physical.at(0), expected[i],
                tolerance, 0.0, fields({field("f1", p.f.at(0)), field("f2", p.f.at(1)),
                    field("primal", *p.primal), field("stationarity", *p.stationarity),
                    field("complementarity", *p.complementarity)})));
            if (i) CHECK(p.start == result.points[i - 1].optimizer);
        }
        CHECK(result.points.back().duplicate_of == 0);
    };
    // f2 <= 0.5 e and the equality of the two weighted normalized costs, respectively.
    check(EpsilonConstraint{0, {0.25, 0.5625, 0.25}}, {0.5, 0.25, 0.5}, "epsilon");
    check(AugmentedChebyshev{{{1, 4}, {9, 1}, {1, 4}}, 0.0}, {2.0 / 3.0, 0.25, 2.0 / 3.0}, "chebyshev");
}

#if defined(__linux__) && defined(__GLIBCXX__)
void check_deadline() {
    for (const auto& [complete, shared] : {std::pair{false, true}, {true, true}, {false, false}}) {
        auto request = law();
        if (!shared) request.controls.maximum_elapsed_time_seconds = 1;
        const std::size_t cross = complete ? 1 : 2;
        request.observations.insert(request.observations.begin() + (complete ? 2 : 1),
            density(400, 1e5, {0.2, 0.3, 0.5}, DensityBranch::Vapor));
        request.observations.push_back(density(410, 1e5, {0.2, 0.3, 0.5}, DensityBranch::Vapor));
        request.weights = {4, 0, 0, 0};
        request.weights[cross] = 9;
        request.checks.push_back({"late density", {3}, CheckMetric::AbsoluteDifference, 1.0, {}});
        core::CalculationWork work;
        timed_work = &work;
        const auto result = pareto(request, {{0}, {cross}}, EpsilonConstraint{0, {0.25}}, tolerance, 100, shared ? 1 : 30);
        timed_work = nullptr;
        if (shared) CHECK(result.stop == ParetoStop::Time && result.anchors.size() == 1 && result.payoff[1].empty());
        else CHECK(result.stop == ParetoStop::AnchorFailure && result.anchors.size() == 2 && !result.payoff[1].empty());
        const auto& anchor = result.anchors.front();
        // The declared start already minimizes the active law. No value-only payoff trial is needed.
        CHECK(anchor.usable && anchor.residual_evaluations == 0 && anchor.failures.empty());
        CHECK(anchor.statuses[complete ? 2 : 1] == ObservationStatus::Available);
        CHECK(anchor.statuses[3] == ObservationStatus::NotEvaluated && !std::isfinite(anchor.residuals[3]));
        CHECK(anchor.acceptance == "unavailable" && anchor.checks.at(0).failed_rows == std::vector<std::size_t>{3});
        if (complete) CHECK(result.payoff[0] == std::vector<double>({0.0, 4.5}));
        else CHECK(anchor.statuses[cross] == ObservationStatus::NotEvaluated && result.payoff[0].empty());
        CHECK(result.points.front().status == ParetoStatus::NotRun);
    }
}
#endif

void check_unavailable_payoff() {
    auto request = law();
    // The law value is finite, but the declared residual overflows on the other group's row.
    request.observations[1].observed = std::numeric_limits<double>::max();
    request.observations[1].scale = 0.5;
    const auto result = pareto(request, groups, EpsilonConstraint{0, {0.25}}, tolerance, 100, 30);
    CHECK(result.stop == ParetoStop::AnchorFailure && result.anchors.size() == 2);
    const auto& anchor = result.anchors.front();
    CHECK(anchor.usable && result.payoff[0].empty() && !result.anchors[1].usable);
    CHECK(anchor.statuses[1] == ObservationStatus::Nonfinite && anchor.predictions[1] == 0.0);
    const auto& failure = anchor.failures.at(0);
    CHECK(failure.observation == 1 && failure.status == ObservationStatus::Nonfinite);
    CHECK(failure.central_value == anchor.predictions[1] && !failure.message.empty() && anchor.first_numerical_failure);
}

void check_actions() {
    auto request = law();
    request.weights = {4.0, 9.0};
    request.coordinates.coordinates.front().scale = 2.0;
    const std::vector<double> ideal{0.125, 0.25}, scales{3.0, 2.0};
    const auto check = [&](const ParetoMethod& method, std::vector<double> x, const std::string& name) {
        ParetoScalarization scalar{groups, method, ideal, scales, 0};
        MinimaxResult out;
        const auto evaluate = [&](const auto& point) {
            const auto rows = evaluated_columns(request, {point.front()});
            CHECK(scalar.assemble(request, rows, point.data(), true, out));
            return scalar.objective;
        };
        const double center = evaluate(x);
        const auto gradient = scalar.gradient;
        CHECK(gradient.size() == x.size());
        for (std::size_t c = 0; c < x.size(); ++c) {
            const double h = std::cbrt(EPS);
            const auto d = ladder([&](double step) {
                auto trial = x;
                trial[c] += step;
                return evaluate(trial);
            }, h);
            const double roundoff = 3.0 * EPS * std::abs(center) / h;
            CHECK(agree("pareto/gradient/" + name + "/" + std::to_string(c), "objective action", "1",
                gradient[c], (4.0 * d.fine - d.coarse) / 3.0, 1e-7 * std::abs(gradient[c]) + 16.0 * roundoff, 0.0,
                fields({field("coarse", d.coarse), field("fine", d.fine), field("roundoff", roundoff)})));
        }
    };
    check(EpsilonConstraint{1, {0.4}}, {0.2}, "epsilon");
    check(AugmentedChebyshev{{{2.0, 3.0}}, 0.3}, {0.2, 1.3}, "augmented");
}

void check_flags() {
    std::vector<ParetoPoint> points;
    for (const auto& f : std::vector<std::vector<double>>{{1, 3}, {2, 2}, {3, 1}, {2, 3}, {2, 2}, {2, 3},
            {2, 2 + tolerance / 2}, {0.5, 5}, {0, 0}}) {
        auto& p = points.emplace_back();
        p.f = f;
        p.normalized = {f[0] - (0.5 + 2 * tolerance), f[1]};
        p.usable = true;
    }
    points.back().usable = false;
    const auto original = points[7].normalized;
    classify_pareto(points, tolerance);
    CHECK(points[0].nondominated() && points[1].nondominated() && points[2].nondominated());
    CHECK(points[3].dominated && !points[3].duplicate_of);
    CHECK(points[4].nondominated() && points[4].duplicate_of == 1);
    CHECK(points[5].dominated && points[5].duplicate_of == 3);
    CHECK(points[6].dominated && points[6].duplicate_of == 1);
    CHECK(points[7].ideal_improved && points[7].normalized == original);
    CHECK(!points.back().nondominated() && !points.back().dominated);
}

}  // namespace
}  // namespace regression_checks

int main(int argc, char** argv) {
    using namespace regression_checks;
    return recording_support::run(argc, argv, {
        {{"native.regression.candidate-workers", "candidates"}, check_candidates},
        {{"native.regression.pareto-front", "front"}, check_front},
#if defined(__linux__) && defined(__GLIBCXX__)
        {{"native.regression.pareto-deadline", "deadline"}, check_deadline},
#endif
        {{"native.regression.pareto-gradient", "gradient"}, check_actions},
        {{"native.regression.pareto-unavailable", "unavailable"}, check_unavailable_payoff},
        {{"native.regression.pareto-flags", "flags"}, check_flags},
    });
}
