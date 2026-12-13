#include "regression_checks_shared.hpp"
#include "regression_clock.hpp"
#include "core/bitwise_equal.hpp"
#include "regression/global_search.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <set>

namespace {

using namespace epcsaft::regression;
using recording_support::field;
using recording_support::fields;
using Point = std::vector<double>;

GlobalFitResult screen(const Point& start, const GlobalBox& box, const GlobalFitControls& controls,
    const GlobalCostFunction& cost) {
    return global_screen(start, box, controls, GlobalSearchClock::time_point::max(), cost);
}

GlobalCost constant(const Point&) { return {0.0, ObservationStatus::Available, {}}; }

void samplers() {
    const GlobalBox unit{{0.0, 0.0}, {1.0, 1.0}};
    const auto sobol = screen({0.0, 0.0}, unit, {GlobalSampler::Sobol, 7, 42, {}, 1, 0.0, 8, 1, 30.0}, constant);
    const std::vector<Point> expected{{0.0, 0.0}, {0.5, 0.5}, {0.75, 0.25}, {0.25, 0.75}, {0.375, 0.375},
        {0.875, 0.875}, {0.625, 0.125}, {0.125, 0.625}};
    CHECK(sobol.samples.size() == expected.size() && sobol.budget_stop == GlobalBudgetStop::None);
    for (std::size_t i = 0; i < expected.size(); ++i)
        CHECK(epcsaft::core::bitwise_equal(sobol.samples[i].point, expected[i]));
    CHECK(sobol.selected == std::vector<std::size_t>{1});

    const GlobalBox unit_three{Point(3, 0.0), Point(3, 1.0)};
    constexpr std::size_t strata = 19;
    const GlobalFitControls controls{GlobalSampler::LatinHypercube, strata, 8723, {}, 0, 0.0, strata + 1, 1, 30.0};
    const auto lhs = screen(Point(3, 0.0), unit_three, controls, constant);
    const auto repeat = screen(Point(3, 0.0), unit_three, controls, constant);
    CHECK(lhs.samples.size() == strata + 1 && repeat.samples.size() == lhs.samples.size());
    CHECK(lhs.samples[0].point == Point(3, 0.0));
    for (std::size_t d = 0; d < 3; ++d) {
        std::set<std::size_t> occupied;
        for (std::size_t i = 1; i <= strata; ++i) {
            const double x = lhs.samples[i].point[d];
            const auto stratum = static_cast<std::size_t>(x * strata);
            CHECK(stratum < strata && x == (stratum + 0.5) / strata);
            CHECK(occupied.insert(stratum).second);
            CHECK(epcsaft::core::bitwise_equal(lhs.samples[i].point, repeat.samples[i].point));
        }
        CHECK(occupied.size() == strata);
    }
}

void sobol_prefix() {
    const GlobalBox unit{{0.0, 0.0}, {1.0, 1.0}};
    const auto controls = GlobalFitControls{GlobalSampler::Sobol, 1025, 42, DifferentialEvolution{4, 2, 0.8, 0.9},
        0, 0.0, 1034, 1, 30};
    const auto full = screen({0.0, 0.0}, unit, controls, constant);
    CHECK(full.de_status == GlobalDeStatus::Completed && full.samples.size() == 1034);
    for (std::size_t i = 1; i <= controls.sample_count; ++i) {
        // First axis is the bit reversal of the Gray-coded sample index.
        double x = 0.0, bit = 0.5;
        for (auto gray = i ^ (i >> 1); gray; gray >>= 1, bit *= 0.5)
            if (gray & 1) x += bit;
        CHECK(full.samples[i].point[0] == x);
    }
    for (int workers : {2, 4}) {
        auto trial = controls;
        if (workers == 2) trial.screen_evaluation_budget = 777;
        const auto result = global_screen({0.0, 0.0}, unit, trial, GlobalSearchClock::time_point::max(), constant, workers);
        CHECK(result.screen_evaluations == trial.screen_evaluation_budget && result.samples.size() == result.screen_evaluations);
        CHECK(result.budget_stop == (workers == 2 ? GlobalBudgetStop::Evaluations : GlobalBudgetStop::None));
        for (std::size_t i = 0; i < result.samples.size(); ++i)
            CHECK(epcsaft::core::bitwise_equal(result.samples[i].point, full.samples[i].point));
    }
}

#if defined(__linux__) && defined(__GLIBCXX__)
void generation_deadline() {
    // Even an implementation that generates the entire design runs out of ticks safely.
    std::size_t ticks = 0, evaluations = 0;
    test_clock = [&] {
        return Clock::time_point{} + std::chrono::seconds(++ticks >= 4096 || evaluations >= 3 ? 1 : 0);
    };
    const auto deadline = fit_deadline_after(1);
    const GlobalFitControls controls{GlobalSampler::Sobol, 100'000'000, 42, {}, 0, 0.0, 100'000'001, 1, 1};
    const auto partial = global_screen({0.0}, {{0.0}, {1.0}}, controls, deadline, [&](const Point& p) {
        ++evaluations;
        return constant(p);
    });
    test_clock = nullptr;
    recording_support::observe("global/bounded-generation", "attempted samples", "1", evaluations, 3, "regression");
    CHECK(partial.budget_stop == GlobalBudgetStop::Time && evaluations == 3 && partial.screen_evaluations == 3);
    CHECK(partial.samples.size() == 3 && partial.samples[1].point == Point{0.5} && partial.samples[2].point == Point{0.75});
}

void generation_interrupt() {
    // Signal during generation, with less than a full Sobol batch of clock ticks.
    static std::size_t ticks;
    for (auto sampler : {GlobalSampler::Sobol, GlobalSampler::LatinHypercube}) {
        ticks = 0;
        test_clock = [] { return Clock::time_point{} + std::chrono::seconds(++ticks >= 128 ? 1 : 0); };
        const auto previous = set_fit_interrupt_poll([] { return ticks >= 16; });
        const GlobalFitControls controls{sampler, 8192, 42, {}, 0, 0.0, 8193, 1, 1};
        bool interrupted = false;
        std::size_t evaluations = 0;
        try {
            (void)global_screen({0.0}, {{0.0}, {1.0}}, controls, fit_deadline_after(1), [&](const Point& p) {
                ++evaluations;
                return constant(p);
            });
        } catch (const FitInterrupted&) {
            interrupted = true;
        }
        set_fit_interrupt_poll(previous);
        test_clock = nullptr;
        CHECK(interrupted && ticks < 128 && evaluations == 1);
        const auto next = screen({0.0}, {{0.0}, {1.0}}, controls, constant);
        CHECK(next.samples.size() == 8193 && next.budget_stop == GlobalBudgetStop::None);
    }
}
#endif

void synchronous_generation() {
    // Seed 42 gives donor triples 213, 203, 103, 021, then 123. CR=0 forces
    // the sole column. On a level surface all four trials replace together.
    const GlobalFitControls controls{GlobalSampler::Sobol, 3, 42, DifferentialEvolution{4, 2, 2.0, 0.0},
        0, 0.0, 9, 1, 30.0};
    const auto result = screen({0.0}, {{0.0}, {1.0}}, controls, constant);
    const Point expected{0.0, 0.5, 0.75, 0.25, 0.5, 0.25, 0.0, 0.5, 0.25};
    CHECK(result.samples.size() == expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i)
        CHECK(result.samples[i].point == Point{expected[i]});
    CHECK(result.generations.size() == 1 && result.budget_stop == GlobalBudgetStop::Evaluations);
}

void himmelblau() {
    const GlobalBox box{{-5.0, -5.0}, {5.0, 5.0}};
    const GlobalFitControls controls{GlobalSampler::Sobol, 256, 42, DifferentialEvolution{48, 35, 0.8, 0.9},
        4, 1.0, 1937, 1, 30.0};
    const auto objective = [](const Point& p) {
        const double a = p[0] * p[0] + p[1] - 11, b = p[0] + p[1] * p[1] - 7;
        return GlobalCost{a * a + b * b, ObservationStatus::Available, {}};
    };
    const auto result = screen({0.0, 0.0}, box, controls, objective);
    CHECK(result.de_status == GlobalDeStatus::Completed && result.generations.size() == 35);
    CHECK(result.budget_stop == GlobalBudgetStop::None && result.screen_evaluations == controls.screen_evaluation_budget);
    CHECK(std::is_sorted(result.generations.rbegin(), result.generations.rend()));
    CHECK(result.selected.size() == 4);
    CHECK(result.samples.at(result.selected.front()).stage == GlobalSampleStage::Evolved);
    for (const auto& exact : std::vector<Point>{{3., 2.}, {-2.805118, 3.131312}, {-3.779310, -3.283186}, {3.584428, -1.848126}}) {
        double error = 10.0;
        std::size_t nearest = 0;
        for (const auto index : result.selected) {
            const auto& point = result.samples[index].point;
            const double distance = std::max(std::abs(point[0] - exact[0]), std::abs(point[1] - exact[1]));
            if (distance < error) {
                error = distance;
                nearest = index;
            }
        }
        CHECK(regression_checks::truth("global/Himmelblau/" + std::to_string(exact[0]), error <= controls.cluster_distance,
            fields({field("max_distance", error), field("cost", *result.samples[nearest].evaluation.cost),
                field("x", result.samples[nearest].point[0]), field("y", result.samples[nearest].point[1])})));
    }
}

void budgets_and_refusals() {
    const GlobalBox unit{{0.0, 0.0}, {1.0, 1.0}};
    auto controls = GlobalFitControls{GlobalSampler::Sobol, 7, 42, DifferentialEvolution{4, 2, 2.0, 0.0},
        3, 0.0, 3, 1, 30.0};
    const auto refusal = [](const Point& p) {
        if (p[0] == 0.5) return GlobalCost{0.0, ObservationStatus::ActionUnavailable, "manufactured refusal"};
        return constant(p);
    };
    const auto short_run = screen({0.0, 0.0}, unit, controls, refusal);
    CHECK(short_run.budget_stop == GlobalBudgetStop::Evaluations && short_run.screen_evaluations == 3);
    CHECK(short_run.de_status == GlobalDeStatus::InsufficientPopulation && short_run.de_requested_population == 4);
    CHECK(short_run.successful_screen_samples == 2 && short_run.generations.empty());
    CHECK(short_run.samples[1].point == Point({0.5, 0.5}));
    const auto& failure = short_run.samples[1].evaluation;
    CHECK(!failure.cost && failure.status == ObservationStatus::ActionUnavailable && failure.cause == "manufactured refusal");
    const std::vector<std::size_t> successful{2};
    CHECK(short_run.selected == successful);

    controls.screen_evaluation_budget = 13;
    // Reject all evolved points independently of completion order.
    std::atomic<unsigned> evaluations{0};
    const auto interrupted = global_screen({0.0, 0.0}, unit, controls, GlobalSearchClock::time_point::max(),
        [&](const Point& point) {
            if (++evaluations > 8) return GlobalCost{std::nullopt, ObservationStatus::DensityUnavailable, "failed evolved trial"};
            return refusal(point);
        }, 4);
    CHECK(interrupted.screen_evaluations == 13 && interrupted.budget_stop == GlobalBudgetStop::Evaluations);
    CHECK(interrupted.de_status == GlobalDeStatus::Stopped && interrupted.generations == std::vector<double>{0.0});
    CHECK(evaluations == 13 && interrupted.samples.size() == 13);
    for (std::size_t i = 8; i < interrupted.samples.size(); ++i) {
        const auto& trial = interrupted.samples[i];
        CHECK(trial.stage == GlobalSampleStage::Evolved && !trial.evaluation.cost);
        CHECK(trial.evaluation.status == ObservationStatus::DensityUnavailable && trial.evaluation.cause == "failed evolved trial");
    }
    CHECK(interrupted.selected.back() < 8);

    auto invalid = unit;
    invalid.second[1] = std::numeric_limits<double>::infinity();
    CHECK(recording_support::refusal([&] { (void)screen({0.0, 0.0}, invalid, controls, constant); }).find("coordinate 1") != std::string::npos);
    CHECK(recording_support::refusal([&] {
        (void)screen(Point(33, 0.0), {Point(33, 0.0), Point(33, 1.0)}, controls, constant);
    }).find("32-dimensional") != std::string::npos);
}

}  // namespace

int main(int argc, char** argv) {
    return recording_support::run(argc, argv, {
        {{"native.regression.global-samplers", "samplers"}, samplers},
        {{"native.regression.global-prefix", "prefix"}, sobol_prefix},
#if defined(__linux__) && defined(__GLIBCXX__)
        {{"native.regression.global-generation-deadline", "deadline"}, generation_deadline},
        {{"native.regression.global-generation-interrupt", "interrupt"}, generation_interrupt},
#endif
        {{"native.regression.global-de", "de"}, synchronous_generation},
        {{"native.regression.global-himmelblau", "himmelblau"}, himmelblau},
        {{"native.regression.global-budgets", "budgets"}, budgets_and_refusals},
    });
}
