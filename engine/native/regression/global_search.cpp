#include "regression/global_search.hpp"

#include "core/trace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <stdexcept>
#include <utility>

namespace epcsaft::regression {
namespace {

using Clock = GlobalSearchClock;
using Random = std::mt19937_64;
using Point = std::vector<double>;

void require(bool condition, const char* message) {
    if (!condition) throw std::invalid_argument(message);
}

struct DirectionSeed {
    std::size_t degree;
    unsigned polynomial;
    std::array<unsigned, 7> initial;
};

// Dimensions 2 through 32 of Joe and Kuo's new-joe-kuo-6.21201.
// https://web.maths.unsw.edu.au/~fkuo/sobol/
//
// Copyright(c) 2008, Frances Y. Kuo and Stephen Joe
// All rights reserved.
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
//     * Redistributions of source code must retain the above copyright
//       notice, this list of conditions and the following disclaimer.
//
//     * Redistributions in binary form must reproduce the above copyright
//       notice, this list of conditions and the following disclaimer in the
//       documentation and/or other materials provided with the distribution.
//
//     * Neither the names of the copyright holders nor the names of the
//       University of New South Wales and the University of Waikato
//       and its contributors may be used to endorse or promote products derived
//       from this software without specific prior written permission.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS ``AS IS'' AND ANY
// EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
// WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
// DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDERS BE LIABLE FOR ANY
// DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
// (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
// LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
// ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
// (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
// SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

constexpr std::array<DirectionSeed, 31> direction_seeds{{
    {1, 0, {1}},
    {2, 1, {1, 3}},
    {3, 1, {1, 3, 1}},
    {3, 2, {1, 1, 1}},
    {4, 1, {1, 1, 3, 3}},
    {4, 4, {1, 3, 5, 13}},
    {5, 2, {1, 1, 5, 5, 17}},
    {5, 4, {1, 1, 5, 5, 5}},
    {5, 7, {1, 1, 7, 11, 19}},
    {5, 11, {1, 1, 5, 1, 1}},
    {5, 13, {1, 1, 1, 3, 11}},
    {5, 14, {1, 3, 5, 5, 31}},
    {6, 1, {1, 3, 3, 9, 7, 49}},
    {6, 13, {1, 1, 1, 15, 21, 21}},
    {6, 16, {1, 3, 1, 13, 27, 49}},
    {6, 19, {1, 1, 1, 15, 7, 5}},
    {6, 22, {1, 3, 1, 15, 13, 25}},
    {6, 25, {1, 1, 5, 5, 19, 61}},
    {7, 1, {1, 3, 7, 11, 23, 15, 103}},
    {7, 4, {1, 3, 7, 13, 13, 15, 69}},
    {7, 7, {1, 1, 3, 13, 7, 35, 63}},
    {7, 8, {1, 3, 5, 9, 1, 25, 53}},
    {7, 14, {1, 3, 1, 13, 9, 35, 107}},
    {7, 19, {1, 3, 1, 5, 27, 61, 31}},
    {7, 21, {1, 1, 5, 11, 19, 41, 61}},
    {7, 28, {1, 3, 5, 3, 3, 13, 69}},
    {7, 31, {1, 1, 7, 13, 1, 19, 1}},
    {7, 32, {1, 3, 7, 5, 13, 19, 59}},
    {7, 37, {1, 1, 3, 9, 25, 29, 41}},
    {7, 41, {1, 3, 5, 13, 23, 1, 55}},
    {7, 42, {1, 3, 7, 3, 13, 59, 17}},
}};

using Directions = std::array<std::uint64_t, 64>;

std::vector<Directions> sobol_directions(std::size_t dimensions) {
    std::vector<Directions> directions(dimensions);
    for (std::size_t j = 0; j < 64; ++j) directions[0][j] = std::uint64_t{1} << (63 - j);
    for (std::size_t d = 1; d < dimensions; ++d) {
        const auto& [degree, polynomial, initial] = direction_seeds[d - 1];
        auto& axis = directions[d];
        for (std::size_t j = 0; j < degree; ++j) axis[j] = std::uint64_t{initial[j]} << (63 - j);
        for (std::size_t j = degree; j < 64; ++j) {
            axis[j] = axis[j - degree] ^ (axis[j - degree] >> degree);
            for (std::size_t k = 1; k < degree; ++k)
                if ((polynomial >> (degree - 1 - k)) & 1u) axis[j] ^= axis[j - k];
        }
    }
    return directions;
}

double unit_real(std::uint64_t bits) { return static_cast<double>(bits >> 11) * 0x1.0p-53; }

std::size_t integer(Random& random, std::size_t count) {
    const auto bound = static_cast<std::uint64_t>(count);
    const auto reject_below = (std::uint64_t{0} - bound) % bound;
    auto bits = random();
    while (bits < reject_below) bits = random();
    return bits % bound;
}

double in_box(double lower, double upper, double fraction) {
    const auto span = upper - lower;
    if (!std::isfinite(span)) return (1.0 - fraction) * lower + fraction * upper;
    return std::clamp(lower + fraction * span, lower, upper);
}

void validate_screen(const GlobalFitControls& controls) {
    require(controls.sampler == GlobalSampler::Sobol || controls.sampler == GlobalSampler::LatinHypercube,
        "global fit needs a Sobol or LatinHypercube sampler");
    require(std::isfinite(controls.cluster_distance) && controls.cluster_distance >= 0.0,
        "global fit cluster_distance must be finite and nonnegative");
    if (!controls.de) return;
    const auto& de = *controls.de;
    require(de.population >= 4, "global fit DE population must be at least 4");
    constexpr double max_differential_weight = 2.0;
    require(de.differential_weight > 0.0 && de.differential_weight <= max_differential_weight,
        "global fit DE differential_weight must be in (0, 2]");
    require(de.crossover >= 0.0 && de.crossover <= 1.0, "global fit DE crossover must be in [0, 1]");
}

void validate_box(const Point& start, const GlobalBox& box, GlobalSampler sampler) {
    require(!start.empty() && box.first.size() == start.size() && box.second.size() == start.size(),
        "global fit needs a complete nonempty optimizer box");
    for (std::size_t i = 0; i < start.size(); ++i) {
        const auto lower = box.first[i], upper = box.second[i];
        if (!(std::isfinite(lower) && std::isfinite(upper) && lower <= upper))
            throw std::invalid_argument("global fit requires finite ordered bounds on optimizer coordinate " + std::to_string(i));
        if (!(start[i] >= lower && start[i] <= upper))
            throw std::invalid_argument("global fit declared start outside bounds on optimizer coordinate " + std::to_string(i));
    }
    require(sampler != GlobalSampler::Sobol || start.size() <= direction_seeds.size() + 1,
        "global fit Sobol dimension exceeds the embedded 32-dimensional table");
}

bool close(const Point& a, const Point& b, double distance) {
    return std::equal(a.begin(), a.end(), b.begin(),
        [distance](double x, double y) { return std::abs(x - y) <= distance; });
}

class Screen final {
public:
    Screen(const GlobalBox& box, const GlobalFitControls& controls,
        Clock::time_point deadline, const GlobalCostFunction& evaluate, int workers)
        : box_(box), controls_(controls), deadline_(deadline), evaluate_(evaluate), workers_(workers), random_(controls.seed) {}

    GlobalFitResult run(const Point& start) {
        if (record({start}, GlobalSampleStage::Screened)) {
            if (controls_.sampler == GlobalSampler::Sobol) sobol();
            else latin_hypercube();
        }
        auto successful = ranked();
        result_.successful_screen_samples = successful.size();
        if (controls_.de) {
            const auto screened = result_.samples.size();
            evolve(successful, *controls_.de);
            if (result_.samples.size() != screened && time_left()) successful = ranked();
        }
        select(successful);
        return std::move(result_);
    }

private:
    bool time_left() {
        if (Clock::now() < deadline_) return true;
        result_.budget_stop = GlobalBudgetStop::Time;
        return false;
    }

    bool can_evaluate() {
        if (!time_left()) return false;
        if (result_.screen_evaluations < controls_.screen_evaluation_budget) return true;
        result_.budget_stop = GlobalBudgetStop::Evaluations;
        return false;
    }

    bool record(std::vector<Point> points, GlobalSampleStage stage) {
        if (!can_evaluate()) return false;
        const auto first = result_.samples.size();
        const auto count = std::min(points.size(), controls_.screen_evaluation_budget - first);
        result_.samples.resize(first + count);
        const auto batch = stage == GlobalSampleStage::Screened ? FitBatch::Screen : FitBatch::Evolution;
        const auto attempted = run_fit_candidates(batch, count, workers_, deadline_, [&](std::size_t i) {
            auto value = evaluate_(points[i]);
            if (value.status != ObservationStatus::Available) value.cost.reset();
            else if (!value.cost || !std::isfinite(*value.cost))
                value = {std::nullopt, ObservationStatus::Nonfinite, "screen objective is unavailable or nonfinite"};
            result_.samples[first + i] = {std::move(points[i]), std::move(value), stage};
        });
        result_.samples.resize(first + attempted);
        result_.screen_evaluations = result_.samples.size();
        if (time_left() && count < points.size()) result_.budget_stop = GlobalBudgetStop::Evaluations;
        return attempted == points.size();
    }

    // Bound the work between host polls without acquiring the Python GIL for every draw.
    bool generating(std::size_t index) {
        if (index % 64 == 0) check_fit_interrupt();
        return time_left();
    }

    void sobol() {
        constexpr std::size_t batch_size = 256;
        const auto directions = sobol_directions(box_.first.size());
        std::vector<std::uint64_t> state(directions.size());
        std::size_t generated = 0;
        while (generated < controls_.sample_count && can_evaluate()) {
            const auto count = std::min({batch_size, controls_.sample_count - generated,
                controls_.screen_evaluation_budget - result_.screen_evaluations});
            std::vector<Point> points;
            points.reserve(count);
            for (std::size_t i = 0; i < count; ++i) {
                if (!generating(i)) return;
                std::size_t column = 0;
                for (auto bits = ++generated; (bits & 1u) == 0; bits >>= 1) ++column;
                auto& point = points.emplace_back(state.size());
                for (std::size_t d = 0; d < state.size(); ++d) {
                    state[d] ^= directions[d][column];
                    point[d] = in_box(box_.first[d], box_.second[d], unit_real(state[d]));
                }
            }
            if (!record(std::move(points), GlobalSampleStage::Screened)) return;
        }
    }

    void latin_hypercube() {
        const auto count = controls_.sample_count;
        if (!count || !can_evaluate()) return;
        const auto planned = std::min(count, controls_.screen_evaluation_budget - result_.screen_evaluations);
        std::vector<Point> points;
        std::vector<std::size_t> permutation;
        permutation.reserve(count);
        for (std::size_t d = 0; d < box_.first.size(); ++d) {
            permutation.clear();
            for (std::size_t i = 0; i < count; ++i) {
                if (!generating(i)) return;
                permutation.push_back(i);
            }
            for (std::size_t i = count; i > 1; --i) {
                if (!generating(i)) return;
                std::swap(permutation[i - 1], permutation[integer(random_, i)]);
            }
            for (std::size_t i = 0; i < planned; ++i) {
                if (!generating(i)) return;
                if (d == 0) points.emplace_back(box_.first.size());
                const double stratum = (static_cast<double>(permutation[i]) + 0.5) / static_cast<double>(count);
                points[i][d] = in_box(box_.first[d], box_.second[d], stratum);
            }
        }
        record(std::move(points), GlobalSampleStage::Screened);
        if (planned < count) can_evaluate();  // The omitted points still belong to the declared design.
    }

    std::vector<std::size_t> ranked() const {
        std::vector<std::size_t> indices;
        for (std::size_t i = 0; i < result_.samples.size(); ++i)
            if (sample_cost(i)) indices.push_back(i);
        std::sort(indices.begin(), indices.end(), [&](std::size_t a, std::size_t b) {
            return std::pair{*sample_cost(a), a} < std::pair{*sample_cost(b), b};
        });
        return indices;
    }

    const std::optional<double>& sample_cost(std::size_t i) const { return result_.samples[i].evaluation.cost; }

    Point make_trial(const std::vector<std::size_t>& population, std::size_t target, const DifferentialEvolution& de) {
        std::array<std::size_t, 4> indices{target};
        for (std::size_t i = 1; i < indices.size(); ++i) {
            const auto end = indices.begin() + i;
            do indices[i] = integer(random_, population.size());
            while (std::find(indices.begin(), end, indices[i]) != end);
        }
        const auto& parent = result_.samples[population[target]].point;
        const auto& a = result_.samples[population[indices[1]]].point;
        const auto& b = result_.samples[population[indices[2]]].point;
        const auto& c = result_.samples[population[indices[3]]].point;
        Point trial = parent;
        const auto forced = integer(random_, trial.size());
        for (std::size_t d = 0; d < trial.size(); ++d) {
            const auto draw = unit_real(random_());
            if (d != forced && draw >= de.crossover) continue;
            const double mutant = a[d] + de.differential_weight * (b[d] - c[d]);
            const double lower = box_.first[d], upper = box_.second[d];
            trial[d] = mutant < lower ? in_box(lower, parent[d], 0.5)
                : mutant > upper ? in_box(parent[d], upper, 0.5) : mutant;
        }
        return trial;
    }

    void evolve(const std::vector<std::size_t>& successful, const DifferentialEvolution& de) {
        result_.de_requested_population = de.population;
        if (successful.size() < de.population) {
            result_.de_status = GlobalDeStatus::InsufficientPopulation;
            return;
        }
        std::vector<std::size_t> population(successful.begin(), successful.begin() + de.population);
        result_.de_status = GlobalDeStatus::Stopped;
        for (std::size_t generation = 0; generation < de.generations; ++generation) {
            if (!can_evaluate()) return;
            std::vector<Point> trials;
            for (std::size_t target = 0; target < population.size(); ++target) {
                if (!generating(target)) return;
                trials.push_back(make_trial(population, target, de));
            }
            const auto first = result_.samples.size();
            if (!record(std::move(trials), GlobalSampleStage::Evolved)) return;
            double best = std::numeric_limits<double>::infinity();
            for (std::size_t target = 0; target < population.size(); ++target) {
                const auto index = first + target;
                if (sample_cost(index) && *sample_cost(index) <= *sample_cost(population[target])) population[target] = index;
                best = std::min(best, *sample_cost(population[target]));
            }
            result_.generations.push_back(best);
        }
        result_.de_status = GlobalDeStatus::Completed;
    }

    void select(const std::vector<std::size_t>& ranked_points) {
        if (controls_.polish_count == 0 || !time_left()) return;
        for (const auto index : ranked_points) {
            if (!time_left()) break;
            const auto& point = result_.samples[index].point;
            if (point == result_.samples.front().point) continue;  // Already reserved outside K.
            if (std::none_of(result_.selected.begin(), result_.selected.end(), [&](std::size_t prior) {
                return close(point, result_.samples[prior].point, controls_.cluster_distance);
            })) {
                result_.selected.push_back(index);
                if (result_.selected.size() == controls_.polish_count) break;
            }
        }
    }

    const GlobalBox& box_;
    const GlobalFitControls& controls_;
    Clock::time_point deadline_;
    const GlobalCostFunction& evaluate_;
    int workers_;
    Random random_;
    GlobalFitResult result_;
};

Point polished_point(const FitResult& fit) {
    auto point = fit.optimizer;
    if (fit.reconciliation) {
        const auto& corrections = fit.reconciliation->corrections;
        point.insert(point.end(), corrections.begin(), corrections.end());
    }
    return point;
}

void summarize_polishes(GlobalFitResult& result, double distance) {
    std::vector<std::size_t> settled;
    for (std::size_t i = 0; i < result.polished.size(); ++i) {
        const auto& fit = result.polished[i].fit;
        if (!fit.usable || !std::isfinite(fit.final_cost)) continue;
        if (!result.best || fit.final_cost < result.polished[*result.best].fit.final_cost) result.best = i;
        if (fit.settled()) settled.push_back(i);
    }
    std::sort(settled.begin(), settled.end(), [&](std::size_t a, std::size_t b) {
        return std::pair{result.polished[a].fit.final_cost, a} < std::pair{result.polished[b].fit.final_cost, b};
    });
    std::vector<Point> representatives;
    for (const auto i : settled) {
        auto point = polished_point(result.polished[i].fit);
        const auto representative = std::find_if(representatives.begin(), representatives.end(),
            [&](const auto& prior) { return close(point, prior, distance); });
        if (representative != representatives.end()) result.minima[representative - representatives.begin()].members.push_back(i);
        else {
            representatives.push_back(std::move(point));
            result.minima.push_back({{i}, i, result.polished[i].fit.final_cost});
        }
    }
}

}  // namespace

GlobalFitResult global_screen(const Point& start, const GlobalBox& box, const GlobalFitControls& controls,
    Clock::time_point deadline, const GlobalCostFunction& cost, int workers) {
    validate_screen(controls);
    validate_box(start, box, controls.sampler);
    return Screen(box, controls, deadline, cost, workers).run(start);
}

GlobalFitResult global_fit(FitRequest request, const GlobalFitControls& controls) {
    core::Scope scope("global_fit");
    require(std::isfinite(controls.maximum_elapsed_time_seconds) && controls.maximum_elapsed_time_seconds > 0.0,
        "global fit maximum_elapsed_time_seconds must be finite and positive");
    require(!request.minimax, "global fit refuses minimax");
    const auto deadline = fit_deadline_after(controls.maximum_elapsed_time_seconds);
    request.evaluation_deadline = deadline;
    request.controls.maximum_iterations = controls.maximum_iterations;
    request.controls.maximum_elapsed_time_seconds = controls.maximum_elapsed_time_seconds;

    const auto workers = std::exchange(request.controls.workers, 1);
    FitPointEvaluator chart(request, deadline);
    auto result = global_screen(chart.declared_start(), chart.bounds(), controls, deadline, [&](const Point& point) {
        FitPointEvaluator evaluator(request, deadline);
        auto value = evaluator.evaluate(point, false);
        if (value.failure) return GlobalCost{std::nullopt, value.failure->status, std::move(value.failure->message)};
        if (value.outside_bounds) return GlobalCost{std::nullopt, ObservationStatus::InadmissibleTrial, "point outside bounds"};
        return GlobalCost{value.cost, ObservationStatus::Available, {}};
    }, workers);

    const auto polish = [&](std::size_t sample, bool declared) {
        auto fit = fit_from_start(request, declared ? nullptr : &result.samples[sample].point, deadline);
        return GlobalPolish{result.samples.empty() ? std::nullopt : std::optional{sample}, declared, std::move(fit)};
    };
    if (Clock::now() < deadline) {
        result.polished.push_back(polish(0, true));
        if (Clock::now() < deadline) {
            result.declared_start_guarantee_established = result.polished.front().fit.usable;
            result.polished.resize(1 + result.selected.size());
            const auto attempted = run_fit_candidates(FitBatch::Polish, result.selected.size(), workers, deadline,
                [&](std::size_t i) { result.polished[i + 1] = polish(result.selected[i], false); });
            result.polished.resize(1 + attempted);
        }
    }
    for (const auto& record : result.polished)
        result.polish_evaluations += record.fit.residual_evaluations + record.fit.jacobian_evaluations;
    summarize_polishes(result, controls.cluster_distance);
    if (Clock::now() >= deadline) result.budget_stop = GlobalBudgetStop::Time;
    return result;
}

}  // namespace epcsaft::regression
