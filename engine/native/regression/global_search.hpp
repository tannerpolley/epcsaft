#pragma once

#include "regression/fit.hpp"

#include <chrono>
#include <cstdint>

namespace epcsaft::regression {

enum class GlobalSampler { Sobol, LatinHypercube };

struct DifferentialEvolution final {
    DifferentialEvolution(std::size_t population, std::size_t generations, double differential_weight, double crossover)
        : population(population), generations(generations), differential_weight(differential_weight), crossover(crossover) {}
    std::size_t population, generations;
    double differential_weight, crossover;
};

struct GlobalFitControls final {
    GlobalFitControls(GlobalSampler sampler, std::size_t sample_count, std::uint64_t seed,
        std::optional<DifferentialEvolution> de, std::size_t polish_count, double cluster_distance,
        std::size_t screen_evaluation_budget, int maximum_iterations, double maximum_elapsed_time_seconds)
        : sampler(sampler), sample_count(sample_count), seed(seed), de(de), polish_count(polish_count),
          cluster_distance(cluster_distance), screen_evaluation_budget(screen_evaluation_budget),
          maximum_iterations(maximum_iterations), maximum_elapsed_time_seconds(maximum_elapsed_time_seconds) {}

    GlobalSampler sampler;
    std::size_t sample_count;
    std::uint64_t seed;
    std::optional<DifferentialEvolution> de;
    std::size_t polish_count;
    double cluster_distance;
    std::size_t screen_evaluation_budget;
    int maximum_iterations;
    double maximum_elapsed_time_seconds;
};

enum class GlobalSampleStage { Screened, Evolved };
enum class GlobalBudgetStop { None, Evaluations, Time };
enum class GlobalDeStatus { NotRequested, InsufficientPopulation, Completed, Stopped };

struct GlobalCost final {
    std::optional<double> cost;
    ObservationStatus status = ObservationStatus::Available;
    std::string cause;
};

struct GlobalSample final {
    std::vector<double> point;
    GlobalCost evaluation;
    GlobalSampleStage stage;
};

struct GlobalPolish final {
    std::optional<std::size_t> sample;
    bool declared_start;
    FitResult fit;
};

struct GlobalMinimum final {
    std::vector<std::size_t> members;  // indices into polished, in order of cost then index
    std::size_t best;
    double cost;
};

struct GlobalFitResult final {
    std::vector<GlobalSample> samples;
    std::vector<double> generations;  // population best cost after each completed generation
    GlobalDeStatus de_status = GlobalDeStatus::NotRequested;
    std::size_t de_requested_population = 0, successful_screen_samples = 0;
    std::vector<std::size_t> selected;  // indices into samples
    std::vector<GlobalPolish> polished;
    std::vector<GlobalMinimum> minima;
    std::optional<std::size_t> best;  // index into polished, including termination
    std::size_t screen_evaluations = 0, polish_evaluations = 0;
    GlobalBudgetStop budget_stop = GlobalBudgetStop::None;
    bool declared_start_guarantee_established = false;
};

using GlobalCostFunction = std::function<GlobalCost(const std::vector<double>&)>;
using GlobalSearchClock = std::chrono::steady_clock;
using GlobalBox = std::pair<std::vector<double>, std::vector<double>>;

// Private seam shared by the Engine fit driver and analytic native tests.
GlobalFitResult global_screen(const std::vector<double>& start, const GlobalBox& box, const GlobalFitControls& controls,
    GlobalSearchClock::time_point deadline, const GlobalCostFunction& cost, int workers = 1);
EPC_API GlobalFitResult global_fit(FitRequest request, const GlobalFitControls& controls);

}  // namespace epcsaft::regression
