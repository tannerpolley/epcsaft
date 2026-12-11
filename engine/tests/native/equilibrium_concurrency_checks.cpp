#include "regression_checks_shared.hpp"
#include "core/bitwise_equal.hpp"

#include <array>
#include <chrono>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <future>

namespace {
using namespace epcsaft;
using namespace epcsaft::equilibrium;
using Clock = std::chrono::steady_clock;

void concurrent_bubbles(unsigned repeats) {
    const HelmholtzModel model(properties_support::neutral_binary());
    constexpr std::size_t threads = 4, cases = 32;
    std::array<EquilibriumProblem, cases> problems;
    for (std::size_t i = 0; i < problems.size(); ++i)
        problems[i] = equilibrium_support::bubble_at(178.0 + 0.1 * double(i));
    const char* forced = std::getenv("EPCSAFT_IPOPT_LINEAR_SOLVER");
    const auto backend = forced && *forced ? linear_solver() : "dense";
    const std::vector<EquilibriumStart> starts(1);  // Enter Ipopt even if a neutral Newton shortcut is available.
    const auto solve = [&](std::size_t i) {
        auto batch = solve_equilibrium_starts(model, problems[i], starts, {});
        CHECK(batch.results.at(0));
        auto state = std::move(*batch.results.front());
        CHECK(state.success && state.requested_tolerance_met.value_or(false));
        CHECK(state.linear_solver == backend && state.ipopt_diagnostics && state.ipopt_diagnostics->callbacks > 0);
        return state;
    };
    std::array<EquilibriumResult, cases> serial, parallel;
    for (unsigned repeat = 0; repeat < repeats; ++repeat) {
        const auto serial_start = Clock::now();
        for (std::size_t i = 0; i < cases; ++i) serial[i] = solve(i);
        const auto serial_time = Clock::now() - serial_start;

        std::array<std::future<void>, threads> workers;
        std::promise<void> launch;
        const auto start = launch.get_future().share();
        const auto parallel_start = Clock::now();
        for (std::size_t t = 0; t < threads; ++t) {
            workers[t] = std::async(std::launch::async, [&, start, t] {
                start.get();
                for (std::size_t i = t; i < cases; i += threads) parallel[i] = solve(i);
            });
        }
        launch.set_value();
        for (auto& worker : workers) worker.get();
        const auto parallel_time = Clock::now() - parallel_start;

        const auto equal = [](double a, double b) {
            return std::isfinite(a) && std::memcmp(&a, &b, sizeof(a)) == 0;
        };
        for (std::size_t i = 0; i < cases; ++i) {
            const auto& a = serial[i];
            const auto& b = parallel[i];
            CHECK(a.solver_status == b.solver_status && a.topology_event == b.topology_event);
            CHECK(a.pressure && b.pressure && equal(*a.pressure, *b.pressure));
            CHECK(a.temperature && b.temperature && equal(*a.temperature, *b.temperature));
            for (const auto& [x, y] : {std::pair{&a.mole_fractions, &b.mole_fractions},
                     {&a.molar_densities, &b.molar_densities}, {&a.amounts, &b.amounts}, {&a.residuals, &b.residuals}}) {
                CHECK(x->size() == y->size() && std::equal(x->begin(), x->end(), y->begin(), equal));
            }
        }
        using Milliseconds = std::chrono::duration<double, std::milli>;
        const double serial_ms = Milliseconds(serial_time).count(), parallel_ms = Milliseconds(parallel_time).count();
        std::printf("%s: %zu bitwise-identical bubbles, %zu threads, serial %.3f ms, parallel %.3f ms, speedup %.3fx\n",
            backend.c_str(), cases, threads, serial_ms, parallel_ms, serial_ms / parallel_ms);
    }
}

void concurrent_spinodals() {
    const HelmholtzModel model(properties_support::neutral_binary());
    auto problem = equilibrium_support::bubble_at(250.0);
    problem.phases.resize(1);
    problem.spinodal.emplace();
    problem.spinodal->density_guess_mol_per_m3 = 4000.0;
    for (int k = 0; k <= 1000; ++k)
        problem.spinodal->density_nodes.push_back(100.0 * std::pow(200.0, k / 1000.0));
    const auto cell = compile_problem(model, problem);
    const auto serial = solve_compiled(cell);
    CHECK(serial.success && serial.spinodal);
    std::array<std::future<EquilibriumResult>, 8> workers;
    std::promise<void> launch;
    const auto ready = launch.get_future().share();
    for (auto& worker : workers)
        worker = std::async(std::launch::async, [&] { ready.wait(); return solve_compiled(cell); });
    launch.set_value();
    for (auto& worker : workers) {
        const auto state = worker.get();
        CHECK(state.success && state.spinodal && state.spinodal->search.evaluations == serial.spinodal->search.evaluations);
        CHECK(state.coordinates == serial.coordinates && state.pressure == serial.pressure);
    }
    std::printf("%s: 8 identical shared spinodal states, %zu scan evaluations each\n",
        linear_solver().c_str(), serial.spinodal->search.evaluations);
}

regression::FitRequest reacting_fit(std::size_t groups) {
    using namespace regression;
    FitRequest request;
    request.controls = regression_checks::budgeted_controls();
    request.parameters = properties_support::neutral_binary();
    request.coordinates.coordinates = {{{{ParameterFamily::Kij, {1, 2}}}, 0, 0.01, -0.1, 0.1, std::nullopt}};
    const HelmholtzModel model(request.parameters);
    for (std::size_t i = 0; i < groups; ++i) {
        auto problem = equilibrium_support::bubble_at(175.0 + 5.0 * double(i) / double(groups - 1));
        problem.reactions = {{"iso", {-1.0, 1.0}, std::nullopt, std::nullopt,
            ReactionLogPolynomial{-1.0, 0.0, 0.0, 0.0, 200.0, 150.0, 220.0, EOS_STANDARD_STATE_ID}, std::nullopt}};
        auto row = regression_checks::solved(ObservationKind::EquilibriumPressure, problem);
        const auto prediction = predict(model, row);
        CHECK(prediction.status == ObservationStatus::Available && prediction.value && prediction.solved);
        CHECK(prediction.solved->ipopt_diagnostics && prediction.solved->ipopt_diagnostics->callbacks > 0);
        row.observed = *prediction.value * 1.01;
        request.observations.push_back(std::move(row));
    }
    return request;
}

void concurrent_fits() {
    auto request = reacting_fit(8);
    request.controls.workers = 1;
    const auto serial = regression::fit(request);
    CHECK(serial.usable && serial.status == "converged" && serial.failures.empty());
    CHECK(serial.predictions.size() == request.observations.size() && serial.jacobian_evaluations > 0);
    for (const auto workers : {2, 4, 8}) {
        request.controls.workers = workers;
        const auto parallel = regression::fit(request);
        CHECK(parallel.usable && parallel.status == serial.status && parallel.statuses == serial.statuses);
        CHECK(parallel.failures.empty() && parallel.iterations == serial.iterations);
        CHECK(parallel.residual_evaluations == serial.residual_evaluations
            && parallel.jacobian_evaluations == serial.jacobian_evaluations);
        CHECK(core::bitwise_equal(parallel.physical, serial.physical));
        CHECK(core::bitwise_equal(parallel.predictions, serial.predictions));
        CHECK(core::bitwise_equal(parallel.residuals, serial.residuals));
        CHECK(core::bitwise_equal(parallel.optimizer_jacobian, serial.optimizer_jacobian));
    }
    std::printf("8 reacting equilibrium state groups bitwise identical with 1/2/4/8 fit workers\n");
}

void nested_minimax() {
    using namespace regression;
    auto request = reacting_fit(2);
    request.minimax.emplace();
    request.minimax->targets = {0, 1};
    request.minimax->q = 0.01;
    request.minimax->tolerance = 1e-8;
    request.minimax->activity_distance = 1e-6;
    request.minimax->margin = 0.1;

    core::Capture capture;
    const auto fit = fit_minimax(request);
    const auto& spans = capture.trace().spans;
    std::size_t nested = 0;
    for (const auto& span : spans) {
        if (std::string_view(span.name) != "ipopt_optimize") continue;
        for (auto parent = span.parent; parent; parent = spans[*parent].parent) {
            if (std::string_view(spans[*parent].name) != "ipopt_optimize") continue;
            ++nested;
            break;
        }
    }
    std::printf("%s: minimax status %s (%s), %zu nested Ipopt solves\n",
        linear_solver().c_str(), fit.status.c_str(), fit.message.c_str(), nested);
    CHECK(nested > 0 && fit.minimax && fit.minimax->linear_solver == linear_solver());
    CHECK(fit.minimax->feasible && fit.minimax->stationary);
}
}  // namespace

int main(int argc, char** argv) {
    concurrent_bubbles(argc > 1 ? std::stoul(argv[1]) : 1);
    nested_minimax();
    concurrent_spinodals();
    concurrent_fits();
}
