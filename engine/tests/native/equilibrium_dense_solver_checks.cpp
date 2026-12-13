#include "core/bitwise_equal.hpp"
#include "equilibrium/dense_kkt_solver.hpp"
#include "equilibrium/ipopt.hpp"
#include "equilibrium_checks_shared.hpp"
#include "surface/parameter_builder.hpp"

#include <array>
#include <filesystem>
#include <fstream>
#include <string_view>

namespace {
using namespace epcsaft;
using namespace epcsaft::equilibrium;
using Ipopt::Index;

void factorization_contract() {
    DenseKktSolver solver;
    CHECK(solver.MatrixFormat() == DenseKktSolver::Triplet_Format && solver.ProvidesInertia());
    const Index rows[] = {1, 2, 2, 2}, cols[] = {1, 1, 1, 2};
    CHECK(solver.InitializeStructure(2, 4, rows, cols) == Ipopt::SYMSOLVER_SUCCESS);
    const auto matrix = [&](const std::array<double, 4>& entries) {
        std::copy(entries.begin(), entries.end(), solver.GetValuesArrayPtr());
    };

    matrix({0, 0.25, 0.75, 0});
    double rhs[] = {4, -3};
    CHECK(solver.MultiSolve(true, rows, cols, 1, rhs, true, 1) == Ipopt::SYMSOLVER_SUCCESS);
    CHECK(solver.NumberOfNegEVals() == 1 && rhs[0] == -3 && rhs[1] == 4);
    CHECK(solver.MultiSolve(false, rows, cols, 1, rhs, true, 0) == Ipopt::SYMSOLVER_WRONG_INERTIA);
    CHECK(solver.work().factorizations == 1 && rhs[0] == -3 && rhs[1] == 4);

    matrix({4, 0, 1, 0.25});
    CHECK(solver.MultiSolve(true, rows, cols, 1, rhs, false, 0) == Ipopt::SYMSOLVER_SINGULAR);
    CHECK(solver.MultiSolve(false, rows, cols, 1, rhs, false, 0) == Ipopt::SYMSOLVER_FATAL_ERROR);

    matrix({4e16, 0, 0, -9e-16});
    rhs[0] = 4e16;
    rhs[1] = -18e-16;
    CHECK(solver.MultiSolve(true, rows, cols, 1, rhs, true, 1) == Ipopt::SYMSOLVER_SUCCESS);
    const auto count = solver.work().factorizations;
    const auto near = [](double a, double b) { return std::abs(a - b) <= 8 * std::numeric_limits<double>::epsilon(); };
    CHECK(near(rhs[0], 1) && near(rhs[1], 2));
    double multiple_rhs[] = {12e16, 9e-16, -8e16, -36e-16};
    CHECK(solver.MultiSolve(false, rows, cols, 2, multiple_rhs, true, 1) == Ipopt::SYMSOLVER_SUCCESS);
    CHECK(near(multiple_rhs[0], 3) && near(multiple_rhs[1], -1) && near(multiple_rhs[2], -2) && near(multiple_rhs[3], 4));
    CHECK(solver.work().factorizations == count);
    std::printf("2x2 block pivot inertia 1, inertia mismatch, exact singularity, duplicate accumulation and multi-RHS reuse passed\n");
}

void trace_row_contract() {
    DenseKktSolver solver;
    const Index rows[] = {1, 2, 3, 3}, cols[] = {1, 2, 2, 3};
    CHECK(solver.InitializeStructure(3, 4, rows, cols) == Ipopt::SYMSOLVER_SUCCESS);
    const double original[][3] = {{1, 0, 0}, {0, 2e-20, 1e-20}, {0, 1e-20, 0}};
    const double triplets[] = {1, 2e-20, 1e-20, 0};
    std::copy(std::begin(triplets), std::end(triplets), solver.GetValuesArrayPtr());
    const std::array<double, 3> rhs{1, 5e-20, 2e-20};
    auto x = rhs;
    CHECK(solver.MultiSolve(true, rows, cols, 1, x.data(), true, 1) == Ipopt::SYMSOLVER_SUCCESS);
    double worst = 0;
    for (std::size_t i = 0; i < rhs.size(); ++i) {
        double residual = -rhs[i];
        double scale = std::abs(rhs[i]);
        for (std::size_t j = 0; j < rhs.size(); ++j) {
            const double term = original[i][j] * x[j];
            residual += term;
            scale += std::abs(term);
        }
        CHECK(std::isfinite(residual));
        worst = std::max(worst, std::abs(residual) / scale);
    }
    std::printf("trace KKT: maximum row-scaled residual %.17g\n", worst);
    CHECK(worst <= 8 * std::numeric_limits<double>::epsilon());
}

void small_pivot_contract() {
    DenseKktSolver solver;
    const Index rows[] = {1, 2, 2, 3, 3}, cols[] = {1, 1, 2, 2, 3};
    CHECK(solver.InitializeStructure(3, 5, rows, cols) == Ipopt::SYMSOLVER_SUCCESS);
    // Unit row maxima preserve the negative Schur pivot -coupling^2 after scaling.
    constexpr double coupling = 1e-9;
    const double triplets[] = {1, 1, 1, coupling, 1};
    std::copy(std::begin(triplets), std::end(triplets), solver.GetValuesArrayPtr());
    double x[] = {0, 0, -coupling};
    CHECK(solver.MultiSolve(true, rows, cols, 1, x, true, 1) == Ipopt::SYMSOLVER_SUCCESS);
    CHECK(solver.NumberOfNegEVals() == 1);
    constexpr double roundoff = 8 * std::numeric_limits<double>::epsilon();
    const double first_row = x[0] + x[1];
    CHECK(std::abs(first_row) <= roundoff);
    CHECK(std::abs(first_row + coupling * x[2]) <= roundoff);
    CHECK(std::abs(coupling * x[1] + x[2] + coupling) <= roundoff * coupling);
}

void select(const char* name, const char* value) {
#ifdef _WIN32
    CHECK(_putenv_s(name, value ? value : "") == 0);
#else
    CHECK((value ? setenv(name, value, 1) : unsetenv(name)) == 0);
#endif
}

struct BubbleOutcome {
    EquilibriumResult state;
    std::size_t factorizations = 0, dimension = 0;
    std::vector<double> options;
    bool recovered = false;
};

BubbleOutcome observe_bubble(const HelmholtzModel& model, const EquilibriumProblem& bubble) {
    core::Capture capture(true);
    BubbleOutcome out;
    out.state = solve_equilibrium(model, bubble);
    for (const auto& event : capture.trace().events) {
        if (std::string_view(event.name) == "dense_kkt_factorizations") {
            out.factorizations += event.values.at(0);
            out.dimension = std::max(out.dimension, static_cast<std::size_t>(event.values.at(1)));
        }
        if (std::string_view(event.name) == "ipopt_backend_options" && out.options.empty()) out.options = event.values;
    }
    out.recovered = std::any_of(capture.trace().spans.begin(), capture.trace().spans.end(),
        [](const auto& span) { return std::string_view(span.name) == "equilibrium_recovery"; });
    const auto& r = out.state;
    std::printf("%s: P=%.17g Pa, rows=%.17g, %zu / %zu / %zu iterations/evaluations/Hessians, "
        "%zu dense factorizations (max dimension %zu), recovery=%d, %s: %s\n",
        r.linear_solver.c_str(), r.pressure.value_or(NAN), r.convergence.residual,
        r.iterations, r.evaluations, r.hessian_calls, out.factorizations, out.dimension, out.recovered,
        r.solver_status.c_str(), r.message.c_str());
    if (!out.options.empty())
        std::printf("bound_relax_factor=%.17g, recalc_y=%.0f, adaptive mu=%.0f\n",
            out.options.at(0), out.options.at(1), out.options.at(2));
    if (r.first_numerical_failure) std::printf("first failure: %s (residual %.17g)\n",
        r.first_numerical_failure->cause.c_str(), r.first_numerical_failure->residual);
    return out;
}

struct OptionsFile {
    const std::filesystem::path path;
    ~OptionsFile() {
        std::error_code ignored;
        std::filesystem::remove(path, ignored);
    }
    void write(const char* text) const {
        std::ofstream output(path);
        output << text;
        CHECK(output.good());
    }
};

constexpr char solver_env[] = "EPCSAFT_IPOPT_LINEAR_SOLVER", file_env[] = "EPCSAFT_IPOPT_OPTIONS_FILE";

void bubble_dispatch(const std::filesystem::path& scratch) {
#include "fixtures/mdea-411-bubble.inc"
    bubble.temperature = FreeValue::fixed(313.15);
    bubble.feed.values = {1.3, 10.76470588235294, 0, 0, 0, 0, 1, 0};
    const auto compiled = compile_problem(model, bubble);
    const double tolerance = bubble.solver_options.value(policy::row);
    const auto check = [&](const EquilibriumResult& state) {
        CHECK(state.has_state() && state.pressure && state.requested_tolerance_met.value_or(false));
        CHECK(state.ipopt_diagnostics && state.ipopt_diagnostics->callbacks > 0);
        CHECK(state.convergence.residual <= tolerance && compiled.classified_residual_norm(state.coordinates) <= tolerance);
        CHECK(std::abs(*state.pressure / 10975251.728482163 - 1) <= tolerance);
        CHECK(state.topology_event == TopologyEvent::None && state.amounts[0] > 0 && state.amounts[1] == 0);
    };

    select(solver_env, nullptr);
    select(file_env, nullptr);
    const auto crossover = policy::EQUILIBRIUM_DENSE_KKT_MAX_DIMENSION;
    const auto fallback = linear_solver();
    CHECK(fallback == "mumps" || fallback == "ma57");
    CHECK(select_ipopt_linear_solver(nullptr, crossover) == "dense");
    CHECK(select_ipopt_linear_solver(nullptr, crossover + 1) == fallback);
    const auto dense = observe_bubble(model, bubble);
    CHECK(dense.state.linear_solver == "dense" && dense.factorizations > 0 && dense.dimension > 0);
    CHECK((dense.options == std::vector<double>{1e-12, 0, 0}));
    check(dense.state);

    const OptionsFile options{scratch / "equilibrium-dense-override.opt"};
    options.write("linear_solver mumps\n");
    select(file_env, options.path.string().c_str());
    select(solver_env, "dense");
    const auto sparse = observe_bubble(model, bubble);
    CHECK(sparse.state.linear_solver == "mumps" && sparse.factorizations == 0);
    CHECK(sparse.options == dense.options);
    check(sparse.state);
    CHECK(std::abs(*dense.state.pressure / *sparse.state.pressure - 1) <= 1e-10);

    const auto check_conflict = [&](const char* text, const char* expected) {
        options.write(text);
        core::Capture capture(true);
        const auto cause = recording_support::refusal([&] { (void)solve_equilibrium(model, bubble); });
        CHECK(cause.find(expected) != std::string::npos);
        CHECK(std::none_of(capture.trace().spans.begin(), capture.trace().spans.end(),
            [](const auto& span) { return std::string_view(span.name) == "ipopt_optimize"; }));
    };
    check_conflict("linear_system_scaling mc19\n", "dense KKT solver requires linear_system_scaling=none");
    const Ipopt::SmartPtr<Ipopt::IpoptApplication> app = ::IpoptApplicationFactory();
    if (Ipopt::IsValid(app->RegOptions()->GetOption("ma57_automatic_scaling")))
        check_conflict("linear_solver mumps\nma57_automatic_scaling yes\n", "ma57_automatic_scaling requires MA57");
    select(file_env, nullptr);
}

void check_selected_endpoint() {
    select(solver_env, "dense");
    select(file_env, nullptr);
    const HelmholtzModel model(properties_support::neutral_binary());
    auto problem = equilibrium_support::bubble_at(265.95);
    problem.pressure = FreeValue::variable(7e6);
    const auto c = compile_problem(model, problem);
    // The internal target is admitted at double precision. Exhaust the refinement
    // allowance after one evaluation and retain that same endpoint and its estimate.
    auto original = solve_compiled(c);
    CHECK(original.has_state());
    const auto estimate = equilibrium_numerical_estimates(c, original);
    CHECK(estimate.physical_radius > policy::MIXTURE_FORWARD_ERROR.value);
    auto work = DriverLimits::recovery_allowance(std::chrono::steady_clock::time_point::max(), 10);
    work.evaluation_cap = 1;
    core::Scope scope("refinement-limit");
    const auto retained = refine_selected_endpoint(c, original, scope, &work);
    CHECK(retained.has_state() && retained.coordinates == original.coordinates && retained.numerical_estimates);
    CHECK(retained.numerical_estimates->physical_radius == estimate.physical_radius);
    CHECK(retained.linear_solve_diagnostics && !retained.linear_solve_diagnostics->reason.empty());
    CHECK(work.evaluations == 1 && retained.evaluations == original.evaluations + work.evaluations);
    CHECK(retained.iterations == original.iterations + work.consumed);

    const auto check_rows = [&](const EquilibriumResult& refined, const std::vector<double>& duals) {
        CHECK(refined.has_state() && refined.numerical_estimates && refined.numerical_estimates->cause.empty());
        CHECK(refined.numerical_estimates->physical_radius <= policy::MIXTURE_FORWARD_ERROR.value);
        CHECK(refined.numerical_estimates->precision_bits == std::numeric_limits<WiderScalar>::digits);
        CHECK(refined.residuals.size() == c.rows.size() && refined.constraint_multipliers.size() == c.rows.size());
        CHECK(core::bitwise_equal(refined.constraint_multipliers, duals));
        CHECK(c.classified_residual_norm(refined.coordinates) <= problem.solver_options.value(policy::row));
    };
    // The optimizer's equality multipliers survive both direct and recovered selection.
    check_rows(solve_equilibrium(model, problem), original.constraint_multipliers);
    auto low = problem;
    low.pressure = FreeValue::variable(1e5);
    const auto recovered = solve_compiled(compile_problem(model, low), {}, nullptr, nullptr, {}, true);
    CHECK(recovered.has_state() && recovered.ipopt_diagnostics);
    check_rows(solve_equilibrium(model, low), recovered.constraint_multipliers);

    core::Capture capture(true);
    const auto selected = solve_equilibrium(model, problem, original);
    CHECK(selected.attempt == Attempt::Newton);
    check_rows(selected, std::vector<double>(c.rows.size()));
    CHECK(std::count_if(capture.trace().events.begin(), capture.trace().events.end(), [](const auto& event) {
        return std::string_view(event.name) == "mixture_precision_activate";
    }) == 1);
}

void check_full_correction() {
    const HelmholtzModel model(properties_support::neutral_binary());
    for (double temperature : {264.0, 265.5}) {
        auto problem = equilibrium_support::bubble_at(temperature);
        problem.pressure = FreeValue::variable(3e6);
        const auto c = compile_problem(model, problem);
        const auto start = solve_equilibrium(model, problem);
        CHECK(start.has_state());
        const auto allowance = [] {
            return DriverLimits{static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value),
                std::chrono::steady_clock::time_point::max()};
        };
        auto work = allowance();
        std::vector<double> seed, full;
        work.admit = [&](const PhasePoint& at) -> std::optional<std::string> {
            if (seed.empty()) seed = at.point;
            else if (full.empty()) full = at.point;
            return {};
        };
        const auto corrected = solve_compiled(c, start, nullptr, &work);
        const auto tolerance = problem.solver_options.value(policy::row);
        CHECK(c.classified_residual_norm(seed) <= tolerance);
        CHECK(corrected.has_state() && corrected.attempt == Attempt::Newton);
        CHECK(corrected.coordinates == full && c.classified_residual_norm(full) <= tolerance);
        std::printf("%.10g K restart: %zu iterations, %zu evaluations, residual %.17g\n",
            temperature, corrected.iterations, corrected.evaluations, corrected.convergence.residual);

        // Deny just the full Newton proposal. No damped or previous point may replace it.
        work = allowance();
        work.admit = [&](const PhasePoint& at) -> std::optional<std::string> {
            if (work.attempts == 1 && work.consumed && at.point == full) return "full correction refused";
            return {};
        };
        const auto fallback = solve_compiled(c, start, nullptr, &work);
        CHECK(fallback.has_state() && fallback.ipopt_diagnostics && fallback.first_numerical_failure);
        CHECK(fallback.first_numerical_failure->cause.find("full correction refused") != std::string::npos);
        CHECK(c.classified_residual_norm(fallback.coordinates) <= tolerance);
    }
}

void source_recovery() {
#include "fixtures/mdea-411-bubble.inc"
    bubble.temperature = FreeValue::fixed(333.15);
    bubble.feed.values = {1.368, 8.615384615384617, 0, 0, 0, 0, 1, 0};
    // This cold pressure seed needs a temperature source inside the original correlation ranges.
    bubble.pressure = FreeValue::variable(1e6);
    select(file_env, nullptr);
    select(solver_env, "mumps");
    const auto mumps = observe_bubble(model, bubble);
    CHECK(mumps.state.linear_solver == "mumps" && !mumps.recovered);
    CHECK(!mumps.state.has_state() && mumps.state.retry == Retry::Source && mumps.state.first_numerical_failure);

    select(solver_env, "dense");
    const auto dense = observe_bubble(model, bubble);
    CHECK(dense.state.linear_solver == "dense" && dense.factorizations > 0);
    CHECK((dense.options == std::vector<double>{1e-12, 0, 0}) && dense.options == mumps.options);
    CHECK(dense.recovered && dense.state.retry == Retry::Source && dense.state.first_numerical_failure);
    CHECK(!dense.state.success && !dense.state.has_state());
    CHECK(dense.state.message.find("; recovery: ") != std::string::npos);
    CHECK(dense.state.iterations > 0 && dense.state.evaluations > 0 && dense.state.hessian_calls > 0);

    select(solver_env, "ma57");
    try {
        (void)linear_solver();
    } catch (const std::invalid_argument& error) {
        std::printf("MA57 unavailable: %s\n", error.what());
        return;
    }
    const auto ma57 = observe_bubble(model, bubble);
    CHECK(ma57.state.linear_solver == "ma57" && ma57.factorizations == 0);
    CHECK(ma57.state.retry == Retry::Source && ma57.recovered && ma57.options == dense.options);
    CHECK(!ma57.state.success && !ma57.state.has_state() && ma57.state.first_numerical_failure);
}
}

int main(int argc, char** argv) {
    try {
        const std::string_view selected = argc > 1 ? argv[1] : "";
        if (!selected.empty() && selected != "algebra" && selected != "dispatch" && selected != "source-recovery") {
            std::fprintf(stderr, "unknown case selector: %s (expected algebra, dispatch or source-recovery)\n", argv[1]);
            return 2;
        }
        // Meson supplies its build directory to all three selectors.
        std::error_code path_error;
        const bool meson_build_dir = argc == 3 && !selected.empty() && selected != "dispatch"
            && std::filesystem::equivalent(argv[2], std::filesystem::absolute(argv[0]).parent_path(), path_error);
        if (argc > 3 || (argc == 3 && selected != "dispatch" && !meson_build_dir)) {
            std::fprintf(stderr, "unexpected arguments: expected a case selector and an optional dispatch build directory\n");
            return 2;
        }
        if (selected.empty() || selected == "algebra") {
            factorization_contract();
            trace_row_contract();
            small_pivot_contract();
        }
        if (selected.empty() || selected == "dispatch") bubble_dispatch(argc > 2 ? argv[2] : "build");
        if (selected.empty() || selected == "source-recovery") {
            check_selected_endpoint();
            check_full_correction();
            source_recovery();
        }
        return 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "%s\n", error.what());
        return 1;
    }
}
