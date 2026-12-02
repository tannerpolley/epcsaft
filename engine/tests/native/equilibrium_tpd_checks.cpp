// #223: phase removal, tangent-plane and normalized reaction-affinity identities.
#include "equilibrium_checks_shared.hpp"
#include "core/exact_zero_dot.hpp"
#include "core/linear_error.hpp"
#include "equilibrium/phase_addition.hpp"
#include "equilibrium/stability_grid.hpp"
#include "surface/parameter_builder.hpp"
#include "fixtures/mea-flash.hpp"

#include <condition_variable>
#include "regression/observations.hpp"
#include <future>
#include <sstream>
#include <cstring>
#include <cstdint>
#include <iostream>
#include <set>
#include <mutex>

namespace equilibrium_checks {

void check_stability_grid() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    using namespace stability_grid_detail;
    const std::vector<Node> binary{{2, 0}, {1, 1}, {0, 2}};
    const std::vector<bool> all{true, true, true};
    CHECK(coverage(binary, all, 2)->distance == 0);
    const auto one_side = coverage(binary, {true, false, true}, 2);
    CHECK(one_side->distance == 2 && one_side->gap == 1);
    CHECK(one_side->admitted == 0 || one_side->admitted == 2);
    CHECK(!coverage(binary, {false, false, false}, 2));

    // Recursive partitioning must keep the outer split fixed.
    const std::vector<Node> ternary{{8, 4, 0}, {2, 10, 0}, {5, 5, 2}, {0, 5, 7}, {1, 9, 2}, {5, 6, 1}};
    const auto ternary_gap = coverage(ternary, {true, true, true, true, true, false}, 12);
    CHECK(ternary_gap->distance == 2 && ternary_gap->gap == 5 && ternary_gap->admitted == 2);

    // Two divalent cations and two monovalent anions. The two diagonals give the same midpoint.
    const std::vector<Vertex> pairs{{0, 2, 1, 3}, {0, 3, 1, 3}, {1, 2, 1, 3}, {1, 3, 1, 3}};
    std::set<Node> unique;
    std::size_t planned = 0;
    enumerate(pairs, 2, 3, 4, [&](Node point) {
        ++planned;
        CHECK(point[0] + point[1] + point[2] + point[3] == 6);
        CHECK(2 * (point[0] + point[1]) == point[2] + point[3]);
        unique.insert(std::move(point));
    });
    CHECK(planned == 10 && unique.size() == 9);
    CHECK(unique.count({1, 1, 2, 2}));

    const HelmholtzModel model(properties_support::neutral_binary());
    auto problem = equilibrium_support::flash(2);
    problem.temperature = FreeValue::fixed(150.0);
    const auto compiled = compile_problem(model, problem);
    const auto parent = solve_compiled(compiled);
    CHECK(parent.has_state());
    auto liquid = problem.phases.front(), vapor = liquid;
    liquid.support = vapor.support = {0, 1};
    vapor.kind = PhaseKind::Vapor;
    const std::vector<PhaseSpec> sides{liquid, vapor};
    const auto complete = stability_grid(compiled, parent, sides, 2, 6);
    CHECK(complete.raw_attempts == 6 && complete.raw.completed);
    for (const auto& row : complete.coverage) {
        CHECK(row.planned == 3 && row.visited == 3 && row.admitted == 3);
        CHECK(row.h == 0.0 && row.rounding_bound == 1.0);
    }
    for (const auto& trial : complete.raw.trials) CHECK(trial.quantities.at("root_calls") >= 1);
    const auto over = stability_grid(compiled, parent, sides, 2, 5);
    CHECK(over.raw_attempts == 6 && over.raw.trials.empty() && over.raw.work.at("trial_invocations") == 0 && over.raw.work.at("root_calls") == 0);
    CHECK(over.raw.message == "raw grid ceiling exceeded");
    const auto default_over = stability_grid(compiled, parent, sides, 1024);
    CHECK(default_over.raw_attempts == 2050 && default_over.ceiling == 2048);
    CHECK(default_over.raw.work.at("root_calls") == 0 && default_over.raw.trials.empty());
    const auto default_equal = stability_grid(compiled, parent, sides, 1023, 2048, false, 0);
    CHECK(default_equal.raw_attempts == 2048 && default_equal.raw.trials.size() == 2048);
    CHECK(default_equal.raw.work.at("root_calls") == 0 && default_equal.raw.work.at("unvisited_nodes") == 2048);
    const auto overflow = stability_grid(compiled, parent, sides, grid_integer_max);
    CHECK(!overflow.raw_attempts && overflow.raw.trials.empty() && overflow.raw.work.at("trial_invocations") == 0 && overflow.raw.work.at("root_calls") == 0);
    CHECK(overflow.raw.message == "raw grid count overflow");
    const auto partial = stability_grid(compiled, parent, sides, 2, 6, true, 1);
    CHECK(!partial.raw.completed && partial.raw.work.at("trial_invocations") == 1);
    CHECK(partial.raw.work.at("root_calls") >= 1 && partial.raw.work.at("unvisited_nodes") == 5);
    CHECK(partial.coverage[0].planned == 3 && partial.coverage[0].visited == 1);
    CHECK(partial.coverage[0].admitted == 1 && partial.coverage[0].h == 2.0);
    CHECK(partial.coverage[1].planned == 3 && partial.coverage[1].visited == 0);
    CHECK(!partial.coverage[1].h && partial.raw.message == "raw grid trial budget exhausted");
    CHECK(partial.refined.work.at("unvisited_refinements") == 1);
    CHECK(partial.refined.message == "refinement trial budget exhausted");

    auto face = liquid;
    face.support = {0};
    const auto shared = stability_grid(compiled, parent, {liquid, face}, 2);
    CHECK(shared.raw_attempts == 4 && shared.raw.trials.size() == 3);
    CHECK(shared.coverage[1].nodes == std::vector<std::size_t>{shared.coverage[0].nodes.front()});
}

void check_feed_charge_permutation() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    auto p = properties_support::parameters(9);
    p.segment_count.assign(9, 1);
    p.sigma_constant = {2.7927, 2.8, 3, 3.1, 2.7, 2.756, 3.2, 3.3, 3.4};
    p.dispersion_energy_over_k = {353.95, 230, 230, 210, 220, 170, 180, 190, 200};
    p.molar_mass_kg_per_mol = {0.01801528, 0.00694, 0.02299, 0.0391, 0.08547, 0.035453, 0.0799, 0.1269, 0.019};
    p.charge_number = {0, 1, 1, 1, 1, -1, -1, -1, -1};
    p.packing_diameter_angstrom = p.debye_huckel_diameter_angstrom = {0, 3, 3, 3, 3, 3, 3, 3, 3};
    p.relative_permittivity[0] = 78.09;
    p.electrolyte_form = ElectrolyteForm::DebyeHuckel;
    p.ionic_dispersion = IonicDispersion::ExcludeSameSign;
    p.permittivity_form = PermittivityForm::IonSuppression;
    const HelmholtzModel model(p);
    const std::vector<std::size_t> order{0, 1, 2, 3, 4, 6, 7, 5, 8};
    const HelmholtzModel permuted(equilibrium_support::permute_parameters(p, order));
    for (double trace : {0.0, 1e-300}) {
        auto problem = equilibrium_support::flash(9);
        problem.feed.values = {1, 1, 0.1, 0.1, trace, 1, 0.1, 0.1, trace};
        CHECK(compile_problem(model, problem).n_feed == problem.feed.values);
        problem.feed.values = equilibrium_support::permute_vector(problem.feed.values, order);
        CHECK(compile_problem(permuted, problem).n_feed == problem.feed.values);
    }
}

void check_exact_zero_trace_dot() {
    using epcsaft::core::exact_zero_dot;
    const std::vector<double> charges{1, 1, 1, 1, -1, -1, -1, -1};
    const std::vector<double> amounts{1, 0.1, 0.1, 1e-300, 0.1, 0.1, 1, 1e-300};
    CHECK(exact_zero_dot(amounts, charges) && exact_zero_dot(charges, amounts));
    auto unbalanced = amounts;
    unbalanced.back() *= 0.5;
    CHECK(!exact_zero_dot(unbalanced, charges));
    const double smallest = std::numeric_limits<double>::denorm_min();
    CHECK(exact_zero_dot({smallest, -smallest}, {smallest, smallest}));
    const double largest = std::numeric_limits<double>::max();
    const double threshold = std::ldexp(1.0, -969);
    CHECK(exact_zero_dot({largest, largest, threshold, -largest, -largest, -threshold}, {1, 1, 1, 1, 1, 1}));
}

void check_liquid_trial_charge_permutation() {
    using namespace epcsaft::equilibrium;
    const std::vector<double> weights{1, 0.1, 0.1, 1, 0.1, 0.1};
    const std::vector<int> charges{1, 1, 1, -1, -1, -1};
    const std::vector<std::size_t> original{0, 1, 2, 3, 4, 5}, reordered{0, 1, 2, 4, 5, 3};
    auto normalized = weights;
    const double total = std::accumulate(weights.begin(), weights.end(), 0.0);
    for (double& value : normalized) value /= total;
    CHECK(reconstruct_trial_composition(weights, original, charges) == normalized);
    CHECK(reconstruct_trial_composition(weights, reordered, charges) == normalized);
}


namespace supplied_records {
using namespace epcsaft;
using namespace epcsaft::equilibrium;
struct Writer {
    std::ostringstream out;
    template<class T, std::enable_if_t<std::is_arithmetic_v<T> || std::is_enum_v<T>, int> = 0>
    void put(T v) {
        if constexpr (std::is_floating_point_v<T>) { std::uint64_t bits; std::memcpy(&bits, &v, sizeof(bits)); out << bits << ';'; }
        else out << static_cast<long long>(v) << ';';
    }
    void put(const std::string& v) { out << v.size() << ':' << v << ';'; }
    template<class T> void put(const std::vector<T>& v) { put(v.size()); for (const auto& x : v) put(x); }
    template<class T> void put(const std::optional<T>& v) { put(v.has_value()); if (v) put(*v); }
    template<class T> void put(const T* v) { put(bool(v)); if (v) put(*v); }
    template<class T> void put(const std::shared_ptr<T>& v) { put(bool(v)); if (v) put(*v); }
    template<class A, class B> void put(const std::pair<A, B>& v) { put(v.first); put(v.second); }
    template<class A, class B> void put(const std::map<A, B>& v) { put(v.size()); for (const auto& x : v) put(x); }
#define FIELD(name) put(v.name)
    void put(const policy::Tolerance& v) { put(std::string(v.name)); FIELD(value); FIELD(category); put(std::string(v.source)); FIELD(factor); FIELD(upstream); }
    void put(const core::ConditioningObservation& v) {
        FIELD(operation); FIELD(basis); FIELD(norm); FIELD(method); FIELD(cause); FIELD(point_kind); FIELD(criterion);
        FIELD(dimension); FIELD(rank); FIELD(precision_bits); FIELD(iteration); FIELD(attempt); FIELD(stage); FIELD(phase);
        FIELD(component); FIELD(threshold); FIELD(condition); FIELD(matrix_norm); FIELD(error); FIELD(criterion_value);
        FIELD(export_displacement); FIELD(coordinates); FIELD(row_scale); FIELD(column_scale); FIELD(controls); FIELD(available);
    }
    void put(const core::NumericalRank& v) {
        FIELD(basis); FIELD(dimension); FIELD(rank); FIELD(threshold); FIELD(observation); FIELD(first_conditioning_warning);
    }
    void put(const core::Convergence& v) {
        FIELD(residual); FIELD(criterion); FIELD(floor); FIELD(amplification); FIELD(contraction); FIELD(iterations);
        FIELD(evaluations); FIELD(stop); FIELD(cause); FIELD(rank); FIELD(backward_error);
    }
    void put(const PhaseSpec& v) {
        FIELD(name); FIELD(kind); FIELD(support); FIELD(support_declared); put(v.amount.kind); put(v.amount.fraction);
        FIELD(composition_guess); FIELD(declared_composition_guess); FIELD(packing_guess);
    }
    void put(const Row& v) { FIELD(kind); FIELD(phase); FIELD(index); }
    void put(const EquilibriumResult& v) {
        FIELD(attempt); FIELD(retry); FIELD(candidate); FIELD(terminal_numerical_failure); FIELD(last_full_evaluation);
        FIELD(phase_pressures); FIELD(first_numerical_failure); FIELD(rank_records); FIELD(last_rank); FIELD(solver_settings);
        FIELD(diagnostic_options_file); FIELD(linear_solver); FIELD(success); FIELD(message); FIELD(solver_status);
        FIELD(temperature); FIELD(pressure); FIELD(amounts); FIELD(mole_fractions); FIELD(molar_densities);
        FIELD(packing_fractions); FIELD(multipliers); FIELD(constraint_multipliers); FIELD(residuals); FIELD(classified_residuals);
        FIELD(coordinates); FIELD(phase_count); FIELD(iterations); FIELD(evaluations); FIELD(hessian_calls);
        FIELD(objective); FIELD(reduced_hessian_minimum); FIELD(convergence); FIELD(rows); FIELD(unknown_count);
        FIELD(jacobian_rank); FIELD(generic_nullity); FIELD(requested_tolerance_met); FIELD(topology_event);
        FIELD(topology_phase); FIELD(topology_pair); FIELD(solid_amounts); FIELD(solid_affinity_decades);
        CHECK(!v.critical_search && !v.rejected_reduction && !v.ipopt_diagnostics && !v.recovered_ipopt_diagnostics
            && !v.optimizer_state && !v.model_identity && !v.ideal_identity && !v.declaration && !v.discovery
            && !v.recovery_stability && !v.vanished_phase_stability && !v.linear_solve_diagnostics
            && !v.numerical_estimates && !v.prepared_endpoint && v.reference_diagnostics.empty()
            && !v.critical && !v.spinodal && !v.failure);
    }
    void put(const StabilityPhaseComparison& v) {
        FIELD(phase); FIELD(added_species); FIELD(missing_species); FIELD(composition_max_distance); FIELD(volume_log_distance);
    }
    void put(const StabilityTrial& v) {
        FIELD(phase); FIELD(seed); FIELD(evidence); FIELD(message); FIELD(optimizer); FIELD(raw_coordinates);
        FIELD(raw_residuals); FIELD(composition); FIELD(split_coordinates); FIELD(basis); FIELD(row_transformation);
        FIELD(quantities); FIELD(split_checks); FIELD(present_phase_comparisons); FIELD(diagnostic_cause);
        FIELD(donor); FIELD(resolved_descent);
    }
    void put(const StabilityReport& v) {
        FIELD(first_numerical_failure); FIELD(last_rank); FIELD(completed); FIELD(no_descent_in_trial_set); FIELD(message);
        FIELD(trials); FIELD(candidate_coordinates); FIELD(standard_over_rt); FIELD(plane_over_rt); FIELD(present_phases); FIELD(work);
    }
#undef FIELD
};
std::string text(StabilityReport v, bool work = false) { if (!work) v.work.clear(); Writer w; w.put(v); return w.out.str(); }
}

void check_candidate_publication() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(properties_support::neutral_binary());
    auto problem = equilibrium_support::flash(2);
    problem.phases = {equilibrium_support::phase("L", PhaseKind::Liquid)};
    const auto compiled = compile_problem(model, problem);
    core::Scope scope("candidate-publication");
    auto candidate = structural_result(compiled, scope);
    // Converged methane/ethane coordinates at 300 K and 1 bar on main b7cf329a1.
    const std::vector<double> coordinates = {-0.6931471805599453, -0.6931471805599453, 1.0, -7.23736496284779, 2.9965471325033444, 2.9909862944698395};
    const auto prepared = compiled.prepare(coordinates);
    candidate.residuals = compiled.evaluate_at(prepared).values;
    candidate.classified_residuals = compiled.classified_residuals(prepared, candidate.residuals);
    candidate.convergence.stop = core::Stop::converged;
    candidate.requested_tolerance_met = true;
    candidate.success = true;
    candidate.candidate = Candidate::Admitted;
    CHECK(publish_candidate(compiled, prepared, candidate, scope).has_state());
    candidate.candidate = Candidate::Absent; candidate.success = true;
    const auto absent = publish_candidate(compiled, prepared, candidate, scope);
    CHECK(!absent.has_state());
    CHECK(!absent.success && absent.amounts.empty());
}

void check_action_scaled_jacobian_overflow() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(properties_support::neutral_binary());
    // Rescale one moiety and move its central multiplier contribution into the constant standards.
    // The physical center stays fixed and the corresponding Jacobian column has maximum 2^-1024.
    auto vapor = equilibrium_support::flash(2);
    vapor.phases[0].kind = PhaseKind::Vapor;
    auto overflow = compile_problem(model, vapor);
    auto center = solve_compiled(overflow);
    CHECK(center.success);
    const auto column = overflow.primal_size;
    const double rt = GAS_CONSTANT_J_PER_MOL_K * *center.temperature;
    const double scale = 0x1p-1024;
    for (const double coefficient : overflow.B[0])
        vapor.standard_gibbs_j_per_mol.push_back(-rt * center.coordinates[column] * coefficient);
    overflow = compile_problem(model, vapor);
    for (auto& coefficient : overflow.B[0]) coefficient *= scale;
    overflow.balance[0] *= scale;
    center.declaration = std::make_shared<const EquilibriumProblem>(overflow.problem);
    center.coordinates[column] = 0.0;
    const auto jacobian = overflow.jacobian(center.coordinates);
    double column_max = 0.0;
    for (std::size_t i = 0; i < overflow.rows.size(); ++i)
        column_max = std::max(column_max, std::abs(jacobian[i * center.coordinates.size() + column]));
    CHECK(std::all_of(jacobian.begin(), jacobian.end(), [](double value) { return std::isfinite(value); }) && column_max == scale);
    const auto action = solved_state_actions(overflow, center,
        {{{SolvedStateObservableKind::PhaseAmount, 0}}, {{0.0, 1.0, {0.0, 0.0}, {}}}});
    const auto& item = action.results.at(0);
    std::printf("Jacobian column maximum=%a, central residual=%.17g, action=%s, cause=%s, LU factorizations=%zu, rank=%zu\n", column_max,
        action.diagnostics.central_residual.value_or(NAN),
        solved_state_status_name(item.status), item.diagnostic_message.value_or("").c_str(),
        action.diagnostics.state_factorizations, action.diagnostics.rank.value_or(center.coordinates.size()));
    CHECK(item.status == SolvedStateActionStatus::RankDeficient && !item.action && !item.diagnostic_message
        && action.diagnostics.state_factorizations == 1 && action.diagnostics.rank
        && *action.diagnostics.rank < center.coordinates.size());

    std::optional<core::Convergence> failure;
    const auto response = solve_implicit(overflow, overflow.prepare(center.coordinates),
        std::vector<double>(center.coordinates.size(), 1.0), &failure, jacobian);
    CHECK(response.empty() && failure && failure->stop == core::Stop::singular
        && failure->cause == "implicit Jacobian rank" && failure->rank
        && failure->rank->rank == *action.diagnostics.rank);
    std::printf("implicit stop=%s, cause=%s, rank=%zu/%zu\n", core::stop_name(failure->stop),
        failure->cause.c_str(), failure->rank->rank, failure->rank->dimension);
}

void check_budget_retry() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    for (auto topology : {TopologyEvent::None, TopologyEvent::PhaseDisappeared})
        CHECK(retry_after(Attempt::Cold, true, true, false, Ipopt::MAXITER_EXCEEDED,
            topology, core::Stop::budget_exhausted, Candidate::Refused) == Retry::PhysicalAmounts);
    CHECK(retry_after(Attempt::Cold, true, false, false, static_cast<Ipopt::SolverReturn>(-1),
        TopologyEvent::None, core::Stop::infeasible, Candidate::Refused) == Retry::None);
    CHECK(retry_after(Attempt::Cold, true, false, false, Ipopt::ERROR_IN_STEP_COMPUTATION,
        TopologyEvent::PhaseDisappeared, core::Stop::stalled, Candidate::Refused) == Retry::PhysicalAmounts);
    CHECK(retry_after(Attempt::Cold, true, false, true, Ipopt::ERROR_IN_STEP_COMPUTATION,
        TopologyEvent::PhaseDisappeared, core::Stop::stalled, Candidate::Refused) == Retry::None);
    CHECK(retry_after(Attempt::Cold, true, false, false, Ipopt::ERROR_IN_STEP_COMPUTATION,
        TopologyEvent::None, core::Stop::stalled, Candidate::Refused) == Retry::None);
}

void check_physical_amount_work() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(properties_support::neutral_binary());
    auto problem = equilibrium_support::flash(2);
    problem.phases = {equilibrium_support::phase("L", PhaseKind::Liquid)};
    problem.reactions = {{"A=B", {-1.0, 1.0}, 1.0}};
    const auto compiled = compile_problem(model, problem);
    core::Scope scope("physical-amount-work");
    auto primary = structural_result(compiled, scope);
    primary.iterations = 7; primary.evaluations = 11; primary.hessian_calls = 3;
    primary.retry = Retry::PhysicalAmounts;
    bool invoked = false;
    const auto accumulated = recover_physical_amounts(compiled, primary, true, scope, nullptr, nullptr,
        nullptr, false, nullptr, 0, &invoked, Work::Accumulated);
    CHECK(invoked);
    invoked = false;
    const auto invocation = recover_physical_amounts(compiled, primary, true, scope, nullptr, nullptr,
        nullptr, false, nullptr, 0, &invoked, Work::Invocation);
    CHECK(invoked);
    CHECK(accumulated.iterations == invocation.iterations + 7);
    CHECK(accumulated.evaluations == invocation.evaluations + 11);
    CHECK(accumulated.hessian_calls == invocation.hessian_calls + 3);
}

// Gross--Sadowski methane/ethane: Full search work must survive nested counting and failed roots.
void check_discovery_work() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    HelmholtzModel model(properties_support::neutral_binary());
    auto problem = equilibrium_support::flash(2);
    problem.temperature = FreeValue::fixed(190.0);
    problem.pressure = FreeValue::fixed(1e6);
    problem.feed.kind = FeedKind::MoleFractions;
    problem.feed.values = {0.5, 0.5};
    problem.phases.clear(); problem.topology_declared = false; problem.discovery = StabilityOptions{};
    std::optional<std::map<std::string, double>> uncaptured;  // capture must not change the reported work
    for (int tracing : {0, 1, 2}) {
        core::CalculationWork request;
        std::optional<core::Capture> capture;
        if (tracing) capture.emplace(tracing == 2);
        const auto result = discover_phases(model, problem);
        CHECK(result.success && result.phase_count == 2);
        const auto& work = result.discovery->work;
        if (!uncaptured) uncaptured = work;
        CHECK(work == *uncaptured);
        // No trace span marks a discovery round, so the per-round work stays a literal table.
        const std::array<std::array<double, 3>, 2> rounds{{{46, 589, 647}, {52, 484, 556}}};
        CHECK(result.discovery->rounds.size() == rounds.size());
        for (std::size_t i = 0; i < rounds.size(); ++i) {
            const auto& round = result.discovery->rounds[i];
            CHECK(round.completed && round.trials.size() == 7);
            CHECK(round.work.at("root_calls") == rounds[i][0] && round.work.at("root_evaluations") == rounds[i][1]
                && round.work.at("energy_evaluations") == rounds[i][2]);
        }
        if (capture) {
            std::size_t roots = 0, density = 0, energy = 0;
            const auto& spans = capture->trace().spans;
            for (const auto& span : spans) {
                if (std::string_view(span.name) == "solve_density") ++roots;
                if (std::string_view(span.name) != "evaluate") continue;
                ++energy;
                for (auto parent = span.parent; parent; parent = spans[*parent].parent)
                    if (std::string_view(spans[*parent].name) == "solve_density") { ++density; break; }
            }
            CHECK(roots == work.at("root_calls") && density == work.at("root_evaluations") && energy == work.at("energy_evaluations"));
        }
        const auto before = request.counts();
        CHECK(before.root_calls == work.at("root_calls") && before.root_evaluations == work.at("root_evaluations")
            && before.energy_evaluations == work.at("energy_evaluations"));
        CHECK(recording_support::refusal([&] { (void)solve_density(model, 190.0, -1.0, {0.5, 0.5}, DensityBranch::Liquid, std::nullopt); })
            .find("invalid pressure -1 Pa") != std::string::npos);
        (void)model.evaluate(190.0, 1.0 / result.molar_densities[0], {0.5, 0.5}, DerivativeOrder::Gradient);
        const auto after = request.counts();
        CHECK(after.root_calls == before.root_calls + 1 && after.root_evaluations == before.root_evaluations
            && after.energy_evaluations == before.energy_evaluations + 1);
        CHECK(std::abs(result.molar_densities[0] / 18534.052764709064 - 1.0) <= 1e-10);
        CHECK(std::abs(result.mole_fractions[0] - 0.21537559277379345) <= 1e-10);
        const auto compiled = compile_problem(model, *result.declaration);
        const auto before_estimate = request.counts();
        const auto estimate = equilibrium_numerical_estimates(compiled, result);
        CHECK(!estimate.residuals.empty());
        const auto after_estimate = request.counts();
        CHECK(after_estimate.root_calls == before_estimate.root_calls
            && after_estimate.root_evaluations == before_estimate.root_evaluations
            && after_estimate.energy_evaluations == before_estimate.energy_evaluations);
    }
}

// Concurrent cold discovery on shared parameter sets reports the same work as the serial solve.
void check_concurrent_first_discovery() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto problem = [](bool ternary) {
        auto p = equilibrium_support::flash(ternary ? 3 : 2);
        p.temperature = FreeValue::fixed(190);
        p.pressure = FreeValue::fixed(1e6);
        p.feed.values = ternary ? std::vector<double>{.3, .3, .4} : std::vector<double>{.5, .5};
        p.phases.clear();
        p.topology_declared = false;
        p.discovery = StabilityOptions{};
        return p;
    };
    const auto parameters = [](bool ternary) {
        return ternary ? properties_support::neutral_ternary() : properties_support::neutral_binary();
    };
    using Work = decltype(EquilibriumResult{}.discovery->work);
    std::array<Work, 4> observed;
    std::mutex mutex;
    std::condition_variable ready;
    int arrived = 0;
    std::vector<std::future<void>> tasks;
    for (std::size_t worker = 0; worker < observed.size(); ++worker) {
        tasks.push_back(std::async(std::launch::async, [&, worker] {
            HelmholtzModel model(parameters(worker % 2));
            const auto p = problem(worker % 2);
            {
                std::unique_lock<std::mutex> lock(mutex);
                ++arrived;
                ready.notify_all();
                ready.wait(lock, [&] { return arrived == 4; });
            }
            const auto first = discover_phases(model, p);
            if (!first.success) throw std::runtime_error("cold discovery failed");
            observed[worker] = first.discovery->work;
            for (int repeat = 0; repeat < 20; ++repeat) {
                const auto result = discover_phases(model, p);
                if (!result.success || result.discovery->work != observed[worker])
                    throw std::runtime_error("concurrent discovery work differs");
            }
        }));
    }
    for (auto& task : tasks) task.get();
    for (std::size_t worker = 0; worker < observed.size(); ++worker) {
        HelmholtzModel model(parameters(worker % 2));
        const auto serial = discover_phases(model, problem(worker % 2));
        if (!serial.success || serial.discovery->work != observed[worker])
            throw std::runtime_error("serial discovery work differs");
        for (const auto& [key, value] : serial.discovery->work)
            std::cout << worker << ',' << key << ',' << value << '\n';
    }
}

// #223 acceptance 8/9: numerical conservation and tangent-plane identities in RT units.
void tpd_compare(const std::string& id, double value, double reference, double tolerance,
                 const std::string& inputs = {}, const char* unit = "1") {
    recording_support::compare(id, "difference", unit, value, reference, recording_support::Rule::Absolute, tolerance,
        0.0, "native-thermodynamic-identity", inputs);
}

// #662: EqID system_gibbs_helmholtz_coordinates retains N*x_i ideal log-curvature at trace support.
void check_trace_ion_curvature() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    auto parameters = properties_support::aqueous_electrolyte();
    parameters.permittivity_form = PermittivityForm::DensityTemperature;
    parameters.dielectric_volume_m3_per_mol = {3.777e-4, 0.0, 0.0};
    parameters.dielectric_temperature_k = {1403.0, 0.0, 0.0};
    const HelmholtzModel model(parameters);
    auto phase = equilibrium_support::phase("L", PhaseKind::Liquid); phase.support = {0, 1, 2};
    for (double q : {1e-170, 1e-230}) {
        const std::vector<double> x{1.0 - 2.0 * q, q, q};
        const auto root = solve_density(model, 298.15, 1000.0, x, DensityBranch::Vapor, std::nullopt);
        const auto derivative = model.evaluate(298.15, 1.0 / root.molar_density, x, DerivativeOrder::IsothermalPhaseHessian);
        std::vector<double> shift(3);
        for (std::size_t i = 0; i < 3; ++i)
            shift[i] = -std::log(x[i] * root.molar_density) - derivative.gradient[2 + i];
        std::vector<std::vector<double>> transform;
        const auto trial = compile_stability_trial(model, 298.15, 1000.0, phase, x, shift, transform);
        auto point = trial.generic_point();
        for (std::size_t i = 0; i < 3; ++i) point[i] = std::log(x[i]);
        point[3] = 1.0;
        point[4] = std::log(model.packing_fraction_coefficient(298.15, x) * root.molar_density);
        std::fill(point.begin() + trial.primal_size, point.end(), 0.0);
        core::Capture capture(true);
        core::Scope scope("trace-ion-curvature");
        const auto result = run_driver(trial, point, structural_result(trial, scope), scope);
        const auto id = "trace-ion-curvature/" + recording_support::number(q);
        const auto inputs = recording_support::fields({recording_support::field("q", q),
            recording_support::field("residual", result.convergence.residual),
            recording_support::field("iterations", result.iterations), recording_support::field("evaluations", result.evaluations),
            recording_support::field("hessian_calls", result.hessian_calls)});
        double minimum = std::numeric_limits<double>::quiet_NaN();
        for (const auto& event : capture.trace().events)
            if (std::string(event.name) == "reduced_hessian_equilibrated") minimum = event.values[0];
        tpd_compare(id + "/minimum", minimum, 1.0, 1e-8, inputs);
        tpd_compare(id + "/stationarity", result.convergence.residual, 0.0, 1e-10, inputs);
        CHECK(result.success);
    }
}

// #1064: identical-ethane A <=> B (K = 1), 200 K, 5 MPa, one liquid. At these pinned returned points the reaction
// direction's curvature vanishes and the next Newton correction moves it across zero, so the certificate is
// indeterminate, not stable (...305) or not positive definite (...294). Provenance: run_driver from generic_point()
// (...305) and from the k_ij = 0 symmetric solution (...294) on main 6bb19aec5. k_ij = 0.128 stays stable.
void check_solve_error_curvature() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto model = [](double k_ij) {
        auto parameters = properties_support::parameters(2);
        const auto ethane = properties_support::ethane();
        for (int i = 0; i < 2; ++i) {
            parameters.segment_count[i] = ethane.segment_count[0]; parameters.sigma_constant[i] = ethane.sigma_constant[0];
            parameters.dispersion_energy_over_k[i] = ethane.dispersion_energy_over_k[0];
            parameters.molar_mass_kg_per_mol[i] = ethane.molar_mass_kg_per_mol[0];
        }
        parameters.k_ij[1] = parameters.k_ij[2] = k_ij;
        return HelmholtzModel(parameters);
    };
    const auto compile = [](const HelmholtzModel& model) {
        auto problem = equilibrium_support::flash(2);
        problem.temperature = FreeValue::fixed(200.0); problem.pressure = FreeValue::fixed(5e6);
        problem.feed.values = {0.5, 0.5};
        problem.phases = {equilibrium_support::phase("L", PhaseKind::Liquid)};
        problem.reactions = {{"A=B", {-1.0, 1.0}, 1.0}};
        return compile_problem(model, problem);
    };
    for (const auto& [k_ij, x] : {std::pair{0.12810288983397305, std::vector<double>{-0.69314520195878637, -0.69314915916501896, 1, -0.99495932258743236, 4.8046732691199043}},
                                  std::pair{0.12810288983397294, std::vector<double>{-0.69314718090402094, -0.69314718021586963, 1, -0.994959322587603, 4.8046732691199026}}}) {
        const auto pair = model(k_ij);
        const auto compiled = compile(pair);
        const auto at = compiled.prepare(x);
        core::Capture capture(true);
        core::Scope scope("solve-error-curvature");
        auto candidate = structural_result(compiled, scope);
        candidate.residuals = compiled.evaluate_at(at).values;
        candidate.classified_residuals = compiled.classified_residuals(at, candidate.residuals);
        candidate.convergence.stop = core::Stop::converged; candidate.requested_tolerance_met = true; candidate.candidate = Candidate::Admitted;
        const auto result = publish_candidate(compiled, at, candidate, scope);
        double minimum = NAN, band = NAN;
        std::vector<double> correction;
        for (const auto& event : capture.trace().events) {
            const std::string name = event.name;
            if (name == "reduced_hessian_equilibrated") minimum = event.values[0];
            if (name == "reduced_hessian_band") band = event.values[0];
            if (name == "reduced_hessian_correction") correction = event.values;
        }
        const auto id = "solve-error-curvature/" + recording_support::number(k_ij);
        const bool recertified = correction.size() == 4 && correction[3] == 1.0;
        const bool indeterminate = !result.success && result.convergence.stop == core::Stop::singular
            && result.message.find("is indeterminate") != std::string::npos;
        const bool ok = recertified && correction[0] > std::abs(minimum) - band && indeterminate;
        recording_support::observe(id + "/change", "solve-error-change", "1", recertified ? correction[0] : NAN,
            std::nullopt, "reduced_hessian_stability",
            recording_support::fields({recording_support::field("minimum", minimum), recording_support::field("band", band),
                recording_support::field("estimate", recertified ? correction[1] : NAN), recording_support::field("correction", recertified ? correction[2] : NAN)}));
        CHECK(ok);
    }
    const auto stable = model(0.128);
    const auto control = solve_compiled(compile(stable));
    CHECK(control.success && control.evaluations == 8);  // main 4d26cd7ea: 8 evaluations, 6 iterations
}

// #664: manufactured isomerisation; one-row closed form for ALG-STABILITY amount correction.
void check_stability_amount_correction() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(properties_support::neutral_binary());
    constexpr double temperature = 180.0, pressure = 1e5, chemical_scale = 7.0;
    const double rt = GAS_CONSTANT_J_PER_MOL_K * temperature;
    bool nonzero_correction = false;
    double unit_slope_error = 0.0;
    std::vector<std::pair<std::size_t, bool>> unit_admissions;
    for (const auto& [fraction, scale] : {std::pair{1e-17, 1.0}, {0.37, 10.0}, {0.83, 1.0}, {0.37, 1.0}, {0.37, 1250.0}}) {
        const std::vector<double> x{fraction, 1.0 - fraction};
        const auto root = solve_density(model, temperature, pressure, x, DensityBranch::Liquid, std::nullopt);
        const double volume = 1.0 / root.molar_density;
        const auto derivative = model.evaluate(temperature, volume, x, DerivativeOrder::IsothermalPhaseHessian);
        auto problem = equilibrium_support::flash(2);
        problem.temperature = FreeValue::fixed(temperature); problem.feed.values = {0.5 * scale, 0.5 * scale};
        for (std::size_t i = 0; i < 2; ++i)
            problem.standard_gibbs_j_per_mol.push_back(rt * (chemical_scale - std::log(x[i] / volume) - derivative.gradient[2 + i]));
        ReactionSpec reaction; reaction.name = "isomerisation"; reaction.stoichiometry = {1.0, -1.0};
        reaction.affinity_j_per_mol = problem.standard_gibbs_j_per_mol[0] - problem.standard_gibbs_j_per_mol[1];
        problem.reactions = {reaction};
        problem.phases[0].composition_guess = x;
        problem.phases[0].packing_guess = model.packing_fraction_coefficient(temperature, x) / volume;
        auto compiled = compile_problem(model, problem);
        const auto parent = solve_compiled(compiled); CHECK(parent.success);
        const auto at = compiled.prepare(parent.coordinates);
        const auto independent = model.evaluate(temperature, at.volume[0], at.composition[0], DerivativeOrder::IsothermalPhaseHessian);
        std::array<double, 2> amount{}, mu{}, intended{}, stored{};
        double rhs = compiled.balance[0];
        const std::string id = "stability-amount-correction/" + recording_support::number(fraction);
        for (std::size_t i = 0; i < 2; ++i) {
            amount[i] = at.amount[0] * at.composition[0][i];
            rhs -= compiled.B[0][i] * amount[i];
            mu[i] = std::log(at.composition[0][i] / at.volume[0]) + independent.gradient[2 + i]
                + problem.standard_gibbs_j_per_mol[i] / rt;
            tpd_compare(id + "/chemical-scale/" + std::to_string(i), mu[i], chemical_scale, 1e-10);
        }
        // Extended arithmetic and the scalar closed form are independent of Eigen's decomposition.
        const long double denominator = static_cast<long double>(amount[0]) * amount[0]
            + static_cast<long double>(amount[1]) * amount[1];
        for (std::size_t i = 0; i < 2; ++i) {
            intended[i] = static_cast<double>(static_cast<long double>(amount[i]) * amount[i]
                * (rhs / compiled.B[0][0]) / denominator);
            stored[i] = amount[i] + intended[i];
        }
        const double total = stored[0] + stored[1];
        double correction = 0.0, energy = 0.0, representation_energy = 0.0;
        for (std::size_t i = 0; i < 2; ++i) {
            const double physical = total * (stored[i] / total);
            const double logged = total * std::exp(std::log(stored[i] / total));
            const double applied = stored[i] - amount[i];
            const double representation = std::abs(physical - stored[i]) + std::abs(logged - physical);
            correction += std::abs(applied) + representation;
            energy += (std::abs(applied) + std::abs(intended[i] - applied) + representation) * std::abs(mu[i]);
            representation_energy += representation * std::abs(mu[i]);
        }
        StabilityOptions options; options.evaluate_supplied_trials = true;
        auto trial = problem.phases[0]; trial.composition_guess = {0.5, 0.5}; options.trials = {trial};
        const auto report = stability_test(compiled, parent, options);
        CHECK(report.completed && report.trials.size() == 1 && energy >= 0.0);
        nonzero_correction = nonzero_correction || energy > 0.0;
        const auto inputs = recording_support::fields({recording_support::field("feed_mol", scale), recording_support::field("rhs_mol", rhs),
            recording_support::field("representation_energy", representation_energy)});
        const auto& quantities = report.present_phases[0];
        tpd_compare(id + "/correction", quantities.at("correction_l1_mol"), correction, 1e-12 * correction, inputs, "mol");
        tpd_compare(id + "/energy", quantities.at("feasibility_estimate_over_rt"), energy, 1e-12 * energy, inputs, "mol");
        tpd_compare(id + "/donor-energy", report.trials[0].quantities.at("feasibility_error_estimate_over_rt"), energy, 1e-12 * energy, inputs, "mol");
        if (fraction == 0.37 && scale != 10.0) {
            const double error = report.trials[0].quantities.at("descent_error_estimate_over_rt");
            options.evaluate_supplied_trials = false;
            const auto full = stability_test(compiled, parent, options);
            CHECK(full.completed && !full.trials.empty());
            std::vector<std::pair<std::size_t, bool>> admissions;
            for (const auto& t : full.trials) admissions.emplace_back(t.split_checks.size(), t.resolved_descent);
            if (scale == 1.0) {
                unit_slope_error = error;
                unit_admissions = std::move(admissions);
            } else {
                // The same composition has the same molar error. The extensive correction
                // at the larger scale must be resolvable at the comparison precision.
                const double rounding = 32 * std::numeric_limits<double>::epsilon();
                CHECK(rhs != 0.0 && energy > rounding);
                tpd_compare("donor-slope/feed-rescaling", error, unit_slope_error, rounding);
                CHECK(admissions == unit_admissions);
            }
        }
        auto coordinates = parent.coordinates;
        std::copy(report.candidate_coordinates.begin(), report.candidate_coordinates.end(), coordinates.begin());
        const auto final = compiled.prepare(coordinates);
        CHECK(final.amount[0] > 0.0 && final.composition[0][0] > 0.0 && final.composition[0][1] > 0.0);
        const auto rows = compiled.evaluate(coordinates);
        for (std::size_t k = 0; k < rows.values.size(); ++k)
            if (compiled.rows[k].kind != RowKind::Chemical && compiled.rows[k].kind != RowKind::Pressure)
                tpd_compare(id + "/feasibility/" + std::to_string(k), rows.values[k], 0.0, 1e-12);
        if (fraction == 1e-17) {
            // Positive supported amounts cannot sum to this deliberately impossible target.
            compiled.balance[0] = -1.0;
            auto impossible = parent; impossible.residuals = compiled.evaluate(parent.coordinates).values;
            const bool refused = recording_support::refusal([&] { (void)stability_test(compiled, impossible, options); })
                .find("stability correction destroys positive support") != std::string::npos;
            tpd_compare(id + "/impossible-target", refused ? 1.0 : 0.0, 1.0, 0.0,
                recording_support::fields({recording_support::field("target_mol", -1.0)}));
        }
    }
    CHECK(nonzero_correction);
}

// #663: manufactured stationary vapor with two independent ionic composition directions.
void check_trial_refinement() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto source = properties_support::nine_species();
    auto p = properties_support::parameters(4);
    const std::vector<std::size_t> kept{0, 3, 4, 6};
    const auto take = [&](const auto& values) {
        auto result = values; result.clear();
        for (auto i : kept) result.push_back(values.at(i));
        return result;
    };
    p.segment_count = take(source.segment_count); p.sigma_constant = take(source.sigma_constant);
    p.sigma_term_component = {0, 0}; p.sigma_term_amplitude = source.sigma_term_amplitude;
    p.sigma_term_exponent = source.sigma_term_exponent;
    p.dispersion_energy_over_k = take(source.dispersion_energy_over_k);
    p.molar_mass_kg_per_mol = take(source.molar_mass_kg_per_mol); p.charge_number = take(source.charge_number);
    p.packing_diameter_angstrom = take(source.packing_diameter_angstrom);
    p.debye_huckel_diameter_angstrom = take(source.debye_huckel_diameter_angstrom);
    p.born_diameter_angstrom = take(source.born_diameter_angstrom); p.solvation_factor = take(source.solvation_factor);
    p.relative_permittivity = take(source.relative_permittivity);
    p.ion_suppression_coefficient = take(source.ion_suppression_coefficient); p.electrolyte_form = source.electrolyte_form;
    p.ionic_dispersion = source.ionic_dispersion; p.ionic_region_relative_permittivity = source.ionic_region_relative_permittivity;
    for (std::size_t i = 0; i < 4; ++i) for (std::size_t j = 0; j < 4; ++j)
        p.k_ij[i * 4 + j] = source.k_ij[kept[i] * 9 + kept[j]];
    p.site_component = {0, 0}; p.site_multiplicity = {1, 1}; p.association_active = {0, 1, 1, 0};
    p.association_energy_over_k = {0, 2425.7, 2425.7, 0}; p.association_volume = {0, .04509, .04509, 0};
    p.permittivity_form = PermittivityForm::DensityTemperature;
    p.dielectric_volume_m3_per_mol = {3.777e-4, 0.0, 0.0, 0.0};
    p.dielectric_temperature_k = {1403.0, 0.0, 0.0, 0.0};
    const HelmholtzModel model(p);
    const double temperature = 298.15, pressure = 1000.0, a = 1e-30, b = 1e-230;
    const std::vector<double> target{1.0 - 2.0 * a - 3.0 * b, a + 2.0 * b, a, b}, seed{.99, .006, .002, .002};
    auto phase = equilibrium_support::phase("V", PhaseKind::Vapor); phase.support = {0, 1, 2, 3};
    const auto root = solve_density(model, temperature, pressure, target, DensityBranch::Vapor, std::nullopt);
    const auto derivative = model.evaluate(temperature, 1.0 / root.molar_density, target, DerivativeOrder::IsothermalPhaseHessian);
    std::vector<double> shift(4);
    for (std::size_t i = 0; i < 4; ++i) shift[i] = -std::log(target[i] * root.molar_density) - derivative.gradient[2 + i];
    std::vector<std::vector<double>> transform;
    const auto trial = compile_stability_trial(model, temperature, pressure, phase, seed, shift, transform);
    const auto start = solve_density(model, temperature, pressure, seed, DensityBranch::Vapor, std::nullopt);
    auto point = trial.generic_point();
    for (std::size_t i = 0; i < 4; ++i) point[i] = std::log(seed[i]);
    point[4] = 1.0; point[5] = std::log(model.packing_fraction_coefficient(temperature, seed) * start.molar_density);
    std::fill(point.begin() + trial.primal_size, point.end(), 0.0);
    core::Capture capture(true); core::Scope scope("trial-refinement");
    std::vector<double> attempt;
    const auto result = run_driver(trial, point, structural_result(trial, scope), scope, &attempt, nullptr, Attempt::Cold, {}, false, true);
    const auto raw = trial.prepare(attempt, true);
    const auto composition = reconstruct_trial_composition(raw.composition[0], phase.support, p.charge_number, phase.kind);
    const auto inputs = recording_support::fields({recording_support::field("composition", composition),
        recording_support::field("target", target), recording_support::field("raw_coordinates", attempt),
        recording_support::field("raw_rows", trial.evaluate_at(raw).values),
        recording_support::field("numerical_rows", trial.numerical_rows(raw, trial.evaluate_at(raw).values)),
        recording_support::field("cause", result.message),
        recording_support::field("iterations", result.iterations), recording_support::field("evaluations", result.evaluations)});
    tpd_compare("trial-refinement/stationarity", result.convergence.residual, 0.0, 1e-10, inputs);
    tpd_compare("trial-refinement/charge", std::inner_product(composition.begin(), composition.end(), p.charge_number.begin(), 0.0), 0.0, 1e-12, inputs);
    tpd_compare("trial-refinement/normalization", std::accumulate(composition.begin(), composition.end(), 0.0), 1.0, 1e-12, inputs);
    for (std::size_t i = 1; i < target.size(); ++i)
        tpd_compare("trial-refinement/log-fraction/" + std::to_string(i), std::log(composition[i]), std::log(target[i]), 1e-7, inputs);
    for (double x : composition) CHECK(std::isfinite(x) && x > 0.0);
    CHECK(result.success);
}

// #347: a vapor trial stationary except for a trace species three limited log steps and 2 more below its root. The fourth
// correction meets the raw criterion, and its composition curvature, of order x_trace, raises the classified maximum above
// the rounding level of the start. That rise is inside the row criterion, so the polish returns the stationary point.
void check_trial_polish_raw_criterion() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(properties_support::neutral_ternary());
    const double temperature = 298.15, pressure = 1e5, trace = 2e-11;
    const double distance = 3.0 * policy::EQUILIBRIUM_TRIAL_LOG_STEP.value + 2.0, low = trace * std::exp(-distance);
    const std::vector<double> seed{0.5, 0.5 - low, low};
    auto phase = equilibrium_support::phase("V", PhaseKind::Vapor); phase.support = {0, 1, 2};
    const auto root = solve_density(model, temperature, pressure, seed, DensityBranch::Vapor, std::nullopt);
    const auto derivative = model.evaluate(temperature, 1.0 / root.molar_density, seed, DerivativeOrder::IsothermalPhaseHessian);
    std::vector<double> shift(3);
    for (std::size_t i = 0; i < 3; ++i) shift[i] = -std::log(seed[i] * root.molar_density) - derivative.gradient[2 + i];
    shift[2] -= distance;
    std::vector<std::vector<double>> transform;
    auto trial = compile_stability_trial(model, temperature, pressure, phase, seed, shift, transform);
    trial.inventory_upper_bounds[2] = low;  // keeps the start inside the optimizer box
    auto point = trial.generic_point();
    for (std::size_t i = 0; i < 3; ++i) point[i] = std::log(seed[i]);
    point[3] = 1.0; point[4] = std::log(model.packing_fraction_coefficient(temperature, seed) * root.molar_density);
    std::fill(point.begin() + trial.primal_size, point.end(), 0.0);
    const double criterion = trial.problem.solver_options.value(policy::row), classified = trial.classified_residual_norm(point);
    CHECK(classified < 0.1 * trace && maximum_abs(trial.evaluate(point).values) > 1.0);
    core::Scope scope("trial-polish-raw-criterion");
    const DriverLimits polish_only{0, std::chrono::steady_clock::time_point::max()};  // zero optimizer iterations
    const auto result = run_driver(trial, point, structural_result(trial, scope), scope, nullptr, &polish_only, Attempt::Cold, {}, false, true);
    tpd_compare("trial-polish-raw-criterion/stationarity", maximum_abs(result.residuals), 0.0, criterion,
        recording_support::fields({recording_support::field("start_classified", classified),
            recording_support::field("returned_classified", result.convergence.residual),
            recording_support::field("residuals", result.residuals), recording_support::field("cause", result.message)}));
    CHECK(result.success && result.convergence.residual > classified && result.convergence.residual <= criterion);
}

void check_phase_removal_inventory() {
    using namespace epcsaft::equilibrium;
    // Gross/Sadowski Table 2 and k_ij=0, gross-2001-methane-ethane/3 packet.
    const epcsaft::HelmholtzModel model(properties_support::neutral_binary());
    auto one = equilibrium_support::flash(2);
    one.phases[0].kind = PhaseKind::Vapor;
    one.phases[0].support = {0, 1};
    one.solver_options.values[epcsaft::policy::row] = 1e-10;
    const auto reference = solve_equilibrium(model, one);
    CHECK(reference.success);
    auto two = one;
    two.phases.push_back(two.phases[0]); two.phases[1].name = "V2";
    const auto compiled = compile_problem(model, two);
    for (const bool disappearing : {true, false}) {
        const std::string id = disappearing ? "removal/disappearance" : "removal/coalescence";
        auto point = compiled.generic_point();
        const auto offsets = compiled.phase_offsets();
        const double second = disappearing ? 5e-9 : 0.6;
        for (std::size_t phase = 0; phase < 2; ++phase) {
            point[offsets[phase]] = point[offsets[phase] + 1] = std::log(0.5);
            point[offsets[phase] + 2] = phase == 0 ? 1.0 - second : second;
            point[offsets[phase] + 3] = std::log(reference.packing_fractions[0]);
        }
        const auto event = check_topology(compiled, point);
        CHECK(event.event == (disappearing ? TopologyEvent::PhaseDisappeared : TopologyEvent::PhasesCoalesced));
        CHECK(disappearing ? event.phase == 1 : event.pair == std::make_pair(std::size_t{0}, std::size_t{1}));
        const auto before = compiled.prepare(point);
        std::map<std::string, double> work;
        auto [reduced, seed] = remove_discovery_phase(compiled, point, &work);
        const auto after_system = compile_problem(model, reduced);
        seed.resize(after_system.unknown_count(), 0.0); // The all-free driver recovers physical multipliers.
        const auto after = after_system.prepare(seed);
        CHECK(after.amount.size() == 1);
        tpd_compare(id + "/amount", after.amount[0], 1.0, 1e-12, {}, "mol");
        std::vector<double> inventory(2, 0.0);
        for (std::size_t i = 0; i < 2; ++i) {
            for (std::size_t phase = 0; phase < 2; ++phase)
                inventory[i] += before.amount[phase] * before.composition[phase][i];
            tpd_compare(id + "/before-component" + std::to_string(i), inventory[i], one.feed.values[i], 1e-12, {}, "mol");
            tpd_compare(id + "/after-component" + std::to_string(i), after.amount[0] * after.composition[0][i], inventory[i], 1e-12, {}, "mol");
        }
        for (std::size_t k = 0; k < compiled.rank; ++k) {
            double merged = 0.0;
            for (std::size_t i = 0; i < 2; ++i) merged += compiled.B[k][i] * after.amount[0] * after.composition[0][i];
            tpd_compare(id + "/moiety" + std::to_string(k), merged, compiled.balance[k], 1e-12, {}, "mol");
        }
        const auto final = solve_equilibrium_from_coordinates(model, reduced, seed);
        CHECK(final.success && final.phase_count == 1);
        for (std::size_t i = 0; i < 2; ++i)
            tpd_compare(id + "/final-x" + std::to_string(i), final.mole_fractions[i], reference.mole_fractions[i], 1e-9);
        tpd_compare(id + "/relative-g", (final.objective - reference.objective) / std::max(1.0, std::abs(reference.objective)), 0.0, 1e-10);
        std::vector<double> attempt;
        const auto rejected = solve_equilibrium_from_coordinates(model, two, point, &attempt);
        recording_support::observe(id + "/driver-event", "topology_event", "1",
            static_cast<double>(rejected.topology_event), std::nullopt, "native-driver", recording_support::fields({
                recording_support::field("attempt", attempt), recording_support::field("success", rejected.success ? 1U : 0U)}));
        if (!disappearing) {
            CHECK(rejected.topology_event == TopologyEvent::PhasesCoalesced && !rejected.has_state());
            CHECK(!attempt.empty());
            CHECK(check_topology(compiled, attempt).event == TopologyEvent::PhasesCoalesced);
            const auto preserved = compiled.prepare(attempt);
            tpd_compare(id + "/attempt-inventory", preserved.amount[0] + preserved.amount[1], 1.0, 1e-12, {}, "mol");
        }
    }
    // #423: a failed attempt whose liquid recipient L1 holds the methane(1e-8)/ethane feed at 300 K and 100 Pa, where
    // the sole root 0.0401 mol/m3 lies below the 7087.88 mol/m3 negative-slope sample. V2 disappears; the recipient's
    // reclosure is refused instead of reseeding L1 on that vapor-side root.
    auto gas = one;
    gas.pressure = FreeValue::fixed(100.0); gas.feed.values = {1e-8, 1.0 - 1e-8};
    const auto vapor = solve_equilibrium(model, gas);
    CHECK(vapor.success);
    auto contradicted = gas;
    contradicted.phases = {gas.phases[0], gas.phases[0]};
    contradicted.phases[0].name = "L1"; contradicted.phases[0].kind = PhaseKind::Liquid; contradicted.phases[1].name = "V2";
    const auto system = compile_problem(model, contradicted);
    auto point = system.generic_point();
    for (std::size_t phase = 0; phase < 2; ++phase) {
        const auto offset = system.phase_offsets()[phase];
        point[offset] = std::log(1e-8); point[offset + 1] = std::log1p(-1e-8);
        point[offset + 2] = phase == 0 ? 1.0 - 5e-9 : 5e-9;
        point[offset + 3] = std::log(vapor.packing_fractions[0]);
    }
    const auto event = check_topology(system, point);
    CHECK(event.event == TopologyEvent::PhaseDisappeared && event.phase == 1 && system.problem.phases[1].name == "V2");
    const auto cause = recording_support::refusal([&] { (void)remove_discovery_phase(system, point); });
    tpd_compare("removal/contradicted-recipient-refused",
        cause.find("liquid branch not admitted by the finite search: the sole stable root 0.04009108") != std::string::npos
            && cause.find("below the negative-slope sample 7087.88") != std::string::npos ? 1.0 : 0.0, 1.0, 0.0,
        recording_support::fields({recording_support::field("dropped", system.problem.phases[1].name),
            recording_support::field("cause", cause)}));
}

void check_tangent_plane_curvature() {
    using namespace epcsaft::equilibrium;
    const epcsaft::HelmholtzModel model(properties_support::neutral_binary());
    auto phase = equilibrium_support::phase("V", PhaseKind::Vapor);
    phase.support = {0, 1};
    std::vector<std::vector<double>> transform;
    const auto shifted = compile_stability_trial(model, 300.0, 1e5, phase, {0.25, 0.75}, {2.0, -3.0}, transform);
    const auto unshifted = compile_stability_trial(model, 300.0, 1e5, phase, {0.25, 0.75}, {0.0, 0.0}, transform);
    for (const auto& bound : inventory_bounds(shifted, phase.support, false, 0.0)) {
        CHECK(bound.feed_normalized_amount);
        tpd_compare("trial-inventory/" + std::to_string(bound.species), shifted.inventory_upper_bounds[bound.species],
            *bound.feed_normalized_amount, epcsaft::policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    }
    auto full = shifted.generic_point();
    full[0] = std::log(0.25); full[1] = std::log(0.75); full[2] = 1.0; full[3] = std::log(0.1);
    const auto hs = shifted.hessian(full), h0 = unshifted.hessian(full);
    const std::size_t nfull = full.size();
    for (std::size_t i = 0; i < nfull; ++i) for (std::size_t j = 0; j < nfull; ++j) {
        const double term = i == j && i < 2 ? (i == 0 ? 0.5 : -2.25)
            : i == 2 && j < 2 ? (j == 0 ? 0.5 : -2.25)
            : j == 2 && i < 2 ? (i == 0 ? 0.5 : -2.25) : 0.0;
        tpd_compare("plane-curvature/" + std::to_string(i) + "/" + std::to_string(j), hs[i * nfull + j] - h0[i * nfull + j], term, 1e-12);
    }
    auto point = full; point.resize(shifted.primal_size);
    GibbsMinimizer nlp(shifted, full);
    Ipopt::Index variables = 0, constraints = 0, jacobian_entries = 0, hessian_entries = 0;
    Ipopt::TNLP::IndexStyleEnum index_style;
    CHECK(nlp.get_nlp_info(variables, constraints, jacobian_entries, hessian_entries, index_style));
    const std::size_t n = point.size(), m = static_cast<std::size_t>(constraints);
    std::vector<double> weights(m);
    for (std::size_t i = 0; i < m; ++i) weights[i] = 0.2 * (i + 1);
    std::vector<double> gradient(n), jac(m * n), h(hessian_entries);
    std::vector<Ipopt::Index> hr(h.size()), hc(h.size());
    CHECK(nlp.eval_grad_f(variables, point.data(), true, gradient.data()));
    CHECK(nlp.eval_jac_g(variables, point.data(), false, constraints, jacobian_entries, nullptr, nullptr, jac.data()));
    CHECK(nlp.eval_h(variables, point.data(), false, 0.7, constraints, weights.data(), true, hessian_entries, hr.data(), hc.data(), nullptr));
    CHECK(nlp.eval_h(variables, point.data(), false, 0.7, constraints, weights.data(), false, hessian_entries, nullptr, nullptr, h.data()));
    const auto rows = callback_rows(shifted);
    for (double step : {1e-4, 3e-5, 1e-5}) {
        double first_error = 0.0, second_error = 0.0;
        for (std::size_t column = 0; column < n; ++column) {
            auto plus = point, minus = point;
            plus[column] += step; minus[column] -= step;
            const auto up = shifted.evaluate(plus), down = shifted.evaluate(minus);
            const double df = (up.objective - down.objective) / (2.0 * step);
            first_error = std::max(first_error, std::abs(df - gradient[column]) / std::max(1.0, std::abs(gradient[column])));
            for (std::size_t row = 0; row < m; ++row) {
                const double dg = (up.values[rows[row]] - down.values[rows[row]]) / (2.0 * step);
                first_error = std::max(first_error, std::abs(dg - jac[row * n + column]) / std::max(1.0, std::abs(jac[row * n + column])));
            }
            const auto gp = weighted_gradient(shifted, plus, weights, 0.7), gm = weighted_gradient(shifted, minus, weights, 0.7);
            for (std::size_t entry = 0; entry < h.size(); ++entry) if (static_cast<std::size_t>(hc[entry]) == column) {
                const double dh = (gp[hr[entry]] - gm[hr[entry]]) / (2.0 * step);
                second_error = std::max(second_error, std::abs(dh - h[entry]) / std::max(1.0, std::abs(h[entry])));
            }
        }
        const auto inputs = recording_support::fields({recording_support::field("step", step), recording_support::field("point", point)});
        tpd_compare("plane-stencil/first/" + recording_support::number(step), first_error, 0.0, 1e-7, inputs);
        tpd_compare("plane-stencil/second/" + recording_support::number(step), second_error, 0.0, 1e-5, inputs);
    }
}

// #29: exact replay across parents protects pressure admission and the candidate plane from reuse.
void check_prepared_supplied_trials() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto exercise = [&](const HelmholtzModel& model, EquilibriumProblem a, std::vector<PhaseSpec> trials) {
        auto b = a; b.pressure.value *= 1.2; b.feed.values[0] *= 1.1;
        const auto ca = compile_problem(model, a), cb = compile_problem(model, b);
        const auto ra = solve_compiled(ca), rb = solve_compiled(cb);
        CHECK(ra.has_state() && rb.has_state());
        auto invalid = trials.front(); invalid.composition_guess[invalid.support.back()] = 0.0;
        auto outside = trials.front(); outside.packing_guess = -0.1;
        auto unrooted = trials.front(); unrooted.packing_guess.reset();
        trials.insert(trials.begin(), invalid); trials.insert(trials.begin() + 2, outside);
        trials.push_back(unrooted); trials.push_back(trials[1]);
        StabilityOptions fresh; fresh.trials = trials; fresh.evaluate_supplied_trials = true;
        fresh.standard_uncertainty_over_rt.assign(model.parameters().component_count(), 1e-7);
        auto prepared = fresh; prepared.trials.reset(); prepared.evaluate_supplied_trials = false;
        prepared.prepared_trials = prepare_supplied_trials(model, a.temperature.value, trials);
        const auto first = stability_test(ca, ra, prepared);
        const auto second = stability_test(cb, rb, prepared);
        const auto again = stability_test(ca, ra, prepared);
        CHECK(supplied_records::text(first, true) == supplied_records::text(again, true));
        CHECK(supplied_records::text(first) == supplied_records::text(stability_test(ca, ra, fresh)));
        CHECK(supplied_records::text(second) == supplied_records::text(stability_test(cb, rb, fresh)));
        for (auto budget : {std::size_t(0), std::size_t(2)}) {
            fresh.trial_budget = prepared.trial_budget = budget;
            const auto x = stability_test(ca, ra, fresh), y = stability_test(ca, ra, prepared);
            CHECK(!x.completed && supplied_records::text(x) == supplied_records::text(y));
        }
        fresh.trial_budget.reset(); prepared.trial_budget.reset();
        CHECK(first.work.at("trial_invocations") == stability_test(ca, ra, fresh).work.at("trial_invocations"));
        regression::Observation observation;
        observation.kind = regression::ObservationKind::Stability;
        observation.form = regression::ResidualForm::Difference;
        observation.observed = 0.0; observation.problem = a; observation.stability_options = prepared;
        CHECK(recording_support::refusal([&] { regression::validate(observation, model); }).find("Full optimized stability trials") != std::string::npos);
        auto mixed = prepared; mixed.trials = trials;
        CHECK(recording_support::refusal([&] { stability_test(ca, ra, mixed); }) == "prepared trials given together with trials");
        const HelmholtzModel other(model.parameters()); const auto co = compile_problem(other, a);
        CHECK(recording_support::refusal([&] { stability_test(co, solve_compiled(co), prepared); }) == "prepared trials model mismatch");
        auto hotter = a; hotter.temperature.value = std::nextafter(a.temperature.value, INFINITY);
        const auto ch = compile_problem(model, hotter);
        CHECK(recording_support::refusal([&] { stability_test(ch, solve_compiled(ch), prepared); }) == "prepared trials temperature mismatch");
        CHECK(recording_support::refusal([&] { stability_measure(ca, ra, prepared); }).find("Full optimized") != std::string::npos);
        auto discovery = a; discovery.phases.clear(); discovery.topology_declared = false; discovery.discovery = prepared;
        CHECK(recording_support::refusal([&] { discover_phases(model, discovery); }) == "prepared trials are not phase discovery");
        auto omitted = trials; omitted[0].support.clear(); omitted[0].support_declared = false;
        CHECK(recording_support::refusal([&] { prepare_supplied_trials(model, a.temperature.value, omitted); }) == "prepared trial requires declared support");
        return first;
    };
    {
        auto parameters = properties_support::aqueous_electrolyte();
        parameters.permittivity_form = PermittivityForm::DensityTemperature;
        parameters.dielectric_volume_m3_per_mol = {3.777e-4, 0.0, 0.0};
        parameters.dielectric_temperature_k = {1403.0, 0.0, 0.0};
        const HelmholtzModel model(parameters);
        auto a = equilibrium_support::flash(3); a.phases.resize(1); a.feed.values = {0.98, 0.01, 0.01};
        a.temperature = FreeValue::fixed(298.15); a.pressure = FreeValue::fixed(1000.0);
        std::vector<PhaseSpec> trials;
        for (auto kind : {PhaseKind::Liquid, PhaseKind::Vapor}) {
            auto phase = a.phases[0]; phase.kind = kind; phase.support = {0, 1, 2}; phase.support_declared = true;
            phase.composition_guess = kind == PhaseKind::Vapor ? std::vector<double>{1.0 - 2e-8, 1e-8, 1e-8} : a.feed.values;
            const auto root = solve_density(model, 298.15, 1000.0, phase.composition_guess, branch_of(kind), {});
            phase.packing_guess = model.packing_fraction_coefficient(298.15, phase.composition_guess) * root.molar_density;
            trials.push_back(phase); phase.packing_guess = *phase.packing_guess * 1.1; trials.push_back(phase);
            if (kind == PhaseKind::Vapor) { phase.packing_guess = 0.4; trials.push_back(phase); }
        }
        const auto r = exercise(model, a, trials);
        CHECK(r.trials[1].evidence == "evaluated" && !r.trials[1].quantities.count("density_side"));
        CHECK(r.trials[4].evidence == "evaluated" && r.trials[4].quantities.at("density_side") == static_cast<double>(DensityBranch::Vapor));
        for (std::size_t i : {std::size_t(5), std::size_t(6)})
            CHECK(!r.trials[i].raw_coordinates.empty() && !r.trials[i].raw_residuals.empty()
                && !r.trials[i].composition.empty() && !r.trials[i].quantities.count("g_over_rt"));
    }
    {
        const HelmholtzModel model(properties_support::aqueous_electrolyte());
        auto a = equilibrium_support::flash(3); a.phases.resize(1); a.feed.values = {0.98, 0.01, 0.01};
        a.temperature = FreeValue::fixed(298.15); a.pressure = FreeValue::fixed(1000.0);
        auto phase = a.phases[0]; phase.support = {0, 1, 2}; phase.support_declared = true;
        phase.composition_guess = a.feed.values;
        const auto root = solve_density(model, 298.15, 1000.0, phase.composition_guess, DensityBranch::Liquid, {});
        phase.packing_guess = model.packing_fraction_coefficient(298.15, phase.composition_guess) * root.molar_density;
        auto off = phase; off.packing_guess = *phase.packing_guess * 1.1;
        const auto r = exercise(model, a, {phase, off});
        CHECK(r.trials[1].evidence == "evaluated");
        CHECK(r.trials[1].quantities.at("density_side") == static_cast<double>(DensityBranch::Liquid));
        CHECK(r.trials[4].quantities.at("density_side") == r.trials[1].quantities.at("density_side"));
        CHECK(r.trials[4].quantities.at("molar_density_mol_m3") == r.trials[1].quantities.at("molar_density_mol_m3"));
        CHECK(r.supplied_minima().size() == 1);
        std::cout << std::setprecision(17) << "packed and rooted liquid density mol/m3 "
            << r.trials[1].quantities.at("molar_density_mol_m3") << " TPD/RT " << r.trials[1].quantities.at("tpd_over_rt")
            << " minima " << r.supplied_minima().size() << '\n';
        CHECK(!r.trials[3].raw_residuals.empty() && !r.trials[3].composition.empty()
            && r.trials[3].quantities.count("condensed_root_log_displacement") && !r.trials[3].quantities.count("g_over_rt"));
    }
    {
        auto parameters = properties_support::parameters(4);
        const auto ethane = properties_support::ethane();
        for (std::size_t i = 0; i < 4; ++i) {
            parameters.segment_count[i] = ethane.segment_count[0]; parameters.sigma_constant[i] = ethane.sigma_constant[0];
            parameters.dispersion_energy_over_k[i] = ethane.dispersion_energy_over_k[0];
            parameters.molar_mass_kg_per_mol[i] = ethane.molar_mass_kg_per_mol[0];
        }
        const HelmholtzModel model(parameters);
        auto a = equilibrium_support::flash(4); a.temperature = FreeValue::fixed(200.0); a.feed.values = {1.0, 0.0, 0.0, 0.0};
        a.reactions = {{"s1=s2", {0.0, -1.0, 1.0, 0.0}, 1.0}};
        auto pure = a.phases[0]; pure.support = {0}; pure.support_declared = true; pure.composition_guess = {1.0, 0.0, 0.0, 0.0}; pure.packing_guess = 0.4;
        auto full = pure; full.support = {0, 1, 2}; full.composition_guess = {0.98, 0.01, 0.01, 0.0};
        auto outside = pure;
        outside.support = {3}; outside.composition_guess = {0.0, 0.0, 0.0, 1.0};
        const auto prepared = exercise(model, a, {pure, full});
        CHECK(prepared.trials[1].evidence == "evaluated" && prepared.trials[3].evidence == "evaluated_without_positive_donor");
        const auto compiled = compile_problem(model, a);
        const auto parent = solve_compiled(compiled);
        StabilityOptions options;
        options.evaluate_supplied_trials = true;
        options.trials = std::vector<PhaseSpec>{pure, full, outside};
        const auto r = stability_test(compiled, parent, options);
        CHECK(r.completed && r.trials.size() == 3);
        CHECK(r.trials[0].evidence == "evaluated" && r.trials[1].evidence == "evaluated_without_positive_donor"
            && r.trials[2].evidence == "not_applicable");
        CHECK(r.undecided() == (std::vector<std::size_t>{1, 2}));
    }
    {
        const HelmholtzModel model(properties_support::neutral_binary());
        auto a = equilibrium_support::flash(2); a.phases.resize(1);
        auto phase = a.phases[0]; phase.kind = PhaseKind::Vapor; phase.support = {0, 1}; phase.support_declared = true;
        phase.composition_guess = {0.5, 0.5}; phase.packing_guess = 0.001;
        const auto one = prepare_supplied_trials(model, a.temperature.value, {phase});
        const auto two = prepare_supplied_trials(model, a.temperature.value, {phase, phase});
        CHECK(one->work.at("energy_evaluations") == 3 && two->work.at("energy_evaluations") == 5);
        CHECK(one->work.at("reconstruction_evaluations") == 2 && two->work.at("reconstruction_evaluations") == 4);
        const auto c = compile_problem(model, a); const auto r = solve_compiled(c);
        StabilityOptions options; options.evaluate_supplied_trials = true; options.trials = std::vector<PhaseSpec>{phase};
        const auto single = stability_test(c, r, options);
        options.trials = std::vector<PhaseSpec>{phase, phase}; const auto pair = stability_test(c, r, options);
        CHECK(pair.work.at("energy_evaluations") - single.work.at("energy_evaluations") == 2);
        options.trials.reset(); options.prepared_trials = one; const auto replay_single = stability_test(c, r, options);
        options.prepared_trials = two; const auto replay_pair = stability_test(c, r, options);
        CHECK(replay_single.work.at("energy_evaluations") == replay_pair.work.at("energy_evaluations"));
        CHECK(replay_pair.work.at("trial_invocations") == 2 && replay_single.work.at("trial_invocations") == 1);
        exercise(model, a, {phase});
    }
    {
#include "fixtures/piperazine-a32-split.inc"
        q.phases.resize(1);
        const auto c = compile_problem(model, q); const auto r = solve_compiled(c); CHECK(r.has_state());
        auto phase = q.phases[0]; phase.composition_guess = c.prepare(r.coordinates).composition[0];
        phase.packing_guess = r.packing_fractions[0]; phase.support_declared = true;
        exercise(model, q, {phase});
    }
}

// EqID tangent_plane_distance and present_phase_tangent_plane_identity (#300).
void check_supplied_tangent_plane(const epcsaft::equilibrium::CompiledSystem& c,
    const epcsaft::equilibrium::EquilibriumResult& central,
    const epcsaft::equilibrium::StabilityReport& minima, const std::string& id, bool stationary = true) {
    using namespace epcsaft::equilibrium;
    const auto& model = *c.model;
    const auto at = c.prepare(central.coordinates);
    const double eps = std::numeric_limits<double>::epsilon();
    for (std::size_t i = 0; i < c.n_feed.size(); ++i) {
        double plane = 0.0;
        for (std::size_t k = 0; k < c.rank; ++k) plane += c.B[k][i] * central.multipliers[k];
        tpd_compare(id + "/chemical-plane/" + std::to_string(i), minima.plane_over_rt[i], plane,
            32.0 * eps * std::max(1.0, std::abs(plane)));
    }
    const auto evaluate = [&](PhaseSpec phase, const std::vector<double>& w, std::optional<double> eta) {
        phase.composition_guess = w; phase.packing_guess = eta;
        StabilityOptions options; options.evaluate_supplied_trials = true;
        options.trials = std::vector<PhaseSpec>{phase};
        return stability_test(c, central, options);
    };
    for (std::size_t i = 0; i < minima.trials.size(); ++i) {
        const auto& t = minima.trials[i];
        if (!t.quantities.count("tpd_over_rt")) continue;
        std::vector<std::vector<double>> transform;
        const auto trial = compile_stability_trial(model, at.temperature, at.pressure, t.phase,
            t.composition, minima.standard_over_rt, transform);
        const auto raw = trial.prepare(t.raw_coordinates, true);
        const auto replay = evaluate(t.phase, t.composition, raw.eta[0]);
        CHECK(replay.trials.size() == 1);
        const auto& e = replay.trials[0]; const auto& q = e.quantities;
        double p0 = 0.0, p1 = 0.0;
        for (auto j : t.phase.support) {
            p0 += t.composition[j] * minima.plane_over_rt[j];
            p1 += e.composition[j] * replay.plane_over_rt[j];
        }
        const double scale = std::max({1.0, std::abs(t.quantities.at("g_over_rt")), std::abs(q.at("g_over_rt")), std::abs(p0), std::abs(p1)});
        const auto inputs = recording_support::fields({recording_support::field("S", scale),
            recording_support::field("raw_eta", raw.eta[0]), recording_support::field("evaluated_eta", q.at("packing_fraction")),
            recording_support::field("input_l1", q.at("input_reconstruction_l1")), recording_support::field("minimum", t.quantities.at("tpd_over_rt"))});
        tpd_compare(id + "/minimum-replay/" + std::to_string(i), q.at("tpd_over_rt"), t.quantities.at("tpd_over_rt"), 32.0 * eps * scale, inputs);
        if (t.optimizer.success) tpd_compare(id + "/optimizer-eta/" + std::to_string(i), t.optimizer.packing_fractions[0], raw.eta[0], 32.0 * eps * raw.eta[0], inputs);
        if (e.composition == t.composition && q.at("packing_fraction") == raw.eta[0])
            tpd_compare(id + "/same-final-point/" + std::to_string(i), q.at("tpd_over_rt"), t.quantities.at("tpd_over_rt"), 0.0, inputs);
        CHECK(e.split_checks.empty() && e.split_coordinates.empty() && !e.resolved_descent);
    }
    if (!stationary) return;
    auto corrected = central.coordinates;
    std::copy(minima.candidate_coordinates.begin(), minima.candidate_coordinates.end(), corrected.begin());
    const auto nearby = c.prepare(corrected);
    for (std::size_t p = 0; stationary && p < at.amount.size(); ++p) if (at.amount[p] > 0.0) {
        for (bool repair : {false, true}) {
            const auto& point = repair ? nearby : at;
            const auto evaluated = evaluate(c.problem.phases[p], point.composition[p], point.eta[p]);
            const auto& t = evaluated.trials[0]; const auto& q = t.quantities;
            const std::string name = id + (repair ? "/corrected/" : "/public/") + std::to_string(p);
            const auto inputs = recording_support::fields({recording_support::field("tpd", q.at("tpd_over_rt")),
                recording_support::field("correction", q.at("donor_correction_over_rt")),
                recording_support::field("pressure_row", q.at("pressure_row")), recording_support::field("input_l1", q.at("input_reconstruction_l1"))});
            tpd_compare(name + "/zero", q.at("tpd_over_rt"), 0.0, q.at("descent_error_estimate_over_rt"), inputs);
            const double v = q.at("volume_m3_per_mol");
            const auto d = model.evaluate(at.temperature, v, t.composition, epcsaft::DerivativeOrder::IsothermalPhaseHessian);
            double chemical = 0.0, charge = 0.0, electric = 0.0;
            std::size_t offset = c.primal_size + c.rank;
            for (const auto& row : c.rows) if (row.kind == RowKind::Electro) {
                if (row.phase == p) electric = central.coordinates[offset];
                ++offset;
            }
            for (auto j : t.phase.support) {
                charge += model.parameters().charge_number[j] * t.composition[j];
                chemical += t.composition[j] * (std::log(t.composition[j] / v)
                    + d.gradient[2 + j] + evaluated.standard_over_rt[j] - evaluated.plane_over_rt[j]
                    - electric * model.parameters().charge_number[j]);
            }
            tpd_compare(name + "/full-identity", q.at("tpd_over_rt"), chemical + electric * charge - q.at("pressure_row"), 32.0 * eps * std::max(1.0, std::abs(q.at("g_over_rt"))), inputs);
        }
        const auto rooted = evaluate(c.problem.phases[p], at.composition[p], std::nullopt);
        const auto& t = rooted.trials[0]; const auto& q = t.quantities;
        const auto root = epcsaft::solve_density(model, at.temperature, at.pressure, t.composition,
            t.phase.kind == PhaseKind::Liquid ? epcsaft::DensityBranch::Liquid : epcsaft::DensityBranch::Vapor, std::nullopt);
        tpd_compare(id + "/root-density/" + std::to_string(p), q.at("molar_density_mol_m3") / root.molar_density, 1.0, 32.0 * eps,
            recording_support::fields({recording_support::field("composition", t.composition), recording_support::field("density", q.at("molar_density_mol_m3"))}));
        tpd_compare(id + "/root-pressure/" + std::to_string(p), q.at("pressure_row"), 0.0, 1e-10);
    }
    auto phase = c.problem.phases[0]; phase.composition_guess = at.composition[0]; phase.packing_guess = at.eta[0];
    auto invalid = phase; invalid.composition_guess[invalid.support.back()] = 0.0;
    StabilityOptions options; options.evaluate_supplied_trials = true; options.trials = std::vector<PhaseSpec>{phase, invalid, phase};
    const auto ordered = stability_test(c, central, options);
    CHECK(ordered.trials.size() == 3 && ordered.trials[0].quantities == ordered.trials[2].quantities);
    CHECK(ordered.trials[1].message.find("nonpositive/nonfinite trial composition") != std::string::npos && ordered.trials[1].quantities.empty());
    tpd_compare(id + "/ordered-repeat", ordered.trials[0].quantities.at("tpd_over_rt"), ordered.trials[2].quantities.at("tpd_over_rt"), 0.0);
    phase.packing_guess = -0.1; options.trials = std::vector<PhaseSpec>{phase};
    const auto unavailable = stability_test(c, central, options);
    CHECK(unavailable.trials[0].message.find("stability point outside packing domain") != std::string::npos && unavailable.trials[0].quantities.empty());
    phase.packing_guess = at.eta[0]; options.trials = std::vector<PhaseSpec>{phase};
    options.standard_uncertainty_over_rt.assign(c.n_feed.size(), 1e-7);
    const auto uncertainty = stability_test(c, central, options);
    tpd_compare(id + "/standard-uncertainty", uncertainty.trials[0].quantities.at("standard_error_estimate_over_rt"), 2e-7, 32.0 * eps * 2e-7);
}

void check_density_correlated_ion_suppression_admission() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    auto p = properties_support::aqueous_electrolyte();
    p.permittivity_form = PermittivityForm::DensityTemperatureIonSuppression;
    p.dielectric_volume_m3_per_mol = {3.777e-4, 0, 0};
    p.dielectric_temperature_k = {1403, 0, 0};
    const std::string vacuum = "unit vacuum limit";
    auto charged = equilibrium_support::phase("charged-liquid", PhaseKind::Liquid);
    charged.support = {0, 1, 2}; charged.support_declared = true;
    auto neutral = equilibrium_support::phase("neutral-vapor", PhaseKind::Vapor);
    neutral.support = {0}; neutral.support_declared = true;
    const auto report_trials = [](const std::string& id, const StabilityReport& report) {
        for (std::size_t j = 0; j < report.trials.size(); ++j) {
            const auto& t = report.trials[j];
            const auto inputs = recording_support::fields({
                recording_support::field("seed", t.seed), recording_support::field("evidence", t.evidence),
                recording_support::field("composition", t.composition), recording_support::field("raw_rows", t.raw_residuals),
                recording_support::field("cause", t.message), recording_support::field("descent", t.resolved_descent)});
            const auto prefix = "density-correlated-ion-suppression/" + id + "/" + std::to_string(j);
            recording_support::observe(prefix, "resolved_descent", "1", t.resolved_descent, std::nullopt, "native-stability-trial", inputs);
            for (const auto* name : {"tpd_over_rt", "donor_slope_over_rt", "descent_error_estimate_over_rt",
                                     "molar_density_mol_m3", "pressure_row", "pressure_density_derivative",
                                     "negative_slope_density_mol_m3", "condensed_root_residual"})
                if (t.quantities.count(name)) recording_support::observe(prefix + "/" + name, name, "native", t.quantities.at(name),
                    std::nullopt, "native-stability-trial", inputs);
        }
    };

    std::map<std::pair<double, std::string>, StabilityReport> reference_reports;
    for (auto form : {PermittivityForm::DensityTemperature, PermittivityForm::DensityTemperatureIonSuppression,
                     PermittivityForm::DensityTemperatureSusceptibilitySuppression}) {
        p.permittivity_form = form;
        const bool adopted = form == PermittivityForm::DensityTemperature;
        const bool quotient = form == PermittivityForm::DensityTemperatureIonSuppression;
        const char* label = adopted ? "adopted" : quotient ? "quotient" : "susceptibility";
        const auto check_report = [&](double temperature, const char* kind, bool nonzero, const StabilityReport& report) {
            const auto key = std::make_pair(temperature, std::string(kind));
            if (adopted) {
                reference_reports.emplace(key, report);
                return;
            }
            if (quotient) return;
            const auto& reference = reference_reports.at(key);
            if (!nonzero) CHECK(report.trials.size() == reference.trials.size());
            for (std::size_t j = 0; j < report.trials.size(); ++j) {
                const auto& trial = report.trials[j];
                CHECK(trial.message.find(vacuum) == std::string::npos);
                CHECK(trial.message.find("condensed domain") == std::string::npos);
                if (nonzero) continue;
                const auto& other = reference.trials[j];
                CHECK(trial.seed == other.seed && trial.evidence == other.evidence);
                CHECK(trial.quantities.size() == other.quantities.size());
                for (const auto& [quantity, value] : trial.quantities) {
                    const double expected = other.quantities.at(quantity);
                    CHECK(std::memcmp(&value, &expected, sizeof(double)) == 0);
                }
            }
        };
        for (bool suppressed : {false, true}) {
            p.ion_suppression_coefficient = suppressed ? std::vector<double>{0, 3.62, 6.80} : std::vector<double>{0, 0, 0};
            if (adopted && suppressed) continue;
            const HelmholtzModel model(p);
            auto problem = equilibrium_support::flash(3);
            problem.feed.values = {0.98, 0.01, 0.01};
            problem.pressure = FreeValue::fixed(1000);
            problem.solver_options.values[policy::row] = 1e-10;
            const std::string alpha = suppressed ? "nonzero" : "zero";
            for (double temperature : {298.15, 800.0}) {
                problem.temperature = FreeValue::fixed(temperature);
                const bool liquid_side = temperature == 298.15;
                const auto compiled = compile_problem(model, problem);
                const auto solved = solve_compiled(compiled);
                CHECK(solved.success);
                auto trial = charged;
                trial.composition_guess = problem.feed.values;
                StabilityOptions options;
                options.trials = std::vector<PhaseSpec>{charged};
                const auto optimized = stability_test(compiled, solved, options);
                const std::string id = std::string(label) + "/" + alpha + (liquid_side ? "/liquid" : "/loopless");
                report_trials(id + "/optimized", optimized);

                check_report(temperature, "optimized", suppressed, optimized);
                auto request = problem;
                request.phases.clear(); request.topology_declared = false; request.discovery = options;
                const auto discovery = discover_phases(model, request);
                CHECK(discovery.discovery && !discovery.discovery->rounds.empty());
                const auto& discovered = discovery.discovery->rounds.front();
                report_trials(id + "/discovery", discovered);
                check_report(temperature, "discovery", suppressed, discovered);
                if (quotient) for (const auto* report : {&optimized, &discovered}) {
                    const auto admitted = std::any_of(report->trials.begin(), report->trials.end(), [](const auto& item) {
                        return item.quantities.count("tpd_over_rt") && item.quantities.count("negative_slope_density_mol_m3");
                    });
                    if (liquid_side) CHECK(admitted);
                    else {
                        // The uniform, salt-rich seed can find its own dense endpoint at 800 K.
                        const auto seed = std::find_if(report->trials.begin(), report->trials.end(), [](const auto& item) {
                            return item.seed == "near-pure-0";
                        });
                        CHECK(seed != report->trials.end());
                        CHECK(seed->evidence == "unresolved" && seed->message.find(vacuum) != std::string::npos);
                        CHECK(!seed->resolved_descent && seed->split_checks.empty() && !seed->quantities.count("tpd_over_rt"));
                        CHECK(!seed->quantities.count("addition_root_residual"));
                    }
                }
                if (quotient && liquid_side) CHECK(discovery.discovery->declarations.size() == 1);
                options.evaluate_supplied_trials = true;
                if (liquid_side) {
                    auto gas = trial;
                    const auto gas_root = solve_density(model, temperature, 1000, gas.composition_guess, DensityBranch::Vapor, {});
                    gas.packing_guess = model.packing_fraction_coefficient(temperature, gas.composition_guess) * gas_root.molar_density;
                    auto vapor = neutral; vapor.composition_guess = {1, 0, 0};
                    options.trials = std::vector<PhaseSpec>{trial, gas, vapor};
                    const auto supplied = stability_test(compiled, solved, options);
                    report_trials(id + "/supplied", supplied);
                    check_report(temperature, "supplied", suppressed, supplied);
                    CHECK(supplied.trials.size() == 3);
                    CHECK(supplied.trials[0].evidence == "evaluated");
                    if (quotient) {
                        CHECK(supplied.trials[1].evidence == "unresolved" && supplied.trials[1].message.find(vacuum) != std::string::npos);
                        CHECK(!supplied.trials[1].resolved_descent && !supplied.trials[1].quantities.count("tpd_over_rt"));
                    } else CHECK(supplied.trials[1].evidence == "evaluated");
                    CHECK(supplied.trials[2].evidence == "evaluated");
                    auto vapor_declaration = problem; trial.kind = PhaseKind::Vapor; vapor_declaration.phases = {trial};
                    const auto cause = recording_support::refusal([&] { (void)compile_problem(model, vapor_declaration); });
                    // Admission can still refuse a charged Vapor in the omitted-charge phase.
                    CHECK(quotient ? cause.find(vacuum) != std::string::npos
                        : cause == "charged vapor cannot be the omitted-charge phase");
                    recording_support::observe(id + "/charged-vapor", "available", "1", 0, std::nullopt, "support-resolution",
                        recording_support::fields({recording_support::field("cause", cause)}));
                } else {
                    options.trials = std::vector<PhaseSpec>{trial};
                    const auto supplied = stability_test(compiled, solved, options);
                    report_trials(id + "/supplied", supplied);
                    check_report(temperature, "supplied", suppressed, supplied);
                    CHECK(supplied.trials.size() == 1);
                    if (quotient) {
                        CHECK(supplied.trials[0].evidence == "unresolved" && supplied.trials[0].message.find(vacuum) != std::string::npos);
                        CHECK(!supplied.trials[0].resolved_descent && !supplied.trials[0].quantities.count("tpd_over_rt"));
                    } else CHECK(supplied.trials[0].evidence == "evaluated");
                }
            }
        }

        if (adopted) continue;
        // The supplied composition itself has a nonpositive suppression denominator.
        p.ion_suppression_coefficient = {0, -1.29, -1.29};
        const HelmholtzModel model(p);
        auto problem = equilibrium_support::flash(3);
        problem.temperature = FreeValue::fixed(298.15);
        problem.feed.values = {0.996, 0.002, 0.002};
        const auto compiled = compile_problem(model, problem);
        const auto solved = solve_compiled(compiled);
        CHECK(solved.success);
        charged.composition_guess = {0.2, 0.4, 0.4};
        StabilityOptions supplied;
        supplied.evaluate_supplied_trials = true; supplied.trials = std::vector<PhaseSpec>{charged};
        const auto refused = stability_test(compiled, solved, supplied);
        report_trials(std::string(label) + "/denominator-refusal", refused);
        CHECK(refused.trials.size() == 1);
        CHECK(refused.trials[0].evidence == "unresolved");
        CHECK(refused.trials[0].message.find("suppression denominator") != std::string::npos);
        CHECK(!refused.trials[0].resolved_descent && !refused.trials[0].quantities.count("tpd_over_rt"));
    }
}

void check_ion_suppression_reacting_liquid_actions() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    auto parameters = properties_support::aqueous_electrolyte();
    parameters.permittivity_form = PermittivityForm::DensityTemperatureIonSuppression;
    parameters.dielectric_volume_m3_per_mol = {3.777e-4, 0, 0};
    parameters.dielectric_temperature_k = {1403, 0, 0};
    parameters.ion_suppression_coefficient = {0, 3.62, 6.80};
    constexpr double T = 298.15, P = 1e5, eps = std::numeric_limits<double>::epsilon();
    auto problem = equilibrium_support::flash(3);
    problem.temperature = FreeValue::fixed(T);
    problem.pressure = FreeValue::fixed(P);
    problem.feed.values = {1.0, 1e-6, 1e-6};
    ReactionSpec reaction;
    reaction.name = "water-to-ion-pair";
    reaction.stoichiometry = {-1, 1, 1};
    reaction.correlation = ReactionLogPolynomial{std::log(1e-8), 0, 0, 0, T, 250, 350, "analytic-source"};
    reaction.reference = ReactionReference{std::nullopt, ReferenceSourceBasis::RawMoleFractionInfiniteDilution};
    problem.reactions = {reaction};
    NeutralReferenceDeclaration reference;
    reference.solvent_index = 0;
    reference.solute_molality_ratios = {0, 1, 1};
    reference.standard_molality_mol_per_kg = 1;
    problem.source_reference = reference;
    const HelmholtzModel model(parameters, {{ParameterFamily::IonSuppressionCoefficient, {1}}});
    const auto compiled = compile_problem(model, problem);
    const auto central = solve_compiled(compiled);
    CHECK(central.success);
    SolvedStateActionDirection motion;
    motion.feed_amounts_mol = {0, 0, 0};
    motion.active_parameters = {1};
    const auto batch = solved_state_first_actions(compiled, central, {{SolvedStateObservableKind::PhaseMoleFraction, 0, 1}}, {motion}).front();
    const auto action = batch.results.front();
    if (!action.action) throw std::runtime_error(std::string(solved_state_status_name(action.status))
        + ": " + action.diagnostic_message.value_or(""));
    const auto resolve = [&](double alpha_change) {
        auto changed = parameters;
        changed.ion_suppression_coefficient[1] += alpha_change;
        const HelmholtzModel candidate(changed);
        const auto solved = solve_equilibrium(candidate, problem);
        CHECK(solved.success);
        return solved.mole_fractions[1];
    };
    const double h = 0.5;
    const double coarse = (resolve(h) - resolve(-h))/(2*h);
    const double fine = (resolve(h/2) - resolve(-h/2))/h;
    const double richardson = (4*fine - coarse)/3;
    tpd_compare("ion-suppression/reacting-composition-action", *action.action, richardson,
        std::abs(fine - coarse) + 32*eps*central.mole_fractions[1]/h,
        recording_support::fields({recording_support::field("central_x", central.mole_fractions),
            recording_support::field("central_residual", central.convergence.residual),
            recording_support::field("linear_residual", batch.diagnostics.maximum_linear_residual.value_or(NAN)),
            recording_support::field("coarse", coarse),
            recording_support::field("fine", fine), recording_support::field("step", h)}));

    auto trial = compiled.problem.phases[0]; trial.packing_guess.reset();
    const auto supplied = [&](const std::vector<double>& w) {
        trial.composition_guess = w;
        StabilityOptions options; options.evaluate_supplied_trials = true; options.trials = std::vector<PhaseSpec>{trial};
        const auto report = stability_test(compiled, central, options);
        CHECK(report.trials.size() == 1 && report.trials[0].evidence == "evaluated");
        return report;
    };
    const double trace = central.mole_fractions[1]/8;
    const std::vector<double> u{-2*trace, trace, trace};
    auto x = central.mole_fractions;
    for (std::size_t i = 0; i < x.size(); ++i) x[i] += u[i];
    const auto center = supplied(x);
    const auto& q = center.trials[0].quantities;
    const auto gradient = [&](const std::vector<double>& w, const State& state) {
        double slope = 0;
        for (std::size_t i = 0; i < w.size(); ++i)
            slope += u[i] * (std::log(w[i]*state.molar_density) + state.residual_chemical_potential_over_rt[i].value()
                + center.standard_over_rt[i] - center.plane_over_rt[i]);
        return slope;
    };
    const auto state = model.state_at_pressure(T, P, x, DensityBranch::Liquid);
    const auto chart = model.pressure_actions(T, P, x, DensityBranch::Liquid,
        {PropertyObservable::LogFugacityCoefficient}, {{0, 0, u, {}}});
    double curvature = 0;
    for (std::size_t i = 0; i < u.size(); ++i)
        curvature += u[i] * (u[i]/x[i] + chart.results[i].action.value());
    const auto sample = [&](double step) {
        auto w = x;
        for (std::size_t i = 0; i < w.size(); ++i) w[i] += step*u[i];
        const auto report = supplied(w);
        const auto& quantities = report.trials[0].quantities;
        return std::pair{quantities.at("tpd_over_rt"), gradient(w, model.state_at_pressure(T, P, w, DensityBranch::Liquid))};
    };
    const auto a = sample(-h), b = sample(h), c = sample(-h/2), d = sample(h/2);
    const auto check = [&](const char* quantity, double actual, double coarse, double fine, double floor) {
        tpd_compare(std::string("ion-suppression/") + quantity, actual, (4*fine - coarse)/3, std::abs(fine - coarse) + floor,
            recording_support::fields({recording_support::field("tpd", q.at("tpd_over_rt")),
                recording_support::field("coarse", coarse), recording_support::field("fine", fine),
                recording_support::field("pressure_row", q.at("pressure_row")), recording_support::field("u", u)}));
    };
    check("tpd-gradient", gradient(x, state), (b.first-a.first)/(2*h), (d.first-c.first)/h,
        64 * eps * std::max(1.0, std::abs(q.at("g_over_rt")))/h);
    check("tpd-hessian-contraction", curvature, (b.second-a.second)/(2*h), (d.second-c.second)/h, 64*eps*trace/h);
}

void check_tangent_plane_admission() {
    using namespace epcsaft::equilibrium;
    tpd_compare("witness/pressure-identity", present_phase_residual_distance(0.0, 1e-10), -1e-10, 0.0);
    tpd_compare("witness/uncertain-descent", descent_resolved(-1e-10, -1e-10, 1e-9) ? 1.0 : 0.0, 0.0, 0.0);
    for (double error : {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::infinity()})
        tpd_compare("witness/missing-error/" + recording_support::number(error), descent_resolved(-1e-10, -1e-10, error) ? 1.0 : 0.0, 0.0, 0.0);
    auto parameters = properties_support::aqueous_electrolyte();
    parameters.permittivity_form = epcsaft::PermittivityForm::DensityTemperature;
    parameters.dielectric_volume_m3_per_mol = {3.777e-4, 0.0, 0.0};
    parameters.dielectric_temperature_k = {1403.0, 0.0, 0.0};
    const epcsaft::HelmholtzModel model(parameters);
    // #675: the admitted aqueous near-pure trial retains its unresolved slope and error.
    auto aqueous = equilibrium_support::flash(3); aqueous.feed.values = {0.98, 0.01, 0.01};
    aqueous.temperature = FreeValue::fixed(298.15); aqueous.pressure = FreeValue::fixed(1000.0);
    aqueous.solver_options.values[epcsaft::policy::row] = 1e-10;
    const auto aqueous_system = compile_problem(model, aqueous);
    const auto aqueous_state = solve_compiled(aqueous_system); CHECK(aqueous_state.success);
    const auto aqueous_report = stability_test(aqueous_system, aqueous_state);
    const auto near_pure = std::find_if(aqueous_report.trials.begin(), aqueous_report.trials.end(), [](const auto& trial) {
        return trial.seed == "near-pure-0" && trial.phase.support.size() == 3;
    });
    CHECK(near_pure != aqueous_report.trials.end());
    CHECK(near_pure->evidence == "no_resolved_descent" && !near_pure->resolved_descent);
    // The trial returns to the parent composition, so its TPD is rounding noise inside the summation estimate and its
    // sign is not a behavior: relaxed Ipopt bounds gave -1.78e-15, unrelaxed +6.22e-15 (estimate 4.96e-14). A search of
    // this fixture (water 0.90-0.995, 500 Pa-1 bar) found no clearly negative unresolved trial, so the donor slope and
    // error are checked only when the sign happens to be negative.
    const auto& aqueous_q = near_pure->quantities;
    CHECK(std::abs(aqueous_q.at("tpd_over_rt")) <= aqueous_q.at("summation_estimate_over_rt"));
    if (aqueous_q.at("tpd_over_rt") < 0.0) {
        CHECK(std::isfinite(aqueous_q.at("donor_slope_over_rt")) && std::isfinite(aqueous_q.at("descent_error_estimate_over_rt")));
        CHECK(aqueous_q.at("descent_error_estimate_over_rt") >= 0.0
            && aqueous_q.at("donor_slope_over_rt") >= -aqueous_q.at("descent_error_estimate_over_rt"));
    }
    // #904: A1 fit:2:0, Kuranov 313.13 K, loading 0.9746714815929381, near-pure-0.
    const std::vector<double> trace_weights{0x1.f64f82d00935bp-1, 0x1.360fa26622b49p-6,
        0x1.c32c20f6c1dc0p-46, 0x1.fb7b5e721a2fbp-638, 0x1.231142a8bdf31p-801,
        0x1.cb0b445880391p-90, 0x1.cc5a6916e3290p-29, 0x1.b7e638a5bc3abp-296};
    const std::vector<int> charges{0, 0, -1, -2, 1, -1, 0, 1};
    const auto legacy = [&](const std::vector<double>& weights, const std::vector<std::size_t>& support,
                            const std::vector<int>& charge_numbers) {
        bool pivot_only = false;
        const auto result = reconstruct_trial_composition(weights, support, charge_numbers, PhaseKind::Liquid, &pivot_only);
        CHECK(!pivot_only && result == reconstruct_trial_composition(weights, support, charge_numbers));
        return result;
    };
    const auto repaired = legacy(trace_weights, {0, 1, 2, 3, 4, 5, 6, 7}, charges);
    double trace_sum = 0.0, trace_charge = 0.0;
    for (std::size_t i = 0; i < repaired.size(); ++i) {
        CHECK(std::isfinite(repaired[i]) && repaired[i] > 0.0);
        trace_sum += repaired[i]; trace_charge += charges[i] * repaired[i];
    }
    const auto trace_inputs = recording_support::fields({recording_support::field("raw", trace_weights),
        recording_support::field("reconstructed", repaired)});
    tpd_compare("trace-ion/normalization", trace_sum, 1.0, epcsaft::policy::COMPOSITION_SUM_TOLERANCE.value, trace_inputs);
    tpd_compare("trace-ion/charge", trace_charge, 0.0, 0.0, trace_inputs);
    const auto ion_only = legacy({1.0, 2.0, 3.0}, {0, 1, 2}, {1, -2, 3});
    tpd_compare("ion-only/normalization", ion_only[0] + ion_only[1] + ion_only[2], 1.0, 1e-12);
    tpd_compare("ion-only/charge", ion_only[0] - 2.0 * ion_only[1] + 3.0 * ion_only[2], 0.0, 1e-12);
    const std::vector<double> raw{0.98, 0.0100000001, 0.0099999999};
    const auto rebuilt = reconstruct_trial_composition(raw, {0, 1, 2}, parameters.charge_number);
    auto off_normalized = raw; for (double& amount : off_normalized) amount *= 1.001;
    const auto normalized = legacy(off_normalized, {0, 1, 2}, parameters.charge_number);
    tpd_compare("witness/off-normalized-reconstruction", normalized[0] + normalized[1] + normalized[2], 1.0, 1e-12);
    const auto inputs = recording_support::fields({recording_support::field("raw", raw), recording_support::field("reconstructed", rebuilt)});
    tpd_compare("witness/reconstructed-charge", rebuilt[1] - rebuilt[2], 0.0, 1e-12, inputs);
    tpd_compare("witness/reconstructed-normalization", rebuilt[0] + rebuilt[1] + rebuilt[2], 1.0, 1e-12, inputs);
    // Lawson Table VIII row 2, #95, optimized near-pure-0 Liquid trial.
    const std::vector<double> dea_trial{0x1.f058cc2ffcd36p-1, 0x1.c11c49c2a709dp-30, 0x1.f4e6783f46d83p-6,
        0x1.b02ac22ad22acp-344, 0x1.39ae13e6b7c52p-45, 0x1.9cfe52d83c611p-179,
        0x1.0b8bffbb726e4p-933, 0x1.e6aae80dcc542p-706, 0x1.278e0210dad25p-224};
    const std::vector<std::size_t> dea_support{0, 1, 2, 3, 4, 5, 6, 7, 8};
    const std::vector<int> dea_charges{0, 0, 0, 1, -1, -1, -2, 1, -1};
    bool pivot_only = false;
    const auto dea_rebuilt = reconstruct_trial_composition(dea_trial, dea_support, dea_charges, PhaseKind::Liquid, &pivot_only);
    CHECK(pivot_only);
    double dea_sum = 0.0, dea_charge = 0.0, raw_charge = 0.0;
    for (auto i : dea_support) {
        CHECK(std::isfinite(dea_rebuilt[i]) && dea_rebuilt[i] > 0.0);
        dea_sum += dea_rebuilt[i];
        dea_charge += dea_charges[i] * dea_rebuilt[i];
        raw_charge += dea_charges[i] * dea_trial[i];
    }
    const auto tolerance = epcsaft::policy::COMPOSITION_SUM_TOLERANCE.value;
    tpd_compare("lawson-viii-2/normalization-defect", dea_sum - 1.0, 0.0, tolerance);
    tpd_compare("lawson-viii-2/charge-defect", dea_charge, 0.0, tolerance);
    const auto dea_inputs = recording_support::fields({recording_support::field("reconstructed", dea_rebuilt)});
    tpd_compare("lawson-viii-2/carbonate-relative", dea_rebuilt[6] / 1.439375003141253e-281, 1.0, 1e-10, dea_inputs);
    const double pivot = (dea_trial[3] - raw_charge) / (1.0 - raw_charge);
    tpd_compare("lawson-viii-2/deah-relative", dea_rebuilt[3] / pivot, 1.0, 1e-10);
    auto dea_off_sum = dea_trial;
    for (double& weight : dea_off_sum) weight *= 1.001;
    const auto support_refusal = [](const std::vector<double>& weights, const std::vector<std::size_t>& support,
                                   const std::vector<int>& charge_numbers) {
        bool pivot_only = false;
        const auto refusal = recording_support::refusal([&] {
            (void)reconstruct_trial_composition(weights, support, charge_numbers, PhaseKind::Liquid, &pivot_only);
        });
        CHECK(!pivot_only && refusal == "reconstruction destroys support");
    };
    support_refusal(dea_off_sum, dea_support, dea_charges);
    support_refusal({0.9999999999995001, 1e-100, 1.0000000000000002e-12, 1e-300}, {0, 1, 2, 3}, {0, 1, -1, -1});
    // Reevaluate the same physical packing, with the spurious charge-plane term removed.
    auto phase = equilibrium_support::phase("L", PhaseKind::Liquid); phase.support = {0, 1, 2};
    std::vector<std::vector<double>> transform;
    const auto trial = compile_stability_trial(model, 298.15, 1e5, phase, rebuilt, {0.0, -100.0, 100.0}, transform);
    auto point = trial.generic_point();
    for (std::size_t i = 0; i < 3; ++i) point[i] = std::log(raw[i]);
    point[3] = 1.0; point[4] = std::log(0.3);
    const auto raw_energy = trial.evaluate(point);
    const auto no_charge_plane = compile_stability_trial(model, 298.15, 1e5, phase, rebuilt, {0.0, 0.0, 0.0}, transform);
    tpd_compare("witness/raw-apparent-charge-descent", raw_energy.objective - no_charge_plane.evaluate(point).objective, -2e-8, 1e-12);
    for (std::size_t i = 0; i < 3; ++i) point[i] = std::log(rebuilt[i]);
    const auto admitted_energy = trial.evaluate(point);
    tpd_compare("witness/reconstructed-charge-descent", admitted_energy.objective - no_charge_plane.evaluate(point).objective, 0.0, 1e-12);
    CHECK(std::isfinite(raw_energy.objective) && std::isfinite(admitted_energy.objective));
    const auto at = trial.prepare(point);
    tpd_compare("witness/reevaluated-charge-plane", -100.0 * at.composition[0][1] + 100.0 * at.composition[0][2], 0.0, 1e-12,
        recording_support::fields({inputs, recording_support::field("raw_energy_over_rt", raw_energy.objective),
            recording_support::field("reevaluated_energy_over_rt", admitted_energy.objective), recording_support::field("volume_m3_per_mol", at.volume[0])}));
    tpd_compare("support/singleton", reconstruct_trial_composition({7.0, 0.0, 0.0}, {0}, parameters.charge_number)[0], 1.0, 0.0);
    for (const auto& support : std::vector<std::vector<std::size_t>>{{}, {0, 1}}) {
        const bool rejected = recording_support::refusal([&] { (void)reconstruct_trial_composition(raw, support, parameters.charge_number); })
            .find(support.empty() ? "invalid reconstruction support" : "one-sign trial support") != std::string::npos;
        tpd_compare("support/reconstruction-rejected/" + std::to_string(support.size()), rejected ? 1.0 : 0.0, 1.0, 0.0);
    }
    auto problem = equilibrium_support::flash(3); problem.feed.values = {0.98, 0.01, 0.01};
    problem.temperature = FreeValue::fixed(298.15); problem.solver_options.values[epcsaft::policy::row] = 1e-10;
    const auto candidate = solve_equilibrium(model, problem); CHECK(candidate.success);
    const auto compiled = compile_problem(model, problem);
    const auto report = stability_test(compiled, candidate);
    check_supplied_tangent_plane(compiled, candidate, report, "supplied/charged");
    // One declared-state owner (#341): a changed row tolerance and phase name leave the state and its rows
    // unchanged, so stability admits them and reports the same trials; a changed feed is another state.
    auto relabeled = problem; relabeled.solver_options.values[epcsaft::policy::row] = 1e-9; relabeled.phases[0].name = "L2";
    const auto relabeled_report = stability_test(compile_problem(model, relabeled), candidate);
    double report_difference = relabeled_report.trials.size() == report.trials.size() ? 0.0 : 1.0;
    const auto widen = [&](const std::vector<double>& x, const std::vector<double>& y) {
        if (x.size() != y.size()) { report_difference = 1.0; return; }
        for (std::size_t i = 0; i < x.size(); ++i) report_difference = std::max(report_difference, std::abs(x[i] - y[i]));
    };
    widen(relabeled_report.plane_over_rt, report.plane_over_rt);
    for (std::size_t i = 0; i < std::min(report.trials.size(), relabeled_report.trials.size()); ++i) {
        widen(relabeled_report.trials[i].composition, report.trials[i].composition);
        const auto& quantities = relabeled_report.trials[i].quantities;
        for (const auto& [key, value] : report.trials[i].quantities)
            if (quantities.count(key)) widen({quantities.at(key)}, {value}); else report_difference = 1.0;
    }
    tpd_compare("declared-state/relabeled-report", report_difference, 0.0, 0.0);
    auto other_feed = problem; other_feed.feed.values = {0.97, 0.015, 0.015};
    const auto refusal = recording_support::refusal([&] { (void)stability_test(compile_problem(model, other_feed), candidate); });
    tpd_compare("declared-state/feed-value", refusal == "stability result/declaration mismatch: feed values differ" ? 1.0 : 0.0, 1.0, 0.0,
        recording_support::fields({recording_support::field("refusal", refusal)}));
    CHECK(!report.trials.empty());
    for (std::size_t p = 0; p < report.present_phases.size(); ++p)
        tpd_compare("witness/present-phase/" + std::to_string(p), report.present_phases[p].at("present_identity_defect_over_rt"), 0.0, 1e-10);
    std::size_t physical_trials = 0;
    for (std::size_t i = 0; i < report.trials.size(); ++i) {
        const auto& item = report.trials[i];
        const auto definition = recording_support::fields({recording_support::field("label", equilibrium_support::phase_kind_name(item.phase.kind)),
            recording_support::field("support", std::vector<int>(item.phase.support.begin(), item.phase.support.end())), recording_support::field("seed", item.seed),
            recording_support::field("evidence", item.evidence), recording_support::field("composition", item.composition),
            recording_support::field("association_floor", item.quantities.count("gradient_floor_max_si_columns")
                ? item.quantities.at("gradient_floor_max_si_columns") : std::numeric_limits<double>::quiet_NaN())});
        if (item.phase.kind == PhaseKind::Vapor)
            for (auto species : item.phase.support) CHECK(parameters.charge_number[species] == 0);
        if (item.composition.empty()) continue;
        ++physical_trials;
        double charge = 0.0, sum = 0.0;
        for (auto species : item.phase.support) { CHECK(item.composition[species] > 0.0); charge += parameters.charge_number[species] * item.composition[species]; sum += item.composition[species]; }
        tpd_compare("support/trial-charge/" + std::to_string(i), charge, 0.0, 1e-12, definition);
        tpd_compare("support/trial-normalization/" + std::to_string(i), sum, 1.0, 1e-12, definition);
        if (item.optimizer.success) tpd_compare("witness/trial-dual/" + std::to_string(i), item.quantities.at("trial_identity_defect_over_rt"), 0.0, 1e-10, definition);
    }
    CHECK(physical_trials > 0);
    for (const auto& support : std::vector<std::vector<std::size_t>>{{}, {0, 1}}) {
        auto invalid = phase; invalid.support = support; invalid.support_declared = true;
        StabilityOptions options; options.trials = std::vector<PhaseSpec>{invalid};
        const bool rejected = recording_support::refusal([&] { (void)stability_test(compiled, candidate, options); })
            .find(support.empty() ? "empty support in phase L" : "inadmissible ionic stability support/label") != std::string::npos;
        tpd_compare("support/physics-rejected/" + std::to_string(support.size()), rejected ? 1.0 : 0.0, 1.0, 0.0);
    }
    // #771: supplied charged Vapor points retain their kind and match their own root, never its sibling.
    for (bool susceptibility : {false, true}) {
        auto vapor_parameters = parameters;
        if (susceptibility) {
            vapor_parameters.permittivity_form = epcsaft::PermittivityForm::DensityTemperatureSusceptibilitySuppression;
            vapor_parameters.ion_suppression_coefficient = {0, 3.62, 6.80};
        }
        const epcsaft::HelmholtzModel suppressed_model(vapor_parameters);
        const auto& vapor_model = susceptibility ? suppressed_model : model;
        const auto parent = susceptibility ? compile_problem(vapor_model, aqueous) : aqueous_system;
        const auto central = susceptibility ? solve_compiled(parent) : aqueous_state;
        CHECK(central.success);
        const std::string prefix = susceptibility ? "susceptibility/charged-vapor/" : "charged-vapor/";
        const std::vector<double> trace{1.0 - 2e-8, 1e-8, 1e-8};
        const auto vapor_root = epcsaft::solve_density(vapor_model, 298.15, 1000.0, trace, epcsaft::DensityBranch::Vapor, std::nullopt);
        const auto liquid_root = epcsaft::solve_density(vapor_model, 298.15, 1000.0, trace, epcsaft::DensityBranch::Liquid, std::nullopt);
        CHECK(liquid_root.molar_density > vapor_root.molar_density);
        StabilityOptions supplied; supplied.evaluate_supplied_trials = true;
        std::vector<PhaseSpec> points;
        for (double rho : {vapor_root.molar_density, 1.1 * vapor_root.molar_density, liquid_root.molar_density}) {
            auto point = phase; point.kind = PhaseKind::Vapor; point.support_declared = true;
            point.composition_guess = trace; point.packing_guess = vapor_model.packing_fraction_coefficient(298.15, trace) * rho;
            points.push_back(point);
        }
        supplied.trials = points;
        const auto evaluated = stability_test(parent, central, supplied);
        CHECK(evaluated.trials.size() == points.size());
        for (std::size_t j = 0; j < points.size(); ++j) {
            const auto& trial = evaluated.trials[j];
            CHECK(trial.phase.kind == PhaseKind::Vapor && trial.phase.support == phase.support);
            const auto id = prefix + "supplied/" + std::to_string(j);
            const auto inputs = recording_support::fields({recording_support::field("composition", trial.composition),
                recording_support::field("raw_rows", trial.raw_residuals), recording_support::field("cause", trial.message)});
            for (const auto& [name, value] : trial.quantities)
                recording_support::observe(id + "/" + name, name.c_str(), "native-field-units", value, std::nullopt,
                    "native-supplied-point", inputs);
            if (j == 0) {
                CHECK(trial.evidence == "evaluated" && std::isfinite(trial.quantities.at("tpd_over_rt")));
                tpd_compare(id + "/pressure", trial.quantities.at("pressure_pa"), 1000.0, 1e-4, inputs, "Pa");
                CHECK(trial.quantities.at("pressure_density_derivative") > 0.0);
            } else CHECK(trial.evidence == "unresolved" && trial.message.find("pressure-root window") != std::string::npos);
        }
        auto charged = aqueous; charged.phases = {points[0]};
        if (!susceptibility) {
            auto dipolar = parameters; dipolar.permittivity_form = epcsaft::PermittivityForm::DipolarPerturbation;
            dipolar.dipole_scaling_debye2 = {5.199, 5.407, 2.563}; dipolar.correlation_integral_parameter = {.1276, .215, .138};
            const epcsaft::HelmholtzModel dipolar_model(dipolar);
            epcsaft::core::Capture refusal_capture(true);
            CHECK(recording_support::refusal([&] { (void)compile_problem(dipolar_model, charged); }).find("not numerically qualified") != std::string::npos);
            for (const auto& span : refusal_capture.trace().spans) CHECK(std::string(span.name) != "evaluate");
        }
        for (bool referenced : {false, true}) {
            auto omitted = charged; omitted.pressure = FreeValue::fixed(1e5); omitted.feed.values = {1.0, 1e-6, 1e-6};
            if (referenced) {
                ReactionSpec reaction; reaction.stoichiometry = {-1, 1, 1};
                reaction.correlation = epcsaft::ReactionLogPolynomial{std::log(1e-8), 0, 0, 0, 298.15, 250, 350, "analytic-source"};
                reaction.reference = epcsaft::ReactionReference{std::nullopt, epcsaft::ReferenceSourceBasis::RawMoleFractionInfiniteDilution};
                omitted.reactions = {reaction};
                epcsaft::NeutralReferenceDeclaration reference; reference.solvent_index = 0;
                reference.solute_molality_ratios = {0, 1, 1}; reference.standard_molality_mol_per_kg = 1;
                omitted.source_reference = reference;
            }
            epcsaft::core::Capture omitted_capture(true);
            CHECK(recording_support::refusal([&] { (void)compile_problem(vapor_model, omitted); }) == "charged vapor cannot be the omitted-charge phase");
            std::size_t eos_evaluations = 0, density_solves = 0;
            for (const auto& span : omitted_capture.trace().spans) {
                eos_evaluations += std::string(span.name) == "evaluate";
                density_solves += std::string(span.name) == "solve_density";
            }
            const auto id = prefix + "omitted-charge-phase/" + (referenced ? "referenced/" : "unreferenced/");
            tpd_compare(id + "eos-evaluations", eos_evaluations, 0.0, 0.0);
            tpd_compare(id + "density-solves", density_solves, 0.0, 0.0);
        }
    }
    // A declared electrolyte bubble has ions absent from its first, neutral vapor phase.
    // Explicit trials must still seed their ionic support with strictly positive amounts.
    auto bubble = problem;
    bubble.phases = {equilibrium_support::phase("V", PhaseKind::Vapor, AmountSpec::pinned(0.0)), phase};
    bubble.phases[0].support = {0}; bubble.phases[1].name = "L";
    // Zero vapor and component balances fix these declared input compositions.
    bubble.phases[0].composition_guess = {1.0};
    bubble.phases[1].composition_guess = bubble.feed.values;
    bubble.pressure = FreeValue::variable(1e5);
    const auto bubble_state = solve_equilibrium(model, bubble); CHECK(bubble_state.success);
    const auto bubble_system = compile_problem(model, bubble);
    StabilityOptions restricted; restricted.trials = std::vector<PhaseSpec>{phase};
    const auto restricted_report = stability_test(bubble_system, bubble_state, restricted);
    check_supplied_tangent_plane(bubble_system, bubble_state, restricted_report, "supplied/bubble", false);
    CHECK(!restricted_report.trials.empty());
    std::size_t positive_trials = 0;
    for (std::size_t i = 0; i < restricted_report.trials.size(); ++i) {
        const auto& item = restricted_report.trials[i];
        if (item.composition.empty()) continue;
        ++positive_trials;
        for (auto species : phase.support) CHECK(item.composition[species] > 0.0);
        tpd_compare("support/absent-first-phase-charge/" + std::to_string(i), item.composition[1] - item.composition[2], 0.0, 1e-12,
            recording_support::fields({recording_support::field("composition", item.composition), recording_support::field("seed", item.seed),
                recording_support::field("label", equilibrium_support::phase_kind_name(item.phase.kind)), recording_support::field("support", std::vector<int>{0, 1, 2})}));
    }
    CHECK(positive_trials > 0);
    const auto charged_parameters = equilibrium_support::permute_parameters(parameters, {1, 2, 0});
    const epcsaft::HelmholtzModel charged_model(charged_parameters);
    const auto charged_trial = compile_stability_trial(charged_model, 298.15, 1e5, phase, {0.01, 0.01, 0.98}, {0.0, 0.0, 0.0}, transform);
    double dual = 0.0;
    for (std::size_t k = 0; k < 2; ++k) dual += (k == 0 ? 2.0 : 4.0) * charged_trial.balance[k];
    tpd_compare("witness/charged-first-dual", dual, 3.0, 1e-12);
    // The numerical trial uses the candidate's physical plane, not the arbitrary
    // multipliers in the arithmetic example or a zero shift that empties solvent.
    auto charged_problem = problem; charged_problem.feed.values = {0.01, 0.01, 0.98};
    const auto charged_system = compile_problem(charged_model, charged_problem);
    const auto charged_candidate = solve_compiled(charged_system); CHECK(charged_candidate.success);
    const auto charged_point = charged_system.prepare(charged_candidate.coordinates);
    auto charged_shift = charged_point.standard.derivative[0];
    for (std::size_t j = 0; j < charged_shift.size(); ++j) for (std::size_t k = 0; k < charged_system.rank; ++k)
        charged_shift[j] -= charged_system.B[k][j] * charged_candidate.multipliers[k];
    const auto actual_trial = compile_stability_trial(charged_model, 298.15, 1e5, phase,
        {0.01, 0.01, 0.98}, charged_shift, transform);
    const auto stationary = solve_compiled(actual_trial); CHECK(stationary.success);
    double stationary_dual = 0.0;
    for (std::size_t k = 0; k < actual_trial.rank; ++k) stationary_dual += stationary.multipliers[k] * actual_trial.balance[k];
    tpd_compare("witness/charged-first-stationary-dual", stationary.objective, stationary_dual, 1e-10);
}

void check_normalized_reaction_affinity() {
    using namespace epcsaft::equilibrium;
    auto parameters = properties_support::parameters(2);
    parameters.segment_count = {1.0, 1.0}; parameters.sigma_constant = {3.0, 3.0};
    parameters.dispersion_energy_over_k = {200.0, 200.0}; parameters.molar_mass_kg_per_mol = {0.030, 0.015};
    const epcsaft::HelmholtzModel model(parameters);
    auto problem = equilibrium_support::flash(2); problem.feed.values = {1.0, 0.0}; problem.solver_options.values[epcsaft::policy::row] = 1e-10;
    problem.reactions = {{"A=2B", {-1.0, 2.0}, 1.0, std::nullopt}};
    const auto candidate = solve_equilibrium(model, problem); CHECK(candidate.success);
    const auto compiled = compile_problem(model, problem);
    StabilityOptions options; auto phase = problem.phases[0]; phase.support = {0, 1}; options.trials = std::vector<PhaseSpec>{phase};
    const auto report = stability_test(compiled, candidate, options);
    check_supplied_tangent_plane(compiled, candidate, report, "supplied/reacting");
    std::size_t stationary_trials = 0;
    for (std::size_t i = 0; i < report.trials.size(); ++i) {
        const auto& item = report.trials[i];
        if (!item.optimizer.success || item.composition.empty()) continue;
        ++stationary_trials;
        const auto derivative = model.evaluate(300.0, item.quantities.at("volume_m3_per_mol"), item.composition, epcsaft::DerivativeOrder::Hessian);
        double affinity = 0.0;
        for (std::size_t species = 0; species < 2; ++species)
            affinity += (species == 0 ? -1.0 : 2.0) * (std::log(item.composition[species] / item.quantities.at("volume_m3_per_mol"))
                + derivative.gradient[2 + species] + report.standard_over_rt[species]);
        tpd_compare("reaction/normalized-affinity/" + std::to_string(i), affinity, item.quantities.at("tpd_over_rt"), 1e-10,
            recording_support::fields({recording_support::field("composition", item.composition), recording_support::field("seed", item.seed)}));
    }
    CHECK(stationary_trials > 0);
    const auto physical = compiled.prepare(candidate.coordinates);
    double affinity = 0.0;
    for (std::size_t species = 0; species < 2; ++species)
        affinity += (species == 0 ? -1.0 : 2.0) * (std::log(physical.composition[0][species] / physical.volume[0])
            + physical.derivative[0].gradient[2 + species] + report.standard_over_rt[species]);
    tpd_compare("reaction/candidate-affinity", affinity, 0.0, 1e-10);
}

// #390: Ascani 2023 esterification, acid/alcohol/ester/water, printed parameters of #387
// (system 1 1-pentanol at 318.15 K, system 2 1-hexanol at 353.6 K). Discovery returns the
// declared lower-G distinct two-liquid state; references are the retained declared solves.
epcsaft::Parameters ascani_2023(int system) {
    const bool s1 = system == 1;
    epcsaft::ParameterDocument d;
    d.component_ids = {"acetic-acid", "alcohol", "ester", "water"};
    d.site_component = {0, 0, 1, 1, 2, 2, 3, 3}; d.site_multiplicity.assign(8, 1);
    d.base_choice = "pc-saft"; d.association_choice = "general-site";
    d.electrolyte_choice = d.permittivity_choice = d.polar_choice = "none";
    const std::array<double, 4> M{60.05196, s1 ? 88.14818 : 102.17476, s1 ? 130.18486 : 144.21144, 18.01528},
        m{1.3402, s1 ? 3.626 : 3.5146, s1 ? 4.7077 : 4.8847, 1.2047}, eps{311.59, s1 ? 247.28 : 262.32, s1 ? 234.57 : 241.42, 353.95},
        sigma{3.8582, s1 ? 3.4508 : 3.6735, s1 ? 3.4729 : 3.5834, 2.7927}, self_e{3044.4, s1 ? 2252.1 : 2538.9, 0.0, 2425.7},
        self_k{0.07555, s1 ? 0.01033 : 0.00575, 0.04509, 0.04509};
    for (std::size_t i = 0; i < 4; ++i) {
        d.entries.push_back({"molar mass", "molar_mass", {i}, M[i], "gram / mole"});
        d.entries.push_back({"charge", "charge_number", {i}, 0.0, "elementary-charge"});
        d.entries.push_back({"segments", "segment_count", {i}, m[i], "dimensionless"});
        d.entries.push_back({"dispersion", "dispersion_energy_over_k", {i}, eps[i], "kelvin"});
        d.entries.push_back({"diameter", "sigma_constant", {i}, sigma[i], "angstrom"});
        d.entries.push_back({"association energy", "association_energy_over_k", {2 * i, 2 * i + 1}, self_e[i], "kelvin"});
        d.entries.push_back({"association volume", "association_volume", {2 * i, 2 * i + 1}, self_k[i], "dimensionless"});
    }
    d.entries.push_back({"water diameter", "sigma_term_amplitude", {0, 3}, 10.11, "angstrom"});
    d.entries.push_back({"water diameter", "sigma_term_exponent", {0, 3}, -0.01775, "1 / kelvin"});
    d.entries.push_back({"water diameter", "sigma_term_amplitude", {1, 3}, -1.417, "angstrom"});
    d.entries.push_back({"water diameter", "sigma_term_exponent", {1, 3}, -0.01146, "1 / kelvin"});
    const std::array<std::size_t, 6> a{0, 0, 0, 1, 1, 2}, b{1, 2, 3, 2, 3, 3};
    const std::array<double, 6> kij = s1 ? std::array<double, 6>{-0.1, -0.1, -0.1247, -0.0095, 0.004804, -0.0228}
        : std::array<double, 6>{-0.033, -0.10218000000000002, -0.1247, -0.0042, 0.032506800000000016, 0.07317500000000007};
    const std::array<double, 6> cross_e = s1 ? std::array<double, 6>{2648.25, 1522.2, 2735.05, 1126.05, 2338.8999999999996, 1212.85}
        : std::array<double, 6>{2791.65, 1522.2, 2735.05, 1269.45, 2482.3, 1212.85};
    const std::array<double, 6> cross_k = s1 ? std::array<double, 6>{0.02784940934583932, 0.05820443410811945,
        0.05686339209809261, 0.02158171005511797, 0.021341087457223958, 0.04455631309050417}
        : std::array<double, 6>{0.020830030355047026, 0.05828606348969585, 0.056849265487925495,
        0.016099303503434192, 0.015798666029097522, 0.044385444116459734};
    for (std::size_t k = 0; k < 6; ++k) {
        d.entries.push_back({"k_ij", "k_ij", {a[k], b[k]}, kij[k], "dimensionless"});
        for (const auto& sites : {std::vector<std::size_t>{2 * a[k], 2 * b[k] + 1}, std::vector<std::size_t>{2 * a[k] + 1, 2 * b[k]}}) {
            d.entries.push_back({"association energy", "association_energy_over_k", sites, cross_e[k], "kelvin"});
            d.entries.push_back({"association volume", "association_volume", sites, cross_k[k], "dimensionless"});
        }
    }
    return epcsaft::build_parameters(d);
}

// Feed [z, 1-z, 0, 0] mol at 1e5 Pa with the Table 4 constant K on the raw mole-fraction basis.
epcsaft::equilibrium::EquilibriumProblem ascani_2023_problem(int system, double z) {
    using namespace epcsaft; using namespace epcsaft::equilibrium;
    const double T = system == 1 ? 318.15 : 353.6;
    auto problem = equilibrium_support::flash(4);
    problem.temperature = FreeValue::fixed(T); problem.pressure = FreeValue::fixed(1e5);
    problem.feed.values = {z, 1.0 - z, 0.0, 0.0}; problem.solver_options.values[epcsaft::policy::row] = 1e-10;
    ReactionSpec reaction; reaction.name = "esterification"; reaction.stoichiometry = {-1, -1, 1, 1};
    reaction.correlation = ReactionLogPolynomial{std::log(system == 1 ? 43.99 : 22.92), 0, 0, 0, T, T, T, "ascani-2023"};
    reaction.reference = ReactionReference{std::nullopt, ReferenceSourceBasis::RawMoleFractionInfiniteDilution};
    problem.reactions = {reaction};
    NeutralReferenceDeclaration reference; reference.solvent_index = 3; reference.solute_molality_ratios = {1, 1, 1, 0};
    reference.standard_molality_mol_per_kg = 1; reference.species_reference.assign(4, SpeciesReference::PureLiquid);
    problem.source_reference = reference;
    return problem;
}

// Reaction-invariant balances B n with B nu = 0: acid+water, alcohol+water, ester-water.
constexpr std::array<std::array<double, 4>, 3> ascani_2023_balances{{{1, 0, 0, 1}, {0, 1, 0, 1}, {0, 0, 1, -1}}};

void check_reacting_liquid_split() {
    using namespace epcsaft; using namespace epcsaft::equilibrium;
    struct Case { int system; double z, g_two, minor; };
    for (const Case& item : {Case{1, 0.66, -1.7399460167689516, 0.007122036772532215},
             Case{2, 0.75, -0.065662761908543296, 0.16528120690812875}, Case{2, 0.76, -0.04111209796253866, 0.13472846849100448},
             Case{2, 0.78, 0.012659963549595034, 0.05694860636520922}}) {
        const std::string id = "reacting-liquid-split/" + std::to_string(item.system) + "/" + std::to_string(item.z).substr(0, 4);
        const HelmholtzModel model(ascani_2023(item.system));
        auto problem = ascani_2023_problem(item.system, item.z);
        problem.phases.clear(); problem.topology_declared = false; problem.discovery = StabilityOptions{};
        const auto result = discover_phases(model, problem);
        CHECK(result.success); CHECK(result.phase_count == 2); CHECK(result.convergence.residual <= 1e-10);
        CHECK(!result.electric_potential_difference_v.has_value());
        tpd_compare(id + "/g", result.objective, item.g_two, 1e-10 * std::max(1.0, std::abs(item.g_two)), {}, "mol");
        tpd_compare(id + "/minor-amount", std::min(result.amounts[0], result.amounts[1]), item.minor, 1e-10, {}, "mol");
        double distance = 0.0;
        for (std::size_t i = 0; i < 4; ++i) distance = std::max(distance, std::abs(result.mole_fractions[i] - result.mole_fractions[4 + i]));
        for (std::size_t k = 0; k < 3; ++k) {
            double balance = 0.0;
            for (std::size_t i = 0; i < 4; ++i)
                balance += ascani_2023_balances[k][i] * (result.amounts[0] * result.mole_fractions[i] + result.amounts[1] * result.mole_fractions[4 + i]);
            tpd_compare(id + "/balance/" + std::to_string(k), balance,
                ascani_2023_balances[k][0] * item.z + ascani_2023_balances[k][1] * (1.0 - item.z), 1e-12, {}, "mol");
        }
        CHECK(distance > 0.3);
    }
}

// #407: the declared aq/org starts of the Ascani reproduction, at 1, 100 and 10,000 mol from the cold
// default start and from the accepted one-mol state, return the same lower-G distinct liquids as
// the discovery references above (pre-#243 declared solves agree), with aq water-rich.
void check_declared_reacting_liquid_split() {
    using namespace epcsaft; using namespace epcsaft::equilibrium;
    struct Case { int system; double z, g_two, minor; std::vector<double> aq, org; };
    for (const Case& item : {Case{1, 0.66, -1.7399460167689516, 0.007122036772532215, {.3, .003, .003, .69}, {.4, .05, .27, .28}},
             Case{2, 0.78, 0.012659963549595034, 0.05694860636520922, {.48, .0013, .0055, .51}, {.58, .012, .22, .19}}}) {
        const HelmholtzModel model(ascani_2023(item.system));
        std::vector<double> accepted;  // primal coordinates of the one-mol cold solve
        for (const double N : {1.0, 100.0, 10000.0}) {
            auto problem = ascani_2023_problem(item.system, item.z);
            for (double& n : problem.feed.values) n *= N;
            auto aq = equilibrium_support::phase("aq", PhaseKind::Liquid), org = equilibrium_support::phase("org", PhaseKind::Liquid);
            aq.composition_guess = item.aq; org.composition_guess = item.org;
            problem.phases = {aq, org};
            const auto compiled = compile_problem(model, problem);
            for (const bool cold : {true, false}) {
                const std::string id = "declared-reacting-liquid-split/" + std::to_string(item.system) + "/"
                    + std::to_string(static_cast<int>(N)) + (cold ? "/cold" : "/accepted");
                auto start = accepted;
                if (!cold) for (const std::size_t i : {std::size_t{4}, std::size_t{10}}) start[i] *= N;  // aq, org amounts
                const auto result = cold ? solve_equilibrium(model, problem)
                                         : solve_equilibrium_from_coordinates(model, problem, add_multipliers(compiled, start));
                CHECK(result.success); CHECK(result.convergence.residual <= 1e-10);
                if (accepted.empty()) accepted.assign(result.coordinates.begin(), result.coordinates.begin() + compiled.primal_size);
                tpd_compare(id + "/g", result.objective / N, item.g_two, 1e-10 * std::max(1.0, std::abs(item.g_two)));
                tpd_compare(id + "/aq-amount", result.amounts[0] / N, item.minor, 1e-12);
                CHECK(result.mole_fractions[3] - result.mole_fractions[7] > 0.3);  // aq water-rich, distinct liquids
                for (std::size_t k = 0; k < 3; ++k) {
                    double balance = 0.0;
                    for (std::size_t i = 0; i < 4; ++i)
                        balance += ascani_2023_balances[k][i] * (result.amounts[0] * result.mole_fractions[i] + result.amounts[1] * result.mole_fractions[4 + i]);
                    tpd_compare(id + "/balance/" + std::to_string(k), balance / N,
                        ascani_2023_balances[k][0] * item.z + ascani_2023_balances[k][1] * (1.0 - item.z), 1e-12);
                }
            }
        }
    }
}

// #391/#410: Gross 2002 Fig. 6 butane(0.42)/1-butanol bubble at 473.15 K, k_ij 0.015, from the
// generated start. The inverse-K finite liquid failed here; the feed liquid on the resolved
// liquid side reaches the declared-start state.
void check_gross_2002_bubble() {
    using namespace epcsaft; using namespace epcsaft::equilibrium;
    ParameterDocument d;
    d.component_ids = {"butane", "1-butanol"};
    d.site_component = {1, 1}; d.site_multiplicity = {1, 1};
    d.base_choice = "pc-saft"; d.association_choice = "general-site";
    d.electrolyte_choice = d.permittivity_choice = d.polar_choice = "none";
    const std::array<double, 2> M{58.123, 74.123}, m{2.3316, 2.7515}, eps{222.88, 259.59}, sigma{3.7086, 3.6139};
    for (std::size_t i = 0; i < 2; ++i) {
        d.entries.push_back({"molar mass", "molar_mass", {i}, M[i], "gram / mole"});
        d.entries.push_back({"charge", "charge_number", {i}, 0.0, "elementary-charge"});
        d.entries.push_back({"segments", "segment_count", {i}, m[i], "dimensionless"});
        d.entries.push_back({"dispersion", "dispersion_energy_over_k", {i}, eps[i], "kelvin"});
        d.entries.push_back({"diameter", "sigma_constant", {i}, sigma[i], "angstrom"});
    }
    d.entries.push_back({"association energy", "association_energy_over_k", {0, 1}, 2544.6, "kelvin"});
    d.entries.push_back({"association volume", "association_volume", {0, 1}, 0.006692, "dimensionless"});
    d.entries.push_back({"k_ij", "k_ij", {0, 1}, 0.015, "dimensionless"});
    const HelmholtzModel model(build_parameters(d));
    auto problem = equilibrium_support::boundary();
    problem.temperature = FreeValue::fixed(473.15); problem.pressure = FreeValue::variable(3.9e6);
    problem.feed.values = {0.42, 0.58}; problem.solver_options.values[epcsaft::policy::row] = 1e-8;
    const auto result = solve_equilibrium(model, problem);
    CHECK(result.success); CHECK(result.convergence.residual <= 1e-8);
    tpd_compare("gross-2002-bubble/P", *result.pressure, 3842628.8934729425, 1e-10 * 3842628.8934729425, {}, "Pa");
    tpd_compare("gross-2002-bubble/rho-L", result.molar_densities.at(0), 7161.966436021788, 1e-10 * 7161.966436021788, {}, "mol/m3");
    tpd_compare("gross-2002-bubble/rho-V", result.molar_densities.at(1), 1639.905384348973, 1e-10 * 1639.905384348973, {}, "mol/m3");
    tpd_compare("gross-2002-bubble/y-butane", result.mole_fractions.at(2), 0.7115607362253475, 1e-10, {}, "1");
}

void gross_2002_component(epcsaft::ParameterDocument& d, std::size_t i, double M, double m, double eps, double sigma) {
    d.entries.push_back({"molar mass", "molar_mass", {i}, M, "kg / mol"});
    d.entries.push_back({"charge", "charge_number", {i}, 0.0, "elementary-charge"});
    d.entries.push_back({"segments", "segment_count", {i}, m, "dimensionless"});
    d.entries.push_back({"dispersion", "dispersion_energy_over_k", {i}, eps, "kelvin"});
    d.entries.push_back({"diameter", "sigma_constant", {i}, sigma, "angstrom"});
}

epcsaft::ParameterDocument gross_2002_associating() {
    epcsaft::ParameterDocument d;
    d.base_choice = "pc-saft"; d.association_choice = "general-site";
    d.electrolyte_choice = d.permittivity_choice = d.polar_choice = "none";
    return d;
}

// Gross 2002 Fig. 10 water/1-pentanol, k_ij 0.016.
epcsaft::Parameters gross_2002_water_pentanol() {
    auto d = gross_2002_associating();
    d.component_ids = {"water", "1-pentanol"};
    d.site_component = {0, 0, 1, 1}; d.site_multiplicity = {1, 1, 1, 1};
    const std::array<double, 2> M{0.018015, 0.08815}, m{1.0656, 3.6260}, eps{366.51, 247.28}, sigma{3.0007, 3.4508},
        eps_ab{2500.7, 2252.1}, kappa{0.034868, 0.010319};
    for (std::size_t i = 0; i < 2; ++i) {
        gross_2002_component(d, i, M[i], m[i], eps[i], sigma[i]);
        d.entries.push_back({"association energy", "association_energy_over_k", {2 * i, 2 * i + 1}, eps_ab[i], "kelvin"});
        d.entries.push_back({"association volume", "association_volume", {2 * i, 2 * i + 1}, kappa[i], "dimensionless"});
    }
    d.entries.push_back({"k_ij", "k_ij", {0, 1}, 0.016, "dimensionless"});
    d.entries.push_back({"wolbach-sandler", "association_combining_rule", {0, 3, 0, 1, 2, 3}, 0.0, "dimensionless"});
    d.entries.push_back({"wolbach-sandler", "association_combining_rule", {1, 2, 0, 1, 2, 3}, 0.0, "dimensionless"});
    return epcsaft::build_parameters(d);
}

// #391: Gross 2002 Fig. 10 water(0.87)/1-pentanol dew at 101,300 Pa, k_ij 0.016, temperature
// started at 375 K. The ordinary solve fails; the cooling onset reaches the first liquid on
// cooling, the pentanol-rich declared-start dew, not the lower 369.425 K root. Water 0.8875
// started at 475 K: the ordinary solve succeeds on the metastable 368.061 K root, whose endpoint
// liquid trials descend, so the onset search returns the 369.966 K declared-start dew.
// Gross 2002 row 149 at 100 times its pressure, 1-propanol(0.413)/ethylbenzene, k_ij 0.023, 10,132,000 Pa
// from 392.05 K: at the ordinary dew's 227.63 K the feed's sole stable density root lies above the scan's
// negative-slope sample (#423). The vapor assignment can fail there, or the two trial phases can
// coincide before branch admission. Neither gives the caller a distinct liquid and vapor.
void check_gross_2002_cooling_onset() {
    using namespace epcsaft; using namespace epcsaft::equilibrium;
    const HelmholtzModel model(gross_2002_water_pentanol());
    auto e = gross_2002_associating();
    e.component_ids = {"1-propanol", "ethylbenzene"};
    e.site_component = {0, 0}; e.site_multiplicity = {1, 1};
    gross_2002_component(e, 0, 0.060096, 2.9997, 233.40, 3.2522);
    gross_2002_component(e, 1, 0.106167, 3.0799, 287.35, 3.7974);
    e.entries.push_back({"association energy", "association_energy_over_k", {0, 1}, 2276.8, "kelvin"});
    e.entries.push_back({"association volume", "association_volume", {0, 1}, 0.015268, "dimensionless"});
    e.entries.push_back({"k_ij", "k_ij", {0, 1}, 0.023, "dimensionless"});
    const HelmholtzModel propanol(build_parameters(e));
    const auto run = [&](const HelmholtzModel& system, double first, double start, double pressure) {
        EquilibriumProblem problem;
        problem.phases = {equilibrium_support::phase("L", PhaseKind::Liquid, AmountSpec::pinned(0.0)),
                          equilibrium_support::phase("V", PhaseKind::Vapor)};
        problem.temperature = FreeValue::variable(start); problem.pressure = FreeValue::fixed(pressure);
        problem.feed.kind = FeedKind::Amounts; problem.feed.values = {first, 1.0 - first}; problem.solver_options.values[epcsaft::policy::row] = 1e-8;
        return cooling_onset(compile_problem(system, problem));
    };
    const auto onset = [&](double water, double start) {
        auto onset = run(model, water, start, 1.013 * 1e5);
        CHECK(onset.first.success); CHECK(!onset.second.empty()); CHECK(onset.first.convergence.residual <= 1e-8);
        return onset;
    };
    const auto [result, reports] = onset(0.87, 375.0);
    tpd_compare("gross-2002-cooling-onset/T", *result.temperature, 369.6782514610692, 1e-10 * 369.6782514610692, {}, "K");
    tpd_compare("gross-2002-cooling-onset/x-water", result.mole_fractions.at(0), 0.46929206305581567, 1e-10, {}, "1");
    tpd_compare("gross-2002-cooling-onset/rho-L", result.molar_densities.at(0), 13988.729693124995, 1e-10 * 13988.729693124995, {}, "mol/m3");
    const auto [metastable, checks] = onset(0.8875, 475.0);
    CHECK(std::count_if(checks.front().trials.begin(), checks.front().trials.end(), [](const auto& t) { return t.resolved_descent; }) == 1);
    tpd_compare("gross-2002-cooling-onset/T-475", *metastable.temperature, 369.9663336068358, 1e-10 * 369.9663336068358, {}, "K");
    const auto refused = run(propanol, 0.413, 392.05, 1.0132e7).first;
    CHECK(!refused.has_state() && !refused.success && !refused.temperature && !refused.pressure
          && refused.amounts.empty() && refused.mole_fractions.empty() && refused.molar_densities.empty());
    const bool vapor_density_refused = refused.message.find(
        "vapor branch not admitted by the finite search: the sole stable root") != std::string::npos;
    // Cooling onset retains the ordinary unstable candidate if its vapor-reference search fails.
    const bool unstable_reference_refusal = refused.candidate == Candidate::Unstable
        && refused.convergence.cause == "local_phase_instability"
        && refused.message.find("phase L has lowest eigenvalue") != std::string::npos
        && refused.message.find("cooling onset refused: vapor reference unavailable: phase V") != std::string::npos
        && vapor_density_refused;
    CHECK(unstable_reference_refusal || (refused.candidate == Candidate::Refused
        && (vapor_density_refused || (refused.topology_event == TopologyEvent::PhasesCoalesced
                                     && refused.convergence.cause == "phases_coalesced"))));
    // Water(0.87) from 600 K: the ordinary dew coalesces into the vapor; a rejected publication is not
    // instability, so the onset search does not run and the failure returns unchanged.
    const auto [coalesced, unsearched] = run(model, 0.87, 600.0, 1.013e5);
    CHECK(!coalesced.success && unsearched.empty() && coalesced.convergence.cause == "phases_coalesced"
          && coalesced.message.find("cooling onset refused") == std::string::npos);
}

// #423: a sole cold root lies on the other side of its negative-slope sample from the declared phase.
// Declared phases are refused; discovery refuses that initial candidate and relabels an added phase to
// the established side with its Gibbs decrease kept; a finite-split donor on the other side is refused.
// Water(0.87)/1-pentanol at 150 K, 101,300 Pa with a vapor trial family; Gross 2001 methane/ethane z=1e-8
// at 300 K, 100 Pa and z=0.5 at 240 K, 3 MPa. Values from main 4363d103 and #423 slice 2.
void check_density_branch_admission() {
    using namespace epcsaft; using namespace epcsaft::equilibrium;
    const HelmholtzModel water_pentanol(gross_2002_water_pentanol()), methane_ethane(properties_support::neutral_binary());
    const auto problem = [](double T, double P, std::vector<double> z) {
        auto p = equilibrium_support::flash(2);
        p.temperature = FreeValue::fixed(T); p.pressure = FreeValue::fixed(P); p.feed.values = std::move(z);
        return p;
    };
    const auto liquid = problem(150.0, 101300.0, {0.87, 0.13}), gas = problem(300.0, 100.0, {1e-8, 1.0 - 1e-8});
    const auto refused = [](const HelmholtzModel& model, EquilibriumProblem p, PhaseKind kind, const char* cause) {
        p.phases[0].kind = kind;
        const auto result = solve_equilibrium(model, p);
        CHECK(!result.success); CHECK(result.molar_densities.empty()); CHECK(result.message.find(cause) != std::string::npos);
    };
    refused(water_pentanol, liquid, PhaseKind::Vapor, "vapor branch not admitted by the finite search: the sole stable root 35911.87");
    refused(methane_ethane, gas, PhaseKind::Liquid, "liquid branch not admitted by the finite search: the sole stable root 0.04009108");
    const auto discover = [](const HelmholtzModel& model, EquilibriumProblem p) {
        auto trial = equilibrium_support::phase("trial-V", PhaseKind::Vapor); trial.support = {0, 1};
        StabilityOptions options; options.trials = std::vector<PhaseSpec>{trial}; options.declaration_budget = 4;
        p.phases.clear(); p.topology_declared = false; p.discovery = options;
        auto result = solve_equilibrium(model, p);
        CHECK(result.success && result.declaration);
        return result;
    };
    const auto split = discover(water_pentanol, liquid);
    CHECK(split.phase_count == 2);
    for (const auto& phase : split.declaration->phases) CHECK(phase.kind == PhaseKind::Liquid);
    tpd_compare("branch-admission/split-g", split.objective, -18.07210327606597, 1e-10 * 18.07210327606597, {}, "mol");
    tpd_compare("branch-admission/split-rho", split.molar_densities.at(1), 11193.38560166406, 1e-10 * 11193.38560166406, {}, "mol/m3");
    tpd_compare("branch-admission/split-amount", split.amounts.at(1), 0.13612504455029806, 1e-10, {}, "mol");
    const auto vapor = discover(methane_ethane, gas);
    CHECK(vapor.phase_count == 1); CHECK(vapor.declaration->phases[0].kind == PhaseKind::Vapor);
    tpd_compare("branch-admission/vapor-rho", vapor.molar_densities.at(0), 0.040091082039588319, 1e-10 * 0.040091082039588319, {}, "mol/m3");
    // Donor: the declared liquid at 240 K has two stable feed roots. Withdrawing its x_methane=0.4623 liquid trial at
    // half and quarter capacity leaves donors whose sole roots lie below their samples; an eighth is admitted.
    const auto compiled = compile_problem(methane_ethane, problem(240.0, 3e6, {0.5, 0.5}));
    const auto declared = solve_compiled(compiled);
    CHECK(declared.success);
    const auto report = stability_test(compiled, declared, StabilityOptions{});
    const auto donor = std::find_if(report.trials.begin(), report.trials.end(), [](const auto& t) {
        return !t.composition.empty() && std::abs(t.composition[0] - 0.46231861363169502) < 1e-8; });
    CHECK(donor != report.trials.end());
    const auto beta = donor->quantities.find("split_beta_mol");
    tpd_compare("branch-admission/donor-beta", beta == donor->quantities.end() ? NAN : beta->second, 0.11623984312000767,
                1e-10 * 0.11623984312000767, {}, "mol");
    CHECK(donor->resolved_descent && donor->split_checks.size() == 3);
    CHECK(donor->split_checks[0].at("admitted") == 0.0 && donor->split_checks[0].at("component_error_mol") <= 1e-12);
    CHECK(donor->message.find("finite split: liquid branch not admitted by the finite search: the sole stable root 2124.87") != std::string::npos
          && donor->message.find("below the negative-slope sample 8026.59") != std::string::npos);
}

// #647 falsifier 4, EqID michelsen_modified_tangent_plane: J_ij = n dln(phi_i)/dn_j at fixed T, P from one
// IsothermalPhaseHessian evaluation against exact pressure-chart ln(phi_i) actions along e_j - x, and
// Gibbs-Duhem sum_i x_i J_ij = 0. Gross 2001 methane/ethane x = 0.7 on its two stable roots; the associating binary liquid.
void check_tangent_plane_jacobian() {
    using namespace epcsaft;
    struct Point { const char* id; Parameters parameters; double T, P; std::vector<double> x; DensityBranch branch; };
    for (const auto& [id, parameters, T, P, x, branch] : std::vector<Point>{
             {"methane-ethane-220K-4MPa/liquid", properties_support::neutral_binary(), 220.0, 4e6, {0.7, 0.3}, DensityBranch::Liquid},
             {"methane-ethane-220K-4MPa/vapor", properties_support::neutral_binary(), 220.0, 4e6, {0.7, 0.3}, DensityBranch::Vapor},
             {"associating-binary-298K-0.1MPa/liquid", properties_support::associating_binary(), 298.15, 1e5, {0.3, 0.7},
              DensityBranch::Liquid}}) {
        const HelmholtzModel model(parameters);
        const double v = 1.0 / solve_density(model, T, P, x, branch, std::nullopt).molar_density;
        const auto J = equilibrium::tangent_plane_jacobian(model.evaluate(T, v, x, DerivativeOrder::IsothermalPhaseHessian), v, {0, 1});
        const auto inputs = recording_support::fields({recording_support::field("T_K", T), recording_support::field("P_Pa", P),
            recording_support::field("x", x), recording_support::field("v_m3_per_mol", v)});
        for (std::size_t j = 0; j < 2; ++j) {
            PressureActionDirection direction{0.0, 0.0, {-x[0], -x[1]}, {}};
            direction.composition[j] += 1.0;
            const auto batch = model.pressure_actions(T, P, x, branch, {PropertyObservable::LogFugacityCoefficient}, {direction});
            double duhem = 0.0, scale = 1.0;
            for (std::size_t i = 0; i < 2; ++i) {
                const auto& action = batch.results.at(i);
                CHECK(action.component == i && action.action);
                const double value = J[i * 2 + j];
                tpd_compare(std::string("tangent-plane-jacobian/") + id + "/J" + std::to_string(i) + std::to_string(j), value,
                    action.action.value_or(NAN), 1e-10 * std::max(1.0, std::abs(value)), inputs);
                duhem += x[i] * value; scale = std::max(scale, std::abs(value));
            }
            tpd_compare(std::string("tangent-plane-jacobian/") + id + "/gibbs-duhem/" + std::to_string(j), duhem, 0.0, 1e-10 * scale, inputs);
        }
    }
}

// #24: certified inventory face; the pure-component TPD is ln(phi_V) - ln(phi_L).
void check_stability_inventory_face() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    auto parameters = properties_support::parameters(3);
    const auto ethane = properties_support::ethane();
    for (std::size_t i = 0; i < 3; ++i) {
        parameters.segment_count[i] = ethane.segment_count[0]; parameters.sigma_constant[i] = ethane.sigma_constant[0];
        parameters.dispersion_energy_over_k[i] = ethane.dispersion_energy_over_k[0];
        parameters.molar_mass_kg_per_mol[i] = ethane.molar_mass_kg_per_mol[0];
    }
    const HelmholtzModel model(parameters), pure(ethane);
    auto problem = equilibrium_support::flash(3);
    problem.temperature = FreeValue::fixed(200.0); problem.feed.values = {1.0, 0.0, 0.0};
    problem.reactions = {{"s1=s2", {0.0, -1.0, 1.0}, 1.0}};
    const auto compiled = compile_problem(model, problem);
    const auto parent = solve_compiled(compiled);
    CHECK(parent.success);
    const auto generated = stability_measure(compiled, parent);
    StabilityOptions omitted;
    omitted.trials = std::vector<PhaseSpec>{equilibrium_support::phase("omitted-liquid", PhaseKind::Liquid),
        equilibrium_support::phase("omitted-vapor", PhaseKind::Vapor)};
    const auto resolved = stability_measure(compiled, parent, omitted);
    // Report both before assertions so the unfixed build records C1b independently of C1.
    std::printf("inventory-face,generated_available=%d,omitted_available=%d,generated_trials=%zu,omitted_trials=%zu\n",
        generated.available, resolved.available, generated.report.trials.size(), resolved.report.trials.size());
    CHECK(generated.available && resolved.available);
    CHECK(generated.report.trials.size() == 2 && resolved.report.trials.size() == 2);
    CHECK(generated.value == resolved.value);
    for (std::size_t i = 0; i < generated.report.trials.size(); ++i) {
        const auto& a = generated.report.trials[i]; const auto& b = resolved.report.trials[i];
        CHECK(a.phase.support == std::vector<std::size_t>{0});
        CHECK(a.phase.kind == b.phase.kind && a.phase.support == b.phase.support && a.seed == b.seed);
        CHECK(a.evidence == b.evidence && a.quantities.at("tpd_over_rt") == b.quantities.at("tpd_over_rt"));
    }
    problem.reactions.clear();
    const auto nonreacting = compile_problem(model, problem);
    const auto reference = stability_measure(nonreacting, solve_compiled(nonreacting));
    CHECK(reference.available);
    const auto liquid = pure.state_at_pressure(200.0, 1e5, {1.0}, DensityBranch::Liquid);
    const auto vapor = pure.state_at_pressure(200.0, 1e5, {1.0}, DensityBranch::Vapor);
    const double identity = vapor.log_fugacity_coefficient->at(0).value() - liquid.log_fugacity_coefficient->at(0).value();
    const double tau = generated.raw_minimum.value();
    const double uncertainty = generated.uncertainty.value();
    CHECK(std::abs(tau - reference.raw_minimum.value()) <= uncertainty + reference.uncertainty.value());
    CHECK(std::abs(tau - identity) <= uncertainty + std::numeric_limits<double>::epsilon());
    std::printf("inventory-face,tau=%.17g,nonreacting=%.17g,lnphi_difference=%.17g,uncertainty=%.17g\n",
        tau, reference.raw_minimum.value(), identity, uncertainty);
    StabilityOptions explicit_support;
    auto phase = equilibrium_support::phase("explicit-liquid", PhaseKind::Liquid);
    phase.support = {0, 1, 2}; phase.support_declared = true;
    explicit_support.trials = std::vector<PhaseSpec>{phase};
    const auto explicit_measure = stability_measure(compiled, parent, explicit_support);
    CHECK(!explicit_measure.available && !explicit_measure.report.trials.empty());
    for (const auto& trial : explicit_measure.report.trials)
        CHECK(trial.evidence == "negative_plane_without_positive_donor");
    std::printf("inventory-face,explicit_trials=%zu,evidence=negative_plane_without_positive_donor\n", explicit_measure.report.trials.size());
}

void check_fixed_state_plane_uncertainty() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    using detail::ParameterFamily;
    // Gross–Sadowski (2002), Figure 6, with the stored #101 fitted values.
    auto parameters = properties_support::parameters(2);
    parameters.segment_count = {2.7515, 2.3316};
    parameters.sigma_constant = {3.6139, 3.7086};
    parameters.dispersion_energy_over_k = {259.59, 222.88};
    parameters.molar_mass_kg_per_mol = {0.074123, 0.058123};
    parameters.k_ij = {0.0, 0.013315296093037322, 0.013315296093037322, 0.0};
    parameters.site_component = {0, 0};
    parameters.site_multiplicity = {1, 1};
    parameters.association_active = {0, 1, 1, 0};
    parameters.association_energy_over_k = {0.0, 2544.6, 2544.6, 0.0};
    parameters.association_volume = {0.0, 0.010066190041574602, 0.010066190041574602, 0.0};
    const HelmholtzModel empty(parameters), fitted(parameters,
        {{ParameterFamily::Kij, {1, 2}}, {ParameterFamily::AssociationVolume, {1, 2}}});

    for (const auto& [pressure, x_butane, reacting] : {std::tuple{1e5, 0.34, false},
            std::tuple{1e3, 0.02, false}, std::tuple{1e5, 0.34, true}}) {
        auto problem = equilibrium_support::flash(2);
        problem.temperature = FreeValue::fixed(333.15);
        problem.pressure = FreeValue::fixed(pressure);
        problem.feed.values = {1.0 - x_butane, x_butane};
        problem.phases = {equilibrium_support::phase("V", PhaseKind::Vapor)};
        if (reacting) {
            ReactionSpec reaction{"1-butanol to butane", {-1.0, 1.0}};
            reaction.correlation = ReactionLogPolynomial{-1.25, 0.0, 0.0, 0.0, 333.15, 330.0, 340.0, "manufactured-reference"};
            reaction.reference = ReactionReference{1e5, ReferenceSourceBasis::RawMoleFractionInfiniteDilution};
            problem.reactions = {reaction};
            problem.source_reference = NeutralReferenceDeclaration{0, {0.0, 1.0}, 1.0, {}};
        }
        const auto empty_compiled = compile_problem(empty, problem);
        const auto fitted_compiled = compile_problem(fitted, problem);
        EquilibriumResult empty_parent;
        StabilityMeasure empty_measure;
        double empty_floor = 0.0;
        for (const auto* compiled : {&empty_compiled, &fitted_compiled}) for (bool detailed : {false, true}) {
            core::Capture capture(detailed);
            const auto solved = solve_equilibrium(*compiled->model, problem);
            CHECK(solved.success && solved.has_state() && solved.convergence.floor);
            auto parent = solved;
            if (compiled == &fitted_compiled) {
                // Hold the state fixed across charts. Independent cold solves can round the phase amount differently.
                parent = empty_parent;
                parent.model_identity = solved.model_identity;
                parent.prepared_endpoint.reset();
                parent.numerical_estimates.reset();
            }
            const auto measure = stability_measure(*compiled, parent);
            const double floor = compiled->evaluate(parent.coordinates).floor;
            std::printf("P=%.17g reacting=%d fitted=%d capture=%d residual=%.17g floor=%.17g point_floor=%.17g "
                "minimum=%.17g uncertainty=%.17g cause=%s\n",
                pressure, reacting, compiled == &fitted_compiled, detailed, solved.convergence.residual,
                *solved.convergence.floor, floor, measure.raw_minimum.value_or(NAN),
                measure.uncertainty.value_or(NAN), measure.cause.c_str());
            CHECK(measure.available && measure.uncertainty && std::isfinite(*measure.uncertainty));
            CHECK(std::isfinite(floor) && std::isfinite(*solved.convergence.floor));
            if (compiled == &empty_compiled && !detailed) {
                empty_parent = parent; empty_measure = measure; empty_floor = floor;
                continue;
            }
            CHECK(parent.coordinates == empty_parent.coordinates);
            CHECK(measure.report.trials.size() == empty_measure.report.trials.size());
            for (std::size_t i = 0; i < measure.report.trials.size(); ++i) {
                const auto& trial = measure.report.trials[i];
                const auto& baseline = empty_measure.report.trials[i];
                CHECK(trial.seed == baseline.seed && trial.composition == baseline.composition);
                CHECK(trial.quantities.at("volume_m3_per_mol") == baseline.quantities.at("volume_m3_per_mol"));
            }
            CHECK(solved.convergence.floor == empty_parent.convergence.floor && floor == empty_floor);
            CHECK(measure.uncertainty == empty_measure.uncertainty);
            CHECK(measure.minima == empty_measure.minima && measure.event == empty_measure.event);
            CHECK(measure.report.no_descent_in_trial_set == empty_measure.report.no_descent_in_trial_set);
            for (std::size_t i = 0; i < measure.report.trials.size(); ++i) {
                const auto& trial = measure.report.trials[i];
                const auto& baseline = empty_measure.report.trials[i];
                const double error = trial.quantities.at("plane_value_error_estimate_over_rt");
                CHECK(std::isfinite(error) && error == baseline.quantities.at("plane_value_error_estimate_over_rt"));
                CHECK(trial.resolved_descent == baseline.resolved_descent);
            }
        }

        // Explicit defining-row floors at the consumed reference state. Project them onto
        // each retained trial plane using the same linear error propagation.
        empty_parent.numerical_estimates.reset();
        empty_parent.prepared_endpoint.reset();
        const auto estimates = equilibrium_numerical_estimates(empty_compiled, empty_parent);
        const auto& point = empty_parent.coordinates;
        const auto at = empty_compiled.prepare(point);
        const auto n = point.size();
        CHECK(estimates.row_floor.size() == n);
        const auto entries = empty_compiled.jacobian_at(at);
        const Eigen::MatrixXd jacobian = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(entries.data(), n, n);
        const auto power = [](double x) { return x > 0.0 ? std::exp2(-std::round(std::log2(x))) : 1.0; };
        const Eigen::VectorXd column = jacobian.cwiseAbs().colwise().maxCoeff().transpose().unaryExpr(power);
        const Eigen::VectorXd row = (jacobian * column.asDiagonal()).cwiseAbs().rowwise().maxCoeff().unaryExpr(power);
        Eigen::MatrixXd plane(2, n);
        const std::vector<double> controls(empty_compiled.extended_control_width());
        for (std::size_t j = 0; j < n; ++j) {
            std::vector<double> unit(n); unit[j] = 1.0;
            const auto series = empty_compiled.row_series(at, {point, unit}, controls, 1, true);
            for (std::size_t i = 0; i < 2; ++i) plane(i, j) = series.standard_minus_plane[i][1];
        }
        const Eigen::Map<const Eigen::VectorXd> residual(empty_parent.residuals.data(), n), floor(estimates.row_floor.data(), n);
        const auto error = core::linear_error(jacobian, residual, plane, floor, row, column);
        CHECK(error.cause.empty());
        for (const auto& trial : empty_measure.report.trials) {
            const auto& q = trial.quantities;
            double explicit_error = q.at("association_energy_estimate_over_rt") + q.at("euler_defect_over_rt") + q.at("summation_estimate_over_rt");
            for (std::size_t i = 0; i < 2; ++i)
                explicit_error += trial.composition[i] * (error.radius[i]
                    + std::numeric_limits<double>::epsilon() * std::abs(empty_measure.report.plane_over_rt[i]));
            for (const auto* term : {"donor_correction_over_rt", "feasibility_error_estimate_over_rt"})
                if (q.count(term)) explicit_error += std::abs(q.at(term));
            CHECK(explicit_error == q.at("plane_value_error_estimate_over_rt"));
        }
    }
}

// Manufactured A=B, K=1e-12 at 150 K: unresolved finite decrease must retain gas-root diagnostics.
void check_stability_phase_comparison() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    HelmholtzModel model(properties_support::neutral_binary());
    auto problem = equilibrium_support::bubble_at(150.0);
    problem.feed.values = {1.0, 0.0}; problem.reactions = {{"A=B", {-1.0, 1.0}, 1e-12}};
    problem.phases[0].support = {0, 1}; problem.phases[0].support_declared = true;
    problem.phases[1].support = {0}; problem.phases[1].support_declared = true;
    problem.phases[1].composition_guess = {1.0, 0.0};
    problem.solver_options.values[policy::row] = 1e-10;
    const auto compiled = compile_problem(model, problem);
    const auto parent = solve_compiled(compiled);
    CHECK(parent.success && parent.residual_norm() <= 1e-10);
    StabilityOptions options;
    auto vapor = problem.phases[1]; vapor.amount = {}; vapor.support = {0, 1}; vapor.composition_guess.clear();
    options.trials = std::vector<PhaseSpec>{problem.phases[0], vapor};
    const auto measure = stability_measure(compiled, parent, options);
    CHECK(!measure.available);
    const auto& report = measure.report;
    const auto found = std::find_if(report.trials.begin(), report.trials.end(), [](const auto& t) {
        return t.phase.kind == PhaseKind::Vapor && t.seed == "near-pure-0";
    });
    CHECK(found != report.trials.end());
    const auto& trial = *found;
    const auto& q = trial.quantities;
    CHECK(trial.evidence == "indeterminate" && trial.diagnostic_cause.empty());
    CHECK(q.at("root_density_side") == static_cast<double>(DensityBranch::Vapor));
    CHECK(q.count("density_side") == 1);
    CHECK(q.at("identity_root_log_displacement") <= policy::DENSITY_ANCHOR_LOG_WINDOW.value);
    CHECK(q.at("identity_root_residual") <= policy::DENSITY_ROOT_RESIDUAL.value);
    CHECK(q.at("donor_slope_over_rt") < -q.at("descent_error_estimate_over_rt"));
    CHECK(trial.split_checks.size() == 9);
    for (const auto& split : trial.split_checks)
        CHECK(split.at("admitted") == 1 && split.at("delta_g_over_rt") >= -split.at("error_estimate_over_rt"));
    CHECK(trial.present_phase_comparisons.size() == problem.phases.size());
    std::size_t cursor = 0;
    for (std::size_t p = 0; p < problem.phases.size(); ++p) {
        std::vector<double> x(2, 0.0);
        for (auto i : problem.phases[p].support) x[i] = std::exp(report.candidate_coordinates.at(cursor++));
        cursor += 2;
        const auto& comparison = trial.present_phase_comparisons[p];
        CHECK(comparison.phase == p && comparison.missing_species.empty());
        CHECK(comparison.added_species == (p == 1 ? std::vector<std::size_t>{1} : std::vector<std::size_t>{}));
        double distance = 0.0;
        for (std::size_t i = 0; i < x.size(); ++i) distance = std::max(distance, std::abs(trial.composition[i] - x[i]));
        CHECK(std::abs(comparison.composition_max_distance - distance) <= 1e-15);
        CHECK(std::abs(comparison.volume_log_distance - std::abs(std::log(q.at("volume_m3_per_mol")
            / report.present_phases[p].at("volume_m3_per_mol")))) <= 1e-15);
    }
    CHECK(trial.present_phase_comparisons[0].volume_log_distance > 3.0);
}


// The declared twelve-species A32 split retains every ion and the original admission.
void check_reaction_relaxed_split() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/piperazine-a32-split.inc"
    auto compiled = compile_problem(model, q);
    core::Scope scope("reaction-relaxed-split");
    auto structural = structural_result(compiled, scope);
    const auto solve = [&] {
        return run_driver(compiled, seed, structural, scope, nullptr, nullptr,
                          Attempt::PhysicalAmounts, {}, false, false, Retry::None);
    };
    const auto ordinary = solve();
    CHECK(ordinary.candidate == Candidate::Refused && !ordinary.has_state());
    // The raw norm describes the last primary iterate. Vapor disappearance rejects this chart.
    CHECK(ordinary.topology_event == TopologyEvent::PhaseDisappeared && ordinary.topology_phase == 1);
    recording_support::observe("reaction-relaxed-split/refused-primary", "raw row infinity norm", "RT",
        ordinary.residual_norm(), std::nullopt, "refused primary chart");
    compiled.reaction_relaxed_split = true;
    const auto split = solve();
    CHECK(split.has_state());
    CHECK(split.requested_tolerance_met);
    recording_support::compare("reaction-relaxed-split/raw", "raw row infinity norm", "RT", split.residual_norm(), 0.0,
        recording_support::Rule::Absolute, 1e-10, 0.0, "unchanged full-row admission",
        recording_support::fields({recording_support::field("T_K", 313.161),
            recording_support::field("P_Pa", 19047.028232736302)}));
    CHECK(split.residual_norm() <= 1e-10);
    CHECK(split.convergence.residual <= 1e-10);
    CHECK(split.amounts.size() == 2);
    CHECK(split.amounts[1] > policy::PHASE_DISAPPEARANCE_AMOUNT.value * compiled.feed_total);
    for (const auto x : split.mole_fractions) CHECK(x > 0.0);
    for (std::size_t p = 0; p < 2; ++p) {
        double charge = 0.0;
        for (std::size_t i = 0; i < compiled.n_feed.size(); ++i)
            charge += model.parameters().charge_number[i] * split.mole_fractions[p * compiled.n_feed.size() + i];
        CHECK(std::abs(charge) <= 1e-10);
    }
    for (const auto& balance : compiled.B) {
        double defect = 0.0;
        for (std::size_t i = 0; i < compiled.n_feed.size(); ++i) {
            double amount = -compiled.n_feed[i];
            for (std::size_t p = 0; p < 2; ++p)
                amount += split.amounts[p] * split.mole_fractions[p * compiled.n_feed.size() + i];
            defect += balance[i] * amount;
        }
        CHECK(std::abs(defect) <= 1e-10 * compiled.feed_total);
    }
    recording_support::observe("reaction-relaxed-split/vapor", "vapor amount", "mol", split.amounts[1], std::nullopt,
        "full-support split",
        recording_support::fields({recording_support::field("iterations", static_cast<int>(split.iterations)),
            recording_support::field("evaluations", static_cast<int>(split.evaluations)),
            recording_support::field("hessians", static_cast<int>(split.hessian_calls)),
            recording_support::field("classified", split.convergence.residual)}));

}

void check_mea_census_state_3() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mea-census-state-3.inc"
    const auto compiled = compile_problem(model, problem);
    const auto parent = solve_compiled(compiled);
    CHECK(parent.success);
    vapor.name = "trial-V";
    liquid.name = "trial-L";
    StabilityOptions options;
    options.trials = std::vector<PhaseSpec>{liquid, vapor};
    const auto report = stability_test(compiled, parent, options);
    CHECK(report.completed && report.trials.size() == 10);
    const auto found = std::find_if(report.trials.begin(), report.trials.end(), [&](const auto& trial) {
        return trial.phase.kind == PhaseKind::Liquid && trial.phase.support == liquid.support && trial.seed == "near-pure-0";
    });
    CHECK(found != report.trials.end());
    const auto& trial = *found;
    const auto& q = trial.quantities;
    const double plane = q.at("tpd_over_rt");
    if (plane < 0.0 && trial.evidence == "no_resolved_descent") {
        CHECK(plane >= -q.at("tpd_arithmetic_error_estimate_over_rt"));
        CHECK(q.at("donor_slope_over_rt") >= -q.at("descent_error_estimate_over_rt"));
    }
    CHECK(trial.split_coordinates.empty());
    CHECK(report.no_descent_in_trial_set);
    CHECK(std::all_of(report.trials.begin(), report.trials.end(), [](const auto& t) {
        return t.optimizer.success && !t.resolved_descent && t.evidence == "no_resolved_descent";
    }));
}

// #7: discovery on the frozen MEA row at 1.859375 mol CO2/mol MEA, 313.15 K, 7,533,583.1305387868 Pa. Its added
// CO2-rich liquid carries carbamate at mole fraction ~1.6e-30 (2.26e-32 mol), whose charge defect is the phase's whole
// ionic charge; before the bounded amount correction discovery refused "destroys positive support" there. It now
// reaches the two water-rich liquids.
void check_mea_trace_ion_discovery() {
    using namespace epcsaft; using namespace epcsaft::equilibrium;
#include "fixtures/mea_capped_addition.inc"
    const HelmholtzModel model(parameters);
    auto problem = row.final_problem;
    problem.feed.values[0] = 1.859375 * row.basis_amount;
    problem.phases.clear(); problem.topology_declared = false; problem.discovery = StabilityOptions{};
    problem.pressure = FreeValue::fixed(7533583.1305387868);
    const auto result = discover_phases(model, problem);
    CHECK(result.success && result.phase_count == 2 && result.residual_norm() <= 1e-10);
    for (std::size_t p = 0; p < 2; ++p)
        CHECK(result.declaration->phases[p].kind == PhaseKind::Liquid && result.amounts[p] > 0.0
            && result.mole_fractions[9 * p + 2] > 0.5);
    (void)thermal; (void)coordinates;
}

void check_reference_parameter_coverage() {
#include "fixtures/mea_capped_addition.inc"
    const HelmholtzModel model(parameters, coordinates.active_parameters(), thermal);
    auto problem = row.problem;
    problem.temperature = FreeValue::fixed(323.15);
    problem.pressure = FreeValue::fixed(101325);
    problem.feed.values[0] = 0.4;
    const auto compiled = compile_problem(model, problem);
    const auto solved = solve_compiled(compiled);
    CHECK(solved.has_state() && solved.residual_norm() <= 1e-10);

    const std::vector<std::vector<double>> state{solved.coordinates, std::vector<double>(solved.coordinates.size())};
    const auto slope = [&](const PhasePoint& point, std::size_t position, const std::vector<std::size_t>& coverage) {
        std::vector<double> control(compiled.control_width());
        control[2 + compiled.n_feed.size() + position] = 1.0;
        return compiled.row_series(point, state, control, 1, false, false, coverage).rows[1];
    };
    const auto prepare = [&] { return compiled.prepare(solved.coordinates, false, nullptr, {}, {}, true); };
    const auto first = slope(prepare(), 0, {0});
    const auto second = slope(prepare(), 1, {0, 1});
    const auto narrow_first = prepare();
    CHECK(slope(narrow_first, 0, {0}) == first);
    CHECK(slope(narrow_first, 1, {0, 1}) == second);
    const auto wide_first = prepare();
    CHECK(slope(wide_first, 1, {0, 1}) == second);
    CHECK(slope(wide_first, 0, {0}) == first);
}

void check_vanished_water_liquid_seed() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mea-nominally-unloaded.inc"
    // Water autoionization in the full model, with only water and its ions on the liquid support.
    problem.pressure = FreeValue::fixed(20000.0);
    problem.feed.values = {0., 0., 1., 0., 0., 0., 0., 0., 0.};
    problem.reactions.resize(1);
    problem.phases[0].support = {2, 7, 8};
    problem.phases[0].composition_guess = {0.98, 0.01, 0.01};
    problem.phases.push_back(PhaseSpec{"V", PhaseKind::Vapor, {2}, true});
    const auto result = solve_equilibrium(model, problem);
    CHECK(result.vanished_phase_stability);
    const auto& trials = result.vanished_phase_stability->trials;
    const auto declared = std::find_if(trials.begin(), trials.end(), [](const auto& trial) { return trial.seed == "declared-liquid"; });
    CHECK(declared != trials.end());
    CHECK(declared->phase.support == (std::vector<std::size_t>{2, 7, 8}));
    CHECK(declared->optimizer.success && declared->quantities.count("liquid_root_residual"));
    CHECK(declared->evidence == "no_resolved_descent");
}

void check_mea_dew_pressure() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mea-census-state-3.inc"
    problem.temperature = FreeValue::fixed(333.15);
    problem.pressure = FreeValue::variable();
    problem.feed.values = {0.1, 1.0, 7.929776437398854, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    problem.phases[0].amount = AmountSpec::pinned(0.0);
    for (auto& ratio : problem.source_reference->solute_molality_ratios) ratio *= 8;
    const auto result = solve_compiled(compile_problem(model, problem));
    if (!result.has_state()) throw std::runtime_error(result.message);
    // A7, round8-dew/dew-boundary.csv, at the reported 0.001 kPa resolution.
    CHECK(std::round(*result.pressure) == 2212.0);
}

void check_mea_below_bubble_hold() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    using Kind = SolvedStateObservableKind;
    auto [parameters, problem] = mea_flash_fixture::declaration(313.15, 3491.5333681323896, 0.4);
    const HelmholtzModel model(std::move(parameters));
    const auto compiled = compile_problem(model, problem);
    const auto state = solve_compiled(compiled);
    std::printf("%s\n", state.message.c_str());
    CHECK(state.success && state.phase_count == 2 && state.held_species.size() == 1);
    const auto& held = state.held_species.front();
    CHECK(held.phase == 0 && held.species == 1);
    const double tolerance = problem.solver_options.value(policy::row);
    std::printf("MEA x=%.17g row=%.17g complementarity=%.17g response=%.17g; CO2 x=%.17g\n",
        held.fraction, held.chemical_row, held.complementarity, held.response.value_or(NAN), state.mole_fractions[0]);
    CHECK(held.fraction == std::exp(std::log(policy::EQUILIBRIUM_HELD_FRACTION.value)));
    const double nominal_hold = policy::EQUILIBRIUM_HELD_FRACTION.value;
    CHECK(nominal_hold * nominal_hold == std::numeric_limits<double>::min());
    CHECK(std::abs(held.chemical_row / 207950.3873609833 - 1) <= 1e-8);
    CHECK(held.complementarity > 0 && held.complementarity <= tolerance
        && held.response && *held.response > 0 && *held.response <= policy::EQUILIBRIUM_POLISH_CORRECTION.value);
    const auto at = compiled.prepare(state.coordinates);
    const double product = at.amount[0] * at.composition[0][1] / compiled.feed_total_at(at) * held.chemical_row;
    CHECK(held.complementarity == product);
    CHECK(std::abs(std::log(state.mole_fractions[0] / 6.2485917e-12)) <= 1e-6);

    // Discovery's declaration driver records the endpoint alongside the result, before phase removal.
    const auto declaration_attempt = [](const CompiledSystem& system, std::vector<double>& attempt) {
        core::Scope scope("held-declaration-attempt");
        return run_driver(system, boundary_start(system), structural_result(system, scope), scope,
            &attempt, nullptr, Attempt::Cold, {}, false, false, Retry::None);
    };
    std::vector<double> attempt;
    const auto addition = declaration_attempt(compiled, attempt);
    CHECK(addition.success && addition.coordinates == attempt && addition.held_species.size() == 1);
    CHECK(std::exp(attempt[compiled.shape[0].x[1]]) == addition.held_species[0].fraction);
    const auto endpoint_floor = compiled.evaluate_at(at).floor;
    std::printf("saved MEA log fraction=%.17g, retained floor=%.17g, evaluated floor=%.17g\n",
        attempt[compiled.shape[0].x[1]], state.convergence.floor.value_or(NAN), endpoint_floor);
    CHECK(endpoint_floor > 0 && state.convergence.floor == endpoint_floor);

    auto swapped_problem = problem;
    swapped_problem.pressure.value = 4888.1467153853455;
    const auto swapped = compile_problem(model, swapped_problem);
    const auto swapped_result = solve_compiled(swapped);
    CHECK(!swapped_result.success && swapped_result.message.find("swapped phase labels") != std::string::npos);
    const auto swapped_addition = declaration_attempt(swapped, attempt);
    const auto topology = check_topology(swapped, attempt);
    const auto ordinary = swapped.prepare(attempt);
    const auto ordinary_rows = swapped.evaluate_at(ordinary);
    std::printf("refused candidate saved MEA x=%.17g, G/RT=%.17g, residual=%.17g\n",
        topology.compositions[0][1], ordinary_rows.objective, swapped_addition.convergence.residual);
    CHECK(attempt[swapped.shape[0].x[1]] != std::log(nominal_hold));
    CHECK(!swapped_addition.success && swapped_addition.message.find("swapped phase labels") != std::string::npos
        && swapped_addition.held_species.empty() && swapped_result.held_species.empty());
    CHECK(swapped_addition.objective == ordinary_rows.objective && swapped_addition.residuals == ordinary_rows.values
        && swapped_addition.classified_residuals == swapped.classified_residuals(ordinary, ordinary_rows.values)
        && swapped_addition.convergence.residual == maximum_abs(swapped_addition.classified_residuals));

    problem.phases[0].support.erase(problem.phases[0].support.begin() + 1);
    const auto reduced = compile_problem(model, problem);
    const auto reference = solve_compiled(reduced);
    CHECK(reference.success);
    const auto compare = [](const auto& actual, const auto& expected, const char* label, double absolute) {
        CHECK(actual.size() == expected.size());
        for (std::size_t i = 0; i < actual.size(); ++i) {
            if (absolute > 0 && i == 1) continue;
            const double error = std::abs(actual[i] - expected[i]);
            std::printf("%s[%zu] actual=%.17g reference=%.17g difference=%.17g\n", label, i, actual[i], expected[i], error);
            CHECK(error <= std::max(absolute, 1e-10 * std::abs(expected[i])));
        }
    };
    compare(state.amounts, reference.amounts, "amount", 0);
    compare(state.molar_densities, reference.molar_densities, "density", 0);
    compare(state.mole_fractions, reference.mole_fractions, "fraction", 1e-14);

    SolvedStateActionDirection feed{0., 0., {0.4, 0., 0., 0., 0., 0., 0., 0., 0.}, {}};
    auto temperature = feed, reaction = feed;
    temperature.temperature_k = 1; temperature.feed_amounts_mol[0] = reaction.feed_amounts_mol[0] = 0;
    reaction.reaction_coefficients.resize(5); reaction.reaction_coefficients[0][0] = 1;
    const std::vector<SolvedStateObservable> observables{{Kind::PhaseAmount, 0}, {Kind::PhaseAmount, 1},
        {Kind::PhaseComponentAmount, 0, 2}, {Kind::PhaseComponentAmount, 0, 3}, {Kind::PhaseComponentAmount, 0, 4}};
    const SolvedStateActionRequest along_feed{{{Kind::PhaseComponentAmount, 0, 1},
        {Kind::PhaseComponentAmount, 0, 2}}, {feed}};
    const auto plain = solved_state_actions(compiled, state, along_feed).results;
    std::shared_ptr<SolvedStateActionWorkspace> workspace;
    const auto prepared = solved_state_actions_prepared(compiled, state, along_feed, workspace).results;
    for (std::size_t i = 0; i < plain.size(); ++i) CHECK(plain[i].action && plain[i].action == prepared[i].action);
    const auto fraction = solved_state_actions_prepared(compiled, state,
        {{{Kind::PhaseAmount, 0}, {Kind::PhaseMoleFraction, 0, 1}}, {feed}}, workspace).results;
    CHECK(fraction[0].action && fraction[1].action);
    const double derivative = *fraction[0].action;
    const double fraction_derivative = *fraction[1].action, amount_derivative = *prepared[0].action;
    std::printf("feed dN_L=%.17g dx_MEA=%.17g dn_MEA=%.17g x_MEA*dN_L=%.17g\n",
        derivative, fraction_derivative, amount_derivative, held.fraction * derivative);
    CHECK(std::abs(fraction_derivative) <= policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value * held.fraction);
    CHECK(derivative != 0 && std::abs(amount_derivative / (held.fraction * derivative) - 1) <= 1e-10);
    const auto actions = solved_state_first_actions(compiled, state, observables, {temperature, reaction, feed});
    const auto reduced_actions = solved_state_first_actions(reduced, reference, observables, {temperature, reaction, feed});
    for (std::size_t d = 0; d < actions.size(); ++d) {
        for (std::size_t i = 0; i < actions[d].results.size(); ++i) {
            const auto& a = actions[d].results[i];
            const auto& b = reduced_actions[d].results[i];
            std::printf("action[%zu,%zu] held=%s reference=%s\n", d, i,
                solved_state_status_name(a.status), solved_state_status_name(b.status));
            CHECK(a.action && b.action);
            const double error = std::abs(*a.action - *b.action);
            const double budget = a.numerical_error.value_or(NAN) + b.numerical_error.value_or(NAN);
            std::printf("actual=%.17g reference=%.17g difference=%.17g relative=%.17g error_budget=%s\n",
                *a.action, *b.action, error, error / std::abs(*b.action), core::optional_number(budget).c_str());
            if (!(error <= 1e-10 * std::abs(*b.action))) CHECK(std::isfinite(budget) && error <= budget);
        }
    }

    PhaseSpec trial{"charged liquid", PhaseKind::Liquid, {1, 2, 3, 4}, true};
    trial.composition_guess = {0, 0.5, 0.25, 0.125, 0.125, 0, 0, 0, 0};
    StabilityOptions stability;
    stability.evaluate_supplied_trials = true;
    stability.trials = std::vector<PhaseSpec>{trial};
    const auto report = stability_test(compiled, state, stability);
    CHECK(report.completed && report.present_phases.size() == 2 && report.trials.size() == 1);
    const auto& evaluated = report.trials.front();
    std::printf("stability %s, trial %s\n", report.message.c_str(), evaluated.message.c_str());
    CHECK(evaluated.donor == 0 && evaluated.quantities.count("donor_chemical_contraction_over_rt") == 1);
    const auto repair = compiled.prepare(report.candidate_coordinates);
    double chemical = evaluated.quantities.at("donor_chemical_contraction_over_rt");
    for (auto i : {2, 3, 4})
        chemical -= evaluated.composition[i] * (std::log(repair.composition[0][i] / repair.volume[0])
            + repair.derivative[0].gradient[2 + i] + report.standard_over_rt[i]);
    const double gap = chemical / evaluated.composition[1] - report.plane_over_rt[1];
    std::printf("stability donor MEA chemical potential minus plane=%.17g\n", gap);
    CHECK(std::abs(gap / held.chemical_row - 1) <= 1e-8);

    ContinuationRequest path{compiled.problem, compiled.problem, state};
    path.target_problem.pressure.value += 1;
    path.options.initial_step = 0.1; path.options.minimum_step = 1e-6; path.options.max_steps = 10;
    const auto continuation = continue_equilibrium(model, path);
    std::printf("continuation %s; attempts=%zu\n", continuation.message.c_str(), continuation.attempts);
    CHECK(continuation.stop == ContinuationStop::held_species && continuation.attempts == 0);
    path.start_result.reset();
    const auto internal_path = continue_equilibrium(model, path);
    std::printf("cold continuation %s; attempts=%zu\n", internal_path.message.c_str(), internal_path.attempts);
    CHECK(internal_path.stop == ContinuationStop::held_species && internal_path.attempts == 0
        && internal_path.last_result && internal_path.last_result->held_species.size() == 1);

    const HelmholtzModel path_model(model.parameters(), {{ParameterFamily::Kij, {2, 18}}});
    path.start_result = solve_equilibrium(path_model, compiled.problem);
    CHECK(path.start_result->success && !path.start_result->held_species.empty());
    path.target_problem = path.start_problem;
    path.parameter_targets = {path_model.active_parameter_values()[0] + 0.01};
    const auto parameter_path = continue_equilibrium(path_model, path);
    std::printf("parameter continuation %s; attempts=%zu\n", parameter_path.message.c_str(), parameter_path.attempts);
    CHECK(parameter_path.stop == ContinuationStop::held_species && parameter_path.attempts == 0);

    auto all_solvents = compiled;
    for (auto& row : all_solvents.rows)
        if (row.kind == RowKind::Chemical && row.phase == 0 && (row.index == 1 || row.index == 2))
            row.held_column = compiled.shape[0].x[row.index];
    auto point = state.coordinates;
    point[compiled.shape[0].x[2]] = point[compiled.shape[0].x[1]];
    auto candidate = state;
    candidate.candidate = Candidate::Admitted;
    candidate.held_species = {{0, 1, held.fraction, held.chemical_row, held.complementarity},
        {0, 2, held.fraction, NAN, NAN}};
    core::Scope scope("hold-all-solvents");
    const auto refused = publish_candidate(all_solvents, all_solvents.prepare(point, true), std::move(candidate), scope, nullptr);
    std::printf("all solvents %s, responses=%s/%s\n", refused.message.c_str(),
        core::optional_number(refused.held_species[0].response).c_str(), core::optional_number(refused.held_species[1].response).c_str());
    CHECK(!refused.success && refused.convergence.cause == "hold_dependent"
        && !refused.held_species[0].response && !refused.held_species[1].response);

    // A held log-fraction row followed by a coupled primal row and a multiplier row.
    auto matrix_system = compiled;
    matrix_system.rows = {{RowKind::Chemical, 0, 1, 0}, {RowKind::Chemical, 0, 2, {}}, {RowKind::Chemical, 0, 3, {}}};
    matrix_system.primal_size = 2;
    const Eigen::VectorXd scale = Eigen::VectorXd::Ones(3);
    Eigen::MatrixXd jacobian = Eigen::MatrixXd::Identity(3, 3);
    const auto matrix = [&] { return jacobian; };
    const auto response_case = [&](core::Stop stop, const char* cause, std::optional<double> response,
                                   const char* message = nullptr) {
        EquilibriumResult witness;
        witness.held_species.push_back({0, 1, held.fraction, held.chemical_row, held.complementarity});
        CHECK(!check_held_responses(matrix_system, matrix, scale, witness));
        std::printf("response witness %s, %s, response=%s\n", core::stop_name(witness.convergence.stop),
            witness.message.c_str(), core::optional_number(witness.held_species[0].response).c_str());
        CHECK(witness.convergence.stop == stop && witness.convergence.cause == cause
            && witness.held_species[0].response == response && (!message || witness.message == message));
    };
    jacobian(2, 2) = NAN;
    response_case(core::Stop::nonfinite, "held_response_unavailable", {});
    jacobian(2, 2) = 0x1p-1024;
    response_case(core::Stop::nonfinite, "held_response_unavailable", {}, "scaled Jacobian is nonfinite");
    jacobian(2, 2) = 0;
    response_case(core::Stop::singular, "held_response_unavailable", {});
    jacobian(2, 2) = 1;
    jacobian(1, 0) = -1;
    response_case(core::Stop::stalled, "hold_dependent", 1);

    jacobian.setIdentity();
    matrix_system.rows[1].held_column = 1;
    auto weighting = model.parameters();
    weighting.permittivity_solvent = {0, 1, 1, 0, 0, 0, 0, 0, 0};
    weighting.solvent_molar_volume_m3_per_mol = {0, 6e-5, 1.8e-5, 0, 0, 0, 0, 0, 0};
    for (const auto form : {PermittivityForm::SolventMoleWeighting, PermittivityForm::SolventVolumeWeighting}) {
        weighting.permittivity_form = form;
        for (const bool normalized : {true, false}) {
            if (!normalized && form == PermittivityForm::SolventVolumeWeighting) continue;  // The model requires normalized volume weights.
            weighting.permittivity_solvent_normalized = normalized;
            const HelmholtzModel weighted(weighting);
            matrix_system.model = &weighted;
            auto witness = refused;
            witness.convergence.cause.clear();
            const bool accepted = check_held_responses(matrix_system, matrix, scale, witness);
            std::printf("solvent form=%d normalized=%d accepted=%d cause=%s\n",
                static_cast<int>(form), normalized, accepted, witness.convergence.cause.c_str());
            if (normalized)
                CHECK(!accepted && witness.convergence.cause == "hold_dependent"
                    && !witness.held_species[0].response && !witness.held_species[1].response);
            else
                CHECK(accepted && witness.held_species[0].response == 0 && witness.held_species[1].response == 0);
        }
    }
}

// Packet 3 nine-species MEA liquid at 318.15 K with 9.7292821 mol amine and `loading` mol CO2 per mol amine.
static auto mea_packet3_liquid(double pressure, double loading) {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mea-published-state-19.inc"
    auto packet = model.parameters();
    packet.born_c_shell = packet.born_c_dielectric = 0.;
    problem.temperature = FreeValue::fixed(318.15);
    problem.pressure = FreeValue::fixed(pressure);
    problem.phases = {PhaseSpec{"L", PhaseKind::Liquid}};
    problem.source_reference.reset();
    problem.feed.values[0] = loading * 9.7292821;
    problem.solver_options.values[policy::row] = 1e-10;
    const double lnk[] = {-605.348, -587.8, -948.2312, -25.1014, -298.6415};
    for (std::size_t i = 0; i < problem.reactions.size(); ++i) {
        problem.reactions[i].reference.reset();
        problem.reactions[i].correlation = ReactionLogPolynomial{lnk[i], 0., 0., 0., 318.15, 250., 450., EOS_STANDARD_STATE_ID};
    }
    return std::tuple{std::move(packet), std::move(problem), parameters.component_ids};
}

void check_mea_packet3_trace_root() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto [packet, problem, component_ids] = mea_packet3_liquid(8877.7929, 1e-6);
    const HelmholtzModel packet3(packet);
    constexpr double tolerance = 1e-10;
    const auto state = solve_equilibrium(packet3, problem, {}, component_ids);
    CHECK(state.success && state.held_species.empty());
    std::printf("packet 3 carbon dioxide x=%.17g, classified residual=%.17g\n", state.mole_fractions[0], state.convergence.residual);
    CHECK(state.mole_fractions[0] > 0 && state.mole_fractions[0] < 1e-20);
    CHECK(state.convergence.residual <= tolerance);
    // Compare the dimensionless coordinates for this root from 25026a72 at the requested precision.
    // Hosted builds differ from that snapshot by roundoff even on the current PR base.
    const std::vector<double> baseline{
        -0x1.821abd251b2e8p+5, -0x1.7d7c63017435bp+1, -0x1.86a138c99426ep-3,
        -0x1.65161a9097186p+1, -0x1.a864c573167c8p+4, -0x1.db812db2488b8p+4,
        -0x1.000be50d86d45p+4, -0x1.cf9e0b72749bbp+3, -0x1.6515f383fada3p+1,
        0x1.5ad161ca1f735p+6, -0x1.9ce57ed48a7eap-1, -0x1.e00b9bee0eb5ep+7,
        -0x1.bd3e6f792993cp+7, -0x1.7ac53de9042f8p+8, -0x1.04f8d2d310b8p+6
    };
    CHECK(state.coordinates.size() == baseline.size());
    for (std::size_t i = 0; i < baseline.size(); ++i)
        CHECK(std::abs(state.coordinates[i] - baseline[i]) <= tolerance);
}

static epcsaft::equilibrium::EquilibriumProblem mea_liquid_split(epcsaft::equilibrium::EquilibriumProblem problem) {
    using epcsaft::equilibrium::FreeValue;
    problem.temperature = FreeValue::fixed(298.15);
    problem.pressure = FreeValue::fixed(1e5);
    problem.feed.values[0] = 0.01625 * problem.feed.values[1];
    auto second = problem.phases.front();
    second.name = "L2";
    second.support = {2, 3, 4, 5, 6, 7, 8};
    second.composition_guess = {8.22e-5, 0.514, 0.455, 1.83e-3, 0.0289, 1.84e-6, 2.01e-8};
    problem.phases.push_back(std::move(second));
    return problem;
}

static void check_electrochemical_identity(const epcsaft::equilibrium::CompiledSystem& compiled,
    const epcsaft::equilibrium::EquilibriumResult& split, const std::string& id) {
    using namespace epcsaft;
    CHECK(split.has_state() && split.requested_tolerance_met.value_or(false) && split.convergence.criterion);
    const auto& model = *compiled.model;
    const double voltage = split.electric_potential_difference_v.value();
    const double rt = GAS_CONSTANT_J_PER_MOL_K * split.temperature.value();
    const auto& z = model.parameters().charge_number;
    const auto first = split.mole_fractions.begin();
    const std::vector<double> a(first, first + z.size()), b(first + z.size(), split.mole_fractions.end());
    const auto state_a = model.state(*split.temperature, split.molar_densities[0], a);
    const auto state_b = model.state(*split.temperature, split.molar_densities[1], b);
    const double row_tolerance = split.convergence.criterion->value;
    const auto inputs = recording_support::fields({recording_support::field("T_K", *split.temperature),
        recording_support::field("P_Pa", *split.pressure)});
    double smallest_bound = std::numeric_limits<double>::infinity();
    double potential_term_at_smallest_bound = 0.0;
    for (std::size_t i = 0; i < z.size(); ++i) {
        if (z[i] == 0 || a[i] == 0.0 || b[i] == 0.0) continue;
        // The common species standard cancels in the density-basis potential difference.
        const double delta_mu_over_rt = std::log(a[i] * state_a.molar_density / (b[i] * state_b.molar_density))
            + state_a.residual_chemical_potential_over_rt[i].value()
            - state_b.residual_chemical_potential_over_rt[i].value();
        const double potential_term = z[i] * FARADAY_C_PER_MOL * voltage / rt;
        const double error = std::abs(delta_mu_over_rt - potential_term);
        const double weight_a = split.amounts[0] * a[i] / compiled.feed_total;
        const double weight_b = split.amounts[1] * b[i] / compiled.feed_total;
        // Each classified chemical row bounds its unweighted error by the row tolerance divided by its weight.
        const double bound = row_tolerance * (1.0 / weight_a + 1.0 / weight_b);
        const auto ion_inputs = recording_support::fields({inputs, recording_support::field("z", z[i]),
            recording_support::field("weight_a", weight_a), recording_support::field("weight_b", weight_b)});
        tpd_compare(id + "/ion-" + std::to_string(i), error, 0.0, bound, ion_inputs, "RT");
        if (bound < smallest_bound) {
            smallest_bound = bound;
            potential_term_at_smallest_bound = std::abs(potential_term);
        }
    }
    CHECK(smallest_bound < potential_term_at_smallest_bound);
    const auto charge = [&](const std::vector<double>& x) {
        return std::inner_product(z.begin(), z.end(), x.begin(), 0.0);
    };
    tpd_compare(id + "/charge-a", charge(a), 0.0, row_tolerance);
    tpd_compare(id + "/charge-b", charge(b), 0.0, row_tolerance);
    recording_support::observe(id + "/voltage", "electric potential difference", "V",
        voltage, std::nullopt, "second liquid minus first", inputs);
}

void check_electric_potential_difference() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mea-nominally-unloaded.inc"
    const auto compiled = compile_problem(model, mea_liquid_split(std::move(problem)));
    check_electrochemical_identity(compiled, solve_compiled(compiled), "electric-potential-difference/forward");
}

void check_prescribed_liquid_coincidence() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(properties_support::aqueous_electrolyte());
    EquilibriumProblem problem;
    problem.temperature = FreeValue::fixed(298.15);
    problem.pressure = FreeValue::variable(1e5);
    const std::vector<double> x{0.98, 0.01, 0.01};
    problem.prescribed_liquid_composition = x;
    PhaseSpec phase;
    phase.kind = PhaseKind::Liquid;
    phase.composition_guess = x;
    phase.name = "a";
    problem.phases.push_back(phase);
    phase.name = "b";
    problem.phases.push_back(phase);
    const auto compiled = compile_problem(model, problem);
    CHECK(compiled.feasible && compiled.rows.size() == 13 && compiled.unknown_count() == 13);
    const auto state = model.state_at_pressure(problem.temperature.value, problem.pressure.value, x, DensityBranch::Liquid);
    auto point = compiled.generic_point();
    for (const auto& phase_layout : compiled.shape) {
        for (std::size_t i = 0; i < x.size(); ++i) point[phase_layout.x[i]] = std::log(x[i]);
        point[phase_layout.volume] = std::log(model.packing_fraction_coefficient(problem.temperature.value, x) * state.molar_density);
    }
    for (std::size_t i = 0; i < x.size(); ++i)
        point[compiled.primal_size + i] = std::log(x[i] * state.molar_density) + *state.residual_chemical_potential_over_rt[i];
    const double residual = maximum_abs(compiled.evaluate(point).values);
    CHECK(residual <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    std::printf("identical state with zero charge multiplier: residual=%.17g, allowance=%.17g\n",
        residual, policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    const auto r = solve_compiled(compiled);
    std::printf("identical-liquid: %s, state=%d, voltage=%d\n", r.message.c_str(), r.has_state(),
        r.electric_potential_difference_v.has_value());
    CHECK(!r.has_state() && !r.electric_potential_difference_v);
    CHECK(r.topology_event == TopologyEvent::PhasesCoalesced);
    CHECK(r.message.find("unresolved separation") != std::string::npos);
}

void check_electric_potential_difference_phase_order() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mea-nominally-unloaded.inc"
    problem = mea_liquid_split(std::move(problem));
    const auto forward = solve_compiled(compile_problem(model, problem));
    std::swap(problem.phases[0], problem.phases[1]);
    const auto compiled = compile_problem(model, problem);
    const auto reverse = solve_compiled(compiled);
    CHECK(forward.has_state() && reverse.has_state());
    const double forward_v = forward.electric_potential_difference_v.value();
    const double reverse_v = reverse.electric_potential_difference_v.value();
    CHECK(forward_v * reverse_v < 0.0);
    check_electrochemical_identity(compiled, reverse, "electric-potential-difference/reverse");
}

void check_phase_addition_omitted_species() {
    using namespace epcsaft::equilibrium;
    const std::vector<double> seed{-0.2, -1.7, 0.1, -3.0};
    const auto same_seed = seed;
    std::vector<PhaseAddition> attempted;
    CHECK(remember_phase_addition(attempted, {PhaseKind::Liquid, {0, 2}, &seed, {1}}));
    // The unreduced addition can try removal after a topology event.
    CHECK(remember_phase_addition(attempted, {PhaseKind::Liquid, {0, 2}, &same_seed, {}}));
    // A different omission changes the chemical rows checked after the solve.
    CHECK(remember_phase_addition(attempted, {PhaseKind::Liquid, {0, 2}, &same_seed, {3}}));
    CHECK(!remember_phase_addition(attempted, {PhaseKind::Liquid, {0, 2}, &same_seed, {1}}));
}

void check_mea_discovery_omitted_species() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mea-nominally-unloaded.inc"
    problem = mea_liquid_split(std::move(problem));
    auto discovery = problem;
    discovery.phases.clear();
    discovery.topology_declared = false;
    discovery.discovery = StabilityOptions{};
    const auto result = discover_phases(model, discovery);
    std::printf("C1 success=%d phases=%zu residual=%.17g message=%s\n",
        result.success, result.phase_count, result.convergence.residual, result.message.c_str());
    CHECK(result.success && result.phase_count == 2);
    const auto& phases = result.declaration->phases;
    CHECK(phases[0].kind == PhaseKind::Liquid && phases[1].kind == PhaseKind::Liquid);
    CHECK(phases[0].support == liquid.support && phases[1].support == problem.phases[1].support);
    CHECK(result.convergence.residual <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    const auto& first = result.discovery->rounds.front();
    const auto& last = result.discovery->rounds.back();
    CHECK(last.completed && std::none_of(last.trials.begin(), last.trials.end(),
        [](const auto& trial) { return trial.resolved_descent; }));
    const auto admitted = std::find_if(first.trials.begin(), first.trials.end(),
        [](const auto& trial) { return trial.quantities.count("addition_gibbs_estimate_over_rt_mol") != 0; });
    CHECK(admitted != first.trials.end());
    for (const auto* species : {"0", "1"}) {
        const double estimate = admitted->quantities.at(std::string("addition_omitted_log_fraction_") + species);
        const double lower = admitted->quantities.at(std::string("addition_omitted_log_bound_") + species);
        CHECK(std::isfinite(estimate) && estimate < lower);
        std::printf("C1 species=%s zero_row_log_fraction=%.17g log_bound=%.17g\n", species, estimate, lower);
    }

    const auto compiled = compile_problem(model, problem);
    const auto declared = solve_compiled(compiled);
    CHECK(declared.success);
    const auto declared_search = stability_test(compiled, declared);
    CHECK(declared_search.completed);

    // Compare energies at the repaired states that supplied the energy estimates.
    const auto snapshot = [](const StabilityReport& search, const EquilibriumResult& state) {
        double energy = 0.0, estimate = 0.0;
        std::vector<double> repair;
        std::size_t offset = 0;
        for (std::size_t p = 0; p < state.phase_count; ++p) {
            const auto& q = search.present_phases.at(p);
            const double amount = search.candidate_coordinates.at(offset + state.declaration->phases[p].support.size());
            energy += amount * q.at("g_over_rt");
            estimate += amount * (q.at("association_energy_estimate_over_rt") + q.at("euler_defect_over_rt")
                + q.at("summation_estimate_over_rt"));
            repair.push_back(amount - state.amounts[p]);
            offset += state.declaration->phases[p].support.size() + 2;
        }
        return std::tuple(energy, estimate, repair);
    };
    const auto [parent_g, parent_error, parent_repair] = snapshot(first, result.discovery->declarations.front());
    const auto [found_g, found_error, found_repair] = snapshot(last, result);
    const auto [reference_g, reference_error, reference_repair] = snapshot(declared_search, declared);
    const double decrease = parent_g - found_g;
    const double margin = admitted->quantities.at("addition_gibbs_estimate_over_rt_mol");
    const double gibbs_scale = std::max({1.0, std::abs(found_g), std::abs(reference_g)});
    CHECK(std::abs(found_g - reference_g) <= policy::EQUILIBRIUM_ROW_RESIDUAL.value * gibbs_scale);
    CHECK(decrease > margin);
    std::printf("C1 parent_G_over_RT_mol=%.17g found=%.17g reference=%.17g difference=%.17g estimate_sum=%.17g "
        "decrease=%.17g margin=%.17g parent_estimate=%.17g parent_repair_mol=%.17g reference_residual=%.17g\n",
        parent_g, found_g, reference_g, found_g - reference_g, found_error + reference_error,
        decrease, margin, parent_error, parent_repair[0], declared.convergence.residual);
    for (std::size_t p = 0; p < result.phase_count; ++p) {
        double fraction_error = 0.0, log_fraction_error = 0.0;
        for (auto j : phases[p].support) {
            const std::size_t offset = p * liquid.support.size() + j;
            const double found = result.mole_fractions[offset], expected = declared.mole_fractions[offset];
            fraction_error = std::max(fraction_error, std::abs(found - expected));
            log_fraction_error = std::max(log_fraction_error, std::abs(std::log(found) - std::log(expected)));
        }
        std::printf("C1 liquid=%zu amount_mol=%.17g amount_difference_mol=%.17g max_fraction_difference=%.17g "
            "max_log_fraction_difference=%.17g discovery_repair_mol=%.17g reference_repair_mol=%.17g\n",
            p + 1, result.amounts[p], result.amounts[p] - declared.amounts[p], fraction_error, log_fraction_error,
            found_repair[p], reference_repair[p]);
    }
}

void check_rank_probe_permittivity_denominator() {
#include "fixtures/mea_capped_addition.inc"
    (void)thermal; (void)coordinates;
    const auto form = PermittivityForm::DensityTemperatureSusceptibilitySuppression;
    document.permittivity_choice = "solvent-density-temperature-ion-specific-susceptibility-suppression";
    const auto mea_parameters = [&](const std::array<double, 6>& coefficients) {
        auto selected = document;
        for (std::size_t i = 0; i < coefficients.size(); ++i) {
            const std::size_t species = i + 3;
            selected.entries.push_back({"component/" + selected.component_ids[species] + "/ion_suppression_coefficient",
                "ion_suppression_coefficient", {species}, coefficients[i], "dimensionless"});
        }
        return build_parameters(selected);
    };
    const HelmholtzModel plain(mea_parameters({0, -6.75, -6.75, -6.75, 0, 0}));
    const HelmholtzModel shifted(mea_parameters({-6.75, 0, 0, 6.75, -6.75, 6.75}));
    const HelmholtzModel zero(mea_parameters({0, 0, 0, 0, 0, 0}));

    for (const bool loaded : {true, false}) {
        const std::string id = loaded ? "permittivity-rank-probe/loaded-MEA" : "permittivity-rank-probe/carbon-free-MEA";
        auto problem = row.problem;
        problem.temperature = FreeValue::fixed(loaded ? 353.15 : 298.15);
        problem.pressure = FreeValue::fixed(loaded ? 101325 : 100000);
        problem.feed.values = {loaded ? 0.55 : 0.0, 1.0,
            loaded ? (0.7 / 0.01801528) / (0.3 / 0.06108) : 7.911157, 0, 0, 0, 0, 0, 0};
        const auto compile = [&](const HelmholtzModel& model, const char* representation) {
            CompiledSystem compiled;
            const auto cause = recording_support::refusal([&] { compiled = compile_problem(model, problem); });
            recording_support::compare_custom(id + "/" + representation + "/compile", "compiled", "1",
                cause.empty(), 1.0, "compiles at the generic rank point", cause.empty(), "native compiler",
                recording_support::fields({recording_support::field("cause", cause)}));
            return compiled;
        };
        const auto a = compile(loaded ? plain : zero, loaded ? "plain" : "zero");
        const auto b = compile(shifted, "shifted");
        const auto left = try_solve_compiled(a), right = try_solve_compiled(b);
        CHECK(left.success && right.success);
        const auto cross_rows = [](const CompiledSystem& target, const EquilibriumResult& solved) {
            CHECK(solved.coordinates.size() >= target.primal_size);
            const auto end = solved.coordinates.begin() + target.primal_size;
            std::vector<double> primal(solved.coordinates.begin(), end);
            // Recover the target declaration's multipliers without moving the physical state.
            const auto prepared = target.prepare(add_multipliers(target, primal));
            return target.evaluate_at(prepared).values;
        };
        const auto a_at_right = cross_rows(a, right), b_at_left = cross_rows(b, left);
        const auto inputs = recording_support::fields({
            recording_support::field("left_x", left.mole_fractions), recording_support::field("right_x", right.mole_fractions),
            recording_support::field("left_rows_at_right", a_at_right), recording_support::field("right_rows_at_left", b_at_left),
            recording_support::field("left_rho", left.molar_densities[0]), recording_support::field("right_rho", right.molar_densities[0])});
        for (std::size_t i = 0; i < left.mole_fractions.size(); ++i) {
            const double x = left.mole_fractions[i], y = right.mole_fractions[i];
            if (std::max(x, y) > 0)
                recording_support::observe(id + "/relative-x/" + document.component_ids[i], "mole fraction relative difference",
                    "1", std::abs(x-y) / std::max(x, y), std::nullopt, "comparison of solved states", inputs);
        }
        if (!loaded) for (std::size_t i : {0, 4, 5, 6})
            CHECK(left.mole_fractions[i] == 0.0 && right.mole_fractions[i] == 0.0);
        recording_support::compare(id + "/density", "molar density", "mol/m^3", left.molar_densities[0], right.molar_densities[0],
            recording_support::Rule::SymmetricClose, 0.0, 1e-10, "separately solved charge references", inputs);
        const auto finite = [](const auto& rows) {
            return std::all_of(rows.begin(), rows.end(), [](double row) { return std::isfinite(row); });
        };
        CHECK(finite(a_at_right) && finite(b_at_left));
        tpd_compare(id + "/cross-rows", std::max(maximum_abs(a_at_right), maximum_abs(b_at_left)),
            0.0, policy::EQUILIBRIUM_ROW_RESIDUAL.value, inputs);
    }

    auto water = properties_support::aqueous_electrolyte();
    water.dielectric_volume_m3_per_mol = {3.777e-4, 0, 0};
    water.dielectric_temperature_k = {1403, 0, 0};
    auto problem = equilibrium_support::flash(3);
    problem.temperature = FreeValue::fixed(298.15);
    problem.feed.values = {0.996, 0.002, 0.002};
    water.permittivity_form = form;
    water.ion_suppression_coefficient = {0, -1.29, -1.29};
    const HelmholtzModel aqueous(water);
    const auto parent = compile_problem(aqueous, problem);
    const auto solved = solve_compiled(parent);
    CHECK(solved.success);
    auto trial = equilibrium_support::phase("ion-only", PhaseKind::Liquid);
    trial.support = {1, 2}; trial.support_declared = true;
    trial.composition_guess = {0, 0.5, 0.5}; trial.packing_guess = 0.2;
    StabilityOptions options;
    options.evaluate_supplied_trials = true;
    options.trials = std::vector<PhaseSpec>{trial};
    const auto refused = stability_test(parent, solved, options);
    CHECK(refused.trials.size() == 1 && refused.trials[0].evidence == "unresolved");
    const auto& cause = refused.trials[0].message;
    tpd_compare("permittivity-rank-probe/ion-only/cause",
        cause.find("invalid permittivity solvent fraction") != std::string::npos, 1.0, 0.0,
        recording_support::fields({recording_support::field("cause", cause)}));

    water.permittivity_form = PermittivityForm::DensityTemperature;
    water.ion_suppression_coefficient = {0, 0, 0};
    const HelmholtzModel inactive_zero(water);
    water.ion_suppression_coefficient = {0, -2, -2};
    const HelmholtzModel ignored(water);
    const auto reference = compile_problem(inactive_zero, problem).generic_point();
    const auto stray = compile_problem(ignored, problem).generic_point();
    CHECK(stray.size() == reference.size() && std::memcmp(stray.data(), reference.data(), stray.size()*sizeof(double)) == 0);
    for (auto suppressed : {PermittivityForm::DensityTemperatureIonSuppression, form}) {
        water.permittivity_form = suppressed;
        const HelmholtzModel active(water);
        const auto compiled = compile_problem(active, problem);
        const auto point = compiled.generic_point();
        const auto& x = compiled.shape[0].x;
        const double load = -2*(std::exp(point[x[1]]) + std::exp(point[x[2]]));
        tpd_compare(suppressed == form ? "permittivity-rank-probe/susceptibility/denominator" : "permittivity-rank-probe/quotient/denominator",
            1 + load, policy::RANK_PROBE_PERMITTIVITY_DENOMINATOR.value, 32*std::numeric_limits<double>::epsilon()*(1 + std::abs(load)));
    }
}

// Independent admission of a reported split: conserved moieties, positive support, phase charge.
void check_split_admission(const epcsaft::HelmholtzModel& model, const epcsaft::equilibrium::CompiledSystem& compiled,
    const epcsaft::equilibrium::EquilibriumProblem& q, const epcsaft::equilibrium::StabilityTrial& t) {
    const std::size_t ns = q.feed.values.size();
    std::vector<double> inventory(ns, 0.0);
    std::size_t k = 0;
    for (std::size_t p = 0; p <= q.phases.size(); ++p) {
        const auto& support = p < q.phases.size() ? q.phases[p].support : t.phase.support;
        std::vector<double> x(ns, 0.0);
        double charge = 0.0;
        for (auto i : support) x[i] = std::exp(t.split_coordinates.at(k++));
        const double amount = t.split_coordinates.at(k++);
        k++;
        for (auto i : support) {
            CHECK(x[i] > 0.0);
            inventory[i] += amount * x[i];
            charge += model.parameters().charge_number[i] * x[i];
        }
        CHECK(std::abs(charge) <= 1e-10);
    }
    CHECK(k == t.split_coordinates.size());
    for (const auto& row : compiled.B) {
        double defect = 0.0;
        for (std::size_t i = 0; i < ns; ++i) defect += row[i] * (inventory[i] - compiled.n_feed[i]);
        CHECK(std::abs(defect) <= 1e-10 * compiled.feed_total);
    }
}

// The exact A32 bubble enters the Full search without a supplied split; the Engine forms its own.
void check_reaction_relaxed_search() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/piperazine-a32-split.inc"
    q.pressure = FreeValue::variable(20600.0);
    q.phases = {l, v};
    const auto compiled = compile_problem(model, q);
    const auto parent = solve_compiled(compiled);
    CHECK(parent.success);
    CHECK(std::abs(*parent.pressure - 19047.0282327363) <= 1e-6);
    StabilityOptions options;
    auto trial = v;
    trial.amount = AmountSpec{};
    options.trials = std::vector<PhaseSpec>{l, trial};
    const std::size_t ns = q.feed.values.size();
    for (const bool uncertain : {false, true}) {
        options.standard_uncertainty_over_rt.assign(uncertain ? ns : 0, 1e-4);
        const auto measure = stability_measure(compiled, parent, options);
        // The prior charge-closed trial's value and estimated numerical error at the same point.
        const double raw = -6.8379823972009035e-6, error = 5.9822236183808962e-10;
        CHECK(measure.raw_minimum && std::abs(*measure.raw_minimum - raw) <= error);
        const auto& t = measure.report.trials.at(measure.minimizing_trial.value_or(0));
        CHECK(t.phase.kind == PhaseKind::Liquid && t.split_checks.size() == 1);
        CHECK(t.split_checks.front().at("integral_qualified") == 1.0);
        CHECK(t.split_checks.front().at("reference_error_over_rt_mol") == 0.0);
        const auto& q3 = t.quantities;
        CHECK(q3.count("split_delta_g_over_rt") && q3.count("split_error_estimate_over_rt") && q3.at("split_beta_mol") > 0.0);
        if (uncertain) {
            CHECK(!measure.available && !measure.value && t.evidence == "indeterminate");
            CHECK(measure.cause.find("split Gibbs difference overlaps zero") != std::string::npos);
            continue;
        }
        CHECK(measure.available && measure.value && *measure.value == *measure.raw_minimum && t.resolved_descent);
        // Retained endpoint: D = -4.209873518572459e-12 mol, E = 1.266171843225926e-13 mol.
        const double D = q3.at("split_delta_g_over_rt"), E = q3.at("split_error_estimate_over_rt");
        recording_support::compare("reaction-relaxed-search/A32", "split Gibbs change over RT", "mol", D,
            -4.209873518572459e-12, recording_support::Rule::Absolute, E + 1.266171843225926e-13, 0.0,
            "Full search, Engine-formed conserved split",
            recording_support::fields({recording_support::field("T_K", 313.161),
                recording_support::field("beta_mol", q3.at("split_beta_mol"))}));
        CHECK(D + E < 0.0);
        check_split_admission(model, compiled, q, t);
    }
}

void check_piperazine_a12s_bubble_stability() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/piperazine-a12s-bubbles.inc"
    struct Bubble {
        int row;
        double temperature_k, pressure_guess_pa, water_mol, carbon_dioxide_mol;
        double tpd_over_rt;
    };
    // Hilliard D.5 feeds on the basis of one mole of piperazine.
    const Bubble bubbles[] = {
        {55, 313.179, 15710.0, 11.191204322204262, 0.818, -0.03090973},
        {56, 313.20099999999996, 16990.0, 11.05744490799465, 0.826, -0.04372674},
        {62, 333.21099999999996, 61400.0, 11.191204322204262, 0.834, -0.00627883},
    };
    const double row_tolerance = problem.solver_options.values.at(policy::row).value();
    const double composition_tolerance = policy::COMPOSITION_SUM_TOLERANCE.value;
    StabilityOptions options;
    vapor.composition_guess.clear();
    options.trials = std::vector<PhaseSpec>{liquid, vapor};
    bool all_witnesses = true;
    for (const auto& bubble : bubbles) {
        problem.temperature = FreeValue::fixed(bubble.temperature_k);
        problem.pressure = FreeValue::variable(bubble.pressure_guess_pa);
        problem.feed.values = {bubble.carbon_dioxide_mol, bubble.water_mol, 0, 0, 0, 0, 1.0, 0, 0, 0, 0, 0};
        const auto compiled = compile_problem(model, problem);
        const auto parent = solve_equilibrium(model, problem);
        CHECK(parent.has_state() && parent.requested_tolerance_met.value_or(false));
        CHECK(parent.convergence.residual <= row_tolerance && parent.amounts.at(1) == 0.0);
        const auto report = stability_test(compiled, parent, options);
        const double inventory_tolerance = policy::ADDITION_MATERIAL_BALANCE.value * std::max(1.0, compiled.feed_total);
        CHECK(report.completed);
        double lowest_tpd = std::numeric_limits<double>::infinity();
        bool witnessed = false;
        for (const auto& trial : report.trials) {
            const auto& q = trial.quantities;
            if (const auto tpd = q.find("tpd_over_rt"); tpd != q.end()) lowest_tpd = std::min(lowest_tpd, tpd->second);
            std::printf("row=%d seed=%s evidence=%s iterations=%zu evaluations=%zu hessian_calls=%zu\n", bubble.row,
                trial.seed.c_str(), trial.evidence.c_str(), trial.optimizer.iterations, trial.optimizer.evaluations,
                trial.optimizer.hessian_calls);
            if (!trial.resolved_descent || trial.phase.kind != PhaseKind::Liquid
                || std::lround(q.at("tpd_over_rt") * 1e8) != std::lround(bubble.tpd_over_rt * 1e8)) continue;
            CHECK(trial.optimizer.success && trial.optimizer.convergence.residual <= row_tolerance);
            CHECK(q.at("root_density_side") == static_cast<double>(DensityBranch::Liquid));
            CHECK(std::abs(q.at("normalization_residual")) <= composition_tolerance);
            CHECK(std::abs(q.at("charge_residual")) <= composition_tolerance);
            const double beta = q.at("split_beta_mol");
            CHECK(beta > 0 && beta < q.at("donor_capacity_mol"));
            const auto split = std::find_if(trial.split_checks.begin(), trial.split_checks.end(), [&](const auto& s) {
                return s.at("admitted") == 1 && s.at("beta_mol") == beta;
            });
            CHECK(split != trial.split_checks.end());
            CHECK(std::abs(split->at("charge_residual")) <= composition_tolerance);
            CHECK(std::abs(split->at("normalization_residual")) <= composition_tolerance);
            CHECK(split->at("component_error_mol") <= inventory_tolerance);
            CHECK(split->at("moiety_error_mol") <= inventory_tolerance);
            CHECK(split->at("delta_g_over_rt") + split->at("error_estimate_over_rt") < 0.0);
            std::printf("row=%d witness=%s tpd=%.15g density=%.12g trial_residual=%.6g charge=%.6g normalization=%.6g"
                        " capacity=%.12g beta=%.12g D=%.12g E=%.12g component_error=%.6g moiety_error=%.6g\n",
                bubble.row, trial.seed.c_str(), q.at("tpd_over_rt"), 1.0 / q.at("volume_m3_per_mol"),
                trial.optimizer.convergence.residual, q.at("charge_residual"), q.at("normalization_residual"),
                q.at("donor_capacity_mol"), beta, split->at("delta_g_over_rt"), split->at("error_estimate_over_rt"),
                split->at("component_error_mol"), split->at("moiety_error_mol"));
            witnessed |= bubble.row != 62 || trial.seed == "near-pure-1";
        }
        std::printf("row=%d witness_found=%d P_Pa=%.15g parent_residual=%.6g lowest_tpd=%.15g report=\"%s\"", bubble.row,
            witnessed, *parent.pressure, parent.convergence.residual, lowest_tpd, report.message.c_str());
        for (const auto& [name, count] : report.work) std::printf(" %s=%.0f", name.c_str(), count);
        std::printf("\n");
        all_witnesses &= witnessed;
    }
    CHECK(all_witnesses);
}

void check_mdea_full_stability() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mdea-373-stability.inc"
    const auto prediction = regression::predict_validated(model, observation);
    CHECK(prediction.status == regression::ObservationStatus::Available && prediction.stability);
    const auto& report = prediction.stability->report;
    CHECK(report.no_descent_in_trial_set && report.trials.size() > 1);
    const auto& trial = report.trials.at(1);
    CHECK(trial.phase.kind == PhaseKind::Liquid && trial.phase.support == liquid.support);
    CHECK(trial.optimizer.convergence.residual <= policy::EQUILIBRIUM_ROW_RESIDUAL.value);
}

void check_mdea_bubble_recovery() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mdea-411-bubble.inc"
    struct Point { double temperature, co2, water, pressure, temperature_max; };
    for (const auto& point : {Point{313.15, 1.3, 10.76470588235294, 10975251.728482163, 422.04},
                              Point{333.15, 1.368, 8.615384615384617, 76512100.41255684, 422.04},
                              Point{333.15, 1.368, 8.615384615384617, 76512100.41255684, 337.0}}) {
        bubble.temperature = FreeValue::fixed(point.temperature);
        bubble.feed.values = {point.co2, point.water, 0, 0, 0, 0, 1, 0};
        for (auto& reaction : bubble.reactions) reaction.correlation->temperature_max = point.temperature_max;
        const auto compiled = compile_problem(model, bubble);
        const auto check = [&](const EquilibriumResult& state) {
            const double tolerance = bubble.solver_options.value(policy::row);
            CHECK(state.has_state() && state.pressure && state.requested_tolerance_met.value_or(false));
            CHECK(state.convergence.residual <= tolerance);
            CHECK(compiled.classified_residual_norm(state.coordinates) <= tolerance);
            CHECK(std::abs(*state.pressure / point.pressure - 1.0) <= tolerance);
            CHECK(state.topology_event == TopologyEvent::None);
            CHECK(state.amounts[0] > 0 && state.amounts[1] == 0);
            CHECK(state.packing_fractions[0] > state.packing_fractions[1]);
        };
        const auto solved = solve_equilibrium(model, bubble);
        regression::Observation observation;
        observation.kind = regression::ObservationKind::EquilibriumPressure;
        observation.problem = bubble;
        observation.observed = point.pressure;
        const auto prediction = regression::predict_validated(model, observation);
        std::printf("T %.2f K, correlation upper limit %.2f K: equilibrium %.12f MPa (row residual %.3g), prediction %.12f MPa\n",
            point.temperature, point.temperature_max, solved.pressure.value_or(NAN) / 1e6,
            solved.convergence.residual, prediction.value.value_or(NAN) / 1e6);
        check(solved);
        CHECK(prediction.status == regression::ObservationStatus::Available && prediction.solved);
        CHECK(prediction.value && std::abs(*prediction.value / point.pressure - 1.0) <= bubble.solver_options.value(policy::row));
        check(*prediction.solved);
    }
}

void check_mdea_trace_loading_bubble() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mdea-trace-loading-bubble.inc"
    const double tolerance = bubble.solver_options.value(policy::row);
    const auto seed = solve_equilibrium(model, bubble);
    CHECK(seed.has_state() && seed.requested_tolerance_met.value_or(false));
    CHECK(close_with_tolerance(*seed.pressure, 7345.449781136624, tolerance));
    CHECK(close_with_tolerance(seed.amounts.at(0), 212.7659574469743, tolerance));
    CHECK(seed.amounts.at(1) == 0.0);

    ContinuationRequest path{bubble, bubble, seed, {0.1, 1e-5, 200, 20}, {}};
    auto& target = path.target_problem;
    target.feed.values[0] = 0.0015723437500000002;
    {
        core::Capture capture(true);
        const auto warm = solve_equilibrium(model, target, seed);
        std::printf("direct warm start: %s, %s\n", warm.solver_status.c_str(), warm.message.c_str());
        CHECK(!warm.success && !warm.has_state());
        CHECK(warm.convergence.stop == core::Stop::stalled && warm.solver_status != "INVALID_NUMBER_DETECTED");
        CHECK(!warm.terminal_numerical_failure);
        // The existing warm retry records an Ipopt restoration stop in this field.
        CHECK(!warm.first_numerical_failure
            || warm.first_numerical_failure->cause == "Ipopt callback: warm attempt stopped on restoration");
        for (const auto* attempt : {&warm.ipopt_diagnostics, &warm.recovered_ipopt_diagnostics})
            CHECK(!*attempt || (*attempt)->application_return != Ipopt::Invalid_Number_Detected);
        CHECK(std::isfinite(warm.convergence.residual) && warm.convergence.residual > tolerance);
        CHECK(warm.hessian_calls > 0 && !warm.residuals.empty() && std::isfinite(maximum_abs(warm.residuals)));
        CHECK(!capture.trace().incomplete);
        CHECK(std::none_of(capture.trace().spans.begin(), capture.trace().spans.end(), [](const auto& span) {
            return span.convergence && span.convergence->stop == core::Stop::nonfinite;
        }));
    }
    const auto continued = continue_equilibrium(model, path);
    std::printf("continuation: %s, %zu accepted steps\n", continued.message.c_str(), continued.accepted_steps);
    CHECK(continued.success && continued.stop == ContinuationStop::reached_target && continued.accepted_steps > 0);
    CHECK(!continued.states.empty());
    const auto& endpoint = continued.states.back();
    const auto cold = solve_equilibrium(model, target);
    for (const auto* state : {&endpoint, &cold}) {
        CHECK(state->has_state() && state->requested_tolerance_met.value_or(false));
        std::printf("%s: P=%.17g Pa, liquid=%.17g mol, vapor=%.17g mol, residual=%.17g\n",
            state == &endpoint ? "continued" : "cold", *state->pressure,
            state->amounts.at(0), state->amounts.at(1), state->convergence.residual);
        CHECK(state->convergence.residual <= tolerance);
        CHECK(state->amounts.at(1) == 0.0);
    }
    CHECK(close_with_tolerance(*endpoint.pressure, *cold.pressure, tolerance));
    CHECK(close_with_tolerance(endpoint.amounts.at(0), cold.amounts.at(0), tolerance));
}

void check_mdea_bubble_refusal_work() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    using namespace epcsaft::regression;
#include "fixtures/mdea-411-bubble.inc"
    bubble.temperature = FreeValue::fixed(333.15);
    bubble.feed.values = {1.368, 8.615384615384617, 0, 0, 0, 0, 1, 0};
    for (auto& reaction : bubble.reactions) reaction.correlation->temperature_min = 330.0;
    const auto equilibrium = solve_equilibrium(model, bubble);
    if (equilibrium.linear_solver != "ma57") return;  // the restricted source retry is qualified on MA57
    CHECK(!equilibrium.success && !equilibrium.has_state());
    Observation pressure;
    pressure.kind = ObservationKind::EquilibriumPressure;
    pressure.problem = bubble;
    const auto direct = predict_validated(model, pressure);

    Observation stability;
    stability.kind = ObservationKind::Stability;
    stability.problem = bubble;
    stability.problem.pressure = FreeValue::fixed(1e8);
    stability.problem.phases.resize(1);
    stability.stability_options.mode = DiscoveryMode::Full;
    stability.pressure_reference = bubble;
    const auto referenced = predict_validated(model, stability);
    CHECK(referenced.status == ObservationStatus::CentralSolveUnavailable && !referenced.value && !referenced.stability);
    CHECK(referenced.pressure_reference && referenced.refusal_convergence);

    std::printf("public equilibrium work %zu / %zu / %zu\n", equilibrium.iterations, equilibrium.evaluations, equilibrium.hessian_calls);
    for (const auto* prediction : {&direct, static_cast<const Prediction*>(referenced.pressure_reference.get())}) {
        CHECK(prediction->status == ObservationStatus::CentralSolveUnavailable && !prediction->value);
        CHECK(prediction->refusal_convergence);
        std::printf("%s pressure work %zu / %zu / %zu, blocking convergence %zu / %zu\n",
            prediction == &direct ? "standalone" : "stability reference",
            prediction->solved ? prediction->solved->iterations : 0,
            prediction->solved ? prediction->solved->evaluations : 0,
            prediction->solved ? prediction->solved->hessian_calls : 0,
            prediction->refusal_convergence->iterations, prediction->refusal_convergence->evaluations);
    }
    for (const auto* prediction : {&direct, static_cast<const Prediction*>(referenced.pressure_reference.get())}) {
        CHECK(prediction->solved && !prediction->solved->has_state());
        CHECK(prediction->solved->iterations == equilibrium.iterations);
        CHECK(prediction->solved->evaluations == equilibrium.evaluations);
        CHECK(prediction->solved->hessian_calls == equilibrium.hessian_calls);
        CHECK(prediction->solved->iterations > prediction->refusal_convergence->iterations);
    }
}

void check_mdea_bubble_work_limit() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    std::size_t density_work = 0;
    const auto run = [&](std::optional<std::size_t> allowance, bool expect_admission, bool at_density = false) {
        // Replay the same cold preparations on a fresh model for each allowance.
#include "fixtures/mdea-313-bubble.inc"
        auto source = bubble;
        source.feed.values.front() = 0.875;
        std::size_t cold_work;
        {
            core::CalculationWork::Limit unbounded{std::numeric_limits<std::size_t>::max()};
            core::CalculationWork meter(true, &unbounded);
            const auto cold = solve_equilibrium(model, source);
            CHECK(cold.has_state() && cold.requested_tolerance_met.value_or(false));
            cold_work = meter.units();
        }
        source.feed.values.front() = 0.88;
        const auto seed = solve_equilibrium(model, source);
        CHECK(seed.has_state() && seed.requested_tolerance_met.value_or(false));

        core::Capture capture(false);
        const auto result = solve_equilibrium(model, bubble, seed, {}, allowance.value_or(cold_work));
        const auto& trace = capture.trace();
        const auto work = std::find_if(trace.events.begin(), trace.events.end(),
            [](const auto& e) { return std::string_view(e.name) == "bubble_work"; });
        CHECK(work != trace.events.end() && work->values.size() == 2);
        const auto limit = allowance.value_or(cold_work);
        CHECK(work->values[1] == static_cast<double>(limit));
        std::printf("MDEA bubble work %.0f / %zu at %s\n", work->values[0], limit, work->reason.c_str());
        const auto spent = static_cast<std::size_t>(work->values.at(0));
        if (expect_admission) {
            CHECK(work->reason.empty());
            // Replay target admission, after the accepted seed has passed its own density check.
            const auto iteration = std::find_if(trace.events.begin(), trace.events.end(),
                [](const auto& e) { return std::string_view(e.name) == "ipopt_iteration"; });
            const auto density = std::find_if(iteration, trace.events.end(),
                [](const auto& e) { return std::string_view(e.name) == "density_admission_work"; });
            CHECK(density != trace.events.end());
            density_work = static_cast<std::size_t>(density->values.at(0));
            constexpr double reference_pressure = 27204273.833506774;  // Pa, retained r4 admission replay
            CHECK(result.has_state() && result.pressure);
            CHECK(std::abs(*result.pressure - reference_pressure) <= 1e-10 * reference_pressure);
            CHECK(result.requested_tolerance_met.value_or(false));
            CHECK(result.convergence.residual <= bubble.solver_options.value(policy::row));
            CHECK(spent > 0 && spent <= allowance.value_or(cold_work));
        } else {
            CHECK(!work->reason.empty() && spent >= limit);
            if (at_density) CHECK(work->reason == "density admission");
            CHECK(result.message.find("bubble work allowance exhausted at " + work->reason) == 0);
            CHECK(result.convergence.stop == core::Stop::budget_exhausted);
            CHECK(!result.pressure && !result.has_state() && result.coordinates.empty());
            CHECK(!result.first_numerical_failure);
            CHECK(std::count_if(trace.events.begin(), trace.events.end(),
                [](const auto& e) { return std::string_view(e.name) == "ipopt_iteration" && e.iteration == 0; }) == 1);
            CHECK(std::none_of(trace.spans.begin(), trace.spans.end(), [](const auto& span) {
                return std::string_view(span.name) == "equilibrium_cold_fallback"
                    || std::string_view(span.name) == "reacting_physical_amount_retry";
            }));
        }
        return spent;
    };

    const auto completed = run(std::nullopt, true);
    CHECK(run(completed, true) == completed);
    CHECK(run(completed - 1, false) == completed);
    // An interior work limit can land at different checkpoints on different solver paths.
    run(2152, false);
    CHECK(run(density_work, false, true) < completed);
}

void check_bubble_branch_end() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto cold = [](const HelmholtzModel& model, const EquilibriumProblem& problem) {
        core::CalculationWork::Limit unbounded{std::numeric_limits<std::size_t>::max()};
        core::CalculationWork work(true, &unbounded);
        auto result = solve_equilibrium(model, problem);
        CHECK(result.has_state() && result.requested_tolerance_met.value_or(false));
        return std::pair{std::move(result), work.units()};
    };
    const auto event = [](const core::Capture& capture, std::string_view name) {
        const auto& events = capture.trace().events;
        return std::find_if(events.begin(), events.end(), [&](const auto& e) { return e.name == name; });
    };
    {
        // Independent #1204 density continuation, validation/build/issue-1204/input.inc
        // SHA-256 9050dc3eff4d631b0f05115bb5e9300968f22aa8c4b8b988ab6b14247de55fe5.
#include "fixtures/mea-313-bubble.inc"
        bubble.feed.values = initial;
        bubble.feed.values[0] = 1.859375;
        const auto [source, allowance] = cold(model, bubble);
        bubble.feed.values[0] = 1.875;
        core::Capture capture(false);
        const auto fold = solve_equilibrium(model, bubble, source, {}, allowance, 2 * allowance);
        CHECK(fold.solver_status == "BRANCH_END" && !fold.has_state() && !fold.pressure);
        CHECK(fold.convergence.stop == core::Stop::budget_exhausted);
        CHECK(fold.topology_event == TopologyEvent::BranchEnd && fold.branch_end);
        CHECK(fold.branch_end->condition == BranchEndCondition::LoadingFold);
        // Rounded up from the refined comparison's absolute errors of 1.96e-9 mol/mol and 0.02513 Pa.
        CHECK(std::abs(fold.branch_end->limiting_feed_mol[0] - 1.8621514046404) <= 3e-9);
        CHECK(std::abs(fold.branch_end->limiting_pressure_pa - 7566373.580452) <= 0.03);
        const auto work = event(capture, "branch_end_work");
        CHECK(work != capture.trace().events.end() && work->reason.empty() && work->values[0] <= 2 * allowance);
        std::vector<std::vector<double>> witnesses;
        double slope = NAN;
        for (const auto& sample : capture.trace().events) {
            if (std::string_view(sample.name) == "corrected_slope" && sample.iteration == 1) slope = sample.values[0];
            if (std::string_view(sample.name) == "branch_end_sample") {
                witnesses.push_back(sample.values);
                witnesses.back().push_back(slope);
                slope = NAN;
            }
        }
        CHECK(witnesses.size() >= 2);
        const auto& before = witnesses[witnesses.size() - 2];
        const auto& after = witnesses.back();
        constexpr double reference_density = 7725.58780, mechanical_limit_density = 7781.70675;
        CHECK(before[2] < reference_density && reference_density < after[2] && after[2] < mechanical_limit_density);
        CHECK(before.back() > 0.0 && after.back() > 0.0);
        CHECK(before[3] > 0.0 && after[3] < 0.0 && before[4] > 0.0 && after[4] < 0.0);
        bubble.feed.values[0] = 2.0;
        const auto beyond = solve_equilibrium(model, bubble, source, {}, allowance, 2 * allowance);
        CHECK(!beyond.has_state() && !beyond.branch_end && beyond.topology_event == TopologyEvent::None);
    }
}

// The slope check_density_branches tests, against a fresh state at the same density and normalized composition.
void check_branch_pressure_slope() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto check = [](const CompiledSystem& compiled, const EquilibriumResult& result) {
        const auto& model = *compiled.model;
        const auto trace = [&] {
            core::Capture capture(false);
            {
                core::Scope scope("branch_pressure_slope");
                (void)check_density_branches(compiled, result, {}, true, scope);
            }
            return capture.take();
        }();
        std::vector<std::pair<double, double>> slopes;
        for (const auto& event : trace.events) {
            if (std::string_view(event.name) != "corrected_slope") continue;
            const auto& prepared = *result.prepared_endpoint;
            CHECK(event.iteration == slopes.size());
            auto x = prepared.composition[slopes.size()];
            const double total = std::accumulate(x.begin(), x.end(), 0.0);
            for (double& value : x) value /= total;
            slopes.emplace_back(event.values.at(0), model.state(prepared.temperature,
                1.0 / prepared.volume[slopes.size()], x).pressure_density_derivative);
            std::printf("branch slope=%.17g fresh=%.17g S/RT=%.17g\n", slopes.back().first, slopes.back().second,
                slopes.back().first / (GAS_CONSTANT_J_PER_MOL_K * prepared.temperature));
        }
        CHECK(slopes.size() == compiled.problem.phases.size());
        return slopes;
    };
    // One phase holding exactly `amounts` at ln eta; at 10 MPa the branch search finds its liquid root.
    const auto witness = [&](const Parameters& parameters, double temperature, const std::vector<double>& amounts, double log_eta) {
        const HelmholtzModel model(parameters);
        auto problem = equilibrium_support::flash(amounts.size());
        problem.temperature = FreeValue::fixed(temperature);
        problem.pressure = FreeValue::fixed(1e7);
        const auto compiled = compile_problem(model, problem);
        auto result = result_origin(compiled);
        result.coordinates.assign(compiled.primal_size, 0.0);
        const auto& layout = compiled.shape.at(0);
        for (std::size_t i = 0; i < amounts.size(); ++i) {
            double& log_amount = result.coordinates[layout.x[i]];
            log_amount = std::log(amounts[i]);
            for (int k = 0; k < 4; ++k) log_amount = std::nextafter(log_amount, -INFINITY);
            for (int k = 0; k < 8 && std::exp(log_amount) != amounts[i]; ++k) log_amount = std::nextafter(log_amount, INFINITY);
        }
        if (layout.amount) result.coordinates[*layout.amount] = 1.0;
        result.coordinates[layout.volume] = log_eta;
        result.prepared_endpoint = std::make_shared<const PhasePoint>(compiled.prepare(result.coordinates));
        CHECK(result.prepared_endpoint->composition[0] == amounts && result.prepared_endpoint->state_model == model.identity());
        result.success = true;
        result.temperature = temperature;
        result.pressure = problem.pressure.value;
        result.amounts = result.mole_fractions = amounts;
        return check(compiled, result).at(0);
    };
    const auto [binary, fresh_binary] = witness(properties_support::identical_ethane_pair(), 308.0,
        {0.5000000000000001, 0.5000000000000001}, -2.1151004984366573);
    CHECK(core::bitwise_equal(binary, fresh_binary));
    const auto [pure, fresh_pure] = witness(properties_support::ethane(), 308.0, {1.0}, -2.115100498436662);
    CHECK(core::bitwise_equal(pure, fresh_pure));
    // Away from the spinodal the pure volume series and the mole total each decide alone.
    for (const auto& [slope, fresh] : {witness(properties_support::ethane(), 308.0, {1.0}, -1.0),
            witness(properties_support::identical_ethane_pair(), 308.0, {0.5, 0.500000001}, -1.0)})
        CHECK(fresh > 0.0 && core::bitwise_equal(slope, fresh));
    // At the spinodal the conditioning bound decides alone for a total one rounding below 1 mol.
    for (double log_eta = -2.1151004984366573, k = 0; k < 8; ++k, log_eta = std::nextafter(log_eta, 0.0)) {
        const auto [slope, fresh] = witness(properties_support::identical_ethane_pair(), 308.0,
            {0.49999999999999994, 0.49999999999999994}, log_eta);
        CHECK(core::bitwise_equal(slope, fresh));
    }
    // One rounding of the amounts crosses a pole of the dipolar Pade term.
    auto dipolar = properties_support::identical_ethane_pair();
    dipolar.segment_count = {1.5, 1.5};
    dipolar.dipole_moment_debye = {0.6239850335750479, 0.6239850335750479};
    dipolar.dipole_count = {1.0, 1.0};
    const auto [pole, fresh_pole] = witness(dipolar, 50.0, {0.49999999999999994, 0.49999999999999994}, -1.3862943611198904);
    CHECK(fresh_pole < 0.0 && core::bitwise_equal(pole, fresh_pole));

    // The nine-species MEA liquid and its vapor take the slope of their prepared Hessians.
    auto [parameters, problem, component_ids] = mea_packet3_liquid(5918.5286, 0.25557798094241313);
    problem.phases.push_back(PhaseSpec{"V", PhaseKind::Vapor, {0, 1, 2}, true});
    const HelmholtzModel model(parameters);
    const auto compiled = compile_problem(model, problem);
    const auto solved = solve_compiled(compiled);
    CHECK(solved.has_state() && solved.prepared_endpoint && solved.prepared_endpoint->state_model == model.identity());
    CHECK(std::count_if(solved.prepared_endpoint->composition[0].begin(), solved.prepared_endpoint->composition[0].end(),
        [](double x) { return x > 0.0; }) == 9);
    model.reset_counters();
    {
        core::Scope scope("branch_pressure_slope");
        CHECK(check_density_branches(compiled, solved, {}, true, scope).accepted);
    }
    const auto work = model.counters();
    CHECK(work.hessian_calls == 0 && work.forward == 0 && work.reverse == 0);
    for (const auto& [slope, fresh] : check(compiled, solved))
        CHECK(slope > 0.0 && fresh > 0.0 && std::abs(slope - fresh) <= std::max(1e-12, 1e-10 * std::max(slope, fresh)));
}

// PZ penalty row: both reaction-relaxed supports converge from support-ordered guesses and resolve descent.
void check_reaction_relaxed_pz_row() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/piperazine-pz-penalty-row.inc"
    const auto compiled = compile_problem(model, q);
    const auto parent = solve_compiled(compiled);
    CHECK(parent.success);
    regression::Observation row;
    row.kind = regression::ObservationKind::Stability;
    row.problem = q;
    const auto prediction = regression::predict(model, row);
    CHECK(prediction.stability);
    const auto& measure = *prediction.stability;
    if (!measure.available) std::cout << measure.cause << std::endl;
    CHECK(measure.report.completed && measure.report.trials.size() == 17 && measure.available);
    CHECK(measure.value && std::abs(*measure.value - (-0.276000003756792)) <= *measure.uncertainty + 6.39e-10);
    CHECK(measure.minima == (std::vector<std::size_t>{1, 6, 10, 11, 12, 13, 15}));
    for (auto index : measure.minima) {
        const auto& t = measure.report.trials[index];
        const auto& quantities = t.quantities;
        CHECK(quantities.at("root_density_side") == static_cast<double>(DensityBranch::Vapor));
        CHECK(quantities.at("reconstructed_stationarity_residual") <= t.optimizer.convergence.criterion->value);
        std::cout << std::setprecision(17) << "stationarity " << index << ' ' << quantities.at("reconstructed_stationarity_residual")
            << ' ' << quantities.at("pressure_row") << ' ' << t.optimizer.convergence.criterion->value << '\n';
    }
    double sum = 0.0, difference = 0.0;
    for (const auto& [index, D0] : {std::pair{1, -5.143629455678e-3}, std::pair{6, -5.143629455531e-3}}) {
        const auto& t = measure.report.trials.at(index);
        const auto& check = t.split_checks.at(0);
        const double D = t.quantities.at("split_delta_g_over_rt"), E = t.quantities.at("split_error_estimate_over_rt");
        CHECK(t.resolved_descent && D + E < 0.0);
        recording_support::compare("reaction-relaxed-pz-row/" + std::to_string(t.phase.support.size()),
            "split Gibbs change over RT", "mol", D, D0, recording_support::Rule::Absolute, E, 0.0,
            "default Full search, Engine-formed conserved split",
            recording_support::fields({recording_support::field("quadrature_panels", check.at("quadrature_panels"))}));
        check_split_admission(model, compiled, q, t);
        sum += E;
        difference = D - difference;
    }
    CHECK(std::abs(difference) <= sum);
}

void check_capped_gibbs_descent() {
    using namespace epcsaft::equilibrium;
    constexpr double integral = -0.0671823633159, ei = 2.7e-11, endpoint = -0.0671823633384, ed = 1.76e-8;
    CHECK(capped_gibbs_descent(integral, ei, endpoint, ed));
    CHECK(!capped_gibbs_descent(integral, ei, endpoint, 0.07));
    CHECK(!capped_gibbs_descent(integral, ei, endpoint - 1e-3, ed));
    CHECK(!capped_gibbs_descent(-10., .5, -12., .5));
    CHECK(!capped_gibbs_descent(integral, 0.07, endpoint, ed));
    CHECK(!capped_gibbs_descent(-INFINITY, ei, endpoint, ed));
    CHECK(!capped_gibbs_descent(integral, ei, endpoint, -ed));
    CHECK(!capped_gibbs_descent(integral, ei, endpoint, INFINITY));
    CHECK(capped_gibbs_descent(integral, ei, endpoint, ed, {0.0}, {0.0}) == CappedGibbsDescent::Resolved);
    CHECK(capped_gibbs_descent(integral, ei, endpoint, ed, {0.0}, {-0.0}) == CappedGibbsDescent::StandardsDiffer);
    CHECK(capped_gibbs_descent(integral, ei, endpoint, ed, {1e-8}, {0.0}) == CappedGibbsDescent::StandardsDiffer);
}

static void check_endpoint_error(const std::map<std::string, double>& q) {
    const double rebuilt =
        q.at("endpoint_energy_error_over_rt_mol") + q.at("endpoint_summation_error_over_rt_mol") +
        q.at("endpoint_feasibility_error_over_rt_mol") + std::abs(q.at("inventory_plane_over_rt_mol")) +
        q.at("parent_error_over_rt_mol") + q.at("standard_error_over_rt_mol") + q.at("repair_error_over_rt_mol");
    CHECK(std::abs(q.at("endpoint_error_over_rt_mol") - rebuilt) <= 4 * std::numeric_limits<double>::epsilon() * rebuilt);
}

static void check_endpoint_energies(const epcsaft::equilibrium::StabilityReport& parent,
    const epcsaft::equilibrium::StabilityReport& split, std::size_t species, std::size_t donor_support,
    const std::map<std::string, double>& q) {
    CHECK(parent.present_phases.size() == 1 && split.present_phases.size() == 2);
    const auto& p = parent.present_phases.front();
    const auto& l = split.present_phases.front();
    const auto& v = split.present_phases.back();
    const long double p_amount = parent.candidate_coordinates.at(donor_support);
    const long double l_amount = split.candidate_coordinates.at(donor_support);
    const long double v_amount = split.candidate_coordinates.end()[-2];
    const long double initial = p_amount * p.at("g_over_rt"), left = l_amount * l.at("g_over_rt"),
        added = v_amount * v.at("g_over_rt");
    const auto energy_error = [](const auto& phase) {
        return phase.at("association_energy_estimate_over_rt") + phase.at("euler_defect_over_rt")
            + phase.at("summation_estimate_over_rt");
    };
    const auto check = [&](const char* term, long double reconstructed) {
        CHECK(std::abs(q.at(term) - reconstructed) <= 4 * std::numeric_limits<double>::epsilon() * std::abs(reconstructed));
    };
    const double gamma = (species + 3) * std::numeric_limits<double>::epsilon();
    check("endpoint_gibbs_change_over_rt_mol", left + added - initial);
    check("endpoint_energy_error_over_rt_mol", p_amount * energy_error(p) + l_amount * energy_error(l) + v_amount * energy_error(v));
    check("endpoint_summation_error_over_rt_mol", gamma / (1 - gamma) * (std::abs(initial) + std::abs(left) + std::abs(added)));
    check("endpoint_feasibility_error_over_rt_mol", p.at("feasibility_estimate_over_rt") + l.at("feasibility_estimate_over_rt"));
    check_endpoint_error(q);
}

void check_mdea_endpoint_gibbs() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mdea-endpoint-a-cap.inc"
#include "fixtures/mdea-endpoint-a-comparison.inc"
    const auto compiled = compile_problem(model, comparison);
    const auto parent = solve_compiled(compiled);
    StabilityOptions options;
    options.plane_value_errors = true;
    const auto report = stability_test(compiled, parent, options);
    CHECK(report.completed && report.descent() == StabilityDescent::ResolvedDescent);
    CHECK(!stability_measure(compiled, parent, options).available);
    auto lv = comparison;
    lv.phases.push_back(vapor);
    const auto split_system = compile_problem(model, lv);
    const auto split = solve_compiled(split_system);
    CHECK(split.has_state() && split.requested_tolerance_met && split.amounts.at(1) > 0.);
    const auto declared = conserved_split_difference(compiled, parent, split_system, split, 0, options);
    CHECK(declared.status == GibbsDifferenceStatus::Decrease);
    const double target = -0.06718236333836, target_error = 1.76e-8;
    const auto& q = declared.quantities;
    const double D = q.at("endpoint_gibbs_change_over_rt_mol"), E = q.at("endpoint_error_over_rt_mol");
    CHECK(std::abs(D - target) <= E + target_error);
    auto negative = options;
    negative.standard_uncertainty_over_rt.assign(comparison.feed.values.size(), 0.0);
    negative.standard_uncertainty_over_rt.front() = -1e-12;
    std::string refused;
    try { conserved_split_difference(compiled, parent, split_system, split, 0, negative); }
    catch (const std::exception& error) { refused = error.what(); }
    CHECK(refused == "invalid standard-term uncertainty estimates");
    StabilityOptions no_trials;
    no_trials.trial_budget = 0;
    check_endpoint_energies(report, stability_test(split_system, split, no_trials),
        comparison.feed.values.size(), liquid.support.size(), q);
    std::vector<std::size_t> undecided;
    std::set<std::pair<PhaseKind, std::string>> witnesses = {
        {PhaseKind::Liquid, "near-pure-0"}, {PhaseKind::Vapor, "near-pure-0"},
        {PhaseKind::Vapor, "near-pure-1"}, {PhaseKind::Vapor, "ideal-gas"}};
    CHECK(report.witnesses().size() == witnesses.size());
    for (std::size_t i = 0; i < report.trials.size(); ++i) {
        const auto& t = report.trials[i];
        if (t.phase.kind == PhaseKind::Liquid && t.phase.support == liquid.support && t.seed == "near-pure-0") {
            undecided.push_back(i);
            CHECK(t.evidence == "indeterminate" && !t.split_checks.empty());
            CHECK(t.message.find("rank-deficient log-charge equations") != std::string::npos);
            for (const auto& check : t.split_checks) CHECK(!check.count("reference_error_over_rt_mol"));
        }
        if (t.quantities.count("tpd_over_rt")) {
            CHECK(t.quantities.count("numerical_plane_value_error_over_rt") == 1);
            CHECK(t.quantities.count("plane_value_error_estimate_over_rt") == 1);
        }
        if (t.phase.support != vapor.support || !witnesses.erase({t.phase.kind, t.seed})) continue;
        const auto& check = t.split_checks.at(0);
        recording_support::observe("mdea-endpoint-gibbs/" + std::to_string(i), "terminal Simpson panels", "1",
            check.at("quadrature_panels"), std::nullopt, "Full search, Engine-formed conserved split");
        CHECK(check.at("integral_qualified") == 0);
        CHECK(check.at("reference_error_over_rt_mol") == 0);
        CHECK(t.resolved_descent && t.message.find("incomplete Gibbs integral refinement") != std::string::npos);
        const double endpoint = check.at("endpoint_gibbs_change_over_rt_mol"), error = check.at("endpoint_error_over_rt_mol");
        CHECK(capped_gibbs_descent(check.at("gibbs_change_over_rt_mol"), check.at("complete_error_over_rt_mol"), endpoint, error));
        CHECK(t.quantities.at("split_delta_g_over_rt") == endpoint && t.quantities.at("split_error_estimate_over_rt") == error);
        CHECK(std::abs(endpoint - D) <= error + E);
        check_endpoint_error(check);
    }
    CHECK(witnesses.empty() && undecided.size() == 1 && report.undecided() == undecided);
}

// Identical associating isomers: the residual contribution cancels analytically.
void check_associating_isomer_gibbs() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    auto p = properties_support::parameters(2);
    p.segment_count = {1.5255, 1.5255};
    p.sigma_constant = {3.2300, 3.2300};
    p.dispersion_energy_over_k = {188.90, 188.90};
    p.molar_mass_kg_per_mol = {.032042, .032042};
    p.site_component = {0, 0, 1, 1};
    p.site_multiplicity = {1, 1, 1, 1};
    p.association_active.assign(16, 0);
    p.association_energy_over_k.assign(16, 0);
    p.association_volume.assign(16, 0);
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            if (a % 2 != b % 2) {
                p.association_active[a * 4 + b] = 1;
                p.association_energy_over_k[a * 4 + b] = 2899.5;
                p.association_volume[a * 4 + b] = .035176;
            }
    HelmholtzModel m(p);
    EquilibriumProblem q;
    q.temperature = FreeValue::fixed(300);
    q.pressure = FreeValue::variable(1e6);
    q.feed.values = {1, 0};
    PhaseSpec l;
    l.name = "L";
    l.support = {0, 1};
    l.support_declared = true;
    auto v = l;
    v.name = "V";
    v.kind = PhaseKind::Vapor;
    v.support = {0};
    v.amount = AmountSpec::pinned(0);
    q.phases = {l, v};
    ReactionSpec rx;
    rx.name = "neutral-isomerization";
    rx.stoichiometry = {-1, 1};
    rx.equilibrium_constant = 1e-8;
    q.reactions = {rx};
    auto c = compile_problem(m, q);
    auto r = solve_compiled(c);
    CHECK(r.success);
    PhaseSpec fullv = v;
    fullv.support = {0, 1};
    fullv.amount = AmountSpec{};
    auto eq = q;
    eq.pressure = FreeValue::fixed(*r.pressure);
    eq.phases[1] = fullv;
    eq.phases[1].amount = AmountSpec{};
    const auto assemble = [&](const CompiledSystem& sc, double pressure) {
        EquilibriumResult er;
        er.success = true;
        for (int j = 0; j < 2; ++j) {
            auto one = sc.problem;
            one.pressure = FreeValue::fixed(pressure);
            one.phases = {sc.problem.phases[j]};
            one.phases[0].amount = AmountSpec::free();
            one.feed.values = {j == 0 ? .9999 : .0001, 0};
            auto oc = compile_problem(m, one);
            auto part = solve_compiled(oc);
            er.success &= part.success;
            er.amounts.push_back(part.amounts.at(0));
            er.mole_fractions.insert(er.mole_fractions.end(), part.mole_fractions.begin(), part.mole_fractions.end());
            er.packing_fractions.push_back(part.packing_fractions.at(0));
            er.molar_densities.push_back(part.molar_densities.at(0));
            er.iterations += part.iterations;
            er.evaluations += part.evaluations;
            er.hessian_calls += part.hessian_calls;
        }
        CHECK(er.success);

        std::vector<double> point;
        for (size_t j = 0; j < 2; ++j) {
            for (size_t i = 0; i < 2; ++i) point.push_back(std::log(er.mole_fractions[j * 2 + i]));
            if (j == 0) point.push_back(er.amounts[j]);
            point.push_back(std::log(er.packing_fractions[j]));
        }
        point.push_back(pressure);
        er.coordinates = add_multipliers(sc, point);
        er.declaration = std::make_shared<const EquilibriumProblem>(sc.problem);
        er.model_identity = m.identity();
        er.temperature = r.temperature;
        er.pressure = pressure;
        er.residuals = sc.evaluate(er.coordinates).values;
        er.multipliers.assign(er.coordinates.begin() + sc.primal_size, er.coordinates.begin() + sc.primal_size + sc.rank);
        return er;
    };
    eq.pressure = FreeValue::variable(*r.pressure);
    eq.phases[1].amount = AmountSpec::pinned(.0001);
    const auto sc = compile_problem(m, eq);
    const auto er = assemble(sc, *r.pressure);
    auto d = conserved_split_difference(c, r, sc, er, 0, {});
    const HelmholtzModel foreign(p);
    const auto foreign_parent = compile_problem(foreign, q);
    CHECK(conserved_split_difference(foreign_parent, r, sc, er, 0, {}).cause
        == "stability test requires this model's accepted declared result");

    // At identical residual interactions, the pure-species Gibbs difference is the
    // mixing term plus the attained A chemical and pressure closure defects.
    std::array<double, 2> closure{};
    for (std::size_t i = 0; i < c.rows.size(); ++i) {
        const auto& row = c.rows[i];
        if (row.kind == RowKind::Chemical && row.index == 0) closure[row.phase] += r.residuals[i];
        if (row.kind == RowKind::Pressure) closure[row.phase] -= r.residuals[i];
    }
    const double target = .0001 * (-std::log1p(1e-8) + closure[1] - closure[0]);
    CHECK(d.status == GibbsDifferenceStatus::Decrease);
    const double value = d.quantities.at("gibbs_change_over_rt_mol"),
                 error = d.quantities.at("complete_error_over_rt_mol");
    CHECK(error < 1.41e-13);
    recording_support::compare("associating-isomer-gibbs", "Gibbs change over RT", "mol", value, target,
        recording_support::Rule::Absolute, error, 0, "identical residual interactions");
    CHECK(std::abs(value - target) <= error);
    CHECK(std::abs(d.quantities.at("endpoint_gibbs_change_over_rt_mol") - target) <= d.quantities.at("endpoint_error_over_rt_mol"));
    CHECK(d.quantities.at("reference_error_over_rt_mol") == 0.0);
    StabilityOptions no_trials;
    no_trials.trial_budget = 0;
    // The parent also retains a zero-pinned incipient phase.
    auto before = stability_test(c, r, no_trials);
    before.present_phases.resize(1);
    check_endpoint_energies(before, stability_test(sc, er, no_trials), 2, 2, d.quantities);

    // Slight compression from the bubble leaves two mechanical roots but a positive cost for the added vapor.
    const double pressure = *r.pressure * 1.001;
    auto fixed = q;
    fixed.pressure = FreeValue::fixed(pressure);
    fixed.phases = {l};
    const auto fc = compile_problem(m, fixed);
    const auto fr = solve_compiled(fc);
    CHECK(fr.has_state());
    auto supplied = eq;
    supplied.pressure = FreeValue::variable(pressure);
    const auto control = compile_problem(m, supplied);
    const auto control_result = assemble(control, pressure);
    const auto unchanged = conserved_split_difference(fc, fr, control, control_result, 0, {});
    CHECK(unchanged.status == GibbsDifferenceStatus::NoDecrease);
    CHECK(unchanged.quantities.at("gibbs_change_over_rt_mol") > 0.0);

    const auto original_standards = stability_test(fc, fr, no_trials).standard_over_rt;
    const double rt = GAS_CONSTANT_J_PER_MOL_K * fixed.temperature.value;
    for (double standard : original_standards) supplied.standard_gibbs_j_per_mol.push_back((standard - .01) * rt);
    const auto shifted = compile_problem(m, supplied);
    const auto shifted_result = assemble(shifted, pressure);
    const auto adjusted = conserved_split_difference(fc, fr, shifted, shifted_result, 0, {});
    const auto& terms = adjusted.quantities;
    CHECK(terms.at("integral_qualified") == 1.0);
    CHECK(adjusted.status == GibbsDifferenceStatus::Overlap);
    const double integral = terms.at("gibbs_change_over_rt_mol");
    const double error_with_reference = terms.at("complete_error_over_rt_mol");
    const double reference_error = terms.at("reference_error_over_rt_mol");
    CHECK(integral + error_with_reference - reference_error < 0.0);
    const auto shifted_report = stability_test(shifted, shifted_result, no_trials);
    const auto& phase = shifted_report.candidate_coordinates;
    double sum = 0.0;
    for (std::size_t i = 0; i < original_standards.size(); ++i)
        sum += std::exp(phase[phase.size() - 4 + i]) * std::abs(shifted_report.standard_over_rt[i] - original_standards[i]);
    const double expected = phase.end()[-2] * sum;
    CHECK(std::abs(reference_error - expected) <= 8 * std::numeric_limits<double>::epsilon() * expected);
}

// #21: published MEA record (density-independent permittivity), census states 19 and 18 at 313.15 K and loading 0.05.
void check_condensed_trial_recovery() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
#include "fixtures/mea-published-state-19.inc"
    auto l = liquid, v = vapor;
    l.name = "trial-L"; v.name = "trial-V";
    StabilityOptions options;
    options.trials = std::vector<PhaseSpec>{l, v};
    const auto slot = [](const StabilityReport& report, const std::string& seed) {
        return *std::find_if(report.trials.begin(), report.trials.end(), [&](const auto& t) {
            return t.phase.kind == PhaseKind::Liquid && t.seed == seed; });
    };
    const auto second_pass = [](const StabilityTrial& t) {
        return t.message.find("condensed domain") != std::string::npos && t.message.find("second pass") != std::string::npos;
    };
    {   // The refusal before optimization recovers from the parent-liquid restriction; the refused endpoint stays unresolved.
        const auto compiled = compile_problem(model, problem);
        const auto parent = solve_compiled(compiled);
        const auto plain = stability_test(compiled, parent, options);  // by default no second pass
        CHECK(!plain.work.count("recovery_density_credits"));
        for (const auto* seed : {"near-pure-0", "positive-neutral-base"})
            CHECK(slot(plain, seed).evidence == "unresolved" && !second_pass(slot(plain, seed)));
        auto with_errors = options;
        with_errors.plane_value_errors = true;
        const auto evaluated = stability_test(compiled, parent, with_errors);
        bool finite = false, refused = false;
        for (const auto& trial : evaluated.trials) {
            const auto& q = trial.quantities;
            const bool has_energy = q.count("tpd_over_rt") && std::isfinite(q.at("tpd_over_rt"));
            finite |= has_energy;
            refused |= !q.count("g_over_rt") && trial.evidence == "unresolved";
            CHECK(q.count("plane_value_error_estimate_over_rt") == has_energy);
            CHECK(q.count("numerical_plane_value_error_over_rt") == has_energy);
        }
        CHECK(finite && refused);
        for (const auto& trial : plain.trials) {
            CHECK(!trial.quantities.count("plane_value_error_estimate_over_rt"));
            CHECK(!trial.quantities.count("numerical_plane_value_error_over_rt"));
        }
        options.retry_condensed_refusals = true;
        const auto report = stability_test(compiled, parent, options);
        CHECK(report.completed && report.trials.size() == 10);
        const auto recovered = slot(report, "near-pure-0");
        const auto& q = recovered.quantities;
        CHECK(recovered.optimizer.success && recovered.evidence == "no_resolved_descent" && second_pass(recovered));
        CHECK(recovered.optimizer.convergence.residual <= 1e-10);
        CHECK(std::abs(q.at("normalization_residual")) <= 1e-10 && std::abs(q.at("charge_residual")) <= 1e-10);
        CHECK(q.at("condensed_root_log_displacement") <= policy::DENSITY_ANCHOR_LOG_WINDOW.value);
        CHECK(1.0 / q.at("volume_m3_per_mol") > q.at("negative_slope_density_mol_m3"));
        CHECK(recovered.message.find("returned a present phase") != std::string::npos);  // no independent coverage
        const auto endpoint = slot(report, "positive-neutral-base");
        CHECK(endpoint.evidence == "unresolved" && second_pass(endpoint));
        CHECK(report.work.at("recovery_guard_refusals") > 0 && report.work.at("recovery_density_credits") > 0);
    }
    // A second pass with no work, one exhausted during its optimizer, and the full allowance keep the original witnesses.
    problem.pressure = FreeValue::fixed(3210.7051705127587);
    const auto compiled = compile_problem(model, problem);
    const auto parent = solve_compiled(compiled);
    const auto forever = std::chrono::steady_clock::time_point::max();
    const auto none = recovered_stability_test(compiled, parent, options, DriverLimits::recovery_allowance(forever, 0));
    const auto spent = recovered_stability_test(compiled, parent, options, DriverLimits::recovery_allowance(forever, 2));
    const auto full = stability_test(compiled, parent, options);
    CHECK(none.work.at("trial_driver_invocations") == 9 && spent.work.at("trial_driver_invocations") == 10);
    CHECK(spent.work.at("iterations") - none.work.at("iterations") == 2);
    auto capped_options = options;
    capped_options.trial_budget = static_cast<std::size_t>(none.work.at("trial_invocations"));
    const auto capped = stability_test(compiled, parent, capped_options);
    CHECK(!capped.completed && capped.message.find("trial budget exhausted") != std::string::npos);
    CHECK(!capped.work.count("recovery_density_credits"));
    CHECK(capped.work.at("trial_invocations") == *capped_options.trial_budget);
    CHECK(capped.trials.back().seed == "dominant-charge-pair-midpoint" && capped.trials.back().optimizer.evaluations > 0);
    for (const auto* report : {&none, &spent}) {
        const auto refused = slot(*report, "near-pure-0");
        CHECK(refused.evidence == "unresolved" && second_pass(refused) && refused.message.find("exhausted") != std::string::npos);
    }
    for (const auto* seed : {"positive-neutral-base", "near-pure-1", "near-pure-2"})
        for (const auto* report : {&spent, &full, &capped}) {
            const auto a = slot(none, seed), b = slot(*report, seed);
            CHECK(a.resolved_descent && b.resolved_descent && a.evidence == b.evidence);
            CHECK(a.quantities.at("tpd_over_rt") == b.quantities.at("tpd_over_rt"));
            CHECK(a.quantities.at("split_delta_g_over_rt") == b.quantities.at("split_delta_g_over_rt"));
        }
    const auto added = slot(full, "near-pure-0");
    CHECK(added.resolved_descent && second_pass(added));
    check_split_admission(model, compiled, problem, added);
    recording_support::observe("condensed-trial-recovery/state-18", "near-pure-0 TPD over RT", "1", added.quantities.at("tpd_over_rt"),
        std::nullopt, "second-pass witness", recording_support::fields({recording_support::field("split_delta_g_over_rt",
            added.quantities.at("split_delta_g_over_rt")), recording_support::field("split_error_estimate_over_rt",
            added.quantities.at("split_error_estimate_over_rt"))}));
}
}  // namespace equilibrium_checks
