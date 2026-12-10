#include "equilibrium_checks_shared.hpp"
#include "fixtures/mea-flash.hpp"
#include "properties_support.hpp"
#include "equilibrium_support.hpp"

#include <iostream>

namespace equilibrium_checks {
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
    CHECK(control.success && control.evaluations <= 11);  // Control budget: 7 Ipopt evaluations, 3 polish points, 1 complete endpoint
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
}

#include "equilibrium/phase_stability.cpp"

namespace {
using namespace epcsaft;
using namespace epcsaft::equilibrium;

void recovery_support() {
    const HelmholtzModel model(properties_support::neutral_binary());
    PhasePoint methane, ethane;
    methane.point = ethane.point = {0, 1, std::log(0.1)};
    methane.composition = {{1, 0}};
    ethane.composition = {{0, 1}};
    methane.volume = {model.packing_fraction_coefficient(240, methane.composition[0]) / 0.1};
    ethane.volume = {model.packing_fraction_coefficient(240, ethane.composition[0]) / 0.1};
    std::map<std::vector<double>, std::optional<std::string>, ReferenceTaylorKeyLess> decisions;
    decisions.try_emplace(recovery_point_key(methane), "methane branch refused");
    CHECK(decisions.try_emplace(recovery_point_key(ethane)).second);
    CHECK(!decisions.try_emplace(recovery_point_key(methane)).second);
}

void split_point() {
    StabilityTrial a;
    a.phase.support = {0, 1};
    a.donor = 0;
    a.composition = {0.5, 0.5};
    a.quantities["volume_m3_per_mol"] = 0.02;
    CHECK(same_split_trial(a, a));
    auto b = a;
    b.composition[0] = std::nextafter(b.composition[0], 1.0);
    b.composition[1] = std::nextafter(b.composition[1], 0.0);
    CHECK(!same_split_trial(a, b));
    b = a;
    auto& volume = b.quantities.at("volume_m3_per_mol");
    volume = std::nextafter(volume, 1.0);
    CHECK(!same_split_trial(a, b));
}

void check_pure_association_publication() {
    using namespace epcsaft; namespace eq = epcsaft::equilibrium;
    HelmholtzModel model(properties_support::ethane());
    eq::CompiledSystem compiled; compiled.model = &model; compiled.primal_size = 4; compiled.feed_total = 1;
    compiled.problem.phases = {equilibrium_support::phase("L", eq::PhaseKind::Liquid, eq::AmountSpec::pinned(1)),
        equilibrium_support::phase("V", eq::PhaseKind::Vapor, eq::AmountSpec::pinned(0))};
    for (auto& phase : compiled.problem.phases) phase.support = {0};
    compiled.shape = {{{0}, std::nullopt, 1}, {{2}, std::nullopt, 3}}; compiled.charge_row.resize(2);  // as compilation lays them out
    eq::PhasePoint prepared; prepared.temperature = 200; prepared.point = {0, std::log(0.2), 0, std::log(0.01)};
    core::Scope scope("pure_association_publication"); core::AssociationObservations observations;
    eq::EquilibriumResult candidate; // Manufactured refusal; no equilibrium prediction is requested.
    auto published = eq::publish_candidate(compiled, prepared, std::move(candidate), scope, nullptr);
    core::NumericalRank rank{"mass_action_site_fractions", 2, 1, 1e-14};
    core::ConditioningObservation warning; warning.cause = "association_pivot_refusal";
    warning.controls = {200, 1000, 1}; core::observe_conditioning(rank, warning, {1, 1});
    core::AssociationObservations::publish(rank); // Deterministic warning collected after the publication move.
    observations.merge(published.rank_records);
    CHECK(published.rank_records.size() == 1 && published.rank_records[0].first_conditioning_warning
        && published.rank_records[0].first_conditioning_warning->coordinates == std::vector<double>({1, 1})
        && published.rank_records[0].first_conditioning_warning->controls == warning.controls);
    std::cout << "manufactured pure publication: warning point=(1,1), controls=(200 K,1000 mol/m^3,1) retained after move\n";
}
}
int main(int argc, char** argv) {
    return recording_support::run(argc, argv, {
        {{"native.equilibrium.recovery-support", "recovery-support"}, recovery_support},
        {{"native.equilibrium.relaxed-split-point", "relaxed-split-point"}, split_point},
        {{"native.specification.pure-association-publication", "pure-association-publication"}, check_pure_association_publication},
        {{"native.equilibrium.candidate-publication", "candidate-publication", "Automatic_fast"}, equilibrium_checks::check_candidate_publication},
        {{"native.equilibrium.mea-below-bubble-hold", "mea-below-bubble-hold", "Automatic_fast"}, equilibrium_checks::check_mea_below_bubble_hold},
        {{"native.equilibrium.solve-error-curvature", "solve-error-curvature", "Automatic_fast"}, equilibrium_checks::check_solve_error_curvature},
    });
}
