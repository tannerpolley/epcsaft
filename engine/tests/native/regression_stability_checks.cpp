#include "regression_checks_shared.hpp"
#include "equilibrium/gibbs_minimizer_nlp.hpp"
#include "equilibrium/gibbs_minimizer.hpp"
#include "fixtures/mea-flash.hpp"
#include "water_isobutanol.hpp"

namespace regression_checks {
void check_held_species_observations() {
    auto [parameters, problem] = mea_flash_fixture::declaration(313.15, 3491.5333681323896, 0.4);
    const HelmholtzModel model(std::move(parameters));
    Observation mea;
    mea.kind = ObservationKind::PhaseMoleFraction;
    mea.problem = problem;
    mea.species = {1};
    auto water = mea;
    water.kind = ObservationKind::PartialPressure;
    water.species = {2};
    auto ratio = water;
    ratio.kind = ObservationKind::PhaseAmountRatio;
    ratio.denominator_species = {1};
    const auto held = predict(model, mea), available = predict(model, water);
    CHECK(held.status == ObservationStatus::HeldSpecies && !held.value && !held.residual);
    CHECK(available.status == ObservationStatus::Available && available.value && available.residual);
    std::printf("fit MEA=%s water_partial_pressure=%.17g Pa\n", held.message.c_str(), *available.value);
    FitRequest request;
    request.parameters = model.parameters();
    request.coordinates.coordinates = {{{{ParameterFamily::Kij, {2, 18}}}, -0.02424240226792941, .2, -1, 1}};
    request.observations = {ratio};
    FitResult failures;
    ObservationEvaluation evaluation;
    ObservationEvaluator evaluator(request, failures, {0});
    CHECK(!evaluator.evaluate(request.coordinates.start(request.parameters), true, evaluation));
    CHECK(evaluation.statuses[0] == ObservationStatus::HeldSpecies && !std::isfinite(evaluation.predictions[0]));
    std::printf("fit ratio=%s\n", failures.failures.back().message.c_str());
}

void check_equilibrium_optimizer_point() {
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(properties_support::identical_ethane_pair());
    auto problem = equilibrium_support::flash(2);
    problem.phases[0].kind = PhaseKind::Vapor;
    const auto compiled = compile_problem(model, problem);
    GibbsMinimizer nlp(compiled, compiled.generic_point());
    Ipopt::Index n, m, jac, hess;
    Ipopt::TNLP::IndexStyleEnum style;
    CHECK(nlp.get_nlp_info(n, m, jac, hess, style));
    auto point = compiled.generic_point();
    std::vector<double> rows(m);
    point.resize(static_cast<std::size_t>(n));
    point.front() = 0.0;
    CHECK(nlp.eval_g(n, point.data(), true, m, rows.data()));
    point.front() = -0.0;
    CHECK(nlp.eval_g(n, point.data(), true, m, rows.data()));
    CHECK(nlp.last_prepared() && std::signbit(nlp.last_prepared()->point.front()));
}

void check_equilibrium_refresh_model() {
    using namespace epcsaft::equilibrium;
    auto parameters = water_isobutanol();
    std::optional<HelmholtzModel> model(std::in_place, parameters);
    const auto* storage = &*model;
    auto problem = equilibrium_support::flash(2);
    problem.phases.resize(1);
    problem.feed.values = {.6, .4};
    const std::vector<std::string> species{"water", "isobutanol"};
    const auto old = compile_problem(*model, problem, species);
    policy::SolverOptions changed; changed.values[policy::row] = 2 * policy::EQUILIBRIUM_ROW_RESIDUAL.value;
    model.emplace(parameters, std::vector<ActiveParameter>{}, std::nullopt, changed);
    CHECK(&*model == storage);
    const auto refreshed = refresh_problem(*model, problem, species, old);
    const auto fresh = compile_problem(*model, problem);
    CHECK(!(old.problem.solver_options == fresh.problem.solver_options));
    CHECK(refreshed.problem.solver_options == fresh.problem.solver_options);
}

void check_supplied_trial_model() {
    using namespace epcsaft::equilibrium;
    auto parameters = water_isobutanol();
    std::optional<HelmholtzModel> model(std::in_place, parameters);
    const auto* storage = &*model;
    Observation row; row.kind = ObservationKind::Stability; row.scale = .1;
    auto& problem = row.problem;
    problem.temperature = FreeValue::fixed(293.15); problem.pressure = FreeValue::fixed(1e5);
    problem.feed.kind = FeedKind::Amounts; problem.feed.values = {.6, .4};
    PhaseSpec liquid; liquid.name = "L"; liquid.kind = PhaseKind::Liquid;
    liquid.support = {0, 1}; liquid.support_declared = true; liquid.composition_guess = {.6, .4};
    problem.phases = {liquid};
    liquid.packing_guess = .3;
    StabilityOptions options;
    options.prepared_trials = prepare_supplied_trials(*model, 293.15, {liquid});
    parameters.dispersion_energy_over_k[0] *= 1.02;
    model.emplace(parameters);
    CHECK(&*model == storage);
    const auto compiled = compile_problem(*model, problem);
    const auto solved = solve_compiled(compiled);
    CHECK(solved.success);
    CHECK(recording_support::refusal([&] { (void)stability_test(compiled, solved, options); }) == "prepared trials model mismatch");
}

void check_equilibrium_result_model() {
    using namespace epcsaft::equilibrium;
    const auto parameters = water_isobutanol();
    std::optional<HelmholtzModel> model(std::in_place, parameters);
    const auto* storage = &*model;
    const auto problem = equilibrium_support::flash(2);
    const auto solved = solve_equilibrium(*model, problem);
    CHECK(solved.has_state());
    model.emplace(parameters);
    CHECK(&*model == storage);
    CHECK(recording_support::refusal([&] { (void)equilibrium_numerical_estimates(*model, solved); })
        == "numerical estimate model/result mismatch");
}

void check_equilibrium_estimate_admission() {
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(water_isobutanol());
    const auto compiled = compile_problem(model, equilibrium_support::flash(2));
    auto solved = solve_compiled(compiled);
    CHECK(solved.has_state());
    auto estimate = equilibrium_numerical_estimates(compiled, solved);
    estimate.precision_bits = std::numeric_limits<double>::digits + 1;
    solved.numerical_estimates = estimate;
    solved.numerical_estimates->residuals.clear();
    const auto recomputed = equilibrium_numerical_estimates(compiled, solved);
    CHECK(recomputed.precision_bits == std::numeric_limits<double>::digits);
    CHECK(!recomputed.residuals.empty() && recomputed.residuals == compiled.evaluate(solved.coordinates).values);
    const auto replayed = equilibrium_numerical_estimates(compiled, solved, solved.prepared_endpoint.get(), false, false, {}, true);
    CHECK(replayed.precision_bits == std::numeric_limits<double>::digits);
    solved.success = false;
    const auto refused = equilibrium_numerical_estimates(compiled, solved);
    solved.numerical_estimates.reset();
    const auto fresh = equilibrium_numerical_estimates(compiled, solved);
    CHECK(fresh.cause == "original_state_unavailable" && refused.cause == fresh.cause);
}

void check_compiled_result_origin() {
    using namespace epcsaft::equilibrium;
    const HelmholtzModel first(water_isobutanol()), second(water_isobutanol());
    const auto problem = equilibrium_support::flash(2);
    const auto first_cell = compile_problem(first, problem), second_cell = compile_problem(second, problem);
    const auto solved = solve_compiled(first_cell);
    CHECK(solved.has_state());
    const auto request = SolvedStateActionRequest{{{SolvedStateObservableKind::PhaseMolarDensity}}, {{0, 0, {0.1, -0.1}, {}}}};
    CHECK(!recording_support::refusal([&] { (void)solved_state_actions(second_cell, solved, request); }).empty());
    auto wrong_kind = solved;
    wrong_kind.model_identity.reset();
    wrong_kind.ideal_identity = std::make_shared<const char>();
    CHECK(!recording_support::refusal([&] { (void)equilibrium_numerical_estimates(first_cell, wrong_kind); }).empty());
}

void check_stability_requirement() {
    using namespace epcsaft::equilibrium;
    HelmholtzModel model(water_isobutanol());
    Observation row; row.kind = ObservationKind::Stability; row.scale = .1;
    auto& p = row.problem;
    p.temperature = FreeValue::fixed(293.15); p.pressure = FreeValue::fixed(1e5);
    p.feed.kind = FeedKind::Amounts; p.feed.values = {.6, .4};
    p.solver_options.values[policy::row] = 1e-10;
    PhaseSpec liquid; liquid.name = "L"; liquid.kind = PhaseKind::Liquid;
    liquid.support = {0, 1}; liquid.support_declared = true; liquid.composition_guess = {.6, .4};
    p.phases = {liquid};
    auto initial = predict(model, row);
    CHECK(initial.stability && initial.stability->available);
    CHECK(*initial.stability->value < -*initial.stability->uncertainty);
    CHECK(!initial.stability->report.no_descent_in_trial_set);
    CHECK(initial.solved->residual_norm() <= 1e-10);
    {
        auto requested = row;
        requested.stability_options.plane_value_errors = true;
        const auto fitted = predict(model, requested);
        CHECK(fitted.stability && fitted.compiled && fitted.solved);
        const auto direct = stability_test(*fitted.compiled, *fitted.solved, requested.stability_options);
        CHECK(direct.trials.size() == fitted.stability->report.trials.size());
        for (std::size_t i = 0; i < direct.trials.size(); ++i) {
            const auto& t = direct.trials[i];
            const auto& fit = fitted.stability->report.trials[i];
            CHECK(t.phase.support == fit.phase.support && t.phase.kind == fit.phase.kind && t.seed == fit.seed);
            for (const auto* key : {"tpd_over_rt", "numerical_plane_value_error_over_rt", "plane_value_error_estimate_over_rt"})
                CHECK(core::bitwise_equal(t.quantities.at(key), fit.quantities.at(key)));
        }
        requested.stability_options.trial_budget = 1;
        const auto partial = stability_test(*fitted.compiled, *fitted.solved, requested.stability_options);
        CHECK(!partial.completed && partial.trials.size() == 1);
        const auto& q = partial.trials.front().quantities;
        CHECK(std::isfinite(q.at("tpd_over_rt")) && q.count("plane_value_error_estimate_over_rt")
            && q.count("numerical_plane_value_error_over_rt"));
    }
    {
        auto referenced = row;
        referenced.pressure_reference = row.problem;
        referenced.pressure_ratio = 2.0;
        const auto center = predict(model, referenced);
        CHECK(center.value && center.solved->pressure == 2e5);
        auto changed_ratio = referenced;
        changed_ratio.pressure_ratio = 3.0;
        const auto fresh = predict(model, changed_ratio);
        CHECK(fresh.value && fresh.value != center.value && fresh.solved->pressure == 3e5);

        auto wrong_reference = referenced;
        wrong_reference.pressure_reference->temperature.value += 1.0;
        auto density = row;
        density.kind = ObservationKind::PhaseDensity;
        for (const auto& mismatched : {changed_ratio, wrong_reference, density}) {
            auto projected = center;
            project_prediction(model, mismatched, projected);
            CHECK(projected.status == ObservationStatus::CentralSolveUnavailable && !projected.value);
            CHECK(differentiate(model, mismatched, center).status == ObservationStatus::ActionUnavailable);
        }
        auto projected = center;
        project_prediction(model, referenced, projected);
        CHECK(projected.value == center.value);
        density.problem.pressure.value = 2e5;
        project_prediction(model, density, projected);
        CHECK(projected.status == ObservationStatus::Available && projected.value == predict(model, density).value);
    }
    auto refused = initial;
    refused.solved->success = false;
    project_prediction(model, row, refused);
    CHECK(refused.status == ObservationStatus::CentralSolveUnavailable && !refused.value && !refused.stability);
    auto supplied = liquid;
    supplied.packing_guess = model.packing_fraction_coefficient(293.15, liquid.composition_guess) * initial.solved->molar_densities.at(0);
    const auto bank = prepare_supplied_trials(model, 293.15, {supplied});
    const auto both = predict_validated(model, row, bank);
    CHECK(both.stability && both.stability->raw_minimum == initial.stability->raw_minimum);
    CHECK(both.supplied_available && both.supplied_stability->trials.size() == 1);
    CHECK(both.supplied_stability->evidence_counts({3}).at("evaluated") == 3);
    CHECK(both.supplied_stability->completed && !both.supplied_stability->no_descent_in_trial_set);
    CHECK(both.supplied_stability->descent() == StabilityDescent::Undecided && both.supplied_stability->undecided().empty());
    StabilityOptions options; options.prepared_trials = bank;
    const auto separate = stability_test(*initial.compiled, *initial.solved, options);
    CHECK(both.supplied_stability->trials[0].quantities == separate.trials.at(0).quantities);
    {
        auto uncertain = row;
        uncertain.stability_options.standard_uncertainty_over_rt = {.001, .001};
        auto vapor = liquid; vapor.kind = PhaseKind::Vapor;
        options.prepared_trials = prepare_supplied_trials(model, 293.15, {liquid, vapor});
        options.standard_uncertainty_over_rt = uncertain.stability_options.standard_uncertainty_over_rt;
        const auto rooted = predict_validated(model, uncertain, options.prepared_trials);
        const auto independent = stability_test(*initial.compiled, *initial.solved, options);
        CHECK(rooted.supplied_available && rooted.supplied_stability->supplied_minima().size() == 2);
        for (std::size_t i = 0; i < 2; ++i) {
            const auto& q = rooted.supplied_stability->trials.at(i).quantities;
            CHECK(q == independent.trials.at(i).quantities && q.at("standard_error_estimate_over_rt") > .0019);
            CHECK(q.at("density_side") == static_cast<double>(i ? DensityBranch::Vapor : DensityBranch::Liquid));
            std::cout << std::setprecision(17) << "supplied root " << q.at("density_side") << " density mol/m3 "
                << q.at("molar_density_mol_m3") << " TPD/RT " << q.at("tpd_over_rt") << " standard error "
                << q.at("standard_error_estimate_over_rt") << " total error " << q.at("descent_error_estimate_over_rt") << '\n';
        }
        auto water = liquid; water.support = {0}; water.composition_guess = {1., 0.};
        auto alcohol = liquid; alcohol.support = {1}; alcohol.composition_guess = {0., 1.};
        auto pure = row; pure.problem.feed.values = {1., 0.}; pure.problem.phases = {water};
        const auto mixed = predict_validated(model, pure, prepare_supplied_trials(model, 293.15, {alcohol, water}));
        CHECK(!mixed.supplied_available && mixed.supplied_stability->completed);
        const auto& points = mixed.supplied_stability->trials;
        CHECK(points.size() == 2 && points[0].evidence == "not_applicable" && points[1].evidence == "evaluated");
        CHECK(mixed.supplied_stability->unresolved_reasons().at("stability support outside fed/reaction union") == 1);
        CHECK(points[1].quantities == predict_validated(model, pure, prepare_supplied_trials(model, 293.15, {water}))
            .supplied_stability->trials.at(0).quantities);
    }
    auto changed = initial;
    changed.stability = std::make_shared<StabilityMeasure>(*initial.stability);
    auto& changed_trial = changed.stability->report.trials.at(*changed.stability->minimizing_trial);
    changed_trial.quantities["density_side"] = static_cast<double>(DensityBranch::Vapor);
    const auto branch_event = stability_transition(0, {}, initial, {}, changed);
    CHECK(initial.stability->minimizing_trial == changed.stability->minimizing_trial);
    CHECK(branch_event.kind.find("minimizer") != std::string::npos);
    std::cout << "{\"case\":\"same-index-root-change\",\"event\":"
        << recording_support::json_string(branch_event.kind) << "}\n";
    auto capped = row; capped.stability_options.trial_budget = 0;
    const auto incomplete = predict_validated(model, capped, bank);
    CHECK(incomplete.supplied_available && incomplete.supplied_stability->trials[0].quantities == separate.trials[0].quantities);
    CHECK(incomplete.stability && !incomplete.stability->available && !incomplete.value);
    const HelmholtzModel active(model.parameters(), {{ParameterFamily::Kij, {1, 2}}});
    const auto active_center = predict(active, row);
    CHECK(differentiate(active, row, active_center).status == ObservationStatus::Available);
    CHECK(differentiate(active, capped, active_center).status == ObservationStatus::ActionUnavailable);
    auto tied = row; tied.problem.phases[0].composition_guess = {.999, .001};
    liquid.name = "L2"; liquid.composition_guess = {.3, .7}; tied.problem.phases.push_back(liquid);
    const auto tie = predict(active, tied);
    CHECK(tie.stability && tie.stability->available && !tie.stability->event.empty() && tie.value == 0.0);
    CHECK(tie.stability->report.no_descent_in_trial_set && tie.stability->minima.size() >= 2);
    CHECK(tie.stability->report.descent() == StabilityDescent::NoWitness);
    const auto tie_action = differentiate(active, tied, tie);
    CHECK(tie_action.status == ObservationStatus::Available && tie_action.value == std::vector{0.0}
        && tie_action.raw_minimum.empty());
    std::cout << std::setprecision(17) << "distinct tie " << *tie.stability->raw_minimum << ' '
        << *tie.stability->uncertainty << ' ' << tie.stability->minima.size() << '\n';
    {
        auto reference = row; reference.kind = ObservationKind::EquilibriumPressure;
        validate(reference, model);
        const auto pressure = predict(model, reference);
        CHECK(pressure.status == ObservationStatus::Available);
        ReferenceCache references;
        auto shared = tied; shared.pressure_reference = reference.problem;
        const auto primed = predict(model, shared, {}, {}, &references);
        CHECK(primed.pressure_reference && primed.pressure_reference->value == pressure.value);
        shared.phase = 1;
        CHECK(validate_declaration(shared, model));
        CHECK(recording_support::refusal([&] { validate(shared, model); }) == "observation phase index");
        CHECK(recording_support::refusal([&] { (void)predict(model, shared, {}, {}, &references, nullptr, nullptr, false,
            std::chrono::steady_clock::time_point::max(), {&shared}); }) == "observation phase index");
    }
    auto uncertain = row; uncertain.stability_options.standard_uncertainty_over_rt = {1., 1.};
    const auto transition = predict(model, uncertain, {}, {}, nullptr, &initial, &model, true);
    CHECK(transition.stability && transition.stability->report.no_descent_in_trial_set);
    const auto event = stability_transition(0, {}, initial, {}, transition);
    const auto action = differentiate(model, uncertain, transition);
    CHECK(event.kind.find("resolution") != std::string::npos);
    CHECK(action.status == ObservationStatus::Available);
    std::cout << "{\"case\":\"resolution-transition\",\"event\":" << recording_support::json_string(event.kind)
        << ",\"previous_classification\":" << recording_support::json_string(event.previous_classification)
        << ",\"classification\":" << recording_support::json_string(event.classification)
        << ",\"previous_tau\":" << *initial.stability->raw_minimum
        << ",\"tau\":" << *transition.stability->raw_minimum
        << ",\"previous_m\":" << *initial.stability->value
        << ",\"available\":" << (transition.stability->available ? "true" : "false")
        << ",\"action_status\":" << recording_support::json_string(observation_status_name(action.status)) << "}\n";

    // Symmetric demixing gives two distinct pure trial phases with equal descending TPDs.
    auto symmetric = properties_support::identical_ethane_pair();
    symmetric.k_ij[1] = symmetric.k_ij[2] = 0.6;
    const HelmholtzModel demixing(symmetric, {{ParameterFamily::DispersionEnergyOverK, {0}}});
    Observation mixed;
    mixed.kind = ObservationKind::Stability;
    mixed.problem.temperature = FreeValue::fixed(350.0);
    mixed.problem.pressure = FreeValue::fixed(5e7);
    mixed.problem.feed.values = {0.5, 0.5};
    mixed.problem.phases = {PhaseSpec{"L", PhaseKind::Liquid}};
    PhaseSpec a{"A", PhaseKind::Liquid}, b{"B", PhaseKind::Liquid};
    a.support = {0}; b.support = {1}; a.support_declared = b.support_declared = true;
    mixed.stability_options.trials = std::vector{a, b};
    const auto ambiguous = predict(demixing, mixed);
    CHECK(ambiguous.stability && !ambiguous.value && !ambiguous.stability->available
        && ambiguous.stability->report.descent() == StabilityDescent::ResolvedDescent);
    const auto& group = *ambiguous.stability;
    CHECK(group.minima.size() == 2 && group.cause == "distinct stationary minima have overlapping value intervals");
    const auto ambiguity = differentiate(demixing, mixed, ambiguous);
    CHECK(ambiguity.status != ObservationStatus::Available && ambiguity.value.empty());
    std::vector<double> gradients;
    for (const auto& support : {a, b}) {
        auto single = mixed;
        single.stability_options.trials = std::vector{support};
        const auto control = predict(demixing, single);
        CHECK(control.value && *control.value < 0.0 && control.stability->report.descent() == StabilityDescent::ResolvedDescent);
        CHECK(std::abs(*control.value - *group.raw_minimum) <= *group.uncertainty + *control.stability->uncertainty);
        const auto exact = differentiate(demixing, single, control);
        CHECK(exact.status == ObservationStatus::Available && exact.value.size() == 1);
        gradients.push_back(exact.value.front());
    }
    CHECK(std::abs(gradients[0] - gradients[1]) > FIRST_ORDER);
    std::cout << "mixed-support tie " << *group.raw_minimum << " +/- " << *group.uncertainty
        << " actions " << gradients[0] << ' ' << gradients[1] << " per K\n";
}

void check_mdea_stability_acceptance() {
    using namespace epcsaft::equilibrium;
#include "fixtures/mdea-endpoint-a-cap.inc"
#include "fixtures/mdea-endpoint-a-comparison.inc"
    Observation row;
    row.kind = ObservationKind::Stability;
    row.problem = cap;
    row.stability_options.plane_value_errors = true;
    const auto ranked = predict(model, row);
    CHECK(ranked.stability && ranked.stability->available && ranked.value == 0.0 && ranked.stability->raw_minimum);
    const auto& bank = ranked.stability->report;
    CHECK(bank.completed && bank.trials.size() == 14 && bank.undecided().empty());
    CHECK(bank.descent() == StabilityDescent::NoWitness);
    for (const auto& trial : bank.trials)
        if (trial.quantities.count("tpd_over_rt")) {
            CHECK(trial.quantities.count("plane_value_error_estimate_over_rt"));
            CHECK(trial.quantities.count("numerical_plane_value_error_over_rt"));
        }
    row.problem = comparison;
    const auto witnessed = predict(model, row);
    CHECK(witnessed.stability && !witnessed.stability->available
        && witnessed.stability->report.descent() == StabilityDescent::ResolvedDescent);
    row.stability_options.trial_budget = 0;
    const auto undecided = predict(model, row);
    CHECK(undecided.stability && !undecided.stability->available
        && undecided.stability->report.descent() == StabilityDescent::Undecided);
    for (bool reverse : {false, true}) {
        FitOutcome outcome;
        outcome.candidate = FitCandidate::Usable;
        outcome.acceptance = FitAcceptance::Pass;
        reduce_stability_acceptance(outcome, reverse ? undecided : witnessed);
        reduce_stability_acceptance(outcome, reverse ? witnessed : undecided);
        CHECK(outcome.acceptance == FitAcceptance::Fail && outcome.candidate == FitCandidate::Values);
    }

    row.stability_options.trial_budget.reset();
    row.stability_options.trials = std::vector<PhaseSpec>{vapor};
    row.scale = 2.0;
    const auto available = predict(model, row);
    CHECK(available.status == ObservationStatus::Available && available.value && *available.value < 0.0);
    FitRequest request;
    request.parameters = parameters;
    request.thermochemistry = thermal;
    request.observations = {row};
    request.weights = {1.0};
    FitResult failures;
    ObservationEvaluator objective(request, failures, {0});
    ObservationEvaluation evaluation;
    CHECK(objective.evaluate({}, false, evaluation));
    const double residual = *available.value / row.scale;
    const double expected = 0.5 * request.weights.front() * residual * residual;
    recording_support::compare("mdea-vapor-stability-cost", "Weighted squared residual over two", "1",
        evaluation.stability_cost, expected, recording_support::Rule::ReferenceScale,
        0.0, 4 * std::numeric_limits<double>::epsilon(), "Vapor {0, 1, 6}, unit weight, scale 2");
    CHECK(evaluation.cost == evaluation.stability_cost && evaluation.data_cost == 0.0);

    // MDEA Endpoint A, comparison:221:problem. Trace ions vanish within composition resolution.
    row.problem.temperature = FreeValue::fixed(313.15);
    row.problem.feed.values[0] = 1.041;
    row.scale = 1.0;
    row.stability_options.trials.reset();
    request.observations = {row};
    request.coordinates.coordinates = {
        {{{ParameterFamily::DispersionEnergyOverK, {7}}}, 243.52151216647658, 10.0, 50.0, 950.0, {}}
    };
    ObservationEvaluator sole_root(request, failures, {0});
    CHECK(sole_root.evaluate({0.0}, true, evaluation));
    const auto& measure = *evaluation.stability_predictions.front()->stability;
    CHECK(measure.coincident_supports && measure.report.descent() == StabilityDescent::ResolvedDescent);
    for (auto j : measure.minima) {
        const auto& trial = measure.report.trials[j];
        const auto root = solve_density(model, 313.15, 5e5, trial.composition, DensityBranch::Vapor, std::nullopt);
        CHECK(root.stable_root_count == 1 && !root.density_loop.negative_slope_density && root.pressure_density_derivative > 0.0);
    }
    CHECK(std::abs(*measure.value - (-0.4224570053173693)) <= *measure.uncertainty);
    CHECK(std::abs(evaluation.optimizer_gradient.front() - (-0.11273332916618692)) <= *measure.uncertainty);
}

void check_nested_support_tangent_plane_action() {
    using namespace epcsaft::equilibrium;
    FitRequest request;
    auto& p = request.parameters = properties_support::parameters(2);
    p.segment_count = {1.6069, 1.6069};
    p.sigma_constant = {3.5206, 3.5206};
    p.dispersion_energy_over_k = {191.42, 191.42};
    p.molar_mass_kg_per_mol = {.03007, .03007};
    request.coordinates.coordinates = {
        {{{ParameterFamily::DispersionEnergyOverK, {0}}, {ParameterFamily::DispersionEnergyOverK, {1}}}, 191.42, 1.0, 150.0, 250.0, {}}
    };
    Observation row;
    row.kind = ObservationKind::Stability;
    auto& problem = row.problem;
    problem.temperature = FreeValue::fixed(200.0);
    problem.pressure = FreeValue::fixed(2e5);
    problem.feed.values = {1.0, 0.0};
    problem.reactions = {{"A=B", {-1.0, 1.0}, 1e-15, {}, {}, {}}};
    problem.solver_options.values[policy::row] = 1e-10;
    PhaseSpec liquid;
    liquid.name = "L";
    liquid.support = {0, 1};
    liquid.support_declared = true;
    problem.phases = {liquid};
    auto vapor = liquid;
    vapor.name = "V";
    vapor.kind = PhaseKind::Vapor;
    auto restricted = vapor;
    restricted.support = {0};
    row.stability_options.trials = std::vector{vapor, restricted};
    request.observations = {row};
    HelmholtzModel model(p, request.coordinates.active_parameters());
    const auto trial_set = [&](const Observation& observation, const HelmholtzModel& eos, double step) {
        const auto prediction = predict(eos, observation);
        if (!prediction.value) std::cout << prediction.message << std::endl;
        CHECK(prediction.stability && prediction.stability->available && prediction.value);
        const auto& measure = *prediction.stability;
        for (auto index : measure.minima) {
            const auto& trial = measure.report.trials[index];
            const auto& q = trial.quantities;
            CHECK(trial.resolved_descent && q.at("split_delta_g_over_rt") + q.at("split_error_estimate_over_rt") < 0.0);
            CHECK(q.at("root_density_side") == static_cast<double>(DensityBranch::Vapor));
            CHECK(std::abs(q.at("normalization_residual")) <= policy::COMPOSITION_SUM_TOLERANCE.value);
            CHECK(trial.composition[1] <= policy::ADDITION_MATERIAL_BALANCE.value);
            CHECK(q.at("reconstructed_stationarity_residual") <= trial.optimizer.convergence.criterion->value);
            std::cout << std::setprecision(17) << "trial " << step << ' ' << index << ' ' << trial.phase.support.size()
                << ' ' << q.at("root_density_side") << ' ' << trial.resolved_descent << ' ' << q.at("tpd_over_rt")
                << ' ' << q.at("plane_value_error_estimate_over_rt") << ' ' << q.at("reconstructed_stationarity_residual")
                << ' ' << q.at("pressure_row") << ' ' << q.at("split_delta_g_over_rt") << ' '
                << q.at("split_error_estimate_over_rt") << ' ' << trial.composition[1] << '\n';
        }
        return prediction;
    };
    const auto center = trial_set(row, model, 0.0);
    const auto direct = [&](const Observation& observation, const Prediction& prediction, const CoordinateSet& coordinates) {
        return differentiate_group(model, {&observation}, prediction, coordinates).front();
    };
    const auto action = direct(row, center, request.coordinates);
    CHECK(action.status == ObservationStatus::Available);
    const double expected = std::accumulate(action.value.begin(), action.value.end(), 0.0);
    CHECK(std::abs(expected - 0.0396268846633831) <= FIRST_ORDER);
    for (const auto& support : {vapor, restricted}) {
        auto single = row;
        single.stability_options.trials = std::vector{support};
        const auto prediction = trial_set(single, model, 0.0);
        const double resolution = *center.stability->uncertainty + *prediction.stability->uncertainty;
        CHECK(std::abs(*center.value - *prediction.value) <= resolution);
        const auto gradient = direct(single, prediction, request.coordinates);
        CHECK(gradient.status == ObservationStatus::Available);
        const double exact = std::accumulate(gradient.value.begin(), gradient.value.end(), 0.0);
        CHECK(std::abs(exact - expected) <= resolution);
        std::cout << "action " << support.support.size() << ' ' << exact << ' ' << expected << ' ' << resolution << '\n';
    }
    double prior = expected;
    for (double h : {0.005, 0.0025, 0.00125}) {
        const auto endpoint = [&](double u) {
            HelmholtzModel shifted(request.coordinates.apply(p, {u}), request.coordinates.active_parameters());
            return trial_set(row, shifted, u);
        };
        const auto plus = endpoint(h), minus = endpoint(-h);
        const double centered = (*plus.value - *minus.value) / (2.0 * h);
        CHECK(std::abs(centered - expected) <= FIRST_ORDER);
        std::cout << "centered " << h << ' ' << centered << ' ' << centered - expected << ' ' << centered - prior
            << ' ' << (*plus.stability->uncertainty + *minus.stability->uncertainty) / (2.0 * h) << '\n';
        prior = centered;
    }
    std::reverse(row.stability_options.trials->begin(), row.stability_options.trials->end());
    const auto reversed = trial_set(row, model, 0.0);
    CHECK(std::abs(*reversed.value - *center.value) <= *reversed.stability->uncertainty + *center.stability->uncertainty);
    CHECK(direct(row, reversed, request.coordinates).status == ObservationStatus::Available);

    const auto same_point = [&](bool admitted) {
        FitResult failures(request);
        ObservationEvaluator evaluator(request, failures, {0});
        ObservationEvaluation value, jacobian;
        CHECK(evaluator.evaluate({0.0}, false, value));
        CHECK(evaluator.evaluate({0.0}, true, jacobian) == admitted);
        if (admitted) {
            CHECK(std::abs(jacobian.optimizer_gradient[0] - expected) <= *center.stability->uncertainty);
        } else {
            CHECK(failures.failures.back().status == ObservationStatus::ActionUnavailable);
            CHECK(failures.failures.back().message.find("reduced-value gap") != std::string::npos);
            std::cout << failures.failures.back().message << '\n';
        }
    };
    same_point(true);
    request.controls.maximum_iterations = 1;
    request.controls.maximum_elapsed_time_seconds = 15.0;
    {
        core::Capture trace(true);
        const auto complete = fit(request);
        if (!complete.initial_cost) std::cout << complete.message << std::endl;
        CHECK(complete.initial_cost && complete.jacobian_evaluations > 0);
        const auto& events = trace.trace().events;
        const auto reused = std::count_if(events.begin(), events.end(), [&](const auto& event) {
            return std::string_view(event.name) == "reuse" && event.values == std::vector{3.0}
                && std::string_view(trace.trace().spans[event.span].name) == "fit_evaluation";
        });
        std::cout << "fit same-point Jacobian requests " << reused << '\n';
    }
    request.coordinates.coordinates = {{{}, std::log(1e-15), 1000.0, -40.0, -30.0, ReactionCoordinate{"A=B"}}};
    same_point(false);
}
}  // namespace regression_checks
