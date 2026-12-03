// S1 and S2: synthetic flash, bubble and reference-reaction solves.
#include "reactive_caloric_shared.hpp"

namespace equilibrium_checks {

// #670: manufactured 2A=B trace inventory, isolated from caloric actions.
void check_trace_reaction_balance() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    auto parameters = properties_support::parameters(3);
    const auto ethane = properties_support::ethane();
    for (std::size_t i = 0; i < 3; ++i) {
        parameters.segment_count[i] = ethane.segment_count[0];
        parameters.sigma_constant[i] = ethane.sigma_constant[0];
        parameters.dispersion_energy_over_k[i] = ethane.dispersion_energy_over_k[0];
        parameters.molar_mass_kg_per_mol[i] = ethane.molar_mass_kg_per_mol[0];
    }
    parameters.dispersion_energy_over_k[2] = 150.0;
    const HelmholtzModel model(parameters);
    EquilibriumProblem problem;
    problem.temperature = FreeValue::fixed(250.0);
    problem.pressure = FreeValue::fixed(101325.0);
    problem.feed.kind = FeedKind::Amounts;
    problem.feed.values = {1.0, 1e-8, 0.0};
    PhaseSpec liquid;
    liquid.name = "L";
    liquid.kind = PhaseKind::Liquid;
    liquid.amount = AmountSpec::free();
    liquid.support = {0, 1, 2};
    liquid.support_declared = true;
    problem.phases = {liquid};
    problem.reactions = {{"2A=B", {0.0, -2.0, 1.0}, 0.01}};
    const auto result = solve_equilibrium(model, problem);
    const double residual = result.convergence.residual;
    const auto inputs = recording_support::fields({recording_support::field("T_K", 250.0),
        recording_support::field("P_Pa", 101325.0), recording_support::field("feed_mol", problem.feed.values),
        recording_support::field("iterations", result.iterations), recording_support::field("evaluations", result.evaluations)});
    recording_support::compare_custom("trace-reaction-balance/rows", "classified_residual", "1", residual, 0.0,
        "residual<=1e-10", residual <= 1e-10, "ALG-EQUILIBRIUM", inputs);
    CHECK(result.success);
    CHECK(compile_problem(model, problem).classified_residual_norm(result.coordinates) <= 1e-10);
    const double inventory = result.amounts[0] * (result.mole_fractions[1] + 2.0 * result.mole_fractions[2]);
    recording_support::compare_custom("trace-reaction-balance/inventory", "conserved_amount", "mol", inventory, 1e-8,
        "abs(inventory-1e-8)<=1e-18", std::abs(inventory - 1e-8) <= 1e-18, "reaction-equilibrium", inputs);
    for (const double x : result.mole_fractions) CHECK(std::isfinite(x) && x > 0.0);
}

void verify_s1(const epcsaft::HelmholtzModel& model,
               const epcsaft::equilibrium::EquilibriumProblem& problem,
               const epcsaft::equilibrium::EquilibriumResult& result,
               const char* case_id) {
    CHECK(result.success);
    const double limit = convergence_limit(result.convergence);
    CHECK(result.residuals.size() == result.rows.size());
    for (std::size_t row = 0; row < result.residuals.size(); ++row) {
        const auto inputs = recording_support::fields({
            recording_support::field("T", *result.temperature),
            recording_support::field("P", *result.pressure),
            recording_support::field("coordinates", result.coordinates),
            recording_support::field("row", row), recording_support::field("limit", limit),
        });
        recording_support::compare(std::string("residual/") + case_id + "/" + std::to_string(row),
            "equilibrium_residual", "1", result.residuals[row], 0.0, recording_support::Rule::ReferenceOrOne, limit,
            0.0, "equilibrium-residual", inputs);
    }
    const auto compiled = epcsaft::equilibrium::compile_problem(model, problem);
    CHECK(compiled.classified_residual_norm(result.coordinates) <= limit);
    const std::size_t components = model.parameters().component_count();
    const double rt = epcsaft::GAS_CONSTANT_J_PER_MOL_K * *result.temperature;
    const auto& charges = model.parameters().charge_number;
    for (std::size_t phase = 0; phase < result.phase_count; ++phase) {
        const auto first = result.mole_fractions.begin()
            + static_cast<std::ptrdiff_t>(phase * components);
        const std::vector<double> x(first, first + static_cast<std::ptrdiff_t>(components));
        const double volume = 1.0 / result.molar_densities[phase];
        const auto derivative = model.evaluate(
            *result.temperature, volume, x, epcsaft::DerivativeOrder::Gradient);
        double gibbs = derivative.value + *result.pressure * volume / rt;
        double lambda_Bx = 0.0;
        double charge = 0.0;
        std::vector<double> chemical(components);
        for (std::size_t species = 0; species < components; ++species) {
            chemical[species] = derivative.gradient[2 + species]
                + std::log(std::max(x[species] / volume,
                                    std::numeric_limits<double>::min()))
                + compiled.standard_gibbs[species] / rt;
            gibbs += x[species] * (
                std::log(std::max(x[species], std::numeric_limits<double>::min()))
                - std::log(volume) - 1.0 + compiled.standard_gibbs[species] / rt);
            charge += charges[species] * x[species];
            for (std::size_t row = 0; row < compiled.rank; ++row)
                lambda_Bx += result.multipliers[row] * compiled.B[row][species] * x[species];
        }
        const auto phase_inputs = recording_support::fields({
            recording_support::field("T", *result.temperature),
            recording_support::field("P", *result.pressure),
            recording_support::field("x", x), recording_support::field("phase", phase),
            recording_support::field("limit", limit),
        });
        recording_support::compare(std::string("gibbs-dual/") + case_id + "/" + std::to_string(phase),
            "gibbs_dual_residual", "1", gibbs, lambda_Bx, recording_support::Rule::ReferenceOrOne, limit, 0.0, "KKT",
            phase_inputs);
        bool ion_phase = false;
        for (const auto species : compiled.problem.phases[phase].support)
            ion_phase = ion_phase || charges[species] != 0;
        if (ion_phase) {
            recording_support::compare(std::string("charge/") + case_id + "/" + std::to_string(phase), "phase_charge",
                "1", charge, 0.0, recording_support::Rule::ReferenceOrOne, limit, 0.0, "charge-balance", phase_inputs);
        }
        for (const auto& reaction : compiled.problem.reactions) {
            double affinity = 0.0;
            for (std::size_t species = 0; species < components; ++species)
                affinity += reaction.stoichiometry[species] * chemical[species];
            recording_support::compare(std::string("affinity/") + case_id + "/" + std::to_string(phase)
                 + "/" + reaction.name,
                "reaction_affinity", "J/mol", affinity, 0.0, recording_support::Rule::ReferenceOrOne, limit, 0.0,
                "reaction-equilibrium", phase_inputs);
        }
    }
    double feed_dual = 0.0;
    for (std::size_t row = 0; row < compiled.rank; ++row)
        feed_dual += result.multipliers[row] * compiled.balance[row];
    recording_support::compare(std::string("feed-dual/") + case_id, "objective", "1", result.objective, feed_dual,
        recording_support::Rule::ReferenceOrOne, limit, 0.0, "KKT",
        recording_support::fields({recording_support::field("T", *result.temperature),
                                   recording_support::field("P", *result.pressure),
                                   recording_support::field("coordinates", result.coordinates),
                                   recording_support::field("limit", limit)}));
}

void check_s1() {
    epcsaft::HelmholtzModel binary_model(properties_support::neutral_binary());
    const auto liquid = equilibrium_support::flash(2);
    epcsaft::core::Capture capture;
    const auto liquid_result = epcsaft::equilibrium::solve_equilibrium(binary_model, liquid);
    verify_s1(binary_model, liquid, liquid_result, "liquid");
    const auto span = std::find_if(capture.trace().spans.begin(), capture.trace().spans.end(),
        [](const auto& item) { return std::string(item.name) == "solve_equilibrium"; });
    CHECK(span != capture.trace().spans.end() && span->convergence.has_value());
    if (span != capture.trace().spans.end() && span->convergence.has_value()) {
        const auto& record = *span->convergence;
        CHECK(record.residual == liquid_result.convergence.residual);
        CHECK(record.criterion == liquid_result.convergence.criterion);
        CHECK(record.floor == liquid_result.convergence.floor);
        CHECK(record.amplification == liquid_result.convergence.amplification);
        CHECK(record.contraction == liquid_result.convergence.contraction);
        CHECK(record.iterations == liquid_result.convergence.iterations);
        CHECK(record.evaluations == liquid_result.convergence.evaluations);
        CHECK(record.stop == liquid_result.convergence.stop);
    }
    auto vapor = equilibrium_support::flash(2);
    vapor.phases[0].kind = epcsaft::equilibrium::PhaseKind::Vapor;
    verify_s1(binary_model, vapor,
              epcsaft::equilibrium::solve_equilibrium(binary_model, vapor), "vapor");
    auto flash = equilibrium_support::flash(3);
    flash.phases = {equilibrium_support::phase("V", epcsaft::equilibrium::PhaseKind::Vapor),
                    equilibrium_support::phase("L", epcsaft::equilibrium::PhaseKind::Liquid)};
    flash.temperature.value = 180.0;
    epcsaft::HelmholtzModel ternary_model(properties_support::neutral_ternary());
    verify_s1(ternary_model, flash,
              epcsaft::equilibrium::solve_equilibrium(ternary_model, flash), "ternary");
    epcsaft::HelmholtzModel reactive_model(equilibrium_support::synthetic_reactive_ternary());
    const auto reactive = equilibrium_support::synthetic_reactive_problem();
    verify_s1(reactive_model, reactive,
              epcsaft::equilibrium::solve_equilibrium(reactive_model, reactive), "reactive");
    auto ethane = equilibrium_support::flash(1);
    ethane.phases = {equilibrium_support::phase("L", epcsaft::equilibrium::PhaseKind::Liquid),
                     equilibrium_support::phase("V", epcsaft::equilibrium::PhaseKind::Vapor,
                                                epcsaft::equilibrium::AmountSpec::pinned(0.0))};
    ethane.temperature.value = 250.0;
    ethane.pressure = epcsaft::equilibrium::FreeValue::variable(1.0e5);
    epcsaft::HelmholtzModel ethane_model(properties_support::ethane());
    verify_s1(ethane_model, ethane,
              epcsaft::equilibrium::solve_equilibrium(ethane_model, ethane), "ethane");
    auto salt = equilibrium_support::flash(3);
    salt.feed.values = {0.98, 0.01, 0.01};
    salt.temperature.value = 298.15;
    epcsaft::HelmholtzModel salt_model(properties_support::aqueous_electrolyte());
    verify_s1(salt_model, salt,
              epcsaft::equilibrium::solve_equilibrium(salt_model, salt), "salt");
}

void check_reaction_quotient_pressure() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    auto problem = equilibrium_support::flash(3);
    problem.source_reference = NeutralReferenceDeclaration{0, {0, 1, 1}, 1};
    problem.reactions = {{"A=2B", {-1, 2, 0}, 1.0, {}, {}, ReactionReference{}}};
    EquilibriumResult state;
    state.temperature = 300.0; state.pressure = 1e6; state.phase_count = 1;
    state.amounts = {1}; state.mole_fractions = {0.5, 0.25, 0.25};
    state.declaration = std::make_shared<const EquilibriumProblem>(problem);
    ThermochemistryRecord record;
    record.standard_pressure = 1e5;
    record.component_intervals.resize(3);
    for (bool declared : {true, false}) {
        const HelmholtzModel model(properties_support::neutral_ternary(), {},
            declared ? std::optional(record) : std::nullopt);
        state.model_identity = model.identity();
        const auto finite = model.state_at_pressure(*state.temperature, *state.pressure, state.mole_fractions, DensityBranch::Liquid);
        state.molar_densities = {finite.molar_density};
        const auto row = reaction_activities(model, state).front();
        CHECK(row.reference_pressure_pa == 1e6);
        if (declared) {
            const double expected = 2 * finite.log_fugacity_coefficient.value()[1].value() - finite.log_fugacity_coefficient.value()[0].value()
                + std::log(0.25 * 0.25 / 0.5 * 10);
            recording_support::compare("reaction-quotient/standard-pressure", "ln_Q_P", "1",
                row.log_pressure_quotient.value(), expected, recording_support::Rule::Absolute, 1e-12, 0.0, "pressure activity definition", "{}");
            CHECK(row.standard_pressure_pa == 1e5);
        } else CHECK(!row.log_pressure_quotient && !row.standard_pressure_pa && !row.pressure_cause.empty());
    }
}

void check_reaction_quotient_actions() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const HelmholtzModel model(properties_support::aqueous_electrolyte());
    auto problem = equilibrium_support::flash(3);
    problem.source_reference = NeutralReferenceDeclaration{0, {0, 1, 1}, 1};
    problem.reactions = {{"A=B+C", {-1, 1, 1}, 1.0, {}, {}, ReactionReference{1e5}}};
    EquilibriumResult state;
    state.temperature = 300.0; state.pressure = 1e6; state.phase_count = 1;
    state.amounts = {1}; state.mole_fractions = {0.98, 0.01, 0.01};
    state.declaration = std::make_shared<const EquilibriumProblem>(problem);
    state.model_identity = model.identity();
    state.molar_densities = {model.state_at_pressure(*state.temperature, *state.pressure,
        state.mole_fractions, DensityBranch::Liquid).molar_density};
    const auto row = reaction_activities(model, state).front();
    const auto& actions = row.log_pressure_quotient_actions;
    CHECK(row.log_pressure_quotient && actions.size() == 5);
    CHECK(std::isfinite(actions[0].value()) && std::isfinite(actions[1].value()) && std::isfinite(actions[2].value()));
    CHECK(!actions[3] && !actions[4] && !row.pressure_cause.empty());
}

void check_neutral_reference_permutations() {
    using namespace epcsaft;
    auto p = properties_support::parameters(5);
    p.segment_count = {1.2047, 1, 1, 1, 1};
    p.sigma_constant = {2.7927, 2.8, 3, 2.756, 3.1};
    p.dispersion_energy_over_k = {353.95, 230, 230, 170, 180};
    p.molar_mass_kg_per_mol = {0.01801528, 0.00694, 0.02299, 0.035453, 0.0799};
    p.charge_number = {0, 1, 1, -1, -1};
    p.packing_diameter_angstrom = p.debye_huckel_diameter_angstrom = {0, 3, 3, 3, 3};
    p.relative_permittivity = {78.09, 0, 0, 0, 0};
    p.electrolyte_form = ElectrolyteForm::DebyeHuckel;
    p.ionic_dispersion = IonicDispersion::ExcludeSameSign;
    p.permittivity_form = PermittivityForm::IonSuppression;
    const auto source = ReactionReference{};
    const std::vector<double> fractional{0, 1, 0.1, 1, 0.1}, integral{0, 1, 1, 1, 1};
    for (bool fractional_ratios : {true, false}) {
        const auto& ratios = fractional_ratios ? fractional : integral;
        auto nu = fractional_ratios ? integral : fractional;
        nu[0] = -1;
        // Cancellation is exact for this ordering even with sequential addition.
        std::vector<std::size_t> order{0, 1, 2, 3, 4};
        const std::vector<std::size_t> paired{0, 1, 3, 2, 4};
        const auto reference = reaction_reference(HelmholtzModel(equilibrium_support::permute_parameters(p, paired)),
            298.15, 1e5, {0, equilibrium_support::permute_vector(ratios, paired), 1},
            equilibrium_support::permute_vector(nu, paired), source);
        CHECK(reference.status == NeutralReferenceStatus::Available && reference.terminal_contraction);
        do {
            const auto solvent = std::find(order.begin(), order.end(), 0) - order.begin();
            const auto row = reaction_reference(HelmholtzModel(equilibrium_support::permute_parameters(p, order)),
                298.15, 1e5, {std::size_t(solvent), equilibrium_support::permute_vector(ratios, order), 1},
                equilibrium_support::permute_vector(nu, order), source);
            CHECK(row.status == reference.status && row.terminal_contraction);
            CHECK(std::abs(*row.terminal_contraction - *reference.terminal_contraction)
                <= 1e-12 * std::max(1.0, std::abs(*reference.terminal_contraction)));
        } while (std::next_permutation(order.begin(), order.end()));
    }
}

void check_mixed_reference_work() {
    using namespace epcsaft;
    const HelmholtzModel model(properties_support::identical_ethane_pair());
    const NeutralReferenceDeclaration declaration{0, {0, 1}, 1, {SpeciesReference::InfiniteDilution, SpeciesReference::PureLiquid}};
    const ReactionReference source{std::nullopt, ReferenceSourceBasis::RawMoleFractionInfiniteDilution};
    const auto read = [&](const std::vector<double>& nu) {
        const HelmholtzModel independent(model.parameters());
        return reaction_references(independent, 260, 5e6, declaration, {nu}, {source}, 1).front();
    };
    const auto mixed = read({-1, 1}), dilute = read({-1, 0});
    CHECK(mixed.status == NeutralReferenceStatus::Available && dilute.status == mixed.status);
    const auto pure = model.state_at_pressure(260, 5e6, {0, 1}, DensityBranch::Liquid);
    PressureActionDirection pressure;
    pressure.pressure = 5e6;
    const auto pure_action = model.reference_taylor(260, 1 / pure.molar_density, {0, 1}, {0, 1}, pressure, 1, false);
    CHECK(pure_action.status == PropertyActionStatus::Available && pure_action.diagnostics.pressure_solves > 0);
    recording_support::compare("mixed-reference/pressure-solves", "pressure_solves", "1",
        mixed.lower_derivatives.at(0).diagnostics.pressure_solves,
        dilute.lower_derivatives.at(0).diagnostics.pressure_solves + pure_action.diagnostics.pressure_solves,
        recording_support::Rule::Absolute, 0.0, 0.0, "sum of independent reference work");
}

// Nasrifar and Tafazzol (2010), Eqs. (1)-(6), (11), Table 1; Kamps (2001), Tables 2-3.
void check_ideal_mole_fraction() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    using recording_support::field;
    using recording_support::fields;
    const auto record = [](const std::string& name, double value, double reference, double tolerance,
                           const std::string& inputs, const char* unit = "1") {
        recording_support::compare(name, name.c_str(), unit, value, reference, recording_support::Rule::Absolute,
            tolerance, 0.0, "independent analytical identity", inputs);
    };
    const auto refused = [&](const auto& call, const char* cause) {
        const auto message = recording_support::refusal(call);
        record(std::string("refusal-") + cause, message.find(cause) != std::string::npos, 1.0, 0.0, field("cause", message));
    };
    const std::array<std::array<double, 6>, 6> coefficients = {{
        {132.899, -13445.9, -22.4773, 0, 273, 498}, {231.456, -12092.1, -36.7816, 0, 273, 498},
        {216.049, -12431.7, -35.4819, 0, 273, 498}, {214.582, -12995.4, -33.5471, 0, 273, 423},
        {-32, -3338, 0, 0, 287, 343}, {-9.4165, -4234.98, 0, 0, 298, 333}}};
    const auto reaction = [&](std::size_t r, std::vector<double> nu) {
        const auto& a = coefficients[r];
        ReactionSpec spec; spec.name = "R" + std::to_string(r + 1); spec.stoichiometry = std::move(nu);
        spec.correlation = ReactionLogPolynomial{a[0], a[1], a[2], a[3], 1.0, a[4], a[5], IDEAL_MOLE_FRACTION_STANDARD_STATE_ID};
        return spec;
    };
    const auto source_log_k = [&](std::size_t r, double T) {
        const auto& a = coefficients[r]; return a[0] + a[1] / T + a[2] * std::log(T) + a[3] * T;
    };
    IdealMoleFraction water({"water", "OH-", "H3O+"}, {0, -1, 1});
    auto p = equilibrium_support::flash(3); p.temperature.value = 298.15;
    p.feed.values = {1.0, 0.0, 0.0}; p.solver_options.values[policy::row] = 1e-10;
    p.reactions = {reaction(0, {-2, 1, 1})};
    const auto r1 = solve_equilibrium(water, p);
    CHECK(r1.success && r1.requested_tolerance_met.value_or(false));
    CHECK(r1.molar_densities.empty() && r1.packing_fractions.empty());
    const auto& x = r1.mole_fractions;
    const double q = std::exp(source_log_k(0, p.temperature.value) / 2.0), xw = 1.0 / (1.0 + 2.0 * q);
    const auto input = fields({field("T_K", p.temperature.value), field("P_Pa", p.pressure.value),
        field("model", IDEAL_MOLE_FRACTION_STANDARD_STATE_ID), field("species", "water,OH-,H3O+"),
        field("x", x), field("N_mol", r1.amounts[0]), field("lnK", source_log_k(0, p.temperature.value)),
        field("iterations", r1.iterations), field("evaluations", r1.evaluations), field("hessian_calls", r1.hessian_calls),
        field("rows", r1.residuals), field("rank", r1.jacobian_rank)});
    record("R1-log-mass-action", std::log(x[1]) + std::log(x[2]) - 2 * std::log(x[0]), source_log_k(0, p.temperature.value), 1e-10, input);
    record("R1-water", x[0], xw, 1e-10, input);
    for (int i : {1, 2}) record("R1-log-ion-" + std::to_string(i), std::log(x[i]), std::log(q * xw), 1e-10, input);
    record("R1-W", r1.amounts[0], 1.0, 1e-10, input, "mol");
    record("R1-normalization", std::accumulate(x.begin(), x.end(), 0.0), 1.0, 1e-10, input);
    record("R1-charge", x[2] - x[1], 0.0, 1e-10, input);
    const auto read = reaction_activities(water, r1)[0];
    CHECK(read.species.activities == std::vector<std::optional<double>>(x.begin(), x.end()));
    CHECK(read.log_quotient && std::abs(*read.log_quotient - source_log_k(0, p.temperature.value)) <= 1e-10);
    auto candidate = r1;
    candidate.mole_fractions = {x[0] - 2 * x[1], 2 * x[1], 2 * x[2]};
    const auto compiled_water = compile_problem(water, p);
    for (std::size_t i = 0; i < 3; ++i) candidate.coordinates[i] = std::log(candidate.mole_fractions[i]);
    check_activity_defect(water, compiled_water, candidate, source_log_k(0, p.temperature.value));
    std::printf("activity-ideal,lnQ=%.17g,lnK=%.17g,xw=%.17g,analytic=%.17g\n", *read.log_quotient, source_log_k(0, p.temperature.value), x[0], xw);
    candidate = r1; candidate.mole_fractions = {1,0,0};
    CHECK(reaction_activities(water, candidate)[0].log_quotient == -INFINITY);
    auto zero_problem = std::make_shared<EquilibriumProblem>(*candidate.declaration);
    zero_problem->reactions[0].stoichiometry = {0,-1,1}; candidate.declaration = zero_problem;
    const auto undefined = reaction_activities(water, candidate)[0];
    CHECK(!undefined.log_quotient && undefined.cause.find("conflicting infinite") != std::string::npos);
    candidate.mole_fractions.clear();
    refused([&] { reaction_activities(water, candidate); }, "physical state or declaration unavailable");
    auto rebased = *p.reactions[0].correlation;
    rebased.a += rebased.c * std::log(p.temperature.value); rebased.reference_temperature = p.temperature.value;
    record("log-reference-scale", evaluate_reaction_properties(rebased, p.temperature.value).ln_k,
        evaluate_reaction_properties(*p.reactions[0].correlation, p.temperature.value).ln_k, 1e-12, input);
    refused([&] { evaluate_reaction_properties(rebased, 250.0); }, "outside reaction correlation");
    auto invalid = p; invalid.reactions[0].correlation->standard_state_id = EOS_STANDARD_STATE_ID;
    refused([&] { compile_problem(water, invalid); }, "reference-basis-mismatch");
    core::Capture capture;
    refused([&] { solve_equilibrium(water, invalid, r1); }, "previous-result starts unsupported before calculation");
    record("start-refusal-native-spans", capture.trace().spans.size(), 0.0, 0.0, input);
    for (bool sulfide : {false, true}) {
        IdealMoleFraction model({"water", "MDEA", sulfide ? "H2S" : "CO2", "OH-", "H3O+",
            sulfide ? "HS-" : "HCO3-", sulfide ? "S--" : "CO3--", "MDEAH+"}, {0,0,0,-1,1,-1,-2,1});
        auto problem = equilibrium_support::flash(8); problem.temperature.value = 313.11;
        const double W = 1.0 / 0.01801528, M = sulfide ? 8.001 : 7.994, G = sulfide ? 6.254 : 6.363;
        problem.feed.values = {W,M,G,0,0,0,0,0}; problem.solver_options.values[policy::row] = 1e-10;
        problem.reactions = {reaction(0, {-2,0,0,1,1,0,0,0}),
            reaction(sulfide ? 3 : 1, {sulfide ? -1.0 : -2.0,0,-1,0,1,1,0,0}),
            reaction(sulfide ? 4 : 2, {-1,0,0,0,1,-1,1,0}), reaction(5, {-1,1,0,0,1,0,0,-1})};
        const auto compiled = compile_problem(model, problem);
        const auto result = solve_equilibrium(model, problem);
        CHECK(result.success && result.requested_tolerance_met.value_or(false));
        CHECK(result.jacobian_rank == 8);
        std::vector<double> n = result.mole_fractions;
        for (double& value : n) value *= result.amounts[0];
        const auto prefix = sulfide ? "H2S-" : "CO2-";
        const auto data = fields({field("T_K", problem.temperature.value), field("P_Pa", problem.pressure.value),
            field("model", IDEAL_MOLE_FRACTION_STANDARD_STATE_ID), field("species", sulfide ? "water,MDEA,H2S,OH-,H3O+,HS-,S--,MDEAH+" : "water,MDEA,CO2,OH-,H3O+,HCO3-,CO3--,MDEAH+"),
            field("feed_mol", problem.feed.values), field("n_mol", n), field("x", result.mole_fractions),
            field("rows", result.residuals), field("classified_rows", result.classified_residuals),
            field("rank", result.jacobian_rank), field("condition", inspect_sensitivity(compiled, result.coordinates, true).condition_estimate), field("iterations", result.iterations), field("evaluations", result.evaluations),
            field("hessian_calls", result.hessian_calls)});
        for (std::size_t r = 0; r < 4; ++r) {
            const auto& spec = problem.reactions[r]; double logQ = 0.0;
            for (std::size_t i = 0; i < 8; ++i) logQ += spec.stoichiometry[i] * std::log(result.mole_fractions[i]);
            const auto ri = static_cast<std::size_t>(std::stoi(spec.name.substr(1)) - 1);
            record(prefix + spec.name, logQ, source_log_k(ri, problem.temperature.value), 1e-10,
                data + ";" + field("lnK", source_log_k(ri, problem.temperature.value)));
        }
        record(std::string(prefix) + "W", n[0]+n[3]+n[4]+(sulfide ? 0.0 : n[5]+n[6]), W, 1e-10, data, "mol");
        record(std::string(prefix) + "M", n[1]+n[7], M, 1e-10, data, "mol");
        record(std::string(prefix) + "gas", n[2]+n[5]+n[6], G, 1e-10, data, "mol");
        record(std::string(prefix) + "charge", n[4]+n[7]-n[3]-n[5]-2*n[6], 0.0, 1e-10, data, "mol");
        record(std::string(prefix) + "normalization", std::accumulate(result.mole_fractions.begin(), result.mole_fractions.end(), 0.0), 1.0, 1e-10, data);
        record(std::string(prefix) + "changed-total", result.amounts[0], W+M+G-(sulfide ? 0.0 : n[5]+n[6]), 1e-10, data, "mol");
        for (double value : n) CHECK(std::isfinite(value) && value > 0.0);
        if (sulfide) continue;
        auto other_pressure = problem; other_pressure.pressure.value = 200000.0;
        const auto high = solve_equilibrium(model, other_pressure);
        CHECK(high.success);
        for (std::size_t i = 0; i < 8; ++i) {
            const auto pressure_data = data + ";" + fields({field("other_P_Pa", *high.pressure), field("other_x", high.mole_fractions), field("other_N_mol", high.amounts[0])});
            record("pressure-n-"+std::to_string(i), high.amounts[0]*high.mole_fractions[i], n[i], 1e-10*std::max(1.0,std::abs(n[i])), pressure_data, "mol");
            record("pressure-x-"+std::to_string(i), high.mole_fractions[i], result.mole_fractions[i], 1e-10, pressure_data);
        }
        std::vector<double> y(8, std::log(1.0/64)), weights(8,0.0), Jstar(64);
        std::size_t a = 0; while (compiled.B[a][0] == 0.0) ++a;
        weights[1] = 1.0; weights[4+a] = 1.0/compiled.B[a][0];
        for (std::size_t row = 0; row < 8; ++row) for (std::size_t j = 0; j < 8; ++j) {
            const auto& nu = problem.reactions[row < 4 ? row : 0].stoichiometry;
            Jstar[row*8+j] = row < 4 ? nu[j]-std::accumulate(nu.begin(),nu.end(),0.0)/8 : compiled.B[row-4][j]/64;
        }
        const auto J = compiled.jacobian(y), H = compiled.hessian(y,weights);
        std::vector<double> hstar(8,-1.0/64), action(8); hstar[0] = 1.0/8;
        for (std::size_t i=0;i<8;++i) action[i]=H[i*8];
        const auto error = [](const auto& actual,const auto& reference) {
            double e = 0.0;
            for (std::size_t i = 0; i < actual.size(); ++i) {
                const double difference = actual[i] - reference[i];
                if (!std::isfinite(actual[i]) || !std::isfinite(reference[i]) || !std::isfinite(difference))
                    throw std::runtime_error("nonfinite derivative comparison");
                e = std::max(e, std::abs(difference) / std::max(1.0, std::abs(reference[i])));
            }
            return e;
        };
        const auto derivative_data = data+";"+fields({field("y",y),field("direction","1,0,0,0,0,0,0,0"),field("B_row",compiled.B[a]),field("weights",weights),field("Jstar",Jstar),field("J_native",J),field("H_action",action),field("hstar",hstar)});
        record("Jacobian-analytical",error(J,Jstar),0.0,1e-8,derivative_data);
        record("Hessian-action-analytical",error(action,hstar),0.0,1e-7,derivative_data);
        for(double step:{1e-3,3e-4,1e-4}) {
            std::vector<double> Jfd(64),hfd(8),Jdiff(64),hdiff(8);
            const auto independent = [&](const auto& point,bool gradient) {
                std::vector<double> values(8,0.0), expy(8); double total=0;
                for(std::size_t j=0;j<8;++j) total+=expy[j]=std::exp(point[j]);
                if(gradient) for(std::size_t j=0;j<8;++j)
                    values[j]=problem.reactions[1].stoichiometry[j]+expy[j]/total+weights[4+a]*compiled.B[a][j]*expy[j];
                else for(std::size_t r=0;r<8;++r) {
                    values[r]= r<4 ? -source_log_k(r==3?5:r,313.11) : -compiled.balance[r-4]/compiled.feed_total;
                    for(std::size_t j=0;j<8;++j) values[r]+=r<4 ? problem.reactions[r].stoichiometry[j]*(point[j]-std::log(total)) : compiled.B[r-4][j]*expy[j];
                }
                return values;
            };
            for(std::size_t j=0;j<8;++j) {
                auto plus=y,minus=y;plus[j]+=step;minus[j]-=step;
                const auto rp=independent(plus,false),rm=independent(minus,false);
                for(std::size_t r=0;r<8;++r) Jfd[r*8+j]=(rp[r]-rm[r])/(2*step);
                if(j==0) {const auto gp=independent(plus,true),gm=independent(minus,true);for(std::size_t i=0;i<8;++i)hfd[i]=(gp[i]-gm[i])/(2*step);}
            }
            for(std::size_t i=0;i<64;++i)Jdiff[i]=J[i]-Jfd[i]+Jstar[i];
            for(std::size_t i=0;i<8;++i)hdiff[i]=action[i]-hfd[i]+hstar[i];
            const auto fd_data=derivative_data+";"+fields({field("step",step),field("J_fd",Jfd),field("H_action_fd",hfd),field("E_J_fd",error(Jfd,Jstar)),field("E_H_fd",error(hfd,hstar))});
            record("Jacobian-centered",error(Jdiff,Jstar),0.0, step==1e-4?1e-8:1.0,fd_data);
            record("Hessian-action-centered",error(hdiff,hstar),0.0,step==1e-4?1e-7:1.0,fd_data);
        }
    }
}

// IAPWS TGD9-18, Table 2, 25 C; ideal concentration standard and log-amount chain rule.
void check_ideal_molarity() {
    using namespace epcsaft;
    using namespace epcsaft::equilibrium;
    const auto compare = [](const char* name, double value, double reference, double tolerance) {
        recording_support::compare(name, name, "1", value, reference, recording_support::Rule::Absolute, tolerance,
            0.0, "analytical ideal concentration identity", "V_m3=0.001 or 0.002;c0_mol_per_m3=1000");
        std::printf("molarity,%s,%.17g,%.17g,%.17g\n", name, value, reference, value-reference);
    };
    const auto refused = [](const std::function<void()>& call, const char* cause) {
        CHECK(recording_support::refusal(call).find(cause) != std::string::npos);
    };
    auto p = equilibrium_support::flash(3); p.temperature.value = 298.15;
    p.feed.values = {55.5,0,0}; p.solver_options.values[policy::row] = 1e-12;
    const double K = std::pow(10.0,-13.995), root = std::sqrt(K);
    p.reactions = {{"water autoionization", {-1,1,1}, K}};
    IdealMoleFraction water({"water","H+","OH-"}, {0,1,-1}, {}, "molarity", 0.001, "water");
    const auto c = compile_problem(water,p);
    const std::vector<double> y = {-0.2,-3.1,-1.7};
    const auto J = c.jacobian(y);
    std::vector<double> w(c.rows.size(),0.0); w[0] = 1.7;
    const auto Hr = c.hessian(y,w);
    double ej=0,eh=0,ebj=0,ebh=0;
    for (std::size_t i=0;i<3;++i) {
        ej=std::max(ej,std::abs(J[i]-(i==0?0.0:1.0)));
        for (std::size_t j=0;j<3;++j) eh=std::max(eh,std::abs(Hr[i*3+j]));
    }
    w[0]=0;
    for (std::size_t k=0;k<c.rank;++k) w[1+k]=0.3+k;
    const auto Hb=c.hessian(y,w);
    for (std::size_t i=0;i<3;++i) {
        double diagonal=0;
        for (std::size_t k=0;k<c.rank;++k) {
            const double expected=c.B[k][i]*std::exp(y[i]);
            ebj=std::max(ebj,std::abs(J[(1+k)*3+i]-expected)/std::max(1.0,std::abs(expected)));
            diagonal+=w[1+k]*expected;
        }
        for (std::size_t j=0;j<3;++j) {
            const double expected=i==j?diagonal:0;
            ebh=std::max(ebh,std::abs(Hb[i*3+j]-expected)/std::max(1.0,std::abs(expected)));
        }
    }
    compare("reaction-J-error",ej,0,1e-12); compare("reaction-H-error",eh,0,1e-12);
    compare("balance-J-error",ebj,0,1e-12); compare("balance-H-error",ebh,0,1e-12);
    for (double V : {0.001,0.002}) {
        for (const std::string solvent : {"water","solvent"}) {
            IdealMoleFraction model({solvent,"H+","OH-"}, {0,1,-1}, {}, "molarity", V, solvent);
            const auto result=solve_equilibrium(model,p);
            CHECK(result.success);
            const auto activity=reaction_activities(model,result)[0];
            CHECK(activity.basis==IDEAL_MOLARITY_STANDARD_STATE_ID);
            compare("water-activity",*activity.species.activities[0],1,0);
            for (std::size_t i=1;i<3;++i) {
                compare("water-ion-concentration-relative",result.amounts[0]*result.mole_fractions[i]/(1000*V)/root,1,1e-8);
                compare("returned-activity",*activity.species.activities[i],result.amounts[0]*result.mole_fractions[i]/(1000*V),1e-12);
            }
            auto candidate=result;
            std::vector<double> amounts=result.mole_fractions;
            for (double& n:amounts) n*=result.amounts[0];
            const double extent=amounts[1]*0.05;
            amounts[0]-=extent; amounts[1]+=extent; amounts[2]+=extent;
            candidate.amounts[0]=std::accumulate(amounts.begin(),amounts.end(),0.0);
            for (std::size_t i=0;i<3;++i) candidate.mole_fractions[i]=amounts[i]/candidate.amounts[0];
            compare("snapshot-lnQ-change",*reaction_activities(model,candidate)[0].log_quotient-*activity.log_quotient,
                std::log1p(0.05)+std::log1p(extent/(result.amounts[0]*result.mole_fractions[2])),1e-10);
            candidate.mole_fractions={0,0.5,0.5};
            refused([&]{reaction_activities(model,candidate);},"unit-activity solvent absent from physical state");
        }
    }
    auto law=p;
    law.reactions[0].equilibrium_constant.reset();
    law.reactions[0].correlation=ReactionLogPolynomial{std::log(K),0,0,0,1,290,310,IDEAL_MOLARITY_STANDARD_STATE_ID};
    const auto scalar=solve_equilibrium(water,p), correlated=solve_equilibrium(water,law);
    for (std::size_t i=0;i<3;++i) compare("scalar-law-amount",scalar.amounts[0]*scalar.mole_fractions[i],
        correlated.amounts[0]*correlated.mole_fractions[i],1e-10);
    law.reactions[0].correlation->standard_state_id=IDEAL_MOLE_FRACTION_STANDARD_STATE_ID;
    refused([&]{compile_problem(water,law);},"reference-basis-mismatch");
    IdealMoleFraction fractions({"water","H+","OH-"}, {0,1,-1});
    law.reactions[0].correlation->standard_state_id=IDEAL_MOLARITY_STANDARD_STATE_ID;
    refused([&]{compile_problem(fractions,law);},"reference-basis-mismatch");
    for (auto V : {std::optional<double>{}, std::optional<double>{0}, std::optional<double>{-1},
                   std::optional<double>{INFINITY},std::optional<double>{NAN}})
        refused([&]{IdealMoleFraction m({"water","H+","OH-"},{0,1,-1},{},"molarity",V);},"molarity requires finite positive solution volume");
    for (const std::string solvent:{"unknown","H+"})
        refused([&]{IdealMoleFraction m({"water","H+","OH-"},{0,1,-1},{},"molarity",0.001,solvent);},"unit-activity solvent must be a known neutral species");
    refused([&]{IdealMoleFraction m({"water"},{0},{},"mole_fraction",0.001);},"mole-fraction basis refuses volume and unit-activity solvent");
    refused([&]{IdealMoleFraction m({"water"},{0},{},"mole_fraction",{},"water");},"mole-fraction basis refuses volume and unit-activity solvent");
    refused([&]{IdealMoleFraction m({"water"},{0},{},"unknown");},"unknown ideal activity basis");
    auto invalid=p; invalid.feed.kind=FeedKind::MoleFractions; invalid.feed.values={1,0,0};
    refused([&]{compile_problem(water,invalid);},"molarity feed requires absolute mol amounts");
    invalid=p; invalid.feed.values={0,1,1}; invalid.reactions.clear();
    refused([&]{compile_problem(water,invalid);},"unit-activity solvent absent from positive liquid support");
    IdealMoleFraction all({"water","H+","OH-"},{0,1,-1},{},"molarity",0.001);
    const auto ordinary=solve_equilibrium(all,p);
    CHECK(ordinary.success);
    const auto a=reaction_activities(all,ordinary)[0];
    compare("nonunit-solvent-mass-action",*a.log_quotient,std::log(K),1e-10);
}

}  // namespace equilibrium_checks
