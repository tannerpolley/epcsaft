#include "../../native/bindings/asl_adapter.cpp"
#include "equilibrium_support.hpp"

namespace {

std::string reactive_record(bool warm_start = false, std::optional<double> row_tolerance = {}, bool caloric = false) {
    // The same manufactured reactive LLE as e5-3, expressed in the ASL record's declared coordinates.
    const auto p = equilibrium_support::synthetic_reactive_ternary();
    epcsaft::ParameterDocument doc;
    doc.component_ids = {"A", "B", "C"};
    doc.base_choice = "pc-saft";
    doc.association_choice = "general-site";
    doc.electrolyte_choice = doc.permittivity_choice = "none";
    doc.site_component = p.site_component;
    doc.site_multiplicity = p.site_multiplicity;
    const auto entry = [&](const char* name, std::vector<std::size_t> indices, double value, const char* unit) {
        doc.entries.push_back({name, name, std::move(indices), value, unit});
    };
    for (std::size_t i = 0; i < 3; ++i) {
        entry("molar_mass", {i}, p.molar_mass_kg_per_mol[i], "kilogram / mole");
        entry("charge_number", {i}, 0.0, "elementary-charge");
        entry("segment_count", {i}, p.segment_count[i], "dimensionless");
        entry("sigma_constant", {i}, p.sigma_constant[i], "angstrom");
        entry("dispersion_energy_over_k", {i}, p.dispersion_energy_over_k[i], "kelvin");
        for (std::size_t j = i + 1; j < 3; ++j) entry("k_ij", {i, j}, p.k_ij[3 * i + j], "dimensionless");
    }
    entry("no_cross_association", {0, 1}, 0.0, "dimensionless");
    for (const std::size_t k : {0, 2}) {
        entry("association_energy_over_k", {k, k + 1}, p.association_energy_over_k[5 * k + 1], "kelvin");
        entry("association_volume", {k, k + 1}, p.association_volume[5 * k + 1], "dimensionless");
    }
    auto problem = equilibrium_support::synthetic_reactive_problem();
    problem.solver_options.values[epcsaft::policy::row] = row_tolerance;
    problem.topology_declared = true;
    for (auto& phase : problem.phases) {
        phase.support = {0, 1, 2};
        phase.support_declared = true;
    }
    if (caloric) {
        // K(Tr) = 1. For A+B=C on the density basis, delta(h) = -R(b+T), delta(cp) = -R.
        constexpr double b = 1500., tr = 298.15, R = epcsaft::GAS_CONSTANT_J_PER_MOL_K;
        problem.standard_gibbs_j_per_mol.clear();
        auto& reaction = problem.reactions.front();
        reaction.equilibrium_constant.reset();
        reaction.correlation = epcsaft::ReactionLogPolynomial{-b/tr, b, 0, 0, tr, 250, 350, eq::EOS_STANDARD_STATE_ID};
        const auto interval = [](double cp, double h, double entropy) {
            return epcsaft::IdealInterval{250, 350, true, true, {epcsaft::IdealPolynomial{{cp}, 298.15, h, entropy}, 1e5}};
        };
        epcsaft::ThermochemistryRecord records;
        records.standard_pressure = 1e5;
        records.component_intervals = {{interval(30, 1000, 40)}, {interval(40, 2000, 60)},
            {interval(70-R, 3000-R*(b+tr), 100-R*(1+b/tr+std::log(R*tr/1e5)))}};
        return eq::asl_record(doc, {{epcsaft::ParameterFamily::Kij, {1, 3}}}, records, problem, {},
            {{0, 0, 0.475}, {0.05, 0.475}, {{1, 0}, {0, 1}, {0, 0}}, 1, 0.1}, {});
    }
    return eq::asl_record(doc, {}, {}, problem, {}, {{0, 0, 0}, problem.feed.values, {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}},
                                                    1, 0.1, warm_start}, {});
}

struct Callback final {
    std::string record = reactive_record();
    std::array<double, 5> q{298.15, 1.0e5, 0.05, 0.475, 0.475};
    std::array<double, 5> gradient{};
    std::array<double, 15> hessian{};
    std::array<char, 5> fixed{0, 1, 0, 0, 0};  // live T: at fixed T and P the reactive LLE has no degree of freedom, so the feed Hessian is zero

    std::pair<double, std::string> call(int order, EquilibriumOrder registered, int row = 0, int kind = 0) {
        int map[]{0, 1, 2, 3, 4, -1, -2, -3};
        const char* ordinals[]{"0", "1", "2"};
        const char* strings[]{record.c_str(), ordinals[row / 3], ordinals[row % 3]};
        arglist args{};
        args.n = kind == 5 ? 7 : kind == 1 ? 6 : 8; args.nr = 5; args.at = map; args.ra = q.data(); args.sa = strings;
        args.dig = fixed.data();
        if (order >= 1) args.derivs = gradient.data();
        if (order >= 2) args.hes = hessian.data();
        const double result = equilibrium_observable(&args, kind, registered);
        return {result, args.Errmsg == nullptr ? "" : args.Errmsg};
    }

    double operator()(int order, int row = 0) {
        const auto [result, error] = call(order, EquilibriumOrder::Exact, row);
        CHECK(error.empty() && std::isfinite(result));
        return result;
    }
};

std::size_t spans(const epcsaft::core::Capture& trace, std::string_view name) {
    return std::count_if(trace.trace().spans.begin(), trace.trace().spans.end(), [&](const auto& span) { return span.name == name; });
}

void check_interleaved_cache() {
    Callback callback;
    callback.q[2] += 0.001;
    const double value = callback(0);
    CHECK(callback(1) == value);
    CHECK(std::isfinite(callback.gradient[2]));
    const auto gradient = callback.gradient;
    CHECK(callback(2) == value);
    CHECK(callback.gradient == gradient);
    CHECK(std::isfinite(callback.hessian[5]));
    const auto hessian = callback.hessian;
    const auto nonzero = [](const auto& values) { return std::any_of(values.begin(), values.end(), [](double v) { return v != 0.0; }); };
    CHECK(nonzero(gradient) && nonzero(hessian));
    const double initial_feed = callback.q[2];
    for (int i = 1; i <= 4; ++i) {
        callback.q[2] = initial_feed + 0.001 * i;
        callback(0);
    }
    callback.q[2] = initial_feed;
    callback.gradient.fill(0.0);  // the hit must rewrite every live derivative
    callback.hessian.fill(0.0);
    epcsaft::core::Capture trace(true);
    CHECK(callback(2) == value);
    CHECK(callback.gradient == gradient);
    CHECK(callback.hessian == hessian);
    CHECK(spans(trace, "solve_equilibrium") == 0);
    CHECK(spans(trace, "solved_state_actions") == 0);
}

void check_warm_start() {
    Callback cold, warm{reactive_record(true)};
    cold.q[2] += 0.006;
    warm.q = cold.q;
    warm(0);
    cold(0);
    cold.q[2] += 0.001;
    warm.q = cold.q;

    std::array<double, 6> cold_amounts{}, warm_amounts{};
    {
        epcsaft::core::Capture trace(true);
        cold(1);
        for (int i = 0; i < 6; ++i) cold_amounts[i] = cold(0, i);
        CHECK(spans(trace, "solve_equilibrium") == 1);
        CHECK(spans(trace, "equilibrium_warm_attempt") == 0);
    }
    {
        epcsaft::core::Capture trace(true);
        warm(1);
        for (int i = 0; i < 6; ++i) warm_amounts[i] = warm(0, i);
        CHECK(spans(trace, "solve_equilibrium") == 1);
        CHECK(spans(trace, "equilibrium_warm_attempt") == 1);
    }
    const auto scale = *std::max_element(cold_amounts.begin(), cold_amounts.end());
    for (std::size_t i = 0; i < cold_amounts.size(); ++i) {
        const bool agrees = std::abs(warm_amounts[i] - cold_amounts[i]) <= 1e-10 * scale;
        recording_support::compare_custom("reactive-lle/warm/" + std::to_string(i), "phase_component_amount", "mol",
            warm_amounts[i], cold_amounts[i], "1e-10 of cold amount scale", agrees, "reactive-liquid-liquid-equilibrium");
        CHECK(agrees);
    }
}

void check_cold_fallback() {
    const auto cold = prepare_equilibrium(reactive_record().c_str(), "phase_component_amount");
    const auto warm = prepare_equilibrium(reactive_record(true).c_str(), "phase_component_amount");
    std::vector<double> q{298.15, 1e5, 0.053, 0.475, 0.475};
    auto& seed = select_state(*warm, q, "phase_component_amount").central;
    CHECK(seed.optimizer_state);
    auto one_liquid = warm->anchor;
    one_liquid.phases.resize(1);
    const auto incompatible = eq::solve_equilibrium(*warm->model, one_liquid);
    CHECK(incompatible.optimizer_state);
    seed.optimizer_state = incompatible.optimizer_state;  // Force refusal by the native optimizer layout check.
    q[2] += 0.001;
    const auto& reference = select_state(*cold, q, "phase_component_amount").central;
    epcsaft::core::Capture trace(true);
    const auto& result = select_state(*warm, q, "phase_component_amount").central;
    CHECK(std::any_of(trace.trace().events.begin(), trace.trace().events.end(), [](const auto& event) {
        return std::string_view(event.name) == "warm_ineligible" && event.reason == "layout changed";
    }));
    CHECK(spans(trace, "solve_equilibrium") == 2);
    CHECK(result.attempt == eq::Attempt::Cold);
    CHECK(bitwise_equal(result.amounts, reference.amounts));
    CHECK(bitwise_equal(result.mole_fractions, reference.mole_fractions));
}

void check_refused_action_seed() {
    Callback warm{reactive_record(true)};
    warm.q[0] += 1.0;  // Different T isolates this sequence from other traces at the same record.
    warm.q[2] += 0.001;
    const auto [enthalpy, error] = warm.call(1, EquilibriumOrder::Exact, 0, true);
    CHECK(std::isnan(enthalpy) && error.find("missing_thermochemistry:system.enthalpy") != std::string::npos);
    {
        epcsaft::core::Capture trace(true);
        warm(0);
        CHECK(spans(trace, "solve_equilibrium") == 0);
    }
    warm.q[2] += 0.001;
    {
        epcsaft::core::Capture trace(true);
        warm(0);
        CHECK(spans(trace, "solve_equilibrium") == 1);
        CHECK(spans(trace, "equilibrium_warm_attempt") == 0);
    }
    warm.q[2] += 0.001;
    epcsaft::core::Capture trace(true);
    warm(0);
    CHECK(spans(trace, "equilibrium_warm_attempt") == 1);
}

void check_outlet_enthalpies() {
    Callback cb{reactive_record(false, {}, true)};
    cb.q.back() = -0.045;
    cb.fixed.fill(0);
    const auto outlet = [&](int ph, EquilibriumOrder order) {
        const auto [value, error] = cb.call(2, order, 3 * ph, 5);
        if (!error.empty()) throw std::runtime_error(error);
        CHECK(std::isfinite(value));
        return value;
    };
    const auto close = [](double a, double b) {
        const auto scale = std::max(std::abs(a), std::abs(b));
        CHECK(std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= std::max(1e-12 * scale, 1e-10 * scale));
    };
    {
        epcsaft::core::Capture trace(true);
        cb(1);
        CHECK(spans(trace, "system_property") == 0 && spans(trace, "solved_state_observable_value") == 0);
        auto& state = equilibrium_contexts.contexts.at(cb.record)->states.front();
        for (int i = 1; i < 5; ++i)
            CHECK(state.rows[i].values.empty() && state.rows[i].gradients.empty() && state.rows[i].hessians.empty());
    }
    for (const double t : {298.15, 303.15}) {
        cb.q[0] = t;
        std::array<double, 2> values;
        {
            epcsaft::core::Capture trace(true);
            for (int ph : {0, 1}) {
                values[ph] = outlet(ph, EquilibriumOrder::Value);
                CHECK(values[ph] == outlet(ph, EquilibriumOrder::Value));
            }
            CHECK(spans(trace, "solved_state_observable_value") == 2 && spans(trace, "solved_state_actions") == 0);
        }
        {
            epcsaft::core::Capture trace(true);
            for (int ph : {0, 1}) {
                close(outlet(ph, EquilibriumOrder::First), values[ph]);
                CHECK(std::isnan(cb.hessian[0]));
            }
            CHECK(spans(trace, "solved_state_actions") == 5);
        }
        const auto q = cb.q;
        const auto& context = *equilibrium_contexts.contexts.at(cb.record);
        const auto& r = context.states.front().central;
        CHECK(r.amounts[0] > 0 && r.amounts[1] > 0 && r.mole_fractions[1] - r.mole_fractions[4] > 0.1);
        for (int i : {0, 1}) { // A+C and B+C conserved, regardless of extent.
            double sum = 0;
            for (int ph : {0, 1}) sum += r.amounts[ph] * (r.mole_fractions[3*ph+i] + r.mole_fractions[3*ph+2]);
            close(sum, q[2+i]+0.475);
        }
        close(values[0]+values[1], cb.call(0, EquilibriumOrder::Value, 0, 1).first);
        std::array<double, 5> gradients[2];
        std::array<double, 15> hessians[2];
        {
            epcsaft::core::Capture trace(true);
            for (int ph : {0, 1}) {
                const double exact = outlet(ph, EquilibriumOrder::Exact);
                close(exact, values[ph]);
                gradients[ph] = cb.gradient;
                hessians[ph] = cb.hessian;
                CHECK(outlet(ph, EquilibriumOrder::Exact) == exact);
            }
            CHECK(spans(trace, "solved_state_actions") == 15);
        }
        // Independently request both outlets from the native API, without ASL's
        // prepared center, mapping, packed columns or per-family caches.
        using Kind = eq::SolvedStateObservableKind;
        eq::SolvedStateActionRequest request;
        request.observables = {{Kind::PhaseEnthalpy, 0}, {Kind::PhaseEnthalpy, 1}, {Kind::SystemEnthalpy}};
        const auto direction = [](int i) {
            eq::SolvedStateActionDirection d;
            d.temperature_k = i == 0;
            d.pressure_pa = i == 1;
            d.feed_amounts_mol = {double(i == 2), double(i == 3), 0.};
            d.active_parameters = {double(i == 4)};
            return d;
        };
        for (int j = 0; j < 5; ++j) for (int i = -1; i <= j; ++i) {
            request.directions = {direction(j)};
            if (i >= 0) request.directions.insert(request.directions.begin(), direction(i));
            const auto rows = eq::solved_state_actions(*context.states.front().compiled, r, request).results;
            for (const auto& row : rows) CHECK(row.status == ActionStatus::Available && row.value && row.action);
            for (int ph : {0, 1}) {
                close(values[ph], *rows[ph].value);
                close(i < 0 ? gradients[ph][j] : hessians[ph][j*(j+1)/2+i], *rows[ph].action);
            }
            close(*rows[0].action + *rows[1].action, *rows[2].action);
        }
        // Compare changes in H and dH/dT on re-solved branches. Two centered
        // steps remove the leading O(h^2) truncation error in each slope.
        constexpr double steps[] = {0.01, 1000, 1e-5, 1e-5, 1e-5};
        for (int j = 0; j < 5; ++j) {
            double difference[2][2][2]{};
            for (int rung : {0, 1}) {
                for (int sign : {-1, 1}) {
                    cb.q = q;
                    cb.q[j] += sign * steps[j] / (rung + 1);
                    for (int ph : {0, 1}) {
                        difference[ph][0][rung] += sign * outlet(ph, EquilibriumOrder::First);
                        difference[ph][1][rung] += sign * cb.gradient[0];
                    }
                }
            }
            for (int ph : {0, 1}) {
                const auto change = [&](int k) {
                    const auto& d = difference[ph][k];
                    return (8*d[1] - d[0])/3;
                };
                close(values[ph] + change(0), values[ph] + 2*steps[j]*gradients[ph][j]);
                close(gradients[ph][0] + change(1), gradients[ph][0] + 2*steps[j]*hessians[ph][j*(j+1)/2]);
            }
        }
        cb.q = q;
    }
}

void check_value_order() {
    check_outlet_enthalpies();
    Callback callback;
    callback.q[2] += 0.0047;
    std::array<double, 6> values;
    {
        epcsaft::core::Capture trace(true);
        for (int row = 0; row < 6; ++row) {
            const auto result = callback.call(2, EquilibriumOrder::Value, row);  // conval supplies both buffers
            values[row] = result.first;
            CHECK(std::isfinite(values[row]) && result.second.empty());
            CHECK(callback.call(2, EquilibriumOrder::Value, row).first == values[row]);
        }
        CHECK(spans(trace, "solve_equilibrium") > 0);
        CHECK(spans(trace, "solved_state_actions") == 0);
    }
    {
        epcsaft::core::Capture trace(true);
        const auto [first, error] = callback.call(2, EquilibriumOrder::First);
        CHECK(values.front() == first && error.empty());
        CHECK(std::isfinite(callback.gradient[2]) && std::isnan(callback.hessian[5]));
        CHECK(spans(trace, "solve_equilibrium") == 0);
        CHECK(spans(trace, "solved_state_actions") == 4); // four live first directions
        for (int row = 0; row < 6; ++row) CHECK(callback(2, row) == values[row]);
        CHECK(std::isfinite(callback.hessian[5]));
        CHECK(spans(trace, "solve_equilibrium") == 0);
    }
}

void check_refused_value_seed() {
    const double limit = epcsaft::policy::EQUILIBRIUM_ROW_RESIDUAL.value;
    Callback warm{reactive_record(true, 4 * limit)};
    warm.q[2] += 0.001;
    constexpr auto row = "phase[0].amount[0]";
    auto& context = equilibrium_contexts.find(warm.record, "equilibrium", [&] { return prepare_equilibrium(warm.record.c_str(), row); });
    auto& central = select_state(context, {warm.q.begin(), warm.q.end()}, row).central;
    CHECK(central.requested_tolerance_met.value_or(false) && central.optimizer_state);
    auto& residuals = central.classified_residuals;
    CHECK(!residuals.empty() && eq::maximum_abs(residuals) <= limit);
    // Exercise the gap between the requested solve tolerance and the ASL value limit.
    const double retained = std::exchange(residuals.front(), 2 * limit);
    CHECK(eq::maximum_abs(residuals) < context.anchor.solver_options.value(epcsaft::policy::row));
    const auto [refused, error] = warm.call(0, EquilibriumOrder::Value);
    CHECK(std::isnan(refused) && error.find("defining_equations_not_satisfied") != std::string::npos);
    residuals.front() = retained;
    {
        epcsaft::core::Capture trace(true);
        const auto [value, hit_error] = warm.call(0, EquilibriumOrder::Value);
        CHECK(std::isfinite(value) && hit_error.empty());
        CHECK(spans(trace, "solve_equilibrium") == 0);
    }
    warm.q[2] += 0.001;
    epcsaft::core::Capture trace(true);
    const auto [value, miss_error] = warm.call(0, EquilibriumOrder::Value);
    CHECK(std::isfinite(value) && miss_error.empty());
    CHECK(spans(trace, "solve_equilibrium") == 1);
    CHECK(spans(trace, "equilibrium_warm_attempt") == 0);
}

void check_legacy_rank_refusal() {
    Callback callback;
    callback.q[2] += 0.0053;
    auto& prepared = equilibrium_contexts;
    constexpr auto row = "phase[0].amount[0]";
    auto& context = prepared.find(callback.record, "equilibrium", [&] { return prepare_equilibrium(callback.record.c_str(), row); });
    auto& state = select_state(context, {callback.q.begin(), callback.q.end()}, row);
    // Start from an admitted state and duplicate one defining row. Both rows
    // are satisfied at q, but the implicit Jacobian has lost a rank.
    auto& compiled = *state.compiled;
    compiled.rows[0] = compiled.rows[1];
    state.central.rows[0] = compiled.rows[0];
    callback.fixed.fill(1);
    const auto cold = callback.call(2, EquilibriumOrder::Exact);
    CHECK(std::isnan(cold.first) && cold.second.find("rank_deficient") != std::string::npos);
    const auto value = callback.call(2, EquilibriumOrder::Value);
    CHECK(std::isfinite(value.first) && value.second.empty());
    const auto after = callback.call(2, EquilibriumOrder::Exact);
    CHECK(std::isnan(after.first) && after.second == cold.second);
}

void check_asl_ideal_correlation_roundtrip_and_request_identity() {
    using namespace epcsaft;
    ParameterDocument doc;
    doc.component_ids = {"A"};
    doc.base_choice = "pc-saft";
    doc.association_choice = doc.electrolyte_choice = doc.permittivity_choice = "none";
    const auto add = [&](const char* name, double value, const char* unit) {
        doc.entries.push_back({name, name, {0}, value, unit});
    };
    add("molar_mass", 0.044097, "kilogram / mole");
    add("charge_number", 0.0, "elementary-charge");
    add("segment_count", 2.0020, "dimensionless");
    add("sigma_constant", 3.6184, "angstrom");
    add("dispersion_energy_over_k", 208.11, "kelvin");
    const auto params = build_parameters(doc);
    const auto eval_hs = [](const HelmholtzModel& model, double T, double rho) {
        const auto batch = model.density_actions(T, rho, {1.0}, {PropertyObservable::TotalEnthalpy, PropertyObservable::TotalEntropy}, {});
        CHECK(batch.results.size() == 2 && batch.results[0].status == PropertyActionStatus::Available
            && batch.results[1].status == PropertyActionStatus::Available
            && batch.results[0].value && batch.results[1].value);
        return std::pair{*batch.results[0].value, *batch.results[1].value};
    };
    const auto make_record = [](const decltype(IdealCorrelation::form)& form, double lower, double upper, bool inc_lo,
                                bool inc_hi, double p_source, double p_std) {
        ThermochemistryRecord thermo;
        thermo.standard_pressure = p_std;
        thermo.component_intervals = {{IdealInterval{lower, upper, inc_lo, inc_hi, IdealCorrelation{form, p_source}}}};
        return thermo;
    };

    const IdealOscillatorSum osc{{8.314462618, 4.0, 31.94, 800.0, 29.98, 2382.0}, 298.15, 1234.5, 270.1};
    const IdealScaledPolynomial wil{{4.0 * GAS_CONSTANT_J_PER_MOL_K, 21.5 * GAS_CONSTANT_J_PER_MOL_K, 1068.68,
                                     0.0977518, -16.3067, 26.2524, -12.6785}, 400.0, 2345.6, 161.2};

    // 1. ASL round-trip must preserve TotalEnthalpy, TotalEntropy, source-pressure shift and endpoint ownership.
    for (const auto& form : {decltype(IdealCorrelation::form){osc}, decltype(IdealCorrelation::form){wil}}) {
        const HelmholtzModel base(params, {}, make_record(form, 250.0, 600.0, true, true, 1.0e5, 1.0e5));
        const auto decoded = prepare_property(eq::asl_property_record(doc, base, false, {}, {}, {}));
        const auto [h0, s0] = eval_hs(base, 350.0, 100.0);
        const auto [hd, sd] = eval_hs(*decoded->model, 350.0, 100.0);
        CHECK(h0 == hd && s0 == sd);

        auto shifted_form = form;
        std::visit([](auto& c) {
            if constexpr (ideal_has_anchor<std::decay_t<decltype(c)>>) c.reference_entropy += 100.0;
        }, shifted_form);
        const HelmholtzModel shifted_s(params, {}, make_record(shifted_form, 250.0, 600.0, true, true, 1.0e5, 1.0e5));
        const auto decoded_s = prepare_property(eq::asl_property_record(doc, shifted_s, false, {}, {}, {}));
        const auto [hs, ss] = eval_hs(*decoded_s->model, 350.0, 100.0);
        CHECK(hs == h0 && std::abs((ss - s0) - 100.0) <= 1.0e-11);

        const HelmholtzModel doubled_p(params, {}, make_record(form, 250.0, 600.0, true, true, 2.0e5, 1.0e5));
        const auto decoded_p = prepare_property(eq::asl_property_record(doc, doubled_p, false, {}, {}, {}));
        const auto [hp, sp] = eval_hs(*decoded_p->model, 350.0, 100.0);
        CHECK(hp == h0 && std::abs((sp - s0) - GAS_CONSTANT_J_PER_MOL_K * std::log(2.0)) <= 1.0e-11);

        const HelmholtzModel open_lo(params, {}, make_record(form, 250.0, 600.0, false, true, 1.0e5, 1.0e5));
        const auto decoded_open = prepare_property(eq::asl_property_record(doc, open_lo, false, {}, {}, {}));
        CHECK(decoded->model->density_actions(250.0, 100.0, {1.0}, {PropertyObservable::TotalEntropy}, {})
                  .results[0].status == PropertyActionStatus::Available);
        CHECK(decoded_open->model->density_actions(250.0, 100.0, {1.0}, {PropertyObservable::TotalEntropy}, {})
                  .results[0].status == PropertyActionStatus::OutsideInterval);
    }

    // 2. Structured equilibrium request identity (same_declaration / refresh_problem) must detect every caloric change.
    const HelmholtzModel model(equilibrium_support::synthetic_reactive_ternary());
    const std::vector<std::string> species{"A", "B", "C"};
    auto make_problem = [&](const IdealInterval& interval) {
        eq::EquilibriumProblem p;
        p.temperature = eq::FreeValue::fixed(350.0);
        p.pressure = eq::FreeValue::fixed(1.0e5);
        p.feed.kind = eq::FeedKind::Amounts;
        p.feed.values = {0.8, 0.2, 0.0};
        eq::PhaseSpec liquid;
        liquid.name = "L";
        liquid.kind = eq::PhaseKind::Liquid;
        liquid.support = {0, 1};
        liquid.support_declared = true;
        p.phases = {liquid};
        p.topology_declared = true;
        p.source_reference = NeutralReferenceDeclaration{0, {0.0, 1.0, 1.0}, 1.0, {}};
        eq::SolidSpec solid;
        solid.name = "S";
        solid.stoichiometry = {0.0, 1.0, 0.0};
        solid.equilibrium_constant = 1.0;
        solid.reference = ReactionReference{1.0e5, {}};
        solid.molar_volume_m3_per_mol = 1.0e-5;
        solid.amount = eq::AmountSpec::pinned(0.0);
        solid.calorics = {interval};
        p.solids = {solid};
        return p;
    };

    auto check_caloric_identity = [&](const auto& base_form, const decltype(IdealCorrelation::form)& other_form) {
        const IdealInterval base_interval{250.0, 600.0, true, true, IdealCorrelation{base_form, 1.0e5}};
        const auto base_problem = make_problem(base_interval);
        const auto compiled = eq::compile_problem(model, base_problem, species);
        {
            epcsaft::core::Capture trace(true);
            const auto reused = eq::refresh_problem(model, base_problem, species, compiled);
            CHECK(spans(trace, "compile_problem") == 0);
            CHECK(reused.problem.solids.size() == 1);
        }
        auto coeff = base_form; coeff.coefficients.back() += 0.5;
        auto tr = base_form; tr.reference_temperature += 1.0;
        auto hr = base_form; hr.reference_enthalpy += 1.0;
        auto sr = base_form; sr.reference_entropy += 1.0;
        const std::vector<IdealInterval> mutations = {
            {250.0, 600.0, true, true, IdealCorrelation{coeff, 1.0e5}},
            {250.0, 600.0, true, true, IdealCorrelation{tr, 1.0e5}},
            {250.0, 600.0, true, true, IdealCorrelation{hr, 1.0e5}},
            {250.0, 600.0, true, true, IdealCorrelation{sr, 1.0e5}},
            {250.0, 600.0, true, true, IdealCorrelation{base_form, 2.0e5}},
            {251.0, 600.0, true, true, IdealCorrelation{base_form, 1.0e5}},
            {250.0, 601.0, true, true, IdealCorrelation{base_form, 1.0e5}},
            {250.0, 600.0, false, true, IdealCorrelation{base_form, 1.0e5}},
            {250.0, 600.0, true, false, IdealCorrelation{base_form, 1.0e5}},
            {250.0, 600.0, true, true, IdealCorrelation{other_form, 1.0e5}},
        };
        for (const auto& mutated : mutations) {
            epcsaft::core::Capture trace(true);
            const auto refreshed = eq::refresh_problem(model, make_problem(mutated), species, compiled);
            CHECK(spans(trace, "compile_problem") == 1);
            CHECK(refreshed.problem.solids[0].calorics[0].lower == mutated.lower);
        }
    };
    check_caloric_identity(osc, wil);
    check_caloric_identity(wil, osc);
}

}  // namespace

int main(int argc, char** argv) {
    return recording_support::run(argc, argv, {
        {{"native.regression.asl-reactive-lle-interleaved-cache", "ASLReactiveLLEInterleavedCache"}, check_interleaved_cache},
        {{"native.regression.asl-reactive-lle-warm-start", "ASLReactiveLLEWarmStart"}, check_warm_start},
        {{"native.regression.asl-reactive-lle-cold-fallback", "ASLReactiveLLEColdFallback"}, check_cold_fallback},
        {{"native.regression.asl-reactive-lle-refused-action-seed", "ASLReactiveLLERefusedActionSeed"}, check_refused_action_seed},
        {{"native.regression.asl-equilibrium-value-order", "ASLEquilibriumValueOrder"}, check_value_order},
        {{"native.regression.asl-reactive-lle-refused-value-seed", "ASLReactiveLLERefusedValueSeed"}, check_refused_value_seed},
        {{"native.regression.asl-equilibrium-legacy-rank-refusal", "ASLEquilibriumLegacyRankRefusal"}, check_legacy_rank_refusal},
        {{"native.regression.asl-ideal-correlation-roundtrip-and-identity", "ASLIdealCorrelationRoundtripAndIdentity"}, check_asl_ideal_correlation_roundtrip_and_request_identity},
    });
}
