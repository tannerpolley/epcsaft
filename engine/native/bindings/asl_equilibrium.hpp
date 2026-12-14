#pragma once

using ActionStatus = eq::SolvedStateActionStatus;

class EquilibriumFailure final : public std::runtime_error {
public:
    EquilibriumFailure(ActionStatus status, const std::string& observable, const std::string& detail = {})
        : std::runtime_error(std::string("epcsaft_equilibrium:")
              + eq::solved_state_status_name(status) + ":" + observable + (detail.empty() ? "" : ": " + detail)) {}
};

struct EquilibriumContext final {
    std::shared_ptr<const HelmholtzModel> model;
    eq::EquilibriumProblem anchor;
    eq::ContinuationOptions options;
    eq::AslFeedMap map;
    eq::EquilibriumResult anchor_result;
    struct State final {
        std::vector<double> q;
        std::shared_ptr<const HelmholtzModel> model;  // owns the model used by compiled and central
        std::optional<eq::CompiledSystem> compiled;
        eq::EquilibriumResult central;
        std::shared_ptr<eq::SolvedStateActionWorkspace> action_workspace;
        std::optional<double> enthalpy_value;
        bool action_refused = false;  // Disqualify the seed until eviction, even if another read succeeds.
        struct Rows final {
            std::vector<double> values;
            // Each column groups the actions for one direction or packed pair.
            std::vector<double> gradients, hessians;
            std::vector<double> value_only;
        } rows[5];  // amounts, system H, fluid H, solid H, solid SI. Allocate columns on demand.
    };
    std::list<State> states;
};

std::string conditioning_warnings(const std::vector<epcsaft::core::NumericalRank>& records) {
    std::ostringstream out; out.precision(17);
    for (const auto& record : records) if (record.first_conditioning_warning) {
        const auto& w = *record.first_conditioning_warning;
        out << "; conditioning warning: " << w.operation << "; basis " << w.basis << "; norm " << w.norm
            << "; method " << w.method << "; cause " << w.cause << "; rank " << w.rank << '/' << w.dimension
            << "; cutoff " << w.threshold << "; condition " << w.condition << "; error " << w.error
            << "; criterion " << w.criterion << ' ' << w.criterion_value << "; bits " << w.precision_bits
            << "; attempt/stage/iteration=" << epcsaft::core::optional_number(w.attempt) << '/' << epcsaft::core::optional_number(w.stage) << '/' << w.iteration << "; point " << w.point_kind;
        for (const auto& [name, values] : {std::pair{"coordinates", &w.coordinates}, {"controls", &w.controls},
            {"row_scale", &w.row_scale}, {"column_scale", &w.column_scale}}) {
            out << "; " << name << '='; for (double value : *values) out << value << ',';
        }
    }
    return out.str();
}

// The refusal of `result` as the context's central state, if any.
std::optional<EquilibriumFailure> central_failure(const EquilibriumContext& context, const eq::EquilibriumResult& result,
                                                 const std::string& observable) {
    const auto failure = [&](ActionStatus status) { return EquilibriumFailure(status, observable, result.message + conditioning_warnings(result.rank_records)
        + (result.first_numerical_failure ? "; first refusal: " + epcsaft::core::describe(*result.first_numerical_failure) : "")); };
    const auto count = context.map.offset.size(), identity = context.map.identity_component;
    if (result.topology_event == eq::TopologyEvent::PhasesCoalesced)
        return failure(ActionStatus::NonuniqueCoalescedPhases);
    if (result.topology_event == eq::TopologyEvent::PhaseDisappeared)
        return failure(ActionStatus::PhaseBoundaryNotDifferentiable);
    if (!result.has_state()) return failure(ActionStatus::CentralSolveUnavailable);
    if (result.topology_event != eq::TopologyEvent::None || result.phase_count != context.anchor.phases.size()
        || result.mole_fractions.size() != result.phase_count * count || result.amounts.size() != result.phase_count
        || result.solid_amounts.size() != context.anchor.solids.size()
        || (result.phase_count == 2 && !(result.mole_fractions[identity] - result.mole_fractions[count + identity] > context.map.minimum_gap)))
        return failure(ActionStatus::PhaseBoundaryNotDifferentiable);
    if (context.map.candidate_solids) return std::nullopt;  // classified by S6, including strict absence
    for (std::size_t s = 0; s < result.solid_amounts.size(); ++s)  // native classification sets an absent amount to 0
        if (!(result.solid_amounts[s] > 0.0))
            return EquilibriumFailure(ActionStatus::PhaseBoundaryNotDifferentiable, observable,
                                     "solid " + context.anchor.solids[s].name + " is absent at the solved state");
    return std::nullopt;
}

std::unique_ptr<EquilibriumContext> prepare_equilibrium(std::string_view record, const std::string& observable) {
    RecordReader reader(record);
    eq::AslModelRecord model;
    auto context = std::make_unique<EquilibriumContext>();
    auto& problem = context->anchor;
    eq::visit(reader, model, problem, context->options, context->map);
    reader.finish();
    context->model = model.make_model(problem.solver_options);
    context->map.validate(problem, context->model->parameters());
    context->anchor_result = eq::solve_equilibrium(*context->model, problem);
    if (auto failure = central_failure(*context, context->anchor_result, observable)) throw *failure;
    return context;
}

ActionStatus continuation_status(eq::ContinuationStop stop) {
    using Stop = eq::ContinuationStop;
    switch (stop) {
    case Stop::invalid_path: case Stop::infeasible: return ActionStatus::DefiningEquationsNotSatisfied;
    case Stop::singular_jacobian: return ActionStatus::RankDeficient;
    case Stop::branch_lost: case Stop::phase_disappeared: case Stop::turning_point: return ActionStatus::PhaseBoundaryNotDifferentiable;
    case Stop::phases_coalesced: return ActionStatus::NonuniqueCoalescedPhases;
    case Stop::left_domain: return ActionStatus::OutsideInterval;
    case Stop::nonfinite: return ActionStatus::Nonfinite;
    default: return ActionStatus::CentralSolveUnavailable;
    }
}

// One native continuation leg from the current central state to `to`; its stop is logged and named after the direct failure.
eq::EquilibriumResult continuation_leg(const EquilibriumContext& context, const HelmholtzModel& model, const eq::EquilibriumProblem& to,
    const eq::EquilibriumResult& from, const std::vector<double>& targets, const std::string& direct, const char* name, const std::string& observable) {
    const auto cause = direct + "; " + name + ": ";
    eq::ContinuationResult result;
    try { result = eq::continue_equilibrium(model, {context.anchor, to, from, context.options, targets}); }
    catch (const std::exception& later) { throw EquilibriumFailure(ActionStatus::CentralSolveUnavailable, observable, cause + later.what()); }
    if (!result.success || result.stop != eq::ContinuationStop::reached_target || result.states.empty()) {
        std::fprintf(stderr, "epcsaft_equilibrium diagnostic: %s stop=%s reached=%.17g message=%s\n", name,
                     eq::continuation_stop_name(result.stop), result.reached_path, result.message.c_str());
        if (result.cause_stop) std::fprintf(stderr, "cause_stop=%s\n", eq::continuation_stop_name(*result.cause_stop));
        if (result.cause_message) std::fprintf(stderr, "cause=%s\n", result.cause_message->c_str());
        if (result.event_phase) std::fprintf(stderr, "event_phase=%zu\n", *result.event_phase);
        if (result.event_pair) std::fprintf(stderr, "event_pair=%zu,%zu\n", result.event_pair->first, result.event_pair->second);
        if (result.last_result) std::fprintf(stderr, "solver=%s raw_residual=%.17g classified_residual=%.17g\n",
            result.last_result->solver_status.c_str(), result.last_result->residual_norm(), result.last_result->convergence.residual);
        throw EquilibriumFailure(continuation_status(result.stop), observable, cause + result.message);  // the message leads with its stop
    }
    return result.states.back();
}

bool solve_from_previous(const EquilibriumContext& context, EquilibriumContext::State& state,
                         const eq::EquilibriumProblem& target, const std::string& observable) {
    const eq::EquilibriumResult* seed = nullptr;
    double distance = std::numeric_limits<double>::infinity();
    for (const auto& previous : context.states) {
        const auto& result = previous.central;
        if (previous.action_refused || previous.model != state.model || !bitwise_equal(previous.q[0], state.q[0])
            || !bitwise_equal(previous.q[1], state.q[1]) || !result.requested_tolerance_met.value_or(false) || !result.optimizer_state)
            continue;
        const auto& feed = previous.compiled->n_feed;
        const double delta = std::inner_product(feed.begin(), feed.end(), target.feed.values.begin(), 0.0,
            std::plus<>(), [](double a, double b) { return std::abs(a - b); });
        if (delta < distance) {
            distance = delta;
            seed = &result;
        }
    }
    if (!seed) return false;
    try {
        auto warm = eq::solve_equilibrium_retaining_compiled(*state.model, target, state.compiled, *seed);
        if (warm.attempt == eq::Attempt::Warm && warm.requested_tolerance_met.value_or(false)
            && !central_failure(context, warm, observable)) {
            state.central = std::move(warm);
            return true;
        }
    } catch (const std::bad_alloc&) { throw; }
    catch (const std::exception&) { /* The declared cold solve owns the refusal. */ }
    state.compiled.reset();
    return false;
}

// q = (T, P, feed controls, theta). Keep each solved state with the model that owns its compiled system.
EquilibriumContext::State solve_state(EquilibriumContext& context, const std::vector<double>& q, const std::string& observable) {
    const auto controls = context.map.anchor.size();
    const std::vector<double> feed(q.begin() + 2, q.begin() + 2 + controls), theta(q.begin() + 2 + controls, q.end());
    EquilibriumContext::State state;
    state.q = q;
    if (bitwise_equal(theta, context.model->active_parameter_values())) state.model = context.model;
    else try {
        const auto same_parameters = std::find_if(context.states.begin(), context.states.end(), [&](const auto& previous) {
            return bitwise_equal(theta, previous.model->active_parameter_values());
        });
        if (same_parameters != context.states.end()) state.model = same_parameters->model;
        else state.model = model_at(*context.model, theta);
    } catch (const std::invalid_argument& error) { throw EquilibriumFailure(ActionStatus::OutsideInterval, observable, error.what()); }
    const auto& model = *state.model;
    auto target = context.anchor;
    target.temperature = eq::FreeValue::fixed(q[0]), target.pressure = eq::FreeValue::fixed(q[1]);
    target.feed.values = context.map.amounts(feed);
    for (const double amount : target.feed.values)
        if (!std::isfinite(amount) || amount < 0.0) throw EquilibriumFailure(ActionStatus::OutsideInterval, observable);
    const bool moved = !bitwise_equal(feed, context.map.anchor) || q[0] != context.anchor.temperature.value || q[1] != context.anchor.pressure.value;
    auto& central = state.central;
    auto& direct_compiled = state.compiled;
    const bool shifted = state.model != context.model;
    if (!moved && !shifted && !context.map.candidate_solids) central = context.anchor_result;
    else if (!context.map.warm_start || !solve_from_previous(context, state, target, observable)) {
        std::optional<EquilibriumFailure> refused;
        std::string direct;  // the direct solve's refusal; empty when it succeeds
        try {
            if (target.solids.empty()) central = eq::solve_equilibrium_retaining_compiled(model, target, direct_compiled);
            else central = eq::solve_equilibrium(model, target);
        }
        catch (const std::exception& error) { direct = error.what(); }
        if (direct.empty() && (refused = central_failure(context, central, observable))) direct = refused->what();
        if (!direct.empty()) {
            direct_compiled.reset();
            for (const auto& solid : context.anchor.solids)
                if (q[0] < solid.correlation->temperature_min || q[0] > solid.correlation->temperature_max)
                    throw EquilibriumFailure(ActionStatus::OutsideInterval, observable, "solid " + solid.name + ": " + direct);
            if (!context.anchor.solids.empty()) {
                if (refused) throw *refused;
                throw std::runtime_error(direct);
            }
            const auto leg = [&](const auto& path, const auto& to, const auto& targets, const char* name) {
                central = continuation_leg(context, path, to, central, targets, direct, name, observable);
            };
            central = context.anchor_result;
            if (shifted) leg(*context.model, context.anchor, theta, "parameter continuation");
            if (moved) leg(model, target, std::vector<double>{}, "continuation");
        }
    }
    if (auto failure = central_failure(context, central, observable)) throw *failure;
    if (!direct_compiled) direct_compiled.emplace(eq::compile_problem(model, target));
    return state;
}

EquilibriumContext::State& select_state(EquilibriumContext& context, const std::vector<double>& q, const std::string& observable) {
    auto& states = context.states;
    const auto found = std::find_if(states.begin(), states.end(), [&](const auto& state) { return bitwise_equal(state.q, q); });
    if (found != states.end()) states.splice(states.begin(), states, found);
    else remember_state(states, solve_state(context, q, observable), 8);  // four interleaved stages and their preceding inputs
    return states.front();
}

// One batch per coordinate and family. A refusal in one outlet does not disqualify its siblings.
void actions(const EquilibriumContext& context, EquilibriumContext::State& state, std::initializer_list<int> coordinates,
             std::size_t family, eq::SolvedStateObservableKind kind, std::size_t row, double* column = nullptr) try {
    using Kind = eq::SolvedStateObservableKind;
    eq::SolvedStateActionRequest request;
    if (family == 0) {
        for (std::size_t phase = 0; phase < context.anchor.phases.size(); ++phase)
            for (std::size_t component = 0; component < context.map.offset.size(); ++component)
                request.observables.push_back({Kind::PhaseComponentAmount, phase, component});
        for (std::size_t s = 0; s < context.anchor.solids.size(); ++s)
            request.observables.push_back({Kind::SolidAmount, s});
    } else if (family == 1) request.observables.push_back({Kind::SystemEnthalpy});
    else {
        const auto count = kind == Kind::PhaseEnthalpy ? context.anchor.phases.size() : context.anchor.solids.size();
        for (std::size_t i = 0; i < count; ++i) request.observables.push_back({kind, i});
    }
    const auto controls = context.map.anchor.size();
    for (const int coordinate : coordinates) {  // a q column (T, P, feed controls, theta); -1 is no direction
        std::vector<double> e(2 + controls + context.model->active_parameters().size(), 0.0);
        if (coordinate >= 0) e.at(coordinate) = 1.0;
        const auto theta = e.begin() + 2 + controls;
        eq::SolvedStateActionDirection direction;
        direction.temperature_k = e[0];
        direction.pressure_pa = e[1];
        direction.feed_amounts_mol = context.map.amounts({e.begin() + 2, theta}, true);
        direction.active_parameters.assign(theta, e.end());
        request.directions.push_back(std::move(direction));
    }
    auto batch = eq::solved_state_actions_prepared(*state.compiled, state.central, request, state.action_workspace);
    for (std::size_t i = 0; i < batch.results.size(); ++i) {
        auto& item = batch.results[i];
        auto status = item.status;
        if (status == ActionStatus::Available && (!item.value || !item.action
            || !std::isfinite(*item.value) || !std::isfinite(*item.action))) status = ActionStatus::Nonfinite;
        const bool floor_value = *coordinates.begin() == -1 && status == ActionStatus::DefiningEquationsNotSatisfied
            && !state.central.requested_tolerance_met.value_or(false) && item.value && std::isfinite(*item.value);
        if (status != ActionStatus::Available && !floor_value) {
            if (family >= 2 && i != row) {
                item.value.reset();
                continue;
            }
            const auto& d = batch.diagnostics;
            throw EquilibriumFailure(status, eq::solved_state_observable_id(item.observable), item.diagnostic_message.value_or("")
                + "; power-of-two column-then-row equilibrated defining Jacobian rank "
                + (d.rank ? std::to_string(*d.rank) : "absent") + "/" + std::to_string(d.state_dimension)
                + "; condition " + epcsaft::core::optional_number(d.condition_estimate)
                + "; backward error " + epcsaft::core::optional_number(d.maximum_linear_residual)
                + (item.property_diagnostics && item.property_diagnostics->first_numerical_failure
                    ? "; " + epcsaft::core::describe(*item.property_diagnostics->first_numerical_failure) : ""));
        }
    }
    auto& values = state.rows[family].values;
    if (values.empty()) values.resize(batch.results.size(), invalid_value);
    for (std::size_t i = 0; i < batch.results.size(); ++i) {
        const auto& item = batch.results[i];
        if (!item.value) continue;
        values[i] = *item.value;
        if (column) column[i] = *item.action;
    }
} catch (...) {
    if (context.map.warm_start) state.action_refused = true;
    throw;
}

// Kinds 3 and 4 are pressure callbacks. Only phase-component amounts take two selectors.
double equilibrium_value(arglist* arguments, int kind, EquilibriumOrder order, std::string& observable,
                         Prepared<EquilibriumContext>& prepared) {
    using Kind = eq::SolvedStateObservableKind;
    const int strings = kind == 0 ? 3 : kind == 1 ? 1 : 2;
    const int n = argument_count(arguments, strings, "equilibrium callback requires real q and the record");
    const auto p = kind != 1 ? selector(arguments, n + 1, kind == 0 ? 2 : 64) : 0, c = kind == 0 ? selector(arguments, n + 2, 64) : 0;
    const auto read = [&]() -> eq::SolvedStateObservable {
        switch (kind) {
        case 0: return {Kind::PhaseComponentAmount, p, c};
        case 1: return {Kind::SystemEnthalpy};
        case 2: return {Kind::SolidAmount, p};
        case 5: return {Kind::PhaseEnthalpy, p};
        case 6: return {Kind::SolidEnthalpy, p};
        case 7: return {Kind::SolidSaturationIndex, p};
        default: reject("invalid equilibrium callback kind");
        }
    }();
    observable = eq::solved_state_observable_id(read);
    const auto record = record_text(string_argument(arguments, n));
    auto& context = prepared.find(record, "equilibrium", [&] { return prepare_equilibrium(record, observable); });
    const auto controls = 2 + context.map.anchor.size();  // T, P and the feed controls
    const auto phases = context.anchor.phases.size(), count = context.map.offset.size();
    if (std::size_t(n) != controls + context.model->active_parameters().size() || c >= count
        || ((kind == 0 || kind == 5) && p >= phases)
        || ((kind == 2 || kind == 6 || kind == 7) && p >= context.anchor.solids.size()))
        reject("control/observable dimension mismatch");
    const std::vector<double> q(arguments->ra, arguments->ra + n);  // a parameter may be negative (k_ij)
    for (std::size_t i = 0; i < q.size(); ++i) {
        if (!std::isfinite(q[i])) throw EquilibriumFailure(ActionStatus::Nonfinite, observable);
        if (i < controls && (i < 2 ? q[i] <= 0.0 : q[i] < 0.0)) throw EquilibriumFailure(ActionStatus::OutsideInterval, observable);
    }
    auto& state = select_state(context, q, observable);
    if (context.map.candidate_solids && order != EquilibriumOrder::Value)
        for (std::size_t s = 0; s < state.central.solid_weak.size(); ++s)
            if (state.central.solid_weak[s])
                throw EquilibriumFailure(ActionStatus::PhaseBoundaryNotDifferentiable, observable,
                                         "weakly active solid " + context.anchor.solids[s].name);
    const std::size_t family = kind >= 5 ? kind - 3 : kind == 1;
    auto& rows = state.rows[family];
    const auto row = kind == 2 ? phases * count + p : kind == 0 ? p * count + c : p;
    const auto width = family == 0 ? phases * count + context.anchor.solids.size() :
        family == 1 ? 1 : family == 2 ? phases : context.anchor.solids.size();
    const auto qualified = [&] { return !rows.values.empty() && std::isfinite(rows.values[row]); };
    if (order == EquilibriumOrder::Value) {
        if (qualified()) return rows.values[row];
        const auto& central = state.central;
        if (central.requested_tolerance_met.value_or(false)
            && eq::maximum_abs(central.classified_residuals) > epcsaft::policy::EQUILIBRIUM_ROW_RESIDUAL.value) {
            if (context.map.warm_start) state.action_refused = true;
            throw EquilibriumFailure(ActionStatus::DefiningEquationsNotSatisfied, observable);
        }
        if (kind == 0) {
            // Match the action's composition normalization before multiplying by the phase amount.
            const auto& x = central.prepared_endpoint->composition[p];
            return central.amounts[p] * (x[c] * (1.0 / std::accumulate(x.begin(), x.end(), 0.0)));
        }
        if (kind == 2) return central.solid_amounts[p];
        // A value carries no sensitivity rank certificate. Only an action batch certifies the values for legacy calls.
        if (family >= 2) {
            if (rows.value_only.empty()) rows.value_only.resize(width, invalid_value);
            auto& value = rows.value_only[row];
            if (std::isnan(value)) {
                const auto item = eq::solved_state_observable_value(*state.compiled, central, read);
                if (item.status != ActionStatus::Available)
                    throw EquilibriumFailure(item.status, observable, item.diagnostic_message.value_or(""));
                if (!item.value || !std::isfinite(*item.value)) throw EquilibriumFailure(ActionStatus::Nonfinite, observable);
                value = *item.value;
            }
            return value;
        }
        if (!state.enthalpy_value) {
            const auto item = eq::solved_state_enthalpy_value(*state.compiled, central);
            if (item.status != ActionStatus::Available)
                throw EquilibriumFailure(item.status, observable, item.diagnostic_message.value_or(""));
            if (!item.value) throw EquilibriumFailure(ActionStatus::Nonfinite, observable);
            state.enthalpy_value = *item.value;
        }
        return *state.enthalpy_value;
    }
    const Derivatives derivatives{arguments};
    derivatives.write(derivatives.order(order), [&](int degree, int i, int j, std::size_t entry) {
        auto& columns = degree == 1 ? rows.gradients : rows.hessians;
        if (columns.empty()) columns.resize(width * (degree == 1 ? n : packed_index(0, n)), invalid_value);
        auto* column = columns.data() + width * entry;
        if (std::isnan(column[row])) {
            if (degree == 1) actions(context, state, {i}, family, read.kind, row, column);
            else actions(context, state, {i, j}, family, read.kind, row, column);
        }
        return column[row];
    });
    if (!qualified()) actions(context, state, {-1}, family, read.kind, row);
    return rows.values[row];
}
