#include "equilibrium_record.hpp"

#include <charconv>
#include <algorithm>
#include <cctype>
#include <cerrno>
#include <cstdlib>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <limits>
#include <list>
#include <memory>
#include <sstream>
#include <mutex>
#include <numeric>
#include <map>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>

// Use the process stderr for retained diagnostics, including direct Pyomo calls without AE stdio hooks.
#define NO_STDIO1
#define No_AE_redefs
#include "../../build/subprojects/packagefiles/asl/funcadd.h"

namespace {

using epcsaft::HelmholtzModel;
using epcsaft::equilibrium::model_at;

thread_local std::string callback_error;

constexpr double invalid_value = std::numeric_limits<double>::quiet_NaN();
namespace eq = epcsaft::equilibrium;

enum class EquilibriumOrder { Value, First, Exact };

constexpr std::size_t packed_index(std::size_t i, std::size_t j) { return j * (j + 1) / 2 + i; }

template <class Live, class F>
void visit_partials(int n, bool gradient, bool hessian, Live live, F visit) {
    if (gradient)
        for (int i = 0; i < n; ++i)
            if (live(i)) visit(1, i, i, i);
    if (hessian)
        for (int j = 0; j < n; ++j)
            if (live(j))
                for (int i = 0; i <= j; ++i)
                    if (live(i)) visit(2, i, j, packed_index(i, j));
}

struct Derivatives {
    arglist* args;
    bool live(int i) const { return !args->dig || !args->dig[i]; }

    int order(EquilibriumOrder maximum) const {
        if (maximum == EquilibriumOrder::Exact && args->hes) return 2;
        return maximum != EquilibriumOrder::Value && args->derivs ? 1 : 0;
    }

    // ASL never reads entries incident to a constant argument.
    template <class F> void write(int order, F evaluate) const {
        if (!args) return;
        visit_partials(args->nr, order && args->derivs, order == 2 && args->hes, [&](int i) { return live(i); },
            [&](int degree, int i, int j, std::size_t entry) {
                (degree == 1 ? args->derivs : args->hes)[entry] = evaluate(degree, i, j, entry);
            });
    }

    void invalidate() const { write(2, [](int, int, int, std::size_t) { return invalid_value; }); }
};

template <class State> void remember_state(std::list<State>& states, State state, std::size_t capacity) {
    states.push_front(std::move(state));
    if (states.size() > capacity) states.pop_back();
}

[[noreturn]] void reject(const std::string& message) {
    throw std::invalid_argument(message);
}

std::string_view record_text(const char* raw) {
    const auto length = strnlen(raw, eq::asl_record_byte_limit + 1);
    if (length > eq::asl_record_byte_limit) reject("equilibrium record exceeds 4 MiB");
    return {raw, length};
}

bool parse_size(std::string_view text, std::size_t& value) {
    const auto parsed = std::from_chars(text.data(), text.data() + text.size(), value);
    return parsed.ec == std::errc{} && parsed.ptr == text.data() + text.size();
}

const char* string_argument(arglist* arguments, int position) {
    if (arguments == nullptr) reject("missing arguments");
    const int index = arguments->at[position];
    if (index >= 0) reject("invalid string argument map");
    const char* value = arguments->sa[-index - 1];
    if (value == nullptr) reject("missing string argument");
    return value;
}

// Real arguments first, then `strings` string arguments, in declaration order; returns the real count.
int argument_count(arglist* arguments, int strings, const char* message) {
    constexpr int maximum = 2 + 2 * epcsaft::equilibrium::asl_record_vector_limit;
    if (arguments == nullptr || arguments->nr < 1 || arguments->nr > maximum || arguments->n != arguments->nr + strings
        || arguments->at == nullptr || arguments->ra == nullptr || arguments->sa == nullptr)
        reject(message);
    const int n = arguments->nr;
    for (int i = 0; i < arguments->n; ++i)
        if (arguments->at[i] != (i < n ? i : n - 1 - i)) reject("invalid argument map");
    return n;
}

std::size_t selector(arglist* arguments, int position, std::size_t maximum) {
    std::size_t v = 0;
    if (!parse_size(string_argument(arguments, position), v) || v >= maximum)
        reject("invalid observable selector");
    return v;
}

// One context per distinct record content, prepared once and retained for the process lifetime.
template <class Context> struct Prepared final {
    std::mutex mutex;
    std::map<std::string, std::unique_ptr<Context>, std::less<>> contexts;
    template <class Prepare> Context& find(std::string_view record, const char* kind, Prepare prepare) {
        if (const auto found = contexts.find(record); found != contexts.end()) return *found->second;
        auto context = prepare();
        auto& result = *contexts.emplace(std::string(record), std::move(context)).first->second;
        std::fprintf(stderr, "epcsaft_%s prepared record %zu\n", kind, contexts.size());
        return result;
    }
};

using epcsaft::core::bitwise_equal;
using ActionStatus = eq::SolvedStateActionStatus;

class EquilibriumFailure final : public std::runtime_error {
public:
    EquilibriumFailure(ActionStatus status, const std::string& observable, const std::string& detail = {})
        : std::runtime_error(std::string("epcsaft_equilibrium:")
              + eq::solved_state_status_name(status) + ":" + observable + (detail.empty() ? "" : ": " + detail)) {}
};

// Record admission reconstructs native inputs; the Surface builder owns parameter rules.
class RecordReader final {
public:
    explicit RecordReader(std::string_view text) : text_(text) {
        if (text.size() > eq::asl_record_byte_limit) reject("equilibrium record exceeds 4 MiB");
    }
    // Bound atom allocation while reading untrusted serialized records.
    std::string next() {
        const auto colon = text_.find(':', position_);
        if (colon == std::string_view::npos) reject("missing netstring length");
        std::size_t length = 0;
        const auto size = text_.substr(position_, colon - position_);
        if (!parse_size(size, length) || (size.size() > 1 && size.front() == '0')
            || length > eq::asl_record_atom_limit || length >= text_.size() - colon - 1
            || text_[colon + 1 + length] != ',') reject("malformed netstring");
        position_ = colon + length + 2;
        return std::string(text_.substr(colon + 1, length));
    }
    void tag(const char* name) {
        if (next() != name) reject(std::string("unexpected record field: ") + name);
    }
    void text(std::string& value) { value = next(); }
    void number(double& value) {  // a hexadecimal float as the writer prints it
        const auto text = next();
        if (text.empty()) reject("missing record number");
        char* end = nullptr;
        errno = 0;
        value = std::strtod(text.c_str(), &end);
        if (std::any_of(text.begin(), text.end(), [](unsigned char c) { return std::isspace(c) != 0; })
            || end != text.c_str() + text.size() || errno == ERANGE || !std::isfinite(value))
            reject("invalid record number");
    }
    // Bound default component-index and count fields during record admission.
    template<class T> void whole(T& value, std::size_t maximum = 64) {
        const auto text = next();
        std::size_t result = 0;
        if (!parse_size(text, result) || result > maximum)
            reject("invalid record integer");
        value = static_cast<T>(result);
    }
    void count(std::size_t& n, std::size_t maximum) { whole(n, maximum); }
    bool present(const char* name, bool) {  // a named block the writer may omit
        const auto start = position_;
        if (next() == name) return true;
        position_ = start;
        return false;
    }
    void finish() const {
        if (position_ != text_.size()) reject("trailing equilibrium record data");
    }
private:
    std::string_view text_;
    std::size_t position_ = 0;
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
        } rows[2];  // 0: phase-component and solid amounts; 1: system enthalpy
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
    if (!moved && !shifted) central = context.anchor_result;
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

// The same admitted center serves both batches. Keep caloric failures local to
// enthalpy and keep the native amount-only fast path available.
eq::SolvedStateActionBatch actions(const EquilibriumContext& context, EquilibriumContext::State& state, std::initializer_list<int> coordinates, bool enthalpy) try {
    eq::SolvedStateActionRequest request;
    if (enthalpy) request.observables.push_back({eq::SolvedStateObservableKind::SystemEnthalpy});
    for (std::size_t phase = 0; !enthalpy && phase < context.anchor.phases.size(); ++phase)
        for (std::size_t component = 0; component < context.map.offset.size(); ++component)
            request.observables.push_back({eq::SolvedStateObservableKind::PhaseComponentAmount, phase, component});
    for (std::size_t s = 0; !enthalpy && s < context.anchor.solids.size(); ++s)
        request.observables.push_back({eq::SolvedStateObservableKind::SolidAmount, s});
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
    for (const auto& item : batch.results) {
        auto status = item.status;
        if (status == ActionStatus::Available && (!item.value || !item.action
            || !std::isfinite(*item.value) || !std::isfinite(*item.action))) status = ActionStatus::Nonfinite;
        const bool floor_value = *coordinates.begin() == -1 && status == ActionStatus::DefiningEquationsNotSatisfied
            && !state.central.requested_tolerance_met.value_or(false) && item.value && std::isfinite(*item.value);
        if (status != ActionStatus::Available && !floor_value) {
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
    auto& values = state.rows[enthalpy].values;
    values.resize(batch.results.size());
    std::transform(batch.results.begin(), batch.results.end(), values.begin(),
                   [](const auto& item) { return *item.value; });
    return batch;
} catch (...) {
    if (context.map.warm_start) state.action_refused = true;
    throw;
}

// A solver only sees an evaluation error; name the typed cause and the trial real arguments.
double report_failure(arglist* arguments, const char* callback, bool value_only = false) {
    std::fprintf(stderr, "%s failure: %s controls=", callback, callback_error.c_str());
    for (int i = 0; arguments != nullptr && arguments->ra != nullptr && i < arguments->nr; ++i)
        std::fprintf(stderr, "%s%.17g", i != 0 ? "," : "", arguments->ra[i]);
    std::fputc('\n', stderr);
    Derivatives{arguments}.invalidate();
    if (arguments != nullptr) {
        if (!value_only && arguments->hes != nullptr) callback_error.insert(0, "\"");
        else if (!value_only && arguments->derivs != nullptr) callback_error.insert(0, "'");
        arguments->Errmsg = callback_error.data();
    }
    return invalid_value;
}

// kind 0: (q, record, phase, component), mol; kind 1: (q, record), the system enthalpy in J; kind 2: (q, record, solid), mol
// of the solid's formula unit. Kinds 0 and 2 read one batch; every kind shares one solved state per record and q. Without
// the exact order, no Hessian pair is computed and its read entries keep the NaN written on entry.
double equilibrium_value(arglist* arguments, int kind, EquilibriumOrder order, std::string& observable,
                         Prepared<EquilibriumContext>& prepared) {
    using Kind = eq::SolvedStateObservableKind;
    const Kind kinds[3] = {Kind::PhaseComponentAmount, Kind::SystemEnthalpy, Kind::SolidAmount};
    const int strings[3] = {3, 1, 2};  // the record, then the selectors
    const int n = argument_count(arguments, strings[kind], "equilibrium callback requires real q and the record");
    const auto p = kind != 1 ? selector(arguments, n + 1, kind == 0 ? 2 : 64) : 0, c = kind == 0 ? selector(arguments, n + 2, 64) : 0;
    observable = eq::solved_state_observable_id({kinds[kind], p, c});
    const auto record = record_text(string_argument(arguments, n));
    auto& context = prepared.find(record, "equilibrium", [&] { return prepare_equilibrium(record, observable); });
    const auto controls = 2 + context.map.anchor.size();  // T, P and the feed controls
    const auto phases = context.anchor.phases.size(), count = context.map.offset.size();
    if (std::size_t(n) != controls + context.model->active_parameters().size() || c >= count
        || (kind == 0 && p >= phases) || (kind == 2 && p >= context.anchor.solids.size()))
        reject("control/observable dimension mismatch");
    const std::vector<double> q(arguments->ra, arguments->ra + n);  // a parameter may be negative (k_ij)
    for (std::size_t i = 0; i < q.size(); ++i) {
        if (!std::isfinite(q[i])) throw EquilibriumFailure(ActionStatus::Nonfinite, observable);
        if (i < controls && (i < 2 ? q[i] <= 0.0 : q[i] < 0.0)) throw EquilibriumFailure(ActionStatus::OutsideInterval, observable);
    }
    auto& state = select_state(context, q, observable);
    auto& rows = state.rows[kind == 1];  // the amount batch also holds the solid amounts
    const auto row = kind == 2 ? phases * count + p : p * count + c;
    if (order == EquilibriumOrder::Value) {
        if (!rows.values.empty()) return rows.values[row];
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
    const auto width = kind == 1 ? 1 : phases * count + context.anchor.solids.size();
    derivatives.write(derivatives.order(order), [&](int degree, int i, int j, std::size_t entry) {
        auto& columns = degree == 1 ? rows.gradients : rows.hessians;
        if (columns.empty()) columns.resize(width * (degree == 1 ? n : packed_index(0, n)), invalid_value);
        auto* column = columns.data() + width * entry;
        if (std::isnan(column[0])) {
            const auto batch = degree == 1 ? actions(context, state, {i}, kind == 1) : actions(context, state, {i, j}, kind == 1);
            std::transform(batch.results.begin(), batch.results.end(), column, [](const auto& item) { return *item.action; });
        }
        return column[row];
    });
    if (rows.values.empty()) actions(context, state, {-1}, kind == 1);
    return rows.values[row];
}

// Pressure-chart property callback (#73): q = (T, P, w_1..w_C, theta_1..theta_m), u = Pw with P = I - zz'/z'z the charge-null projector
// (identity for a neutral record; IEEE summation roundoff at electroneutral points is removed on active ions so exact zeros stay zero),
// s = sum(u), x = u/s. Native pressure actions along the O(1), sum- and charge-free
// directions b_j = Pe_j - x sigma_j, sigma_j = 1'Pe_j, supply the value and actions; only dx/dw_j = b_j/s and the exact
// chain d2x/dw_j dw_k = -(sigma_k dx/dw_j + sigma_j dx/dw_k)/s are applied here. A theta column is one native
// parameter direction at fixed (T, P, x), independently of the output rows in AslPropertyRows.
struct PropertyContext final {
    bool require_phase_identity = false;
    std::shared_ptr<const HelmholtzModel> model;
    struct Branch final {
        std::vector<double> q, values;
        std::vector<std::vector<double>> gradients, hessians;
        std::vector<std::pair<int, std::string>> failures;  // per row: lowest failing order (3: none) and cause
        int order = -1;
        std::vector<bool> live;  // per q column: whether its derivatives are read

        Branch() = default;
        Branch(const std::vector<double>& point, std::size_t rows, const std::vector<bool>& mask)
            : q(point), values(rows), failures(rows, {3, ""}), live(mask) {}

        void allocate(int requested) {
            const auto n = q.size();
            if (requested >= 1 && gradients.empty()) gradients.assign(values.size(), std::vector<double>(n));
            if (requested == 2 && hessians.empty())
                hessians.assign(values.size(), std::vector<double>(n * (n + 1) / 2));
        }
    } solid_rows;  // solid rows need no density root
    // Masks and row groups own separate derivative results but share the same physical point.
    struct Point final {
        std::shared_ptr<const HelmholtzModel> model;  // the root and chart require the producing model's identity
        epcsaft::PressureRootSlot cold_root;
        std::optional<double> density;
        std::unique_ptr<epcsaft::OsmoticPressureChart> chart;
    };
    struct State final {
        std::size_t phase, first;
        Branch rows;
        std::shared_ptr<Point> point;
        int exact_order = -1;  // the common-pressure rows may already be at higher order
    };
    std::list<State> states;
    std::vector<eq::SolidSpec> solids;
    std::optional<epcsaft::NeutralReferenceDeclaration> reference;
    std::optional<std::size_t> solvent_index;

    std::shared_ptr<const HelmholtzModel> model_for(const std::vector<double>& q, std::size_t first) {
        const std::vector<double> theta(q.begin() + first, q.end());
        if (bitwise_equal(theta, model->active_parameter_values())) return model;
        for (const auto& state : states)
            if (bitwise_equal(theta.data(), theta.size(), state.rows.q.data() + first, state.rows.q.size() - first))
                return state.point->model;
        model = model_at(*model, theta);
        return model;
    }
};

std::unique_ptr<PropertyContext> prepare_property(std::string_view record) {
    RecordReader reader(record);
    eq::AslModelRecord model;
    epcsaft::policy::SolverOptions solver_options;
    auto context = std::make_unique<PropertyContext>();
    std::optional<std::string> solvent;
    eq::visit(reader, model, context->require_phase_identity, solver_options, context->solids, context->reference, solvent);
    reader.finish();
    context->model = model.make_model(solver_options);
    context->solvent_index = eq::asl_solvent_index(model.document, context->model->parameters(), solvent);
    eq::admit_solid_declarations(*context->model, context->reference, context->solids);
    return context;
}

const PropertyContext::Branch& evaluate_property(PropertyContext& context, std::size_t phase, const std::vector<double>& q,
    const std::vector<bool>& live, int order, std::size_t first = eq::AslPropertyRows::density, bool exact = false) {
    using Status = epcsaft::PropertyActionStatus;
    using Observable = epcsaft::PropertyObservable;
    const std::size_t c = context.model->parameters().component_count(), first_parameter = 2 + c, n = q.size();
    const eq::AslPropertyRows layout(c, context.solids.size());
    const bool osmotic = first == layout.osmotic_pressure;
    const bool responses = first == layout.compressibility_factor;
    const auto rows = osmotic ? layout.compressibility_factor - first
        : responses ? layout.joule_thomson_coefficient + 1 - first : layout.first_solid;
    auto& states = context.states;
    std::shared_ptr<PropertyContext::Point> point;
    const auto found = std::find_if(states.begin(), states.end(), [&](const auto& state) {
        if (state.phase != phase || !bitwise_equal(state.rows.q, q)) return false;
        point = state.point;
        return state.first == first && state.rows.live == live;
    });
    if (found != states.end() && (exact ? found->exact_order : found->rows.order) >= order) {
        states.splice(states.begin(), states, found);
        return states.front().rows;
    }
    if (!point) {
        point = std::make_shared<PropertyContext::Point>();
        point->model = context.model_for(q, first_parameter);
    }
    const auto& model = *point->model;
    auto state = found == states.end() ? PropertyContext::State{phase, first, {q, rows, live}, point} : *found;
    auto& branch = state.rows;
    const auto& z = model.parameters().charge_number;
    const double zz = std::inner_product(z.begin(), z.end(), z.begin(), 0.0);
    std::vector<double> u(q.begin() + 2, q.begin() + 2 + c), x(c), sigma(c, 1.0);
    if (zz > 0.0) {  // admit within the native tolerance, then apply P = I - zz'/z'z (removing pure IEEE roundoff on active ions)
        const double total = std::accumulate(u.begin(), u.end(), 0.0);
        for (std::size_t i = 0; i < c; ++i) x[i] = u[i] / total;
        model.validate_electroneutrality(x);
        const double zw = std::inner_product(z.begin(), z.end(), u.begin(), 0.0), z1 = std::accumulate(z.begin(), z.end(), 0.0);
        double z_abs = 0.0, weighted_charge = 0.0;
        for (std::size_t i = 0; i < c; ++i) {
            z_abs += std::abs(z[i]) * u[i];
            weighted_charge += u[i] * z[i] * z[i];
            sigma[i] = 1.0 - z[i] * z1 / zz;
        }
        if (std::abs(zw) <= static_cast<double>(c) * std::numeric_limits<double>::epsilon() * z_abs && weighted_charge > 0.0)
            for (std::size_t i = 0; i < c; ++i) u[i] -= u[i] * z[i] * zw / weighted_charge;
        else
            for (std::size_t i = 0; i < c; ++i) u[i] -= z[i] * zw / zz;
    }
    const double sum = std::accumulate(u.begin(), u.end(), 0.0);
    for (std::size_t i = 0; i < c; ++i) x[i] = u[i] / sum;
    std::vector<epcsaft::PressureActionDirection> basis(first_parameter, {0.0, 0.0, std::vector<double>(c, 0.0), {}});
    basis[0].temperature = 1.0;
    basis[1].pressure = 1.0;
    for (std::size_t j = 0; j < c; ++j)
        for (std::size_t i = 0; i < c; ++i)
            basis[2 + j].composition[i] = (i == j ? 1.0 : 0.0) - (zz > 0.0 ? z[i] * z[j] / zz : 0.0) - x[i] * sigma[j];
    for (const auto& a : model.active_parameters()) basis.push_back({0.0, 0.0, std::vector<double>(c, 0.0), {{a.family, a.indices, 1.0}}});
    const auto cause = [](Status status, std::string fallback) {
        if (status == Status::PressureSingular) return std::string("nonmechanical_root");
        return status == Status::SupportChange || status == Status::IonicInsertion ? "support_insertion" : fallback;
    };
    const auto fail = [&](std::size_t row, int k, Status status, const epcsaft::PropertyActionDiagnostics* diagnostics = nullptr) {
        if (k >= branch.failures[row].first) return;
        const auto reason = status == Status::MissingThermochemistry ? "MissingThermochemistry"
            : status == Status::OutsideInterval ? "OutsideInterval" : status == Status::MissingMolarMass ? "MissingMolarMass"
            : status == Status::EnergyOrderUnavailable ? "EnergyOrderUnavailable" : "unavailable_derivative";
        auto message = "epcsaft_property:" + cause(status, reason) + ":" + std::to_string(static_cast<int>(status))
            + ":" + (first + row == layout.density ? "density" : std::to_string(first + row));
        if (status == Status::ThermalBoundary || status == Status::OutsideInterval)
            message += ": thermochemistry interval at T=" + epcsaft::core::optional_number(q[0]) + " K";
        if (diagnostics && status != Status::OutsideInterval && status != Status::MissingThermochemistry)
            message += "; site rank " + std::to_string(diagnostics->site_rank)
                + "; pivot ratio " + epcsaft::core::optional_number(diagnostics->site_pivot_ratio)
                + "; association residual " + epcsaft::core::optional_number(diagnostics->association_residual);
        if (diagnostics && diagnostics->first_numerical_failure)
            message += "; " + epcsaft::core::describe(*diagnostics->first_numerical_failure);
        branch.failures[row] = {k, std::move(message)};
    };
    branch.allocate(order);
    const auto weight = [&](std::size_t i) { return i >= 2 && i < first_parameter; };
    const auto project = [&](bool gradient, const auto& compute) {
        visit_partials(n, gradient, order == 2, [&](int i) { return live[i]; },
            [&](int degree, std::size_t i, std::size_t j, std::size_t packed) {
                const auto denominator = std::pow(sum, weight(i) + (degree == 2 && weight(j)));
                auto& derivatives = degree == 1 ? branch.gradients : branch.hessians;
                compute(degree, i, j, [&](std::size_t row, double action) {
                    derivatives[row][packed] = action / denominator
                        - (degree == 2 && weight(i) && weight(j)
                            ? (sigma[j - 2] * branch.gradients[row][i] + sigma[i - 2] * branch.gradients[row][j]) / sum
                            : 0.0);
                });
            });
    };
    const auto requested = phase == 0 ? epcsaft::DensityBranch::Liquid : epcsaft::DensityBranch::Vapor;
    const auto check_branch = [&](auto returned, auto count, bool cold) {
        if ((cold && context.require_phase_identity && returned == epcsaft::DensityBranch::Unspecified)
            || (returned != epcsaft::DensityBranch::Unspecified && returned != requested))
            throw std::runtime_error("epcsaft_property:branch_mismatch:requested=" + std::to_string(static_cast<int>(requested))
                + ":returned=" + std::to_string(static_cast<int>(returned)) + ":T=" + epcsaft::core::optional_number(q[0])
                + ":P=" + epcsaft::core::optional_number(q[1]) + ":stable_root_count="
                + (count ? std::to_string(*count) : "absent"));
    };
    if (osmotic) {
        using Request = epcsaft::OsmoticRequest;
        using Outcome = epcsaft::OsmoticPressureStatus;
        if (!point->chart) point->chart = std::make_unique<epcsaft::OsmoticPressureChart>();
        const auto& closure = point->chart->prepare(model, q[0], q[1], x, *context.solvent_index,
            exact ? Request::Exact : Request::ConstantVolume);
        if (closure.ln_solvent_activity)
            check_branch(closure.solution->returned_density_branch(), closure.solution->stable_root_count, true);
        const std::array values{closure.value(), closure.osmotic_pressure_constant_volume, closure.ln_solvent_activity};
        for (std::size_t row = exact ? 0 : 1; row < rows; ++row) {
            if (values[row]) branch.values[row] = *values[row];
            else {
                const auto status = closure.status == Outcome::PressureLimit ? "PressureLimit"
                    : closure.status == Outcome::NoCrossing ? "NoCrossing" : "Unresolved";
                branch.failures[row] = {0, std::string("epcsaft_property:") + status + ":" + std::to_string(first + row)
                    + ": " + closure.cause};
            }
        }
        if (exact) state.exact_order = order;
        // A refused shifted equality still supplies common-pressure values. Defer their actions to their own request.
        if (exact && !closure.value()) order = 0;
        if (order && closure.ln_solvent_activity) {
            std::vector<epcsaft::PressureActionDirection> axes;
            std::vector<std::size_t> index(n);
            for (std::size_t i = 0; i < n; ++i) if (live[i]) {
                index[i] = axes.size();
                axes.push_back(std::move(basis[i]));
            }
            if (!axes.empty()) {
                const auto derivatives = point->chart->derivatives(model, axes, order == 2);
                project(true, [&](int degree, std::size_t i, std::size_t j, const auto& store) {
                    const auto& actions = degree == 1 ? derivatives.first[index[i]] : derivatives.second[index[i]][index[j]];
                    for (std::size_t row = exact ? 0 : 1; row < rows; ++row) {
                        const auto& item = actions[row];
                        if (item.action && item.status == Status::Available) store(row, *item.action);
                        else fail(row, degree, item.status);
                    }
                });
            }
        }
    } else {
        const auto observables = responses
            ? std::vector{Observable::CompressibilityFactor, Observable::SpeedOfSound, Observable::IsothermalCompressibility,
                          Observable::IsobaricExpansivity, Observable::JouleThomsonCoefficient}
            : std::vector{Observable::TotalEnthalpy, Observable::LogFugacityCoefficient};
        // With live T its first action uses the cold root, even after a value-only request.
        std::optional<double> anchor;
        if (branch.order > 0 || (branch.order == 0 && !live[0])) anchor = point->density;
        const auto evaluate_rows = [&](const HelmholtzModel::PressureAction& evaluate) {
            const auto run = [&](const std::vector<epcsaft::PressureActionDirection>& directions) {
                const auto batch = evaluate(directions);
                if (batch.density_status == Status::DensityUnavailable || !batch.molar_density) {
                    const auto& m = batch.density_message;
                    std::string root = batch.density_convergence ? "inner_iteration_failure" : "unavailable_derivative";
                    if (m.find("ambiguous") != std::string::npos) root = "ambiguous_branch";
                    if (m.find("no stable density root") != std::string::npos || m.find("density domain is empty") != std::string::npos)
                        root = "no_density_root";
                    throw std::runtime_error("epcsaft_property:" + cause(batch.density_status, root) + ":"
                        + std::to_string(static_cast<int>(batch.density_status)) + ":density:"
                        + (batch.diagnostics.first_numerical_failure ? epcsaft::core::describe(*batch.diagnostics.first_numerical_failure)
                            : batch.density_convergence ? epcsaft::core::describe(*batch.density_convergence) : "") + "; " + m);
                }
                check_branch(batch.diagnostics.returned_branch, batch.diagnostics.stable_root_count, !anchor);
                std::vector<double> actions(rows);
                const bool initial = !anchor && branch.order < 0;
                if (!anchor) point->density = anchor = *batch.molar_density;
                if (initial && !responses) branch.values[layout.density] = *anchor;
                const int degree = static_cast<int>(directions.size());
                if (degree && !responses) {
                    const auto density = degree == 1 && !batch.density_action.empty()
                        ? std::optional{batch.density_action.front()} : batch.density_mixed_action;
                    if (batch.density_status == Status::Available && density) actions[layout.density] = *density;
                    else fail(layout.density, degree, batch.density_status, &batch.diagnostics);
                }
                const auto start = responses ? 0 : layout.molar_enthalpy;
                for (std::size_t row = start; row < rows; ++row) {
                    const auto& item = batch.results[row - start];
                    if (initial && item.value) branch.values[row] = *item.value;
                    if (initial && !item.value) fail(row, 0, item.status, &batch.diagnostics);
                    actions[row] = item.action.value_or(0.0);
                    if (degree && (item.status != Status::Available || !item.action))
                        fail(row, degree, item.status, &batch.diagnostics);
                }
                return actions;
            };
            if (!anchor && (order == 0 || !live[0])) run({});
            project(branch.order < 1 && order >= 1, [&](int degree, std::size_t i, std::size_t j, const auto& store) {
                const auto actions = degree == 1 ? run({basis[i]}) : run({basis[i], basis[j]});
                for (std::size_t row = 0; row < rows; ++row) store(row, actions[row]);
            });
        };
        model.pressure_actions(q[0], q[1], x, requested, observables, anchor, anchor ? nullptr : &point->cold_root, evaluate_rows);
    }
    branch.order = std::max(branch.order, order);
    if (found != states.end()) states.erase(found);
    remember_state(states, std::move(state), 128);
    return states.front().rows;
}

// EqID solid_standard_gibbs on the record basis: l_s = ln K^rho_s(T, P0) + V_s (P - P0)/RT - dnu ln(P/(RT rho0)), rho0 =
// 1 mol/m^3, so sum_i nu_i (ln x_i + ln phi_i) = l_s at saturation. It depends on (T, P, theta) only.
void evaluate_solids(PropertyContext& context, const std::vector<double>& q, const std::vector<bool>& live, int order) {
    auto& rows = context.solid_rows;
    if (bitwise_equal(rows.q, q) && rows.live == live && rows.order >= order) return;
    const std::size_t S = context.solids.size(), n = q.size(), first = n - context.model->active_parameters().size();
    const auto model = context.model_for(q, first);
    std::vector<std::size_t> parameters;  // the live parameters: their first-order jets, and pairs at order 2
    for (std::size_t k = first; order >= 1 && k < n; ++k) if (live[k]) parameters.push_back(k - first);
    rows = {q, S, live};
    rows.allocate(order);
    rows.order = order;
    const double T = q[0], P = q[1], RT = epcsaft::GAS_CONSTANT_J_PER_MOL_K * T;
    eq::ReferenceJets jets;
    jets.temperature_order = live[0] ? std::max(order, 0) : 0;
    jets.parameters = parameters;
    if (order >= 2) jets.pairs = parameters;
    for (std::size_t s = 0; s < S; ++s) {
        const auto& solid = context.solids[s];
        const auto row = std::to_string(first + s) + ": solid " + solid.name + ": ";
        const auto fail = [&](int k, const char* cause, const std::string& detail) {
            if (k < rows.failures[s].first) rows.failures[s] = {k, "epcsaft_property:" + (cause + (":" + row)) + detail};
        };
        const double P0 = *solid.reference->reference_pressure_pa;
        eq::SolidLogK law;
        try {
            // Bounded laws check the system pressure. Their reference is still evaluated at P0.
            const double pressure = solid.pressure_min_pa || solid.pressure_max_pa ? P : P0;
            law = eq::solid_log_k(*model, T, pressure, context.reference, {solid}, jets)[0];
        } catch (const std::exception& error) {
            const bool outside = solid.outside_pressure_interval(P)
                || T < solid.correlation->temperature_min || T > solid.correlation->temperature_max;
            fail(0, outside ? "OutsideInterval" : "unavailable_derivative", error.what());
            continue;
        }
        const auto& C = law.reference;
        const double V = solid.molar_volume_m3_per_mol, dnu = std::accumulate(solid.stoichiometry.begin(), solid.stoichiometry.end(), 0.0);
        rows.values[s] = law.ln_k + law.scale + *C.partial() + V * (P - P0) / RT - dnu * std::log(P / RT);
        // A requested column the reference owner did not admit fails the row at its order.
        const auto column = [&](int k, std::size_t a, std::optional<std::size_t> i = {}, std::optional<std::size_t> j = {}) {
            const auto v = C.column(a, 0, i, j);
            if (v.state == epcsaft::ReferenceColumnState::Available) return v.value;
            fail(k, "unavailable_derivative", "reference column d^" + std::to_string(a) + "/dT; " + C.message);
            return 0.0;
        };
        if (!order) continue;
        auto& g = rows.gradients[s];
        if (live[0]) g[0] = *law.slope + column(1, 1) - V * (P - P0) / (RT * T) + dnu / T;
        if (live[1]) g[1] = V / RT - dnu / P;
        for (std::size_t k = first; k < n; ++k) if (live[k]) g[k] = column(1, 0, k - first);
        if (order < 2) continue;
        const auto h = [&](std::size_t i, std::size_t j) -> double& { return rows.hessians[s][packed_index(i, j)]; };
        if (live[0]) h(0, 0) = *law.curvature + column(2, 2) + 2.0 * V * (P - P0) / (RT * T * T) - dnu / (T * T);
        if (live[0] && live[1]) h(0, 1) = -V / (RT * T);
        if (live[1]) h(1, 1) = dnu / (P * P);
        for (std::size_t k = first; k < n; ++k) {
            if (live[0] && live[k]) h(0, k) = column(2, 1, k - first);
            for (std::size_t l = first; l <= k; ++l) if (live[l] && live[k]) h(l, k) = column(2, 0, l - first, k - first);
        }
    }
}

double property_value(arglist* arguments, EquilibriumOrder maximum, Prepared<PropertyContext>& prepared) {
    const int n = argument_count(arguments, 3, "property callback requires real arguments and three strings");
    const auto record = record_text(string_argument(arguments, n));
    auto& context = prepared.find(record, "property", [&] { return prepare_property(record); });
    const std::size_t c = context.model->parameters().component_count();
    if (std::size_t(n) != 2 + c + context.model->active_parameters().size()) reject("argument count differs");
    const eq::AslPropertyRows layout(c, context.solids.size());
    const auto row = selector(arguments, n + 1, layout.joule_thomson_coefficient + 1);
    const auto phase = selector(arguments, n + 2, 2);
    const std::vector<double> q(arguments->ra, arguments->ra + n);
    // Zero weights enter at their exact infinite-dilution limit.
    for (std::size_t i = 0; i < q.size(); ++i)
        if (!std::isfinite(q[i]) || (i < 2 + c && q[i] < 0.0) || (i < 2 && q[i] == 0.0))
            reject("T and P must be finite and positive, weights finite and nonnegative, parameters finite");
    if (!(std::accumulate(q.begin() + 2, q.begin() + 2 + c, 0.0) > 0.0)) reject("weights must have a positive sum");
    const Derivatives derivatives{arguments};
    const int order = derivatives.order(maximum);
    std::vector<bool> used(n);
    for (int i = 0; i < n; ++i) used[i] = derivatives.live(i);
    const auto first = row >= layout.compressibility_factor ? layout.compressibility_factor
        : row >= layout.osmotic_pressure ? layout.osmotic_pressure : row >= layout.first_solid ? layout.first_solid : layout.density;
    const bool solid = row >= layout.first_solid && row < layout.osmotic_pressure;
    if (solid) evaluate_solids(context, q, used, order);
    else if (first == layout.osmotic_pressure && (!context.solvent_index || phase != 0))
        reject("osmotic properties require an explicit neutral solvent and liquid phase");
    const auto& branch = solid ? context.solid_rows
        : evaluate_property(context, phase, q, used, order, first, row == layout.osmotic_pressure);
    const auto r = row - first;
    if (branch.failures[r].first <= order) throw std::runtime_error(branch.failures[r].second);
    derivatives.write(order, [&](int degree, int, int, std::size_t entry) {
        return (degree == 1 ? branch.gradients : branch.hessians)[r][entry];
    });
    return branch.values[r];
}

struct IonicReferenceContext {
    IonicReferenceContext(std::unique_ptr<HelmholtzModel> snapshot, eq::AslIonicReference declaration)
        : model(std::move(snapshot)), reference(std::move(declaration)) {}

    const std::unique_ptr<const HelmholtzModel> model;
    const eq::AslIonicReference reference;
    std::array<double, 2> coordinates{};
    std::unique_ptr<epcsaft::IonicReferencePoint> center;
};

std::unique_ptr<IonicReferenceContext> prepare_ionic_reference(std::string_view record) {
    RecordReader reader(record);
    eq::AslModelRecord snapshot;
    epcsaft::policy::SolverOptions options;
    eq::AslIonicReference reference;
    eq::visit(reader, snapshot, options, reference);
    reader.finish();
    auto model = snapshot.make_model(options);
    epcsaft::validate_ionic_reference(model->parameters(), reference.solvent_fractions, reference.ions,
                                      reference.stoichiometry);
    return std::make_unique<IonicReferenceContext>(std::move(model), std::move(reference));
}

// Keep one registry with a separate lock for each callback family.
struct PreparedRecords {
    Prepared<EquilibriumContext> equilibrium;
    Prepared<PropertyContext> property;
    Prepared<IonicReferenceContext> ionic_reference;
} prepared_records;
auto& equilibrium_contexts = prepared_records.equilibrium;

double ionic_reference_value(arglist* arguments) {
    if (arguments) arguments->Errmsg = nullptr;
    try {
        const int n = argument_count(arguments, 2, "ionic reference callback requires T, P, record and ion selector");
        if (!arguments || !arguments->ra || n != 2) reject("ionic reference requires exactly two real arguments");
        const std::array q{arguments->ra[0], arguments->ra[1]};
        for (double coordinate : q)
            if (!(coordinate > 0) || !std::isfinite(coordinate)) reject("T and P must be finite and positive");
        const auto record = record_text(string_argument(arguments, n));
        const auto ion = selector(arguments, n + 1, 2);
        auto& prepared = prepared_records.ionic_reference;
        const std::lock_guard lock(prepared.mutex);
        auto& context = prepared.find(record, "ionic_reference", [&] { return prepare_ionic_reference(record); });
        if (!context.center || context.coordinates != q) {
            context.center = std::make_unique<epcsaft::IonicReferencePoint>(
                *context.model, q[0], q[1], context.reference.solvent_fractions);
            context.coordinates = q;
        }
        const auto component = context.reference.ions[ion];
        const double value = context.center->log_fugacity(component, 0, 0);
        const Derivatives derivatives{arguments};
        derivatives.write(derivatives.order(EquilibriumOrder::Exact), [&](int degree, int i, int j, std::size_t) {
            const int nt = (i == 0) + (degree == 2 && j == 0);
            return context.center->log_fugacity(component, nt, degree - nt);
        });
        return value;
    } catch (const std::exception& error) {
        callback_error = std::string("epcsaft_ionic_reference:") + error.what();
    }
    return report_failure(arguments, "epcsaft_ionic_reference");
}

constexpr int property_kind = 3;

double dispatch(arglist* arguments, int kind, EquilibriumOrder maximum) {
    const bool property = kind == property_kind;
    const bool value_only = maximum == EquilibriumOrder::Value;
    auto& records = prepared_records;
    std::lock_guard<std::mutex> lock(property ? records.property.mutex : records.equilibrium.mutex);
    if (arguments) arguments->Errmsg = nullptr;
    if (!value_only) Derivatives{arguments}.invalidate();
    std::string observable = "request";
    try {
        if (property) return property_value(arguments, maximum, records.property);
        return equilibrium_value(arguments, kind, maximum, observable, records.equilibrium);
    } catch (const EquilibriumFailure& error) {
        callback_error = error.what();
    } catch (const std::exception& error) {
        const std::string what = error.what();
        if (property) {
            if (dynamic_cast<const std::invalid_argument*>(&error))
                callback_error = "epcsaft_property:invalid_input:" + what;
            else callback_error = what.rfind("epcsaft_property:", 0) == 0 ? what : "epcsaft_property:native_failure:" + what;
        } else {
            std::fprintf(stderr, "epcsaft_equilibrium diagnostic: %s\n", error.what());
            callback_error = "epcsaft_equilibrium:untyped:" + observable + ": " + what;
        }
    } catch (...) {
        if (property) throw;
        else callback_error = "epcsaft_equilibrium:untyped:" + observable;
    }
    const auto prefix = property ? "epcsaft_property" : "epcsaft_equilibrium";
    return report_failure(arguments, prefix, value_only);
}

template <int Kind, EquilibriumOrder Maximum> double callback(arglist* arguments) {
    return dispatch(arguments, Kind, Maximum);
}

[[maybe_unused]] double equilibrium_observable(arglist* arguments, int kind, EquilibriumOrder maximum) {
    return dispatch(arguments, kind, maximum);
}

}  // namespace

// A `_first_order` name computes no Hessian pair, for a solver that reads no Hessian; it shares the exact name's solved states.
extern "C" void funcadd_ASL(AmplExports* exports) {
    if (exports == nullptr || exports->Addfunc == nullptr) return;
    using Order = EquilibriumOrder;
    const std::tuple<const char*, rfunc, int> functions[] = {
        {"epcsaft_equilibrium_phase_component_amount", callback<0, Order::Exact>, -5},
        {"epcsaft_equilibrium_system_enthalpy", callback<1, Order::Exact>, -3},
        {"epcsaft_equilibrium_solid_amount", callback<2, Order::Exact>, -4},
        {"epcsaft_equilibrium_phase_component_amount_first_order", callback<0, Order::First>, -5},
        {"epcsaft_equilibrium_system_enthalpy_first_order", callback<1, Order::First>, -3},
        {"epcsaft_equilibrium_solid_amount_first_order", callback<2, Order::First>, -4},
        {"epcsaft_equilibrium_phase_component_amount_value", callback<0, Order::Value>, -5},
        {"epcsaft_equilibrium_system_enthalpy_value", callback<1, Order::Value>, -3},
        {"epcsaft_equilibrium_solid_amount_value", callback<2, Order::Value>, -4},
        {"epcsaft_pressure_property", callback<property_kind, Order::Exact>, -7},
        {"epcsaft_pressure_property_first_order", callback<property_kind, Order::First>, -7},
        {"epcsaft_ionic_reference", ionic_reference_value, 4}};
    for (const auto& [name, function, count] : functions)
        exports->Addfunc(name, function, FUNCADD_REAL_VALUED | FUNCADD_STRING_ARGS, count, nullptr, exports);
}
