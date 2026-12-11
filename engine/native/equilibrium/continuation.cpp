#include "equilibrium/continuation.hpp"

#include "core/bitwise_equal.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"
#include "equilibrium/stoichiometry.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace epcsaft::equilibrium {
namespace continuation_detail {

std::string layout_difference(const CompiledSystem& a, const CompiledSystem& b) {
    if (a.problem.phases.size() != b.problem.phases.size()) return "phase count differs";
    for (std::size_t p = 0; p < a.problem.phases.size(); ++p)
        if (a.problem.phases[p].support != b.problem.phases[p].support)
            return "admitted support of phase " + a.problem.phases[p].name + " differs";
    if (a.rows.size() != b.rows.size()) return "row count differs";
    if (!std::equal(a.rows.begin(), a.rows.end(), b.rows.begin(), [](const auto& x, const auto& y) {
        return x.kind == y.kind && x.phase == y.phase && x.index == y.index;
    })) return "row identity differs";
    if (a.primal_size != b.primal_size || a.rank != b.rank || a.charge_row_count != b.charge_row_count
        || a.pinned_count != b.pinned_count || a.free_intensive_count != b.free_intensive_count)
        return "coordinate layout differs";
    return {};
}

// Molar density of a prepared phase on the driver's log-composition chart.
double chart_density(const HelmholtzModel& model, const PhasePoint& prepared, std::size_t phase) {
    const auto& x = prepared.composition[phase];
    return (model.parameters().ideal_gas ? std::accumulate(x.begin(), x.end(), 0.0) : 1.0) / prepared.volume[phase];
}

bool inside_domain(const CompiledSystem& c, std::vector<double>& point, bool project) {
    if (!all_numeric(point)) return false;
    const bool ideal = c.model->parameters().ideal_gas;
    const auto bound = [project](double& value, double limit, bool upper) {
        if (upper ? value <= limit : value >= limit) return true;
        if (project) value = limit;
        return project;
    };
    for (const auto& phase : c.shape) {
        for (auto i : phase.x) if (!bound(point[i], 0, true)) return false;
        if (phase.amount && !bound(point[*phase.amount], 0, false)) return false;
        const double eta = std::exp(point[phase.volume]);
        if (ideal ? !(eta > 0 && std::isfinite(eta) && std::isfinite(1 / eta)) : !admitted_packing_fraction(eta))
            return false;
    }
    if (c.problem.loading) {
        const double loading = point[c.loading_column()];
        if (loading < c.problem.loading->lower || loading > c.problem.loading->upper) return false;
    }
    return std::all_of(point.begin() + c.primal_size - c.free_intensive_count,
        point.begin() + c.primal_size, [](double x) { return x > 0; });
}

// Passage through a critical point between consecutive accepted states swaps a pair's
// identities: every nonzero component of the inter-phase difference vector (delta ln eta and
// each delta x_i) changes sign while both states pass the coincidence predicate. That is the
// pair's coalescence (owner decision 2026-09-16); zero components carry no sign information.
std::optional<std::pair<std::size_t, std::size_t>> swapped_pair(
    const CompiledSystem& compiled, const std::vector<double>& before, const std::vector<double>& after
) {
    // Accepted states only: every chart composition has a positive total.
    const auto a = check_topology(compiled, before);
    const auto b = check_topology(compiled, after);
    for (std::size_t left = 0; left + 1 < a.compositions.size(); ++left) {
        for (std::size_t right = left + 1; right < a.compositions.size(); ++right) {
            bool informative = false, swapped = true;
            const auto compare = [&](double before, double after) {
                if (before == 0.0 || after == 0.0) return;
                informative = true;
                swapped &= (before > 0.0) != (after > 0.0);
            };
            compare(a.log_packing[left] - a.log_packing[right], b.log_packing[left] - b.log_packing[right]);
            for (std::size_t i = 0; swapped && i < a.compositions[left].size(); ++i)
                compare(a.compositions[left][i] - a.compositions[right][i], b.compositions[left][i] - b.compositions[right][i]);
            if (informative && swapped) return std::make_pair(left, right);
        }
    }
    return std::nullopt;
}

const PhasePoint* published_point(const CompiledSystem& compiled, const EquilibriumResult& result) {
    const auto& at = result.prepared_endpoint;
    return result.has_state() && at && same_result_origin(compiled, result)
        && core::bitwise_equal(at->point, result.coordinates) ? at.get() : nullptr;
}

std::vector<double> tangent(const CompiledSystem& c, const PhasePoint& at,
    const std::vector<double>& controls, std::optional<core::Convergence>& failure,
    const std::vector<double>& orientation) {
    if (c.problem.envelope) {
        std::vector<double> rhs(c.rows.size());
        rhs.back() = -1.0;
        if (orientation.empty()) return solve_implicit(c, at, rhs, &failure);
        auto jacobian = c.jacobian_at(at);
        auto border = jacobian.end() - at.point.size();
        // Use log-intensive scales for the arclength metric in the linearized chart.
        for (std::size_t i = 0; i < at.point.size(); ++i)
            border[i] = orientation[i];
        border[c.primal_size - 2] /= at.temperature * at.temperature;
        border[c.primal_size - 1] /= at.pressure * at.pressure;
        return solve_implicit(c, at, rhs, &failure, std::move(jacobian));
    }
    const auto rows = c.row_series(at, {at.point, std::vector<double>(at.point.size())}, controls, 1, false, false, {}, true);
    return solve_implicit(c, at, rows.rows[1], &failure);
}

bool admit(const CompiledSystem& c, EquilibriumResult& state, const std::vector<double>& anchors,
    bool supplied, core::Scope& scope, const DriverLimits* limits, SpinodalWorkspace* spinodal) {
    if (!state.has_state()) return false;
    if (!state.held_species.empty()) return false;
    if (supplied) {
        const auto at = c.prepare(state.coordinates);
        const auto rows = c.evaluate_at(at);
        auto& convergence = state.convergence;
        core::stopping_criterion(convergence, c.problem.solver_options, policy::row);
        convergence.residual = maximum_abs(c.classified_residuals(at, rows.values));
        convergence.floor = rows.floor;
        convergence.stop = core::classify(convergence.residual, *convergence.criterion, convergence.floor, {}, false);
        if (convergence.stop != core::Stop::converged && convergence.stop != core::Stop::converged_to_floor) {
            state.message = "supplied state: " + core::describe(convergence);
            return false;
        }
    }
    const auto topology = check_topology(c, state.coordinates);
    if (topology.event != TopologyEvent::None) {
        state.topology_event = topology.event;
        state.topology_phase = topology.phase;
        state.topology_pair = topology.pair;
        state.message = "candidate fails the phase topology predicate";
        return false;
    }
    try {
        const auto branch = c.mode_count ? admit_null_mode(c, state, spinodal)
            : check_density_branches(c, state, anchors, anchors.empty(), scope, limits);
        if (branch.accepted) return true;
        state.message = "branch lost: " + branch.message;
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        state.message = "branch lost: " + std::string(error.what());
    }
    return false;
}

EquilibriumResult correct(const CompiledSystem& c, std::vector<double> point,
    const DriverLimits* limits, StageWork& work, const EquilibriumResult* previous, SpinodalWorkspace* spinodal) {
    auto result = solve_equilibrium_from_coordinates(c, point, nullptr, limits,
        previous ? previous->optimizer_state : nullptr, spinodal);
    work.add_counts(result.iterations, result.evaluations, result.hessian_calls);
    if (result.failure) with_failure(result.failure, [&](const std::exception& error) {
        if (dynamic_cast<const IpoptOptionsFileError*>(&error)) throw;
        rethrow_driver_defect(error);
        core::retain_failure(result.first_numerical_failure, error, "boundary corrector");
    });
    core::retain_first(work.first_numerical_failure, result.first_numerical_failure);
    return result;
}

namespace {

struct Path {
    EquilibriumProblem base;
    std::vector<double> feed;
    std::vector<double> direction;

    Path(const EquilibriumProblem& declaration, const CompiledSystem& from, const EquilibriumProblem& target,
        const CompiledSystem& to, const std::vector<double>& active = {}, const std::vector<double>& parameters = {})
        : base(declaration), feed(from.n_feed), direction(from.extended_control_width()) {
        if (!base.temperature.free) direction[0] = to.problem.temperature.value - base.temperature.value;
        if (!base.pressure.free) direction[1] = to.problem.pressure.value - base.pressure.value;
        std::transform(to.n_feed.begin(), to.n_feed.end(), feed.begin(), direction.begin() + 2, std::minus<>());
        for (std::size_t i = 0; i < parameters.size(); ++i)
            direction[2 + feed.size() + i] = parameters[i] - active[i];
        for (std::size_t i = 0; i < equilibrium_targets.size(); ++i) {
            const auto& field = equilibrium_targets[i];
            const auto member = base.*field.molar ? field.molar : field.extensive;
            if (base.*member) direction[from.target_control(i)] = *(target.*member) - *(base.*member);
        }
        if (!from.has_caloric_condition() && !from.problem.volume_m3) direction.resize(from.control_width());
    }

    EquilibriumProblem at(const EquilibriumProblem& target, const std::vector<double>& target_feed, double q) const {
        auto p = base;
        const auto lerp = [q](double a, double b) { return (1 - q) * a + q * b; };
        p.feed.kind = FeedKind::Amounts;
        p.feed.values = feed;
        std::transform(feed.begin(), feed.end(), target_feed.begin(), p.feed.values.begin(), lerp);
        if (!base.temperature.free) p.temperature = FreeValue::fixed(lerp(base.temperature.value, target.temperature.value));
        if (!base.pressure.free) p.pressure = FreeValue::fixed(lerp(base.pressure.value, target.pressure.value));
        for (const auto& field : equilibrium_targets) {
            const auto member = base.*field.molar ? field.molar : field.extensive;
            if (base.*member) p.*member = lerp(*(base.*member), *(target.*member));
        }
        return p;
    }
};

// Log-coordinate values and slopes in the envelope chart. Use the packing terms
// already prepared for the Jacobian: V = coefficient(T, x) / eta, rho = sum(x) / V.
std::vector<std::array<double, 2>> envelope_coordinates(const CompiledSystem& compiled, const PhasePoint& prepared,
                                                        const std::vector<double>& tangent) {
    const auto& y = prepared.point;
    const double dt = tangent[compiled.primal_size - 2];
    std::vector<std::array<double, 2>> coordinates{
        {std::log(prepared.temperature), dt / prepared.temperature},
        {std::log(prepared.pressure), tangent[compiled.primal_size - 1] / prepared.pressure}};
    for (std::size_t p = 0; p < prepared.shape.size(); ++p) {
        const auto& layout = prepared.shape[p];
        const auto& packing = prepared.packing[p];
        const auto& support = compiled.problem.phases[p].support;
        const auto& x = prepared.composition[p];
        const double amount = std::accumulate(x.begin(), x.end(), 0.0);
        double dn = 0.0, dk = packing.temperature_derivative * dt;
        for (std::size_t j = 0; j < support.size(); ++j) {
            const double motion = tangent[layout.x[j]];
            dn += x[support[j]] * motion;
            dk += packing.component[support[j]] * motion;
        }
        coordinates.push_back({std::log(amount / prepared.volume[p]),
            dn / amount - dk / packing.coefficient + tangent[layout.volume]});
    }
    const std::size_t pin = compiled.problem.phases[0].is_pinned() ? 0 : 1;  // the zero-pinned phase
    const auto &pinned = prepared.shape[pin].x, &feed = prepared.shape[1 - pin].x;
    for (std::size_t i = 0; i < feed.size(); ++i)
        coordinates.push_back({y[pinned[i]] - y[feed[i]], tangent[pinned[i]] - tangent[feed[i]]});
    return coordinates;
}
// Cubic Hermite value at s = 0 from (value, d/ds) at s0 and s1 in one coordinate.
double hermite(double s0, double s1, const std::array<double, 2>& a, const std::array<double, 2>& b) {
    const double h = s1 - s0, t = -s0 / h;
    return (2 * t * t * t - 3 * t * t + 1) * a[0] + (t * t * t - 2 * t * t + t) * h * a[1]
        + (-2 * t * t * t + 3 * t * t) * b[0] + (t * t * t - t * t) * h * b[1];
}

// The feed's critical cell seeded at (ln T, ln P, ln rho*) with u = D^-1 dn of the common-volume displacement
// dn = V*(rho_inc x_inc - rho_feed x_feed) at `state` (V* scales out; orientation kept).
EquilibriumResult critical_candidate(const HelmholtzModel& model, const CompiledSystem& compiled,
                                     const EquilibriumResult& state, const std::array<double, 3>& seed) {
    const std::size_t c = compiled.n_feed.size(), pin = compiled.problem.phases[0].is_pinned() ? 0 : 1;
    EquilibriumProblem cell = compiled.problem;
    cell.envelope.reset();
    cell.phases = {compiled.problem.phases[1 - pin]};
    cell.temperature = FreeValue::variable(std::exp(seed[0]));
    cell.pressure = FreeValue::variable(std::exp(seed[1]));
    cell.critical = CriticalDeclaration{std::exp(seed[2]), std::vector<double>(c)};
    for (std::size_t i = 0; i < c; ++i)
        cell.critical->mode_guess[i] = (state.molar_densities[pin] * state.mole_fractions[pin * c + i]
            - state.molar_densities[1 - pin] * state.mole_fractions[(1 - pin) * c + i])
            / std::sqrt(compiled.feed_composition[i]);
    return try_solve_compiled(compile_problem(model, cell));
}

ContinuationStop stop_of(const EquilibriumResult& state) {
    if (!state.held_species.empty()) return ContinuationStop::held_species;
    if (state.topology_event == TopologyEvent::PhaseDisappeared) return ContinuationStop::phase_disappeared;
    if (state.topology_event == TopologyEvent::PhasesCoalesced) return ContinuationStop::phases_coalesced;
    if (state.message.rfind("branch lost:", 0) == 0 || (state.spinodal && !state.has_state()))
        return ContinuationStop::branch_lost;
    switch (state.convergence.stop) {
    case core::Stop::nonfinite: return ContinuationStop::nonfinite;
    case core::Stop::infeasible: return ContinuationStop::infeasible;
    case core::Stop::left_domain: return ContinuationStop::left_domain;
    case core::Stop::singular: return ContinuationStop::singular_jacobian;
    default: return ContinuationStop::stalled;
    }
}

} // namespace

ContinuationResult trace_path(const HelmholtzModel& model, const ContinuationRequest& request,
    const DriverLimits* limits, const std::vector<double>& initial_anchors) {
    core::Scope scope("continue_equilibrium");
    ContinuationResult out;
    auto& work = out.observations;
    const auto finish = [&](ContinuationStop stop, std::string cause = {}) {
        out.stop = stop;
        out.success = stop == ContinuationStop::reached_target || stop == ContinuationStop::critical_endpoint;
        out.message = continuation_stop_name(stop);
        if (!cause.empty()) out.message += ": " + cause;
        return std::move(out);
    };
    const auto reject = [&](EquilibriumResult state, double value, ContinuationStop stop) {
        out.attempted_path = value;
        out.cause_stop = stop;
        out.cause_convergence = state.convergence;
        out.cause_message = state.message;
        out.event_phase = state.topology_phase;
        out.event_pair = state.topology_pair;
        core::retain_failure(work.first_numerical_failure, state.message, "continuation");
        state.optimizer_state.reset();
        out.last_result = std::move(state);
    };
    auto a = request.start_problem;
    auto b = request.target_problem;
    const bool envelope = a.envelope.has_value();
    const auto& options = request.options;
    const double window = policy::DENSITY_ANCHOR_LOG_WINDOW.value;
    if (request.start_result && !request.start_result->held_species.empty()) {
        reject(*request.start_result, 0.0, ContinuationStop::held_species);
        return finish(ContinuationStop::held_species, "supplied start holds a species");
    }
    if (!a.solids.empty() || !b.solids.empty() || a.prescribed_liquid_composition || b.prescribed_liquid_composition)
        throw std::invalid_argument("continuation unavailable with solids or prescribed liquid composition");
    if (!(options.minimum_step > 0 && options.max_steps)
        || (envelope ? !(options.envelope_straddle > 0 && 2 * options.envelope_straddle <= options.envelope_max_log_step)
                     : !(options.initial_step >= options.minimum_step && options.initial_step <= 1)))
        throw std::invalid_argument("invalid continuation options");
    a.solver_options = a.solver_options.resolved(model.solver_options());
    b.solver_options = b.solver_options.resolved(model.solver_options());
    if (!envelope) if (const auto difference = declaration_difference(a, b); !difference.empty())
        return finish(ContinuationStop::invalid_path, difference);
    auto current = compile_problem(model, a);
    if (!current.feasible) return finish(ContinuationStop::invalid_path, "endpoint is not full rank: " + structural_result(current, scope).message);
    const bool pure = current.n_feed.size() == 1;
    const bool parameters_move = !request.parameter_targets.empty();
    const auto parameter_start = model.active_parameter_values();
    const auto parameter_model = [&](double q) -> std::unique_ptr<HelmholtzModel> {
        if (!parameters_move) return {};
        auto parameters = model.parameters();
        for (std::size_t i = 0; i < parameter_start.size(); ++i) {
            const auto& coordinate = model.active_parameters()[i];
            for (const auto index : coordinate.indices)
                detail::family_values(parameters, coordinate.family).first[index] =
                    (1 - q) * parameter_start[i] + q * request.parameter_targets[i];
        }
        return std::make_unique<HelmholtzModel>(std::move(parameters), model.active_parameters(),
            model.thermochemistry(), model.solver_options());
    };
    std::optional<Path> path;
    std::vector<double> target_feed;
    if (!envelope) {
        if (parameters_move && (request.parameter_targets.size() != parameter_start.size() || !all_numeric(request.parameter_targets)))
            return finish(ContinuationStop::invalid_path, "invalid physical parameter endpoints");
        auto target_model = parameter_model(1);
        const auto target = compile_problem(target_model ? *target_model : model, b);
        if (const auto difference = layout_difference(current, target); !difference.empty())
            return finish(ContinuationStop::invalid_path, difference);
        if (!target.feasible) return finish(ContinuationStop::invalid_path, "endpoint is not full rank: " + structural_result(target, scope).message);
        target_feed = target.n_feed;
        path.emplace(a, current, b, target, parameter_start, request.parameter_targets);
        const auto& motion = path->direction;
        const auto parameters_begin = motion.begin() + 2 + target_feed.size();
        const auto parameters_end = parameters_begin + parameter_start.size();
        const auto moving = [](auto first, auto last) { return std::any_of(first, last, [](double value) { return value != 0; }); };
        const bool controls_move = moving(motion.begin(), parameters_begin) || moving(parameters_end, motion.end());
        if (a.spinodal && (parameters_move || path->feed != target_feed))
            return finish(ContinuationStop::invalid_path, "spinodal continuation holds composition and parameters fixed");
        if (parameters_move && controls_move)
            return finish(ContinuationStop::invalid_path, "parameter path must hold intensives and resolved feed fixed");
        if (parameters_move ? parameter_start == request.parameter_targets : !controls_move)
            return finish(ContinuationStop::invalid_path, parameters_move ? "no active parameter differs" : "no fixed intensive or resolved feed differs");
    }

    const bool supplied = request.start_result && !envelope && !parameters_move;
    EquilibriumResult initial;
    double q = envelope ? a.envelope->target : 0.0;
    if (request.start_result && (request.start_result->coordinates.size() != current.unknown_count()
        || request.start_result->rows.size() != current.rows.size() || request.start_result->phase_count != a.phases.size()))
        return finish(ContinuationStop::invalid_path, "supplied start result layout differs");
    SpinodalWorkspace initial_scan;
    try {
        initial = supplied ? *request.start_result : correct(current,
            request.start_result ? request.start_result->coordinates : boundary_start(current, true, limits, &work, {}, false, &initial_scan),
            limits, work, nullptr, &initial_scan);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        if (!initial_scan.diagnostics) throw;
        initial = spinodal_search_failure(structural_result(current, scope), error.what(), *initial_scan.diagnostics);
    }
    if (!admit(current, initial, initial_anchors, supplied, scope, limits, &initial_scan)) {
        const auto cause = stop_of(initial);
        reject(std::move(initial), q, cause);
        return finish(cause == ContinuationStop::held_species ? cause : ContinuationStop::initial_failure, *out.cause_message);
    }
    if (parameters_move) out.parameter_values.push_back(parameter_start);
    const double closing_pressure = std::log(*initial.pressure);
    const auto publish = [&](EquilibriumResult state, const CompiledSystem& c) {
        if (c.problem.envelope) out.conditions.push_back(*c.problem.envelope);
        if (!out.states.empty()) {
            ++out.accepted_steps;
            out.reached_path = q;
        }
        out.path_values.push_back(q);
        out.states.push_back(std::move(state));
    };
    publish(std::move(initial), current);
    std::unique_ptr<HelmholtzModel> current_model;
    std::vector<double> direction, heading, orientation;
    std::vector<std::array<double, 2>> coordinates;
    double step = envelope ? 0 : options.initial_step;
    double previous_q = NAN, previous_weight = NAN, first_refused = NAN;
    bool passed = false, closing = false;
    std::size_t retries = 0;
    while (out.accepted_steps < options.max_steps && !(limits && (limits->expired() || out.attempts >= options.max_steps))) {
        const auto& state = out.states.back();
        const auto& y = state.coordinates;
        if (direction.empty()) {
            const auto* prepared = published_point(current, state);
            if (prepared && parameters_move && !prepared->parameter_actions) prepared = nullptr;
            const auto local = prepared ? std::optional<PhasePoint>{}
                : std::make_optional(current.prepare(y, false, nullptr, {}, {}, parameters_move));
            const auto& at = prepared ? *prepared : *local;
            direction = tangent(current, at, envelope ? std::vector<double>{} : path->direction,
                out.cause_convergence, orientation);
            if (direction.empty()) {
                core::retain_first(work.first_numerical_failure, out.cause_convergence);
                return finish(ContinuationStop::singular_jacobian, "implicit tangent is unavailable at the accepted state");
            }
            if (envelope) coordinates = envelope_coordinates(current, at, direction);
        }
        auto prediction = direction;
        auto chart = coordinates;
        auto problem = a;
        auto anchors = state.molar_densities;
        Step trial{q, std::min(q + step, 1.0)};
        auto& [from, to] = trial;
        std::vector<double> next_heading;
        bool straddle = false;
        if (envelope) {
            next_heading = {chart[0][1], chart[1][1]};
            for (std::size_t i = 4; i < chart.size(); ++i) next_heading.push_back(chart[i][1]);
            double sign = heading.empty() || std::inner_product(heading.begin(), heading.end(), next_heading.begin(), 0.0) >= 0 ? 1 : -1;
            for (auto& v : next_heading) v *= sign;
            std::size_t axis = 1;
            for (std::size_t i = 0; !closing && i < chart.size(); ++i)
                if (i != 2 && i != 3 && std::abs(chart[i][1]) > std::abs(chart[axis][1])) axis = i;
            EnvelopeCondition condition{axis == 0 ? EnvelopeCoordinate::LogTemperature
                : axis == 1 ? EnvelopeCoordinate::LogPressure : EnvelopeCoordinate::LogK,
                axis < 4 ? 0 : current.problem.phases[0].support[axis - 4], chart[axis][0]};
            const auto& accepted = *current.problem.envelope;
            // Stay on the accepted control until the chart switches. Residual rounding at
            // the ln K threshold would otherwise spend the step budget clipping to it.
            if (condition.kind == accepted.kind && condition.component == accepted.component)
                condition.target = accepted.target;
            const double scale = chart[axis][1];
            if (scale == 0) return finish(ContinuationStop::singular_jacobian, "envelope tangent has no selected component");
            for (auto& v : prediction) v /= scale;
            for (auto& entry : chart) entry[1] /= scale;
            sign = std::copysign(sign > 0 ? 1.0 : -1.0, scale * sign);
            from = condition.target;
            const double gap = chart[2][0] - chart[3][0];
            if (pure && std::abs(gap) <= 4 * window) {
                const std::array<double, 3> seed{chart[0][0], chart[1][0], (chart[2][0] + chart[3][0]) / 2};
                out.critical_seeds.push_back({seed.begin(), seed.end()});
                auto point = critical_candidate(model, current, state, seed);
                if (!point.success) return finish(ContinuationStop::stalled, point.message);
                out.critical_points.push_back(std::move(point));
                return finish(ContinuationStop::critical_endpoint, "last distinct saturation state retained");
            }
            const bool toward_zero = condition.kind == EnvelopeCoordinate::LogK && !passed && from * sign < 0;
            straddle = toward_zero && std::abs(from) <= options.envelope_straddle;
            double delta = step > 0 ? step : std::min(options.envelope_max_log_step,
                0.9 * window / std::max(std::abs(chart[2][1]), std::abs(chart[3][1])));
            if (pure) delta = std::min(delta, 0.375 * std::abs(gap / (chart[2][1] - chart[3][1])));
            to = closing ? closing_pressure : straddle ? -from : from + sign * delta;
            if (toward_zero && !straddle && (std::abs(to) < options.envelope_straddle || to * from <= 0))
                to = std::copysign(options.envelope_straddle, from);
            problem.phases = current.problem.phases;
            if (straddle) for (auto& phase : problem.phases)
                phase.kind = phase.kind == PhaseKind::Liquid ? PhaseKind::Vapor : PhaseKind::Liquid;
            problem.envelope = condition;
            problem.envelope->target = to;
            for (std::size_t i = 0; i < anchors.size(); ++i) anchors[i] = std::exp(chart[2 + i][0] + (to - from) * chart[2 + i][1]);
        } else {
            // Avoid an extra endpoint solve when accumulated step rounding lands within 64 ULPs of 1.
            if (1.0 - to <= 64 * std::numeric_limits<double>::epsilon()) to = 1.0;
            problem = path->at(b, target_feed, to);
        }
        auto next_model = parameter_model(to);
        auto next = compile_problem(next_model ? *next_model : model, problem);
        if (const auto difference = layout_difference(current, next); !difference.empty())
            return finish(ContinuationStop::invalid_path, difference);
        if (!next.feasible) return finish(ContinuationStop::singular_jacobian, structural_result(next, scope).message);
        ++out.attempts;
        auto predicted = trial.predict(y, prediction);
        EquilibriumResult candidate;
        bool accepted = false;
        if (inside_domain(next, predicted)) {
            SpinodalWorkspace scan;
            try {
                if (next.problem.spinodal) {
                    spinodal_corrector(next, limits, anchors[0], state.spinodal ? &state.spinodal->search : nullptr, scan);
                    predicted[next.shape[0].volume] = std::log(scan.diagnostics->seed
                        * model.packing_fraction_coefficient(next.seed_temperature(), next.feed_composition));
                }
                candidate = correct(next, predicted, limits, work, retries ? nullptr : &state, &scan);
                accepted = admit(next, candidate, anchors, false, scope, limits, &scan);
                if (!accepted && parameters_move && candidate.has_state()) {
                    const auto at = next.prepare(predicted, true);
                    for (std::size_t i = 0; i < anchors.size(); ++i) anchors[i] = chart_density(*next.model, at, i);
                    accepted = admit(next, candidate, anchors, false, scope, limits, &scan);
                }
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                if (next.problem.spinodal)
                    candidate = spinodal_search_failure(structural_result(next, scope), error.what(), *scan.diagnostics);
                else {
                    candidate.message = error.what();
                    candidate.convergence = core::refusal(error.what());
                    if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error))
                        candidate.convergence = failure->record;
                    core::retain_failure(candidate.first_numerical_failure, error, "continuation corrector");
                }
            }
        } else {
            candidate.convergence.stop = core::Stop::left_domain;
            candidate.message = "predicted coordinates leave the admitted domain";
        }

        const auto pair = accepted ? swapped_pair(next, y, candidate.coordinates) : std::nullopt;
        if (pair && !straddle) {
            accepted = false;
            candidate.topology_event = TopologyEvent::PhasesCoalesced;
            candidate.topology_pair = pair;
            candidate.message = "phases swapped identity between accepted states";
        }
        if (accepted && straddle && !pair) {
            accepted = false;
            candidate.message = "requested ln K sign change produced no identity swap";
        }
        const double weight = 1.0 / (1.0 + std::inner_product(direction.begin(), direction.end(), direction.begin(), 0.0));
        if (!accepted) {
            const auto stop = stop_of(candidate);
            reject(std::move(candidate), to, stop);
            if (straddle || closing || stop == ContinuationStop::phase_disappeared || (pair && !straddle)
                || stop == ContinuationStop::nonfinite || stop == ContinuationStop::infeasible)
                return finish(stop, *out.cause_message);
            if (!retries) first_refused = to;
            step = std::abs(trial.half());
            if (step < options.minimum_step || retries >= options.max_retries_per_step) {
                const double fold = q + (q - previous_q) * weight / (previous_weight - weight);
                if (!envelope && previous_weight > weight && fold <= first_refused)
                    return finish(ContinuationStop::turning_point, "path component of the tangent vanishes near " + core::optional_number(fold));
                return finish(stop == ContinuationStop::held_species ? stop : step < options.minimum_step
                    ? ContinuationStop::step_too_small : ContinuationStop::budget_exhausted, *out.cause_message);
            }
            ++retries;
            ++out.retries;
            continue;
        }
        if (envelope) orientation = direction;
        direction.clear();
        if (envelope) {
            if (straddle) {
                const auto at = next.prepare(candidate.coordinates);
                direction = tangent(next, at, {}, out.cause_convergence);
                if (direction.empty()) return finish(ContinuationStop::singular_jacobian, "passage tangent unavailable");
                coordinates = envelope_coordinates(next, at, direction);
                const auto& there = coordinates;
                const std::array<double, 3> seed{hermite(from, to, chart[0], there[0]), hermite(from, to, chart[1], there[1]),
                    (hermite(from, to, chart[2], there[2]) + hermite(from, to, chart[3], there[3])) / 2};
                out.critical_seeds.push_back({seed.begin(), seed.end()});
                auto point = critical_candidate(model, next, candidate, seed);
                if (!point.success) return finish(ContinuationStop::stalled, point.message);
                out.critical_points.push_back(std::move(point));
                passed = true;
            }
            double error = 0;
            for (std::size_t i = 0; i < anchors.size(); ++i)
                error = std::max(error, std::abs(std::log(candidate.molar_densities[i] / anchors[i])));
            step = std::min(options.envelope_max_log_step, std::abs(trial.delta()) * std::min(2.0, std::sqrt(window / (2 * error))));
            heading = std::move(next_heading);
        } else if (next.problem.spinodal) {
            const auto offset = current.mode_offset();
            if (std::inner_product(y.begin() + offset, y.begin() + offset + current.mode_count,
                    candidate.coordinates.begin() + offset, 0.0) < 0) {
                for (std::size_t i = 0; i < current.mode_count; ++i) {
                    candidate.coordinates[offset + i] *= -1;
                    candidate.spinodal->mode[i] *= -1;
                    candidate.residuals[current.mode_row() + i] *= -1;
                    candidate.classified_residuals[current.mode_row() + i] *= -1;
                }
                candidate.prepared_endpoint.reset();
                candidate.optimizer_state.reset();
            }
        }
        previous_q = q;
        previous_weight = weight;
        q = to;
        retries = 0;
        const bool reached = envelope ? closing : q == 1;
        closing = envelope && passed && (chart[1][0] - closing_pressure) * (std::log(*candidate.pressure) - closing_pressure) <= 0;
        if (parameters_move) out.parameter_values.push_back(next.model->active_parameter_values());
        publish(std::move(candidate), next);
        current = std::move(next);
        current_model = std::move(next_model);
        if (reached) return finish(ContinuationStop::reached_target);
    }
    return finish(ContinuationStop::budget_exhausted, "continuation steps or work exhausted");
}

} // namespace continuation_detail

const char* continuation_stop_name(ContinuationStop stop) noexcept {
    switch (stop) {
    case ContinuationStop::reached_target: return "reached_target";
    case ContinuationStop::initial_failure: return "initial_failure";
    case ContinuationStop::invalid_path: return "invalid_path";
    case ContinuationStop::singular_jacobian: return "singular_jacobian";
    case ContinuationStop::branch_lost: return "branch_lost";
    case ContinuationStop::phase_disappeared: return "phase_disappeared";
    case ContinuationStop::phases_coalesced: return "phases_coalesced";
    case ContinuationStop::left_domain: return "left_domain";
    case ContinuationStop::infeasible: return "infeasible";
    case ContinuationStop::nonfinite: return "nonfinite";
    case ContinuationStop::stalled: return "stalled";
    case ContinuationStop::step_too_small: return "step_too_small";
    case ContinuationStop::budget_exhausted: return "budget_exhausted";
    case ContinuationStop::critical_endpoint: return "critical_endpoint";
    case ContinuationStop::turning_point: return "turning_point";
    case ContinuationStop::held_species: return "held_species";
    }
    return "unknown";
}

ContinuationResult continue_equilibrium(const HelmholtzModel& model, const ContinuationRequest& request) {
    return continuation_detail::trace_path(model, request);
}

} // namespace epcsaft::equilibrium
