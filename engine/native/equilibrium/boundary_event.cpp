#include "equilibrium/boundary_event.hpp"
#include "equilibrium/action_detail.hpp"
#include "equilibrium/gibbs_minimizer.hpp"
#include "equilibrium/stoichiometry.hpp"

namespace epcsaft::equilibrium {
namespace {
using namespace action_detail;
using Quantity = BoundaryQuantity;
using Event = BoundaryStatus;

struct Switch {
    bool solid;
    std::size_t ordinal, column;
};

// The pinned chart and the TP chart differ by one amount slot and the
// released intensive (fluids). The basis and the order of duals are unchanged.
struct Limit {
    CompiledSystem system;
    Switch change;
    bool present;
    Center center;
    Vector radius;
    Series controls;
    BoundaryBranch& branch;
    Quantity quantity;

    Limit(CompiledSystem c, Switch s, bool active, const Series& point, const Vector& u, Series external,
          BoundaryBranch& side, const std::vector<bool>& sites)
        : system(std::move(c)), change(s), present(active),
          center(system.prepare(point, false, nullptr, {}, sites, true)), radius(u),
          controls(std::move(external)), branch(side),
          quantity(active ? (s.solid ? Quantity::SolidAmountFraction : Quantity::FluidAmountFraction)
                          : (s.solid ? Quantity::NegativeSaturationIndex : Quantity::StationaryTPD)) {
        const auto n = point.size();
        const auto& at = center.at;
        auto& indicator = branch.indicator;
        indicator.quantity = quantity;
        center.jacobian = matrix(system.jacobian_at(at), n, n);
        const auto values = system.evaluate_at(at).values;
        center.info.central_residual = maximum_abs(values);
        center.checked = true;
        if (*center.info.central_residual > std::min(system.problem.solver_options.value(policy::row),
                                                     policy::EQUILIBRIUM_ROW_RESIDUAL.value))
            center.gate = Status::DefiningEquationsNotSatisfied;
        if (active) indicator.value = point[s.column] / system.feed_total;
        else if (s.solid) indicator.value = -system.solid_affinity(at, s.ordinal) / std::log(10.);
        else {
            center.shadow = {s.ordinal, s.column};
            double sum = 0;
            for (std::size_t r = 0; r < n; ++r) {
                const auto& row = system.rows[r];
                if (row.phase != s.ordinal || row.kind != RowKind::Chemical) continue;
                center.jacobian(r, s.column) = -1;
                sum += at.composition[s.ordinal][row.index] * std::exp(-values[r]);
            }
            indicator.value = -std::log(sum);
        }
        center.factor.emplace(center.jacobian);
        center.info.state_factorizations = 1;
    }

    // The border fixes the external path speed at one. Eliminate that scalar,
    // then differentiate the normalization t / sqrt(t' W t) in the projection.
    Status estimate(const BoundaryPath& path, const Series& tangent, BoundaryIndicator& result, bool normalize) {
        const auto& c = system;
        const auto& at = center.at;
        const auto n = tangent.size(), m = controls.size();
        const auto& j = center.jacobian;
        const auto& f = *center.factor;
        const auto d = Direction(c, at, path.direction).control;
        Series du(m);
        if (path.uncertainty) {
            validate_request(c, {{{Kind::Temperature}}, {*path.uncertainty}});
            du = Direction(c, at, *path.uncertainty).control;
            if (vector(du).minCoeff() < 0) throw std::invalid_argument("negative path uncertainty");
        }
        const Vector t = vector(tangent);
        const bool si = quantity == Quantity::NegativeSaturationIndex;
        RowSeriesErrors budget;
        if (si) budget.projected_solid = change.ordinal;
        const auto series = center.series(c, {at.point, tangent}, d, false, {}, &budget);
        if (series.energy != PropertyActionStatus::Available) return solved_state_status(series.energy);
        const double unit = present ? c.feed_total : si ? -std::log(10.) : 1;
        const double raw = (si ? series.solid_affinity[change.ordinal][1] : t[change.column]) / unit;
        Vector g = Vector::Zero(n);
        if (si) {
            for (std::size_t i = 0; i < c.rank; ++i)
                g[c.primal_size + i] = c.solids[change.ordinal].balance[i] / unit;
        } else g[change.column] = 1 / unit;
        // Only physical columns enter the metric. A shadow is not a phase.
        Vector weight = Vector::Zero(n), external = Vector::Zero(m);
        if (normalize) {
            for (std::size_t p = 0; p < c.shape.size(); ++p) {
                if (center.shadow && p == change.ordinal) continue;
                const auto& l = c.shape[p];
                for (auto i : l.x) weight[i] = 1;
                weight[l.volume] = 1;
                if (l.amount) weight[*l.amount] = 1 / c.feed_total;
            }
            for (const auto& solid : c.solids) if (solid.column) weight[*solid.column] = 1 / c.feed_total;
            external[0] = 1 / at.temperature;
            external[1] = 1 / at.pressure;
            external.segment(2, c.n_feed.size()).setConstant(1 / c.feed_total);
        }
        const Vector wt = weight.cwiseProduct(t), wd = external.cwiseProduct(vector(d));
        const double length = normalize ? std::sqrt(wt.squaredNorm() + wd.squaredNorm()) : 1;
        if (!(length > 0 && std::isfinite(length))) return Status::RankDeficient;
        const double speed = 1 / length;
        result.slope = raw * speed;
        if (normalize) branch.path_rate = speed;
        if (!budget.reference_cause.empty()) {
            result.cause = budget.reference_cause;
            return Status::ReferenceUnavailable;
        }
        Vector row_error(n);
        for (std::size_t r = 0; r < n; ++r) row_error[r] = budget.rows[r].radius();
        double direct_error = 0;
        const double scale = raw * speed * speed;
        const Vector gradient = speed * (g - scale * weight.cwiseProduct(wt));
        // The nominal series already includes all direct terms. Only uncertain
        // tangent inputs need their own partial with the state tangent held fixed.
        const Series zero(n);
        for (std::size_t k = 0; k < m; ++k) {
            if (!du[k]) continue;
            Series unit_control(m);
            unit_control[k] = 1;
            const auto col = center.series(c, {at.point, zero}, unit_control);
            if (col.energy != PropertyActionStatus::Available) return solved_state_status(col.energy);
            row_error += vector(col.rows[1]).cwiseAbs() * du[k];
            const double direct = si ? col.solid_affinity[change.ordinal][1] / unit : 0;
            const double metric = scale * external[k] * wd[k];
            direct_error += (std::abs(direct - metric) + RowError::gamma(3) * (std::abs(direct) + std::abs(metric))) * du[k];
        }
        // Polarize the analytic second jets with the tangent held fixed.
        // Each second Taylor coefficient is half of the repeated derivative.
        for (std::size_t k = 0; k < n + m; ++k) {
            const double u = k < n ? radius[k] : controls[k - n];
            if (!u) continue;
            Series plus = tangent, minus = tangent, a = d, b = d;
            const double delta = k < n ? 1 : k == n ? at.temperature : at.pressure;
            (k < n ? plus[k] : a[k-n]) += delta;
            (k < n ? minus[k] : b[k-n]) -= delta;
            const auto left = center.series(c, {at.point, plus, zero}, a);
            const auto right = center.series(c, {at.point, minus, zero}, b);
            for (auto energy : {left.energy, right.energy})
                if (energy != PropertyActionStatus::Available) return solved_state_status(energy);
            const auto l = vector(left.rows[2]), r = vector(right.rows[2]);
            row_error += (u / (2 * delta)) * ((l - r).cwiseAbs() + RowError::gamma(2) * (l.cwiseAbs() + r.cwiseAbs()));
            const double a2 = si ? left.solid_affinity[change.ordinal][2] : 0;
            const double b2 = si ? right.solid_affinity[change.ordinal][2] : 0;
            const double mixed = (a2 - b2) / (2 * delta * unit);
            const double metric = k >= n ? scale * wd[k-n] * wd[k-n] * external[k-n] : 0;
            direct_error += u * (std::abs(mixed + metric) + RowError::gamma(4) *
                ((std::abs(a2) + std::abs(b2)) / std::abs(2 * delta * unit) + std::abs(metric)));
        }
        const Matrix projection = gradient.transpose();
        const auto error = core::linear_error(j, vector(series.rows[1]), projection, row_error, f.row, f.column, &f.lu);
        if (!error.cause.empty()) {
            result.cause = error.cause;
            return f.status() == Status::RankDeficient ? Status::RankDeficient : Status::Nonfinite;
        }
        result.correction = std::abs(error.correction[0]);
        result.floor = error.floor[0];
        result.defect = error.defect[0];
        result.center = speed * direct_error;
        if (si) {
            const auto& affinity = budget.solid_affinity[change.ordinal];
            result.inner = speed * affinity.inner / std::abs(unit);
            // Log, division to decades and final multiplication by speed.
            result.arithmetic = speed * RowError::gamma(affinity.operations + 3) * affinity.magnitude / std::abs(unit);
        } else result.arithmetic = RowError::gamma(present ? 2 : 1) * std::abs(*result.slope);
        if (normalize) {
            // Reciprocal scales for all amounts, the feeds, T and P. Then two
            // weighted norms (multiply, square, sum), square root and reciprocal.
            std::size_t reciprocals = 3;
            for (const auto& phase : c.shape) reciprocals += phase.amount.has_value();
            for (const auto& solid : c.solids) reciprocals += solid.column.has_value();
            result.arithmetic += RowError::gamma(reciprocals + 3 * (n + m) - 1 + 2) * std::abs(*result.slope);
        }
        const double total = error.radius[0] + result.center + result.inner + result.arithmetic;
        if (!std::isfinite(total) || !std::isfinite(*result.slope)) return Status::Nonfinite;
        result.error = total;
        return Status::Available;
    }

    void evaluate(const BoundaryPath& path, BoundaryIndicator& result,
                  const std::vector<SolvedStateObservable>& reads, bool normalize) {
        result.quantity = quantity;
        result.value = branch.indicator.value;
        try {
            auto action = limit_action(system, center, {reads, {path.direction}});
            result.status = action.status;
            if (action.status != Status::Available) return;
            result.status = estimate(path, action.tangent, result, normalize);
            if (!normalize || result.status != Status::Available) return;
            for (auto& item : action.batch.results) {
                if (center.shadow && item.observable.phase == change.ordinal && intensive_phase_read(item.observable.kind)) {
                    item.value.reset();
                    item.action.reset();
                    item.status = Status::PhaseBoundaryNotDifferentiable;
                    item.diagnostic_message = "phase absent on this side";
                } else if (item.action) *item.action *= *branch.path_rate;
            }
            branch.actions = std::move(action.batch);
        } catch (const ReferenceUnavailable& failure) {
            result.status = Status::ReferenceUnavailable;
            result.cause = failure.what();
        } catch (const AssociationJacobianFailure& failure) {
            result.status = solved_state_status(failure.status);
            result.cause = failure.what();
        }
    }
};
}  // namespace

BoundaryActions boundary_actions(const CompiledSystem& pinned, BoundaryEvent event,
                                 const std::vector<SolvedStateObservable>& observables,
                                 std::optional<BoundaryLocation> location) {
    BoundaryActions output{std::move(event), std::move(location)};
    auto& e = output.event;
    const auto& b = e.boundary;
    for (auto* side : {&e.before, &e.after}) {
        side->indicator = {};
        side->actions.reset();
        side->path_rate.reset();
    }
    if (output.location) {
        auto& l = *output.location;
        if (l.coordinate.empty()) throw std::invalid_argument("event location needs a named coordinate");
        l.denominator = l.numerator = {};
        l.action.reset();
    }
    if (e.status == Event::Unlocated) return output;
    const auto refuse = [&](Event status, std::string cause) {
        e.status = status;
        e.cause = std::move(cause);
        return std::move(output);
    };
    if (b.topology_event == TopologyEvent::PhasesCoalesced)
        return refuse(Event::CoalescedPhases, "phases_coalesced");
    if (!pinned.model || !b.has_state() || !same_result_origin(pinned, b) ||
        b.coordinates.size() != pinned.unknown_count() || !all_numeric(b.coordinates))
        return refuse(Event::Unavailable, "central_solve_unavailable");
    const auto& p = pinned.problem;
    const bool solid = e.kind == BoundaryKind::SolidOnset || e.kind == BoundaryKind::SolidExhausted;
    const bool entering = e.kind == BoundaryKind::PhaseAppears || e.kind == BoundaryKind::SolidOnset;
    if (p.critical || p.spinodal || p.azeotrope || p.envelope || p.loading || p.prescribed_liquid_composition ||
        p.discovery || !b.held_species.empty() || !pinned.conserved_traces.empty())
        return refuse(Event::Unavailable, "unsupported_boundary_chart");
    const auto topology = check_topology(pinned, b.coordinates);
    if (topology.event == TopologyEvent::PhasesCoalesced)
        return refuse(Event::CoalescedPhases, "phases_coalesced");
    if (topology.event == TopologyEvent::PhaseDisappeared || pinned.pinned_count > std::size_t(!solid))
        return refuse(Event::SimultaneousEvents, "simultaneous_events");
    if (pinned.has_caloric_condition() || p.volume_m3 || pinned.free_intensive_count != std::size_t(!solid))
        return refuse(Event::Unavailable, "unsupported_boundary_chart");
    auto present = p;
    present.temperature = FreeValue::fixed(*b.temperature);
    present.pressure = FreeValue::fixed(*b.pressure);
    auto absent = present;
    std::optional<std::size_t> selected;
    for (std::size_t i = 0; i < p.phases.size(); ++i) {
        if (b.declaration->phases[i].name != p.phases[i].name) return refuse(Event::InconsistentEventSide, "phase_identity");
        if (!solid && p.phases[i].name == e.name && p.phases[i].is_zero_pinned()) selected = i;
    }
    const auto c = classify_result(pinned, b);
    const auto at = c.prepare(b.coordinates);
    if (at.temperature != *b.temperature || at.pressure != *b.pressure || at.amount != b.amounts ||
        b.solid_amounts.size() != p.solids.size()) return refuse(Event::InconsistentEventSide, "boundary_state");
    const double tolerance = std::min(p.solver_options.value(policy::row), policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    for (std::size_t i = 0; i < p.solids.size(); ++i) {
        const auto affinity = c.solid_affinity(at, i);
        if (solid && p.solids[i].name == e.name) {
            if (c.solids[i].column || b.solid_amounts[i] != 0 || !(std::abs(affinity) <= tolerance))
                return refuse(Event::InconsistentEventSide, "solid_not_at_exhaustion");
            selected = i;
        } else if (!c.solids[i].present && std::abs(affinity) <= tolerance)
            return refuse(Event::SimultaneousEvents, "simultaneous_events");
    }
    if (!selected || e.name.empty()) return refuse(Event::InconsistentEventSide, "boundary_identity");
    const auto k = *selected;
    if (solid) present.solids[k].amount = AmountSpec::free();
    else {
        present.phases[k].amount = AmountSpec::free();
        absent.phases.erase(absent.phases.begin() + k);
    }
    auto& active = entering ? e.after : e.before;
    auto& inactive = entering ? e.before : e.after;
    // Releasing the pinned amount at fixed T,P can exceed the balance rank.
    // Diagnose that degeneracy before compilation applies the phase rule.
    if (!solid && p.phases.size() > c.rank) return refuse(Event::SingularJacobian, "singular_jacobian");
    const auto match = [&](const BoundaryBranch& branch, const EquilibriumProblem& expected) {
        const auto& request = branch.declaration ? *branch.declaration : expected;
        if (request.discovery || request.phases.size() != expected.phases.size()) return false;
        for (std::size_t i = 0; i < request.phases.size(); ++i)
            if (request.phases[i].name != expected.phases[i].name) return false;
        try {
            return same_solved_problem(compile_problem(*pinned.model, request).problem, expected);
        } catch (const std::invalid_argument&) {
            return false;
        }
    };
    if (!match(active, present) || !match(inactive, absent))
        return refuse(Event::InconsistentEventSide, "inconsistent_event_side");
    if (!active.declaration) active.declaration = present;
    if (!inactive.declaration) inactive.declaration = absent;
    const auto values = c.evaluate_at(at).values;
    if (!(maximum_abs(values) <= tolerance))
        return refuse(Event::Unavailable, "defining_equations_not_satisfied");
    if (!solid) {
        // The incipient stationarity solution must be a distinct local minimum.
        const auto spectrum = helmholtz_spectrum(at.derivative[k], at.composition[k], p.phases[k].support);
        if (!(spectrum.values[0] > spectrum.band)) return refuse(Event::Unavailable, "unresolved_trial");
    }
    const auto n = b.coordinates.size();
    const Matrix j = matrix(c.jacobian_at(at), n, n);
    const EquilibratedFactor factor(j);
    if (factor.status() == Status::RankDeficient) return refuse(Event::SingularJacobian, "singular_jacobian");
    if (factor.status() != Status::Available) return refuse(Event::Unavailable, "nonfinite_jacobian");
    const auto uncertainty = c.row_uncertainty(at);
    if (!uncertainty.cause.empty()) return refuse(Event::Unavailable, uncertainty.cause);
    Vector floor = row_floor(j, physical_scale(c, at), uncertainty);
    try {
        RowSeriesErrors center;
        RowSeriesWorkspace workspace(at);
        c.row_series(workspace, {at.point}, Series(c.extended_control_width()), 0, false, false, {}, true, &center);
        if (!center.reference_cause.empty()) return refuse(Event::Unavailable, center.reference_cause);
        for (std::size_t r = 0; r < n; ++r) {
            if (!std::isfinite(center.rows[r].radius())) return refuse(Event::Unavailable, "nonfinite_row_error");
            floor[r] = std::max(floor[r], center.rows[r].radius());
        }
    } catch (const ReferenceUnavailable& failure) {
        return refuse(Event::Unavailable, failure.what());
    } catch (const AssociationJacobianFailure& failure) {
        return refuse(Event::Unavailable, failure.what());
    }
    const auto error = core::linear_error(j, vector(values), Matrix::Identity(n,n), floor, factor.row, factor.column, &factor.lu);
    if (!error.cause.empty()) return refuse(Event::Unavailable, error.cause);
    auto tp = compile_problem(*pinned.model, present);
    if (tp.B != c.B || tp.charge_row != c.charge_row || tp.n_feed != c.n_feed)
        return refuse(Event::Unavailable, "incompatible_boundary_chart");
    for (std::size_t i = 0; i < tp.solids.size(); ++i) tp.solids[i].present = c.solids[i].present;
    if (solid) tp.solids[k].present = true;
    const auto column = solid ? *tp.solids[k].column : *tp.shape[k].amount;
    // In this projection every chart Jacobian entry is zero or one.
    Series point = b.coordinates, u = coefficients(error.radius), external(tp.extended_control_width());
    if (!solid) {
        const auto released = c.primal_size - 1;
        external[p.pressure.free] = u[released];
        point.erase(point.begin() + released);
        u.erase(u.begin() + released);
    }
    point.insert(point.begin() + column, 0.);
    u.insert(u.begin() + column, 0.);
    const auto reads = observables.empty() ? std::vector<SolvedStateObservable>{{Kind::Temperature}} : observables;
    validate_request(tp, {reads, {e.path.direction}});
    std::vector<bool> sites;
    bool plane = false;
    for (const auto& o : reads) {
        if (o.kind == Kind::AssociationSiteFraction) sites.resize(tp.shape.size()), sites[o.phase] = true;
        plane |= o.kind == Kind::SpeciesStandardMinusPlane;
    }
    const Switch sw{solid, k, column};
    Limit on(tp, sw, true, point, vector(u), external, active, sites);
    if (solid) tp.solids[k].present = false;
    else {
        tp.shape[k].amount.reset();
        tp.problem.phases[k].amount = AmountSpec::pinned(0);
    }
    Limit off(std::move(tp), sw, false, point, vector(u), external, inactive, sites);
    for (auto* side : {&on, &off}) {
        side->center.plane = plane;
        side->evaluate(e.path, side->branch.indicator, reads, true);
    }
    const auto& left = e.before.indicator;
    const auto& right = e.after.indicator;
    const bool before = left.resolved() && *left.slope < 0;
    const bool after = right.resolved() && *right.slope > 0;
    if (!before || e.side == BoundarySide::After || observables.empty()) e.before.actions.reset();
    if (!after || e.side == BoundarySide::Before || observables.empty()) e.after.actions.reset();
    if (output.location) {
        auto& l = *output.location;
        off.evaluate(l.lambda, l.denominator, {{Kind::Temperature}}, false);
        off.evaluate(l.theta, l.numerator, {{Kind::Temperature}}, false);
    }
    for (const auto& side : {left, right}) {
        if (side.status == Status::RankDeficient) return refuse(Event::SingularJacobian, "singular_jacobian");
        if (side.status != Status::Available) return refuse(Event::Unavailable, side.cause.empty() ? solved_state_status_name(side.status) : side.cause);
    }
    if (!left.resolved() || !right.resolved()) return refuse(Event::GrazingEvent, "grazing_event");
    if (!before || !after) return refuse(Event::InconsistentEventSide, "inconsistent_event_side");
    e.status = Event::Transverse;
    e.cause.clear();
    if (output.location) {
        auto& l = *output.location;
        if (l.denominator.resolved() && l.numerator.status == Status::Available) {
            const double value = -*l.numerator.slope / *l.denominator.slope;
            if (std::isfinite(value)) l.action = value;
        }
    }
    return output;
}

}  // namespace epcsaft::equilibrium
