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

struct Motion {
    double t, p, ut, up;
    explicit Motion(const BoundaryPath& path)
        : t(path.direction.temperature_k), p(path.direction.pressure_pa),
          ut(path.uncertainty ? path.uncertainty->temperature_k : 0),
          up(path.uncertainty ? path.uncertainty->pressure_pa : 0) {}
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
    enum class Slope { Locator, Arclength, External };
    Status estimate(const BoundaryPath& path, const Series& tangent, const Series& du, BoundaryIndicator& result, Slope basis) {
        const bool normalize = basis == Slope::Arclength;
        const auto& c = system;
        const auto& at = center.at;
        const auto n = tangent.size(), m = controls.size();
        const auto& j = center.jacobian;
        const auto& f = *center.factor;
        const auto d = Direction(c, at, path.direction).control;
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
        if (basis != Slope::Locator) {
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
        Vector wt = weight.cwiseProduct(t), wd = external.cwiseProduct(vector(d));
        const double length = std::sqrt(wt.squaredNorm() + wd.squaredNorm());
        if (length > 0 && std::isfinite(length) && std::isfinite(1 / length)) branch.path_rate = 1 / length;
        else if (normalize) return Status::RankDeficient;
        // A pure source motion may leave every physical coordinate stationary.
        // Its external slope and error do not differentiate the length metric.
        if (!normalize) {
            wt.setZero();
            wd.setZero();
        }
        const double speed = normalize ? 1 / length : 1;
        result.slope = raw * speed;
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
        const auto state_scale = physical_scale(c, at);
        // N scales every amount and feed rate, and the present indicator.
        double inventory = wd.segment(2, c.n_feed.size()).squaredNorm();
        for (const auto& phase : c.shape) if (phase.amount) inventory += wt[*phase.amount] * wt[*phase.amount];
        for (const auto& solid : c.solids) if (solid.column) inventory += wt[*solid.column] * wt[*solid.column];
        for (std::size_t k = 0; k < n + m; ++k) {
            const double u = k < n ? radius[k] : controls[k - n];
            if (!u) continue;
            Series plus = tangent, minus = tangent, a = d, b = d;
            const double delta = k < n ? state_scale[k] : k == n ? at.temperature : k == n+1 ? at.pressure : c.feed_total;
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
            const double metric = k < n ? 0 : k < n+2 ? scale * wd[k-n] * wd[k-n] * external[k-n]
                                                       : scale * inventory / c.feed_total;
            const double amount = present && k >= n+2 ? raw / c.feed_total : 0;
            direct_error += u * (std::abs(mixed + metric - amount) + RowError::gamma(5) *
                ((std::abs(a2) + std::abs(b2)) / std::abs(2 * delta * unit) + std::abs(metric) + std::abs(amount)));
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

    // Before moves against the path. Both signs must be admissible for a
    // location partial, including when a center interval touches an endpoint.
    std::string source_bound(Motion d, BoundarySide side, const std::vector<SolvedStateObservable>& reads) const {
        const auto outward = [side](double rate, double error) {
            return (side == BoundarySide::Both ? std::abs(rate) : side == BoundarySide::Before ? -rate : rate) + error > 0;
        };
        const auto& at = center.at;
        for (std::size_t i = 0; i < system.solids.size(); ++i) {
            if (!system.solids[i].present && !(change.solid && change.ordinal == i) &&
                std::none_of(reads.begin(), reads.end(), [i](const auto& o) {
                    return o.kind == Kind::SolidSaturationIndex && o.phase == i;
                })) continue;
            const auto& solid = system.problem.solids[i];
            if (solid.correlation) {
                const auto& law = *solid.correlation;
                if (at.temperature - controls[0] <= law.temperature_min && outward(-d.t, d.ut))
                    return "solid " + solid.name + ": temperature_min";
                if (at.temperature + controls[0] >= law.temperature_max && outward(d.t, d.ut))
                    return "solid " + solid.name + ": temperature_max";
            }
            if (solid.pressure_min_pa && at.pressure - controls[1] <= *solid.pressure_min_pa && outward(-d.p, d.up))
                return "solid " + solid.name + ": pressure_min_pa";
            if (solid.pressure_max_pa && at.pressure + controls[1] >= *solid.pressure_max_pa && outward(d.p, d.up))
                return "solid " + solid.name + ": pressure_max_pa";
        }
        return {};
    }

    void evaluate(const BoundaryPath& path, BoundaryIndicator& result,
                  const std::vector<SolvedStateObservable>& reads, BoundarySide side) {
        result.quantity = quantity;
        result.value = branch.indicator.value;
        const bool normalize = side != BoundarySide::Both;
        Series du(controls.size());
        if (path.uncertainty) {
            validate_direction(system, *path.uncertainty, 1);
            du = Direction(system, center.at, *path.uncertainty).control;
            if (vector(du).minCoeff() < 0) throw std::invalid_argument("negative path uncertainty");
        }
        result.cause = source_bound(Motion(path), side, reads);
        if (!result.cause.empty()) {
            result.status = Status::OutsideInterval;
            return;
        }
        try {
            auto action = limit_action(system, center, {reads, {path.direction}});
            result.status = action.status;
            result.cause = std::move(action.cause);
            if (result.status == Status::Available) result.status = estimate(path, action.tangent, du, result,
                normalize ? Slope::Arclength : Slope::Locator);
            if (result.status != Status::Available) {
                if (result.cause.empty()) result.cause = solved_state_status_name(result.status);
                return;
            }
            if (!normalize) return;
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
    e.before.actions.reset();
    e.after.actions.reset();
    if (output.location) {
        auto& l = *output.location;
        if (l.coordinate.empty()) throw std::invalid_argument("event location needs a named coordinate");
        l.denominator = l.numerator = {};
        l.action.reset();
        l.cause.clear();
    }
    // Selectors refer to the pinned declaration even when no adjacent chart is available.
    auto reads = observables;
    if (pinned.model) validate_selectors(pinned, reads);
    // A local crossing cannot overturn a driver's refusal of an adjacent state.
    if (e.status != Event::Supplied && e.status != Event::Located && e.status != Event::Transverse)
        return output;
    e.center_radii.reset();
    for (auto* side : {&e.before, &e.after}) {
        side->indicator = {};
        side->path_rate.reset();
    }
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
    const bool border = solid && !e.locator_radii;
    if (border && !e.locator) return refuse(Event::Unavailable, "missing_solid_locator");
    const auto size = n + border;
    Matrix j = Matrix::Zero(size, size);
    j.topLeftCorner(n,n) = matrix(c.jacobian_at(at), n, n);
    Vector residual(size), scales(size), floor;
    residual.head(n) = vector(values);
    scales.head(n) = physical_scale(c, at);
    auto uncertainty = c.row_uncertainty(at);
    if (!uncertainty.cause.empty()) return refuse(Event::Unavailable, uncertainty.cause);
    Series external(c.extended_control_width());
    if (e.locator_radii || border) {
        const auto& controls = border ? *e.locator : *e.locator_radii;
        const auto& feed = controls.feed_amounts_mol;
        if (!feed.empty() && feed.size() != c.n_feed.size()) return refuse(Event::Unavailable, "locator_feed_width");
        external[0] = controls.temperature_k;
        external[1] = controls.pressure_pa;
        std::copy(feed.begin(), feed.end(), external.begin()+2);
        if (!all_numeric(external) || (!border && vector(external).minCoeff() < 0))
            return refuse(Event::Unavailable, "invalid_locator_controls");
        if (border) {
            const auto& charge = c.model->parameters().charge_number;
            if (!feed.empty() && !exact_zero_dot(Series(charge.begin(), charge.end()), feed))
                return refuse(Event::Unavailable, "charged_solid_locator");
            const auto support = c.feed_support_status(external);
            if (support != PropertyActionStatus::Available)
                return refuse(Event::Unavailable, solved_state_status_name(solved_state_status(support)));
        }
    }
    try {
        RowSeriesErrors center;
        if (border) center.projected_solid = k;
        RowSeriesWorkspace workspace(at);
        const Series zero(n), fixed(external.size());
        const auto origin = c.row_series(workspace, {at.point}, fixed, 0, false, false, {}, true, &center);
        if (origin.energy != PropertyActionStatus::Available)
            return refuse(Event::Unavailable, solved_state_status_name(solved_state_status(origin.energy)));
        if (!center.reference_cause.empty()) return refuse(Event::Unavailable, center.reference_cause);
        if (border) {
            // F(y,a) = 0, A(y,a)/RT = 0. The pinned amount is never a variable.
            // Scale the locator in its own units by a unit relative T, P or feed change.
            const double rate = std::max({std::abs(external[0])/at.temperature, std::abs(external[1])/at.pressure,
                                          norm(vector(external).segment(2, c.n_feed.size()))/c.feed_total});
            if (!(rate > 0 && std::isfinite(rate) && std::isfinite(1/rate))) return refuse(Event::Unavailable, "invalid_solid_locator");
            scales[n] = 1/rate;
            const auto col = c.row_series(workspace, {at.point, zero}, external, 1);
            if (col.energy != PropertyActionStatus::Available)
                return refuse(Event::Unavailable, solved_state_status_name(solved_state_status(col.energy)));
            j.col(n).head(n) = vector(col.rows[1]);
            j.row(n).segment(c.primal_size, c.rank) = vector(c.solids[k].balance).transpose();
            j(n,n) = col.solid_affinity[k][1];
            residual[n] = c.solid_affinity(at,k);
            const auto& affinity = center.solid_affinity[k];
            uncertainty.terms.push_back(affinity.magnitude);
            uncertainty.inner.push_back(affinity.inner);
            center.rows.push_back(affinity);
        }
        floor = row_floor(j, scales, uncertainty);
        for (std::size_t r = 0; r < size; ++r) {
            if (!std::isfinite(center.rows[r].radius())) return refuse(Event::Unavailable, "nonfinite_row_error");
            floor[r] = std::max(floor[r], center.rows[r].radius());
        }
        if (!border) for (std::size_t i = 0; i < 2 + c.n_feed.size(); ++i) {
            if (!external[i] || (i == 0 && p.temperature.free) || (i == 1 && p.pressure.free)) continue;
            Series unit(external.size());
            unit[i] = 1;
            const auto col = c.row_series(workspace, {at.point, zero}, unit, 1);
            if (col.energy != PropertyActionStatus::Available)
                return refuse(Event::Unavailable, solved_state_status_name(solved_state_status(col.energy)));
            floor += vector(col.rows[1]).cwiseAbs() * external[i];
        }
    } catch (const ReferenceUnavailable& failure) {
        return refuse(Event::Unavailable, failure.what());
    } catch (const AssociationJacobianFailure& failure) {
        return refuse(Event::Unavailable, failure.what());
    }
    const EquilibratedFactor factor(j);
    if (factor.status() == Status::RankDeficient) return refuse(Event::SingularJacobian, "singular_jacobian");
    if (factor.status() != Status::Available) return refuse(Event::Unavailable, "nonfinite_jacobian");
    const auto error = core::linear_error(j, residual, Matrix::Identity(size,size), floor, factor.row, factor.column, &factor.lu);
    if (!error.cause.empty()) return refuse(Event::Unavailable, error.cause);
    if (border) for (auto& x : external) x = std::abs(x) * error.radius[n];
    auto tp = compile_problem(*pinned.model, present);
    if (tp.B != c.B || tp.charge_row != c.charge_row || tp.n_feed != c.n_feed)
        return refuse(Event::Unavailable, "incompatible_boundary_chart");
    for (std::size_t i = 0; i < tp.solids.size(); ++i) tp.solids[i].present = c.solids[i].present;
    if (solid) tp.solids[k].present = true;
    const auto column = solid ? *tp.solids[k].column : *tp.shape[k].amount;
    // In this projection every chart Jacobian entry is zero or one.
    Series point = b.coordinates, u = coefficients(error.radius.head(n));
    if (!solid) {
        const auto released = c.primal_size - 1;
        auto& intensive = external[p.pressure.free];
        intensive = std::max(intensive, u[released]);
        point.erase(point.begin() + released);
        u.erase(u.begin() + released);
    }
    if (!all_numeric(external)) return refuse(Event::Unavailable, "nonfinite_locator_radius");
    e.center_radii = BoundaryControls{external[0], external[1], Series(external.begin()+2, external.begin()+2+c.n_feed.size())};
    point.insert(point.begin() + column, 0.);
    u.insert(u.begin() + column, 0.);
    validate_observable_chart(tp, reads, 1);
    validate_direction(tp, e.path.direction, 1);
    if (output.location) {
        validate_direction(tp, output.location->lambda.direction, 1);
        validate_direction(tp, output.location->theta.direction, 1);
    }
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
        side->evaluate(e.path, side->branch.indicator, reads,
                       &side->branch == &e.before ? BoundarySide::Before : BoundarySide::After);
    }
    const auto& left = e.before.indicator;
    const auto& right = e.after.indicator;
    const bool before = left.resolved() && *left.slope < 0;
    const bool after = right.resolved() && *right.slope > 0;
    if (!before || e.side == BoundarySide::After || observables.empty()) e.before.actions.reset();
    if (!after || e.side == BoundarySide::Before || observables.empty()) e.after.actions.reset();
    if (output.location) {
        auto& l = *output.location;
        off.evaluate(l.lambda, l.denominator, {}, BoundarySide::Both);
        off.evaluate(l.theta, l.numerator, {}, BoundarySide::Both);
        if (l.denominator.status != Status::Available) l.cause = l.denominator.cause;
        else if (l.numerator.status != Status::Available) l.cause = l.numerator.cause;
        else if (!l.denominator.resolved()) l.cause = "grazing_location";
    }
    for (const auto& side : {left, right}) {
        if (side.status == Status::OutsideInterval) return refuse(Event::InconsistentEventSide, side.cause);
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
            if (!std::isfinite(value)) l.cause = "nonfinite_location";
            else {
                const double error = (*l.numerator.error + std::abs(value) * *l.denominator.error) /
                                     (std::abs(*l.denominator.slope) - *l.denominator.error);
                Motion combined(l.theta);
                const Motion lever(l.lambda);
                combined.t += value * lever.t;
                combined.p += value * lever.p;
                combined.ut += std::abs(value)*lever.ut + error*(std::abs(lever.t)+lever.ut);
                combined.up += std::abs(value)*lever.up + error*(std::abs(lever.p)+lever.up);
                if (!std::isfinite(combined.t) || !std::isfinite(combined.p) ||
                    !std::isfinite(combined.ut) || !std::isfinite(combined.up)) l.cause = "nonfinite_location";
                else l.cause = off.source_bound(combined, BoundarySide::Both, {});
                if (l.cause.empty()) l.action = value;
            }
        }
    }
    return output;
}

namespace {
using namespace action_detail;

// Enumerate supported vertices of the reduced Gibbs complementarity problem.
// A dependent column cannot extend an independent support. Its circuit can
// still give an unbounded nonnegative ray, including the zero-matrix case.
SolidBoundarySide incident_sides(const Vector& h, const Matrix& m, const Matrix* inventory = nullptr) {
    SolidBoundarySide out;
    const auto n = h.size();
    const double eps = policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value;
    std::vector<std::size_t> active;
    std::vector<Vector> rays;
    const auto visit = [&](auto&& self, Eigen::Index next) -> void {
        if (core::CalculationWork::stop_at("solid incident support")) {
            out.complete = false;
            out.cause = "solid_support_budget_exhausted";
            return;
        }
        core::CalculationWork::equilibrium_entry();
        Vector u = Vector::Zero(n);
        double backward = 0;
        bool regular = true;
        if (!active.empty()) {
            const Matrix block = m(active, active);
            const EquilibratedFactor factor(block);
            const bool dependent = inventory &&
                EquilibratedFactor((*inventory)(Eigen::all, active)).lu.rank() < block.cols();
            regular = !dependent && factor.status() == Status::Available;
            if (!regular) {
                const EquilibratedFactor full(m(Eigen::all, active));
                if (full.lu.dimensionOfKernel() == 1) {
                    Vector ray = Vector::Zero(n);
                    ray(active) = full.column.cwiseProduct(full.lu.kernel().col(0));
                    if (ray.maxCoeff() <= 0) ray *= -1;
                    if (ray.minCoeff() >= 0 && norm(m * ray) <= eps * matrix_norm(m) * norm(ray)) rays.push_back(ray);
                }
                if (dependent || full.lu.rank() < full.scaled.cols()) return;
            } else {
                const Vector rhs = -h(active);
                const Vector x = factor.solve_scaled(factor.row.cwiseProduct(rhs));
                const Vector scaled_rhs = factor.row.cwiseProduct(rhs);
                backward = factor.error(core::compensated_defect(factor.scaled, x, scaled_rhs), x, scaled_rhs);
                u(active) = factor.column.cwiseProduct(x);
                if (!u.allFinite() || !(backward <= eps)) {
                    out.complete = false;
                    out.cause = "unresolved_reduced_solve";
                    return;
                }
                // A zero basic entry belongs to the smaller support.
                regular = u(active).minCoeff() > 0;
            }
        }
        if (regular) {
            const Vector d = h + m * u;
            const Vector scale = h.cwiseAbs() + m.cwiseAbs() * u.cwiseAbs();
            bool feasible = d.allFinite(), grazing = false;
            for (Eigen::Index i = 0; i < n; ++i) {
                const double band = eps * scale[i];
                if (u[i] > 0) feasible &= std::abs(d[i]) <= band;
                else {
                    feasible &= d[i] >= -band;
                    grazing |= std::abs(d[i]) <= band;
                }
            }
            if (feasible) {
                SolidBoundaryBranch branch;
                branch.entering = active;
                branch.rank = active.size();
                branch.amount_slopes = coefficients(u);
                branch.dual_slopes = coefficients(d);
                branch.backward_error = backward;
                branch.degenerate = grazing;
                out.degenerate |= grazing;
                out.branches.push_back(std::move(branch));
            }
        }
        for (Eigen::Index i = next; i < n; ++i) {
            active.push_back(i);
            self(self, i + 1);
            active.pop_back();
            if (core::CalculationWork::stopped()) return;
        }
    };
    visit(visit, 0);
    // Equal duals define one convex face. Differences of feasible vertices
    // and compatible recession rays span its affine hull. The orthogonal
    // complement gives precisely the identifiable linear totals.
    std::vector<bool> grouped(out.branches.size());
    for (std::size_t i = 0; i < out.branches.size(); ++i) if (!grouped[i]) {
        const auto base = vector(out.branches[i].amount_slopes);
        const auto d = vector(out.branches[i].dual_slopes);
        SolidSolutionFamily family;
        family.vertices.push_back(i);
        Matrix directions(n, 0);
        const auto append = [&](const Vector& v) {
            const auto width = directions.cols();
            directions.conservativeResize(n, width + 1);
            directions.col(width) = v;
            if (directions.fullPivLu().rank() <= width) directions.conservativeResize(n, width);
            else family.null_space.push_back(coefficients(v));
        };
        for (std::size_t j = i + 1; j < out.branches.size(); ++j) {
            const Vector delta = vector(out.branches[j].amount_slopes) - base;
            if (norm(m * delta) > eps * matrix_norm(m) * norm(delta)) continue;
            grouped[j] = true;
            family.vertices.push_back(j);
            append(delta);
        }
        if (!rays.empty()) {
            // Each coordinate a ray can increase must have zero dual slack
            // on the same componentwise scale used to admit the vertex.
            const Vector scale = h.cwiseAbs() + m.cwiseAbs() * base.cwiseAbs();
            for (const auto& ray : rays) {
                bool compatible = true;
                for (Eigen::Index j = 0; j < n; ++j)
                    if (ray[j] > 0 && std::abs(d[j]) > eps * scale[j]) compatible = false;
                if (compatible) append(ray);
            }
        }
        if (directions.cols()) {
            const auto lu = directions.transpose().eval().fullPivLu();
            if (lu.dimensionOfKernel()) {
                const Matrix invariants = lu.kernel();
                for (Eigen::Index j = 0; j < invariants.cols(); ++j) {
                    family.invariants.push_back(coefficients(invariants.col(j)));
                    family.totals.push_back(invariants.col(j).dot(base));
                }
            }
            out.families.push_back(std::move(family));
        }
    }
    out.nonunique = out.branches.size() > 1 || !out.families.empty();
    out.degenerate |= !out.families.empty();
    if (out.branches.empty() && out.cause.empty()) out.cause = "no_feasible_incident_branch";
    return out;
}
}  // namespace

SolidBoundarySide solid_lcp(const std::vector<double>& h, const std::vector<std::vector<double>>& m) {
    core::Scope scope("solid_lcp");
    if (h.empty() || m.size() != h.size() || !all_numeric(h)) throw std::invalid_argument("invalid solid LCP forcing");
    Eigen::MatrixXd a(h.size(), h.size());
    for (std::size_t i = 0; i < h.size(); ++i) {
        if (m[i].size() != h.size() || !all_numeric(m[i])) throw std::invalid_argument("invalid solid LCP matrix");
        a.row(i) = action_detail::vector(m[i]).transpose();
    }
    return incident_sides(action_detail::vector(h), a);
}

SolidBoundaryActions solid_boundary_actions(const CompiledSystem& pinned, const EquilibriumResult& b,
    const std::vector<std::string>& weak, const BoundaryPath& path, std::vector<SolvedStateObservable> reads,
    const std::vector<BoundaryControls>& locators, const std::optional<BoundaryControls>& radii) {
    using namespace action_detail;
    core::Scope scope("solid_boundary_actions");
    SolidBoundaryActions out;
    out.boundary = b;
    out.weak_solid_names = weak;
    out.feed_scale = pinned.feed_total;
    const auto refuse = [&](std::string cause, Event status = Event::Unavailable) {
        out.status = status;
        out.cause = std::move(cause);
        return std::move(out);
    };
    if (!pinned.model || !b.has_state() || !same_result_origin(pinned, b) ||
        b.coordinates.size() != pinned.unknown_count() || !all_numeric(b.coordinates))
        return refuse("central_solve_unavailable");
    auto p = pinned.problem;
    if (pinned.free_intensive_count || pinned.pinned_count || pinned.has_caloric_condition() || p.volume_m3 ||
        p.critical || p.spinodal || p.azeotrope || p.envelope || p.loading || p.prescribed_liquid_composition ||
        p.discovery || !b.held_species.empty() || !pinned.conserved_traces.empty())
        return refuse("unsupported_boundary_chart");
    if (check_topology(pinned, b.coordinates).event != TopologyEvent::None)
        return refuse("simultaneous_fluid_event", Event::SimultaneousEvents);
    validate_selectors(pinned, reads);
    validate_direction(pinned, path.direction, 1);
    validate_observable_chart(pinned, reads, 1);
    const double tolerance = std::min(p.solver_options.value(policy::row), policy::EQUILIBRIUM_ROW_RESIDUAL.value);
    const auto c = classify_result(pinned, b);
    const auto at = c.prepare(b.coordinates);
    if (at.amount != b.amounts || at.temperature != *b.temperature || at.pressure != *b.pressure ||
        b.solid_amounts.size() != c.solids.size() || !(maximum_abs(c.evaluate_at(at).values) <= tolerance))
        return refuse("boundary_state");
    const auto count = weak.size();
    if (!count || (radii && !locators.empty())) return refuse("invalid_solid_locator");
    std::vector<std::size_t> ids, independent;
    Matrix inventory(c.rank, count);
    for (std::size_t s = 0; s < c.solids.size(); ++s) {
        const auto& solid = c.solids[s];
        const auto affinity = c.solid_affinity(at, s);
        if (ids.size() < count && p.solids[s].name == weak[ids.size()]) {
            if (solid.column || b.solid_amounts[s] != 0 || !(std::abs(affinity) <= tolerance))
                return refuse("solid_not_at_exhaustion", Event::InconsistentEventSide);
            p.solids[s].amount = AmountSpec::free();
            inventory.col(ids.size()) = vector(solid.balance);
            ids.push_back(s);
        } else if (!solid.present && !(affinity < -tolerance))
            return refuse("unlisted_weak_solid", Event::SimultaneousEvents);
    }
    if (ids.size() != count) return refuse("boundary_identity");
    auto tp = compile_problem(*pinned.model, p);
    if (tp.B != c.B || tp.charge_row != c.charge_row || tp.n_feed != c.n_feed)
        return refuse("incompatible_boundary_chart");
    for (std::size_t s = 0; s < tp.solids.size(); ++s) tp.solids[s].present = c.solids[s].present;
    Series point = b.coordinates;
    for (auto s : ids) point.insert(point.begin() + *tp.solids[s].column, 0);
    const auto n = point.size(), width = tp.extended_control_width();
    Series external(width), zero(n), fixed(width), du(width);
    std::vector<bool> sites;
    bool plane = false;
    for (const auto& o : reads) {
        if (o.kind == Kind::AssociationSiteFraction) sites.resize(tp.shape.size()), sites[o.phase] = true;
        plane |= o.kind == Kind::SpeciesStandardMinusPlane;
    }
    const Switch first{true, ids.front(), *tp.solids[ids.front()].column};
    BoundaryBranch scratch;
    Limit off(tp, first, false, point, Vector::Zero(n), external, scratch, sites);
    auto& center = off.center;
    center.plane = plane;
    if (center.gate != Status::Available) return refuse("defining_equations_not_satisfied");
    if (center.factor->status() != Status::Available) return refuse("singular_jacobian", Event::SingularJacobian);
    if (path.uncertainty) {
        validate_direction(tp, *path.uncertainty, 1);
        du = Direction(tp, center.at, *path.uncertainty).control;
        if (vector(du).minCoeff() < 0) return refuse("negative_path_uncertainty");
    }
    try {
        // Eq. 3.62. Count independent saturation equalities on the inactive
        // chart over T, P and neutral feed motions, including the liquid response.
        // Equal inventory columns need not have equal thermal or pressure slopes.
        if (!radii) {
            if (count == 1) independent.push_back(0);
            else {
                const auto& charge = tp.model->parameters().charge_number;
                const auto pivot = std::find_if(charge.begin(), charge.end(), [](auto z) { return z != 0; });
                // Scalar K admits a fixed-T chart only. A requested thermal
                // path or locator must still pass the row-series slope check.
                const bool thermal = path.direction.temperature_k != 0 ||
                    std::any_of(locators.begin(), locators.end(), [](const auto& q) { return q.temperature_k != 0; }) ||
                    std::all_of(tp.solids.begin(), tp.solids.end(), [](const auto& s) { return s.log_k_slope.has_value(); });
                Matrix events = Matrix::Zero(count, 2 + tp.n_feed.size());
                for (std::size_t k = thermal ? 0 : 1; k < 2 + tp.n_feed.size(); ++k) {
                    Series q(width);
                    q[k] = k == 0 ? at.temperature : k == 1 ? at.pressure : tp.feed_total;
                    if (k >= 2 && pivot != charge.end())
                        q[2 + (pivot - charge.begin())] -= q[k] * charge[k-2] / *pivot;
                    const auto col = center.series(tp, {point, zero}, q);
                    if (col.energy != PropertyActionStatus::Available) return refuse("locator_action_unavailable");
                    const Vector dw = center.factor->solve(-vector(col.rows[1]));
                    events.col(k) = inventory.transpose() * dw.segment(tp.primal_size, tp.rank);
                    for (std::size_t i = 0; i < count; ++i) events(i,k) += col.solid_affinity[ids[i]][1];
                }
                if (!events.allFinite()) return refuse("locator_action_unavailable");
                const auto rank = events.transpose().eval().fullPivLu();
                for (Eigen::Index i = 0; i < rank.rank(); ++i) independent.push_back(rank.permutationQ().indices()[i]);
            }
            if (independent.empty() || locators.size() != independent.size()) return refuse("missing_independent_solid_locators");
        }
        const auto borders = independent.size(), size = n + borders;
        // The inactive chart has one extra identity row per weak amount.
        // Border it with an independent affinity equation per locator.
        Matrix j = Matrix::Zero(size, size);
        j.topLeftCorner(n,n) = center.jacobian;
        Vector residual(size), scales(size);
        residual.head(n) = vector(tp.evaluate_at(center.at).values);
        scales.head(n) = physical_scale(tp, center.at);
        auto uncertainty = tp.row_uncertainty(center.at);
        if (!uncertainty.cause.empty()) return refuse(uncertainty.cause);
        Matrix controls = Matrix::Zero(width, borders);
        const auto control = [&](const BoundaryControls& q) {
            Series a(width);
            if (!q.feed_amounts_mol.empty() && q.feed_amounts_mol.size() != tp.n_feed.size())
                throw std::invalid_argument("locator feed width");
            a[0] = q.temperature_k;
            a[1] = q.pressure_pa;
            std::copy(q.feed_amounts_mol.begin(), q.feed_amounts_mol.end(), a.begin()+2);
            if (!all_numeric(a)) throw std::invalid_argument("nonfinite solid locator");
            return a;
        };
        for (std::size_t i = 0; i < borders; ++i) {
            auto a = control(locators[i]);
            const auto& z = tp.model->parameters().charge_number;
            if ((!z.empty() && !exact_zero_dot(Series(z.begin(), z.end()), Series(a.begin()+2, a.begin()+2+tp.n_feed.size()))) ||
                tp.feed_support_status(a) != PropertyActionStatus::Available) return refuse("invalid_solid_locator");
            const double rate = std::max({std::abs(a[0])/at.temperature, std::abs(a[1])/at.pressure,
                                          norm(vector(a).segment(2,tp.n_feed.size()))/tp.feed_total});
            if (!(rate > 0 && std::isfinite(1/rate))) return refuse("invalid_solid_locator");
            scales[n+i] = 1/rate;
            controls.col(i) = vector(a);
            const auto col = center.series(tp, {point, zero}, a);
            if (col.energy != PropertyActionStatus::Available) return refuse("locator_action_unavailable");
            j.col(n+i).head(n) = vector(col.rows[1]);
            for (std::size_t k = 0; k < borders; ++k)
                j(n+k,n+i) = col.solid_affinity[ids[independent[k]]][1];
        }
        Vector arithmetic(size);
        for (std::size_t i = 0; i < std::max<std::size_t>(1, borders); ++i) {
            RowSeriesErrors budget;
            if (borders) budget.projected_solid = ids[independent[i]];
            const auto origin = center.series(tp, {point}, fixed, false, {}, &budget);
            if (!budget.reference_cause.empty()) return refuse(budget.reference_cause);
            if (origin.energy != PropertyActionStatus::Available) return refuse("center_error_unavailable");
            for (std::size_t r = 0; r < n; ++r) arithmetic[r] = budget.rows[r].radius();
            if (borders) {
                const auto s = *budget.projected_solid;
                j.row(n+i).segment(tp.primal_size,tp.rank) = vector(tp.solids[s].balance).transpose();
                residual[n+i] = tp.solid_affinity(center.at,s);
                const auto& error = budget.solid_affinity[s];
                uncertainty.terms.push_back(error.magnitude);
                uncertainty.inner.push_back(error.inner);
                arithmetic[n+i] = error.radius();
            }
        }
        Vector floor = row_floor(j, scales, uncertainty).cwiseMax(arithmetic);
        if (radii) {
            external = control(*radii);
            if (vector(external).minCoeff() < 0) return refuse("negative_locator_radius");
            for (std::size_t i = 0; i < width; ++i) if (external[i]) {
                Series unit(width);
                unit[i] = 1;
                const auto col = center.series(tp, {point, zero}, unit);
                if (col.energy != PropertyActionStatus::Available) return refuse("locator_action_unavailable");
                floor += vector(col.rows[1]).cwiseAbs() * external[i];
            }
        }
        const EquilibratedFactor bordered(j);
        if (bordered.status() != Status::Available) return refuse("singular_locator", Event::SingularJacobian);
        const auto error = core::linear_error(j, residual, Matrix::Identity(size,size), floor,
                                               bordered.row, bordered.column, &bordered.lu);
        if (!error.cause.empty()) return refuse(error.cause);
        if (borders) external = coefficients(controls.cwiseAbs() * error.radius.tail(borders));
        out.center_radii = BoundaryControls{external[0], external[1], Series(external.begin()+2, external.begin()+2+tp.n_feed.size())};
        const auto action = limit_action(tp, center, {{}, {path.direction}});
        if (action.status != Status::Available) return refuse(solved_state_status_name(action.status));
        const auto drive = Direction(tp, center.at, path.direction).control;
        const auto response = center.series(tp, {point, action.tangent}, drive);
        if (response.energy != PropertyActionStatus::Available) return refuse("forcing_unavailable");
        Matrix m(count,count), tangents(n,count);
        for (std::size_t i = 0; i < count; ++i) {
            out.forcing_h.push_back(-response.solid_affinity[ids[i]][1]);
            Vector rhs = Vector::Zero(n);
            for (std::size_t r = 0; r < n; ++r)
                if (tp.rows[r].kind == RowKind::SolidAffinity && tp.rows[r].index == ids[i]) rhs[r] = tp.feed_total;
            tangents.col(i) = center.factor->solve(rhs);
            const auto col = center.series(tp, {point, coefficients(tangents.col(i))}, fixed);
            if (col.energy != PropertyActionStatus::Available) return refuse("reduced_matrix_unavailable");
            for (std::size_t k = 0; k < count; ++k) m(k,i) = -col.solid_affinity[ids[k]][1];
        }
        if (!m.allFinite() || !all_numeric(out.forcing_h)) return refuse("nonfinite_reduced_system");
        for (std::size_t i = 0; i < count; ++i) out.reduced_matrix_m.push_back(coefficients(m.row(i).transpose()));
        const auto side = [&](double sign, BoundarySide which) {
            auto answer = incident_sides(sign * vector(out.forcing_h), m, &inventory);
            for (auto& family : answer.families) for (auto& t : family.totals) t *= sign;
            for (auto& branch : answer.branches) {
                for (auto& u : branch.amount_slopes) u *= sign;
                for (auto& d : branch.dual_slopes) d *= sign;
                auto chart = tp;
                for (auto i : branch.entering) {
                    branch.entering_names.push_back(weak[i]);
                    chart.solids[ids[i]].present = true;
                }
                BoundaryBranch work;
                Limit limit(chart, first, chart.solids[first.ordinal].present, point, error.radius.head(n), external, work, sites);
                limit.center.plane = plane;
                const auto result = limit_action(chart, limit.center, {reads, {path.direction}});
                if (result.status != Status::Available) branch.cause = solved_state_status_name(result.status);
                else {
                    const Vector expected = vector(action.tangent) + tangents * vector(branch.amount_slopes);
                    const double scale = norm(vector(action.tangent)) + norm(tangents.cwiseAbs() * vector(branch.amount_slopes).cwiseAbs());
                    if (!(norm(vector(result.tangent)-expected) <= policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value * scale))
                        branch.cause = "inconsistent_reconstructed_tangent";
                    for (std::size_t i = 0; i < count && branch.cause.empty(); ++i) {
                        const auto s = ids[i];
                        limit.change = {true, s, *chart.solids[s].column};
                        limit.present = chart.solids[s].present;
                        limit.quantity = limit.present ? BoundaryQuantity::SolidAmountFraction : BoundaryQuantity::NegativeSaturationIndex;
                        branch.cause = limit.source_bound(Motion(path), which, reads);
                        if (!branch.cause.empty()) break;
                        BoundaryIndicator indicator;
                        const auto status = limit.estimate(path, result.tangent, du, indicator, Limit::Slope::External);
                        if (status != Status::Available) {
                            branch.cause = solved_state_status_name(status);
                            break;
                        }
                        branch.path_rate = work.path_rate;
                        const double unit = limit.present ? 1 : std::log(10.);
                        const double slope = *indicator.slope * unit;
                        const double predicted = limit.present ? branch.amount_slopes[i] : branch.dual_slopes[i];
                        const double radius = *indicator.error * unit;
                        branch.slope_errors.push_back(radius);
                        if (std::abs(slope - predicted) > radius + policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value * std::abs(predicted))
                            branch.cause = "inconsistent_incident_slope";
                        if (!(sign * slope > radius)) branch.degenerate = answer.degenerate = true;
                    }
                    if (branch.cause.empty() && !reads.empty()) branch.actions = result.batch;
                }
                if (!branch.cause.empty()) {
                    answer.complete = false;
                    answer.cause = branch.cause;
                }
            }
            return answer;
        };
        out.before = side(-1, BoundarySide::Before);
        out.after = side(1, BoundarySide::After);
        for (const auto* answer : {&out.before, &out.after})
            if (!answer->cause.empty()) return refuse(answer->cause);
        if (out.before.nonunique || out.after.nonunique) return refuse("nonunique_incident_derivatives", Event::SimultaneousEvents);
        if (out.before.degenerate || out.after.degenerate) return refuse("grazing_event", Event::GrazingEvent);
        out.status = Event::Transverse;
        return out;
    } catch (const ReferenceUnavailable& failure) {
        return refuse(failure.what());
    } catch (const AssociationJacobianFailure& failure) {
        return refuse(failure.what());
    }
}

}  // namespace epcsaft::equilibrium
