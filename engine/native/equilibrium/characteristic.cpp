#include "equilibrium/characteristic.hpp"

namespace epcsaft::equilibrium {
namespace {
using Cause = CharacteristicCause;
using Point = CharacteristicPoint;
using Pair = CurvePair;
using Stop = ContinuationStop;
constexpr auto refinement_limit = static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value);

double dot(Pair a, Pair b) {
    return a[0] * b[0] + a[1] * b[1];
}
double norm(Pair a) {
    return std::hypot(a[0], a[1]);
}
Pair unit(Pair a) {
    const auto d = norm(a);
    return {a[0] / d, a[1] / d};
}
Pair difference(Pair a, Pair b) {
    return {a[0] - b[0], a[1] - b[1]};
}
Pair move_by(Pair a, Pair b, double h) {
    return {a[0] + h * b[0], a[1] + h * b[1]};
}

double derivative_error(const CharacteristicLevel &l, Pair n) {
    double error = 0;
    for (int j : {0, 1})
        error += std::abs(n[j]) *
                 (l.gradient_error[j] + 2 * std::numeric_limits<double>::epsilon() * std::abs(l.gradient[j]));
    return error;
}
double residual(const Point &p) {
    return std::abs(p.level.residual) + p.level.residual_error;
}
bool positive(const Point &p) {
    return p.level.mechanical_slope > p.level.mechanical_error;
}

struct Section {
    Pair origin, axis;
    double lo, hi;
    bool clip(double x, double dx, double lower, double upper) {
        if (dx == 0) return x >= lower && x <= upper;
        double a = (lower - x) / dx, b = (upper - x) / dx;
        if (a > b) std::swap(a, b);
        lo = std::max(lo, a);
        hi = std::min(hi, b);
        return hi >= lo;
    }
};

struct Tracer {
    const CharacteristicRequest &request;
    const std::function<CharacteristicLevel(double, double)> &evaluate;
    const Parameters *parameters;
    CharacteristicTrace out{};
    Pair lower{}, upper{};
    Pair scaled(Pair p) const { return {p[0] / request.scales[0], p[1] / request.scales[1]}; }
    Pair scaled(const Point &p) const { return scaled(Pair{p.temperature, p.molar_density}); }
    bool fail(Cause cause, std::string message) {
        out.cause = cause;
        out.message = std::move(message);
        return false;
    }
    bool unresolved(const char *message, double error, std::size_t iterations, std::size_t evaluations) {
        core::Convergence record;
        auto criterion = policy::EQUILIBRIUM_ROW_RESIDUAL;
        criterion.value = request.tolerance;
        record.criterion = std::make_shared<const policy::Tolerance>(criterion);
        record.residual = error;
        record.iterations = iterations;
        record.evaluations = evaluations;
        record.stop = core::classify(error, criterion, {}, {}, iterations == refinement_limit);
        record.cause = message;
        if (!out.first_numerical_failure) out.first_numerical_failure = record;
        return fail(Cause::Resolution, message);
    }
    bool sample(Pair q, Pair n, Point &p) {
        ++out.evaluations;
        auto physical = [&](int j) {
            if (q[j] <= lower[j]) return request.lower[j];
            if (q[j] >= upper[j]) return request.upper[j];
            return q[j] * request.scales[j];
        };
        p.temperature = physical(0);
        p.molar_density = physical(1);
        try {
            p.level = evaluate(p.temperature, p.molar_density);
        } catch (const core::FluidDomainError &e) {
            out.invalid_trials.push_back({p.temperature, p.molar_density});
            return fail(Cause::Domain, e.what());
        } catch (const std::runtime_error &e) {
            out.invalid_trials.push_back({p.temperature, p.molar_density});
            if (const auto *failure = dynamic_cast<const core::ConvergenceFailure *>(&e))
                if (!out.first_numerical_failure)
                    out.first_numerical_failure = failure->first_numerical_failure.value_or(failure->record);
            return fail(Cause::Evaluation, e.what());
        }
        const auto &l = p.level;
        const double size = norm(l.gradient);
        if (norm(n) == 0 && size > 0) n = unit(l.gradient);
        const double slope = std::abs(dot(l.gradient, n)) - derivative_error(l, n);
        p.projected_error = slope > 0 ? residual(p) / slope : INFINITY;
        out.last_finite = p;
        if (size <= norm(l.gradient_error) && residual(p) <= request.tolerance)
            return fail(norm(l.gradient_error) == 0 ? Cause::Singular : Cause::Resolution,
                        "level gradient not resolved at root");
        return true;
    }
    bool root(const Point &p) const {
        return residual(p) <= request.tolerance && p.projected_error <= request.tolerance;
    }
    // A failed enclosure calls for subdivision. Only an actual sample proves exclusion.
    bool connected(const Point &a, const Point &b) {
        if (!parameters || parameters->temperature_law_slot.empty()) return true;
        std::size_t remaining = refinement_limit;
        const auto check = [&](auto &self, const Point &left, const Point &right) -> bool {
            if (properties::law_interval_admitted(*parameters, left.temperature, right.temperature)) return true;
            if (!remaining) return fail(Cause::Resolution, "unresolved temperature-law interval");
            --remaining;
            Point mid{};
            const auto q = scaled(left);
            if (!sample(move_by(q, difference(scaled(right), q), 0.5), {}, mid)) return false;
            return self(self, left, mid) && self(self, mid, right);
        };
        return check(check, a, b);
    }
    // ALG-CHARACTERISTIC: correct on a single connected transverse section.
    bool correct(Section line, Point &result, bool normal = false) {
        const auto before = out.evaluations;
        auto at = [&](double s, Point &p) { return sample(move_by(line.origin, line.axis, s), line.axis, p); };
        double a = line.lo, b = line.hi;
        Point low{}, high{};
        if (!at(a, low)) return false;
        if (a == b) {
            result = low;
            if (root(low)) return true;
            if (std::abs(low.level.residual) <= request.tolerance + low.level.residual_error)
                return unresolved("seed outside projected error budget", std::max(residual(low), low.projected_error), 0, 1);
            return fail(Cause::NoBracket, "unverified seed");
        }
        if (!at(b, high)) return false;
        out.brackets.push_back({low, high});
        if (!connected(low, high)) return false;
        const auto sign = [](const Point &p) {
            return (p.level.residual > p.level.residual_error) - (p.level.residual < -p.level.residual_error);
        };
        const auto slope = [&](const Point &p) { return dot(p.level.gradient, line.axis); };
        const double orientation = normal || slope(low) > 0 ? 1 : -1;
        const auto transverse = [&](const Point &p) {
            return orientation * slope(p) > derivative_error(p.level, line.axis);
        };
        if (!transverse(low) || !transverse(high)) {
            if (sign(low) == sign(high) && sign(low) != 0 && slope(low) == 0 && slope(high) == 0)
                return fail(Cause::NoBracket, "constant nonzero section");
            return fail(Cause::Transversality, "unresolved or reversing transverse derivative");
        }
        // A valid pair of endpoints cannot rescue a failed predictor inside this section.
        if (normal && a < 0 && b > 0) {
            if (!at(0, result)) return false;
            if (!transverse(result)) return fail(Cause::Transversality, "ambiguous predictor");
            if (root(result)) return true;
            if (sign(result) < 0) {
                a = 0;
                low = result;
            } else if (sign(result) > 0) {
                b = 0;
                high = result;
            } else
                return fail(Cause::Resolution, "predictor sign unresolved");
            out.brackets.back() = {low, high};
        }
        if (root(low) || root(high)) {
            result = root(low) ? low : high;
            return true;
        }
        if (!sign(low) || !sign(high)) return fail(Cause::Resolution, "uncertain section endpoint sign");
        if (!(orientation * sign(low) < 0 && orientation * sign(high) > 0))
            return fail(Cause::NoBracket, "no resolved sign bracket");
        std::size_t k = 0;
        while (k < refinement_limit) {
            const bool left = residual(low) <= residual(high);
            const auto &best = left ? low : high;
            const double s = properties::safeguarded_step(a, b, (left ? a : b) - best.level.residual / slope(best));
            if (!(s > a && s < b)) break;
            ++k;
            if (!at(s, result)) return false;
            if (!transverse(result)) return fail(Cause::Transversality, "lost transverse derivative");
            if (root(result)) return true;
            if (!sign(result)) break;
            if (sign(result) == sign(low)) {
                a = s;
                low = result;
            } else {
                b = s;
                high = result;
            }
            out.brackets.back() = {low, high};
        }
        const auto &last = *out.last_finite;
        return unresolved("section uncertainty or refinement budget", std::max(residual(last), last.projected_error), k,
                          out.evaluations - before);
    }
    bool advance(Pair q, Pair v, Pair n, double h, Point &result, bool &face) {
        Section line{move_by(q, v, h), n, -h, h};
        bool clipped = false, inside = true;
        for (int j : {0, 1}) {
            inside = inside && line.clip(line.origin[j], n[j], lower[j], upper[j]);
            clipped = clipped || !inside || line.lo > -h || line.hi < h;
        }
        const bool corrected = inside && correct(line, result, true);
        if (corrected) {
            bool reversal = false;
            for (int j : {0, 1}) {
                const double y = scaled(result)[j];
                if ((y == lower[j] && v[j] < 0) || (y == upper[j] && v[j] > 0)) face = true;
                if (n[j] * result.level.gradient[j] < 0) reversal = true;
            }
            if (!clipped && !reversal) return true;
        } else if (!clipped || (inside && out.cause != Cause::NoBracket)) return false;
        // Intersect each forward face with the local predictor rectangle.
        double first = INFINITY;
        for (int j : {0, 1}) {
            if (!v[j]) continue;
            const auto k = 1 - j;
            Pair origin = q, axis{};
            origin[j] = v[j] > 0 ? upper[j] : lower[j];
            if (origin[j] == q[j]) continue;
            axis[k] = 1;
            Section edge{origin, axis, lower[k] - q[k], upper[k] - q[k]};
            const auto offset = difference(origin, q);
            if (!edge.clip(dot(offset, v), v[k], 0, h) || !edge.clip(dot(offset, n), n[k], -h, h)) continue;
            Point hit{};
            if (!correct(edge, hit)) {
                if (out.cause != Cause::NoBracket) {
                    if (corrected || face) out.rejected.push_back(result);
                    return false;
                }
                continue;
            }
            if (dot(hit.level.gradient, n) <= derivative_error(hit.level, n) || n[k] * hit.level.gradient[k] <= 0) {
                if (corrected || face) out.rejected.push_back(result);
                return fail(Cause::Transversality, "face root lost branch orientation");
            }
            const auto d = dot(difference(scaled(hit), q), v);
            if (d > 0 && d < first) {
                if ((corrected || face) && scaled(result) != scaled(hit)) out.rejected.push_back(result);
                result = hit;
                first = d;
                face = true;
            }
        }
        return corrected || face || fail(Cause::NoBracket, "no corrected forward section or face");
    }
    bool mechanical(Pair q, Pair v, Pair n, Point &right) {
        Point left = out.points.back();
        double a = 0, b = dot(difference(scaled(right), q), v);
        const auto before = out.evaluations;
        for (std::size_t k = 0;; ++k) {
            out.mechanical_bracket = CurveBracket{left, right};
            const auto &m = right.level;
            if (std::abs(m.mechanical_slope) + m.mechanical_error <= request.tolerance ||
                (m.mechanical_slope < -m.mechanical_error &&
                 norm(difference(scaled(left), scaled(right))) + left.projected_error + right.projected_error <=
                     request.tolerance)) {
                out.rejected.push_back(right);
                right = left;
                return true;
            }
            if (k == refinement_limit || m.mechanical_slope >= -m.mechanical_error)
                return unresolved("unresolved mechanical crossing", std::abs(m.mechanical_slope) + m.mechanical_error,
                                  k, out.evaluations - before);
            const double mid = a + (b - a) / 2;
            Section line{move_by(q, v, mid), n, -mid, mid};
            for (int j : {0, 1})
                if (!line.clip(line.origin[j], n[j], lower[j], upper[j]))
                    return fail(Cause::Resolution, "mechanical section outside bounds");
            Point trial{};
            if (!correct(line, trial, true) || !connected(left, trial)) return false;
            if (positive(trial)) {
                left = trial;
                a = mid;
            } else {
                right = trial;
                b = mid;
            }
        }
    }
    void run() {
        out.request = request;
        lower = scaled(request.lower);
        upper = scaled(request.upper);
        auto q = scaled(request.start);
        auto delta = difference(scaled(request.end), q);
        Point p{};
        if (!correct({q, norm(delta) > 0 ? unit(delta) : Pair{}, 0, norm(delta)}, p)) {
            if (out.last_finite) out.rejected.push_back(*out.last_finite);
            return;
        }
        if (!positive(p)) {
            out.rejected.push_back(p);
            fail(p.level.mechanical_slope < -p.level.mechanical_error ? Cause::Unstable : Cause::Resolution,
                 "initial mechanical slope not resolved positive");
            return;
        }
        out.points.push_back(p);
        const auto &options = request.options;
        double h = options.initial_step;
        Pair previous = unit(request.direction);
        while (out.accepted_steps < options.max_steps) {
            q = scaled(out.points.back());
            const auto &level = out.points.back().level;
            const auto n = unit(level.gradient);
            Pair v{n[1], -n[0]};
            if (dot(previous, v) < 0) v = {-v[0], -v[1]};
            if (!(dot(previous, v) * norm(level.gradient) > derivative_error(level, {-previous[1], previous[0]}))) {
                out.stop = Stop::singular_jacobian;
                fail(Cause::Transversality, "ambiguous tangent orientation");
                return;
            }
            for (int j : {0, 1})
                if ((q[j] == lower[j] && v[j] < 0) || (q[j] == upper[j] && v[j] > 0)) {
                    out.stop = Stop::reached_target;
                    out.cause = Cause::Bound;
                    return;
                }
            for (std::size_t retry = 0;; ++retry) {
                ++out.attempts;
                bool face = false, event = false;
                Point next{};
                const auto before = out.evaluations;
                bool ok = advance(q, v, n, h, next, face);
                if (ok && !connected(out.points.back(), next)) {
                    out.rejected.push_back(next);
                    ok = false;
                }
                if (ok && !(dot(difference(scaled(next), q), v) > next.projected_error))
                    ok = fail(Cause::Resolution, "no resolved forward progress");
                if (ok && !positive(next)) {
                    event = true;
                    ok = mechanical(q, v, n, next);
                }
                if (ok) {
                    if (scaled(next) != q) {
                        out.points.push_back(next);
                        ++out.accepted_steps;
                    }
                    previous = v;
                    out.message.clear();
                    if (event || face) {
                        out.cause = event ? Cause::MechanicalLimit : Cause::Bound;
                        out.stop = event ? Stop::branch_lost : Stop::reached_target;
                        return;
                    }
                    break;
                }
                if (!out.first_failure) {
                    out.first_failure = out.cause;
                    out.first_message = out.message;
                }
                if (out.last_finite && out.evaluations > before && out.cause != Cause::Evaluation &&
                    out.cause != Cause::Domain)
                    out.rejected.push_back(*out.last_finite);
                const auto half = continuation_detail::Step{0, h}.half();
                if (retry >= options.max_retries_per_step || half < options.minimum_step) {
                    out.stop = half < options.minimum_step ? Stop::step_too_small : Stop::budget_exhausted;
                    return;
                }
                h = half;
                ++out.retries;
            }
        }
        out.stop = Stop::budget_exhausted;
        fail(Cause::StepBudget, "accepted step budget");
    }
};
} // namespace

CharacteristicTrace
continuation_detail::trace_level(const CharacteristicRequest &r,
                                 const std::function<CharacteristicLevel(double, double)> &evaluate,
                                 const Parameters *parameters) {
    const auto &o = r.options;
    if (!(all_finite(r.scales) && all_finite(r.lower) && all_finite(r.upper) && all_finite(r.start) &&
          all_finite(r.end) && all_finite(r.direction) && norm(r.direction) > 0 && std::isfinite(norm(r.direction)) &&
          r.lower[0] > 0 && r.lower[1] >= 0 && r.tolerance > 0 && std::isfinite(r.tolerance) &&
          o.initial_step >= o.minimum_step && std::isfinite(o.initial_step) && o.minimum_step > 0 && o.max_steps))
        throw std::invalid_argument("invalid characteristic bounds, orientation, tolerance or step controls");
    for (int j : {0, 1})
        if (!(r.scales[j] > 0 && r.lower[j] < r.upper[j] && r.lower[j] <= std::min(r.start[j], r.end[j]) &&
              r.upper[j] >= std::max(r.start[j], r.end[j]) && std::isfinite(r.upper[j] / r.scales[j])))
            throw std::invalid_argument("invalid characteristic scale, bound or seed");
    Tracer tracer{r, evaluate, parameters};
    tracer.run();
    return std::move(tracer.out);
}

CharacteristicTrace trace_characteristic(const HelmholtzModel &model, const CharacteristicRequest &request) {
    core::Scope scope("trace_characteristic");
    auto trace = continuation_detail::trace_level(request, [&](double t, double rho) {
        return model.characteristic_level(request.curve, t, rho, request.composition, request.scales[0],
                                          request.scales[1]);
    }, &model.parameters());
    if (model.parameters().ideal_gas && trace.cause == Cause::Singular) {
        trace.cause = Cause::NonIsolated;
        trace.message = "ideal-gas level vanishes identically";
    }
    return trace;
}
} // namespace epcsaft::equilibrium
