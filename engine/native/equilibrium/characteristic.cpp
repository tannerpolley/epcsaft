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
    std::size_t refinements = 0;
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
    static int resolved(double value, double error) {
        return (value > error) - (value < -error);
    }
    static int sign(const Point &p) {
        return resolved(p.level.residual, p.level.residual_error);
    }
    enum class Interval { Clear, Bracket, Split };
    Interval classify(const Point &a, const Point &b, Pair axis, bool departure) const {
        const auto &x = a.level, &y = b.level;
        const double rounding = std::numeric_limits<double>::epsilon() * (std::abs(x.residual) + std::abs(y.residual));
        const int change = resolved(y.residual - x.residual, x.residual_error + y.residual_error + rounding);
        const double dx = dot(x.gradient, axis), dy = dot(y.gradient, axis);
        const double ex = derivative_error(x, axis), ey = derivative_error(y, axis);
        const int left = resolved(dx, ex), right = resolved(dy, ey);
        const bool same = sign(a) && sign(a) == sign(b);
        if (same) {
            // A maximum of |F| separates the samples from zero. Localize a minimum first.
            if (left == sign(a) && right == -left) return Interval::Clear;
            if (left == -sign(a) && right == -left &&
                norm(difference(scaled(a), scaled(b))) <= request.tolerance) return Interval::Clear;
            const bool flat_left = dx == 0 && ex == 0, flat_right = dy == 0 && ey == 0;
            if (flat_left && flat_right && x.residual == y.residual) return Interval::Clear;
            if (change && ((flat_left && right == change) || (flat_right && left == change))) return Interval::Clear;
        }
        // Even matching slopes can conceal a reversal between the samples.
        const bool point = a.temperature == b.temperature && a.molar_density == b.molar_density;
        if (!left || left != right || (!point && change != left)) return Interval::Split;
        if (departure || (same && !root(a) && !root(b))) return Interval::Clear;
        return Interval::Bracket;
    }
    bool subdivide() {
        if (refinements == refinement_limit) return fail(Cause::Resolution, "event subdivision budget");
        ++refinements;
        return true;
    }
    // A failed enclosure calls for subdivision. Only an actual sample proves exclusion.
    bool connected(const Point &a, const Point &b) {
        if (!parameters || parameters->temperature_law_slot.empty()) return true;
        const auto check = [&](auto &self, const Point &left, const Point &right) -> bool {
            if (properties::law_interval_admitted(*parameters, left.temperature, right.temperature)) return true;
            if (!subdivide()) return false;
            Point mid{};
            const auto q = scaled(left);
            if (!sample(move_by(q, difference(scaled(right), q), 0.5), {}, mid)) return false;
            return self(self, left, mid) && self(self, mid, right);
        };
        return check(check, a, b);
    }
    // ALG-CHARACTERISTIC: correct on a single connected transverse section.
    bool correct(Section line, Point &result, bool normal = false, const CurveBracket *samples = nullptr) {
        const auto before = out.evaluations;
        auto at = [&](double s, Point &p) { return sample(move_by(line.origin, line.axis, s), line.axis, p); };
        double a = line.lo, b = line.hi;
        Point low{}, high{};
        if (samples) {
            low = samples->front();
            high = samples->back();
        } else if (!at(a, low)) return false;
        if (a == b) {
            result = low;
            if (root(low)) return true;
            if (std::abs(low.level.residual) <= request.tolerance + low.level.residual_error)
                return unresolved("seed outside projected error budget", std::max(residual(low), low.projected_error), 0, 1);
            return fail(Cause::NoBracket, "unverified seed");
        }
        if (!samples && !at(b, high)) return false;
        out.brackets.push_back({low, high});
        if (!connected(low, high)) return false;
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
    bool section(Pair q, Pair v, Pair n, double d, double h, Point &p) {
        Section line{move_by(q, v, d), n, -h, h};
        for (int j : {0, 1})
            if (!line.clip(line.origin[j], n[j], lower[j], upper[j]))
                return fail(Cause::NoBracket, "section outside bounds");
        return correct(line, p, true);
    }
    bool advance(Pair q, Pair v, Pair n, double h, Point &result, bool &face, bool &event) {
        // Each edge is parameterized in increasing forward distance, including the
        // part of a starting face reachable after an inward departure.
        struct Edge {
            Section line;
            int fixed;
            double start, rate;
        };
        std::vector<Edge> edges;
        for (int j : {0, 1})
            for (double bound : {lower[j], upper[j]}) {
                const int k = 1 - j;
                Pair origin = q, axis{};
                origin[j] = bound;
                axis[k] = v[k] < 0 ? -1 : 1;
                const auto offset = difference(origin, q);
                const double start = dot(offset, v), rate = std::abs(v[k]);
                Section edge{origin, axis, -INFINITY, INFINITY};
                if (edge.clip(q[k], axis[k], lower[k], upper[k]) && edge.clip(start, rate, 0, h) &&
                    edge.clip(dot(offset, n), dot(axis, n), -h, h) && start + rate * edge.hi > 0)
                    edges.push_back({edge, j, start, rate});
            }
        std::sort(edges.begin(), edges.end(), [](const Edge &a, const Edge &b) {
            return a.start + a.rate * a.line.lo < b.start + b.rate * b.line.lo;
        });

        Point left = out.points.back();
        const auto distance = [&](const Point &p) { return dot(difference(scaled(p), q), v); };
        const auto follow = [&](Point &p) {
            if (!connected(left, p)) {
                out.rejected.push_back(p);
                return false;
            }
            if (!(distance(p) - distance(left) > left.projected_error + p.projected_error)) {
                out.rejected.push_back(p);
                return fail(Cause::Resolution, "no resolved forward progress");
            }
            if (!positive(p)) {
                event = true;
                return mechanical(q, v, n, h, left, p);
            }
            left = p;
            return true;
        };
        const auto visit = [&](auto &self, double a, double b) -> bool {
            double split = INFINITY, first = INFINITY;
            Point hit{};
            bool reachable = false;
            for (const auto &edge : edges) {
                auto line = edge.line;
                if (!line.clip(edge.start, edge.rate, a, std::min({b, first, split}))) continue;
                reachable = true;
                const double mid = line.lo + (line.hi - line.lo) / 2;
                const auto at = [&](double s, Point &p) {
                    return sample(move_by(line.origin, line.axis, s), line.axis, p);
                };
                CurveBracket ends{};
                auto &lo = ends.front(), &hi = ends.back();
                Point center{};
                if (!at(line.lo, lo) || !at(mid, center) || !at(line.hi, hi)) return false;
                const bool departure = line.origin[edge.fixed] == q[edge.fixed] && line.lo == 0;
                const auto early = classify(lo, center, line.axis, departure);
                const auto late = classify(center, hi, line.axis, false);
                if (early == Interval::Clear && late == Interval::Clear) continue;
                if (early == Interval::Split || late == Interval::Split) {
                    if (early == Interval::Split) out.brackets.push_back({lo, center});
                    if (late == Interval::Split) out.brackets.push_back({center, hi});
                    const double d = edge.start + edge.rate * mid;
                    if (!(a < d && d < b) || line.hi - line.lo <= request.tolerance)
                        return fail(Cause::Transversality, "unresolved face order or derivative");
                    split = std::min(split, d);
                    continue;
                }
                if (early == Interval::Bracket) {
                    line.hi = mid;
                    hi = center;
                } else {
                    line.lo = mid;
                    lo = center;
                }
                Point candidate{};
                if (!correct(line, candidate, false, &ends)) return false;
                const double d = distance(candidate);
                const int j = edge.fixed;
                const double outward = line.origin[j] == upper[j] ? 1 : -1;
                const auto &level = candidate.level;
                // Rotate the local gradient with the same handedness as (n,v).
                const double tangent = (v[j] * n[1 - j] - v[1 - j] * n[j]) * level.gradient[1 - j];
                if (!(d > a && dot(level.gradient, n) > derivative_error(level, n) &&
                      outward * tangent > derivative_error(level, line.axis))) {
                    out.rejected.push_back(candidate);
                    return fail(Cause::Transversality, "face root lost outward orientation");
                }
                if (first < INFINITY && std::abs(d - first) <= candidate.projected_error + hit.projected_error &&
                    scaled(hit) != scaled(candidate)) {
                    out.rejected.push_back(hit);
                    out.rejected.push_back(candidate);
                    return fail(Cause::Resolution, "unresolved face order");
                }
                if (d < first) {
                    if (first < INFINITY) out.rejected.push_back(hit);
                    first = d;
                    hit = candidate;
                }
            }
            const auto halves = [&](double d) {
                if (!(a < d && d < b)) return fail(Cause::Resolution, "unresolved section order");
                if (!subdivide()) return false;
                if (!self(self, a, d)) return false;
                return face || event || self(self, d, b);
            };
            // The unresolved half may overlap a hit before the proposed split.
            if (split < INFINITY) {
                if (first < INFINITY) out.rejected.push_back(hit);
                return halves(split);
            }
            // Retain the proposed endpoint if a preceding section excludes it.
            const bool bound = first < INFINITY;
            const double mid = a + (std::min(b, first) - a) / 2;
            if (!bound && !section(q, v, n, b, h, hit))
                return reachable && out.cause == Cause::NoBracket && halves(mid);
            if (reachable) {
                Point probe{};
                if (!section(q, v, n, mid, h, probe)) {
                    out.rejected.push_back(hit);
                    return out.cause == Cause::NoBracket && halves(mid);
                }
                if (!follow(probe)) {
                    out.rejected.push_back(hit);
                    return false;
                }
                if (event) {
                    out.rejected.push_back(hit);
                    result = probe;
                    return true;
                }
            }
            if (!follow(hit)) return false;
            result = hit;
            face = bound;
            return true;
        };
        return visit(visit, 0, h);
    }
    bool mechanical(Pair q, Pair v, Pair n, double h, Point left, Point &right) {
        double a = dot(difference(scaled(left), q), v), b = dot(difference(scaled(right), q), v);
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
            if (m.mechanical_slope >= -m.mechanical_error || !subdivide())
                return unresolved("unresolved mechanical crossing", std::abs(m.mechanical_slope) + m.mechanical_error,
                                  k, out.evaluations - before);
            const double mid = a + (b - a) / 2;
            Point trial{};
            if (!section(q, v, n, mid, h, trial) || !connected(left, trial)) return false;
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
            for (int j : {0, 1}) {
                if (q[j] != lower[j] && q[j] != upper[j]) continue;
                if (std::abs(level.gradient[1 - j]) <= level.gradient_error[1 - j]) {
                    out.stop = Stop::singular_jacobian;
                    fail(Cause::Transversality, "unresolved tangent on starting face");
                    return;
                }
                if ((q[j] == lower[j] && v[j] < 0) || (q[j] == upper[j] && v[j] > 0)) {
                    out.stop = Stop::reached_target;
                    out.cause = Cause::Bound;
                    return;
                }
            }
            for (std::size_t retry = 0;; ++retry) {
                ++out.attempts;
                bool face = false, event = false;
                Point next{};
                const auto before = out.evaluations;
                refinements = 0;
                const bool ok = advance(q, v, n, h, next, face, event);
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
