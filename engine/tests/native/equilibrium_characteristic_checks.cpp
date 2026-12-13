#include "equilibrium/characteristic.hpp"
#include "equilibrium_support.hpp"

namespace equilibrium_checks {
namespace {
using namespace epcsaft;
using namespace epcsaft::equilibrium;
using Curve = CharacteristicCurve;
using Cause = CharacteristicCause;
using continuation_detail::trace_level;
constexpr double tol = policy::EQUILIBRIUM_ROW_RESIDUAL.value;
constexpr std::array curves{Curve::Zeno, Curve::Boyle, Curve::Amagat, Curve::Charles};

void verify(const CharacteristicTrace &trace, Cause cause) {
    if (trace.cause != cause)
        std::printf("unexpected stop %d after %zu steps: %s\n", int(trace.cause), trace.accepted_steps,
                    trace.message.c_str());
    CHECK(trace.cause == cause && trace.points.size() == trace.accepted_steps + 1);
    for (const auto &p : trace.points) {
        CHECK(std::abs(p.level.residual) + p.level.residual_error <= trace.request.tolerance);
        CHECK(p.projected_error <= trace.request.tolerance && p.level.mechanical_slope > p.level.mechanical_error);
        CHECK(p.temperature >= trace.request.lower[0] && p.temperature <= trace.request.upper[0]);
        CHECK(p.molar_density >= trace.request.lower[1] && p.molar_density <= trace.request.upper[1]);
    }
}

void analytic() {
    // Z=1+b r+t r². Exercise both disconnected Zeno and Boyle vacuum anchors.
    CharacteristicRequest request{Curve::Zeno, {1}, {1, 1}, {0.4, 0}, {5, 3}, {}, {}, {0, 1}, {0.05, 1.e-6, 200, 12}};
    const auto provider = [&](double t, double r) {
        const double b = 2 - (t - 2) * (t - 2), db = 4 - 2 * t;
        CharacteristicLevel l{t * r * (1 + b * r + t * r * r), 0, 0, {}, {}, 1 + 2 * b * r + 3 * t * r * r, 0};
        switch (request.curve) {
        case Curve::Zeno:
            l.residual = b + t * r;
            l.gradient = {db + r, t};
            break;
        case Curve::Boyle:
            l.residual = b + 2 * t * r;
            l.gradient = {db + 2 * r, 2 * t};
            break;
        case Curve::Amagat:
            l.residual = t * (db + r);
            l.gradient = {db + r - 2 * t, t};
            break;
        case Curve::Charles:
            l.residual = 2 - t * t - t * r;
            l.gradient = {-2 * t - r, -t};
            break;
        }
        return l;
    };
    for (auto curve : curves)
        for (bool high : {false, true}) {
            if (high && (curve == Curve::Amagat || curve == Curve::Charles)) continue;
            request.curve = curve;
            request.start = {high ? 3. : curve == Curve::Amagat ? 1.5 : 0.5, 0};
            request.end = {high ? 4. : curve == Curve::Amagat ? 2.5 : curve == Curve::Charles ? 1.75 : 1., 0};
            const auto trace = trace_level(request, provider);
            const auto anchor = curve == Curve::Amagat    ? 2.
                                : curve == Curve::Charles ? std::sqrt(2.)
                                                          : 2 + (high ? 1 : -1) * std::sqrt(2.);
            verify(trace, high && curve == Curve::Boyle ? Cause::MechanicalLimit : Cause::Bound);
            CHECK(std::abs(trace.points.front().temperature - anchor) <= tol * std::max(1., anchor));
            for (const auto &p : trace.points) {
                const double t = p.temperature, b = 2 - (t - 2) * (t - 2);
                const double r = curve == Curve::Zeno     ? -b / t
                                 : curve == Curve::Boyle  ? -b / (2 * t)
                                 : curve == Curve::Amagat ? 2 * t - 4
                                                          : 2 / t - t;
                CHECK(std::abs(p.molar_density - r) <= tol * std::max(1., std::abs(r)));
            }
            if (high && curve == Curve::Boyle) {
                CHECK(trace.mechanical_bracket);
                const auto &[a, b] = *trace.mechanical_bracket;
                CHECK(a.temperature == trace.points.back().temperature && a.molar_density == trace.points.back().molar_density);
                for (const auto &side : *trace.mechanical_bracket) {
                    const double t = side.temperature, r = side.molar_density;
                    const double coefficient = 2 - (t - 2) * (t - 2);
                    const double m = 1 + r * (coefficient + t * r) + r * (coefficient + 2 * t * r);
                    CHECK(std::abs(side.level.mechanical_slope - m) <= tol);
                    CHECK(std::abs(coefficient + 2 * t * r) <= tol);
                    CHECK(std::abs(side.level.residual) + side.level.residual_error <= tol && side.projected_error <= tol);
                }
                CHECK(a.level.mechanical_slope > a.level.mechanical_error);
                CHECK(std::abs(b.level.mechanical_slope) + b.level.mechanical_error <= tol ||
                      (b.level.mechanical_slope < -b.level.mechanical_error &&
                       std::hypot(b.temperature - a.temperature, b.molar_density - a.molar_density) +
                           a.projected_error + b.projected_error <= tol));
                const auto slope = [](double t) { return 1 - std::pow(2 - (t - 2) * (t - 2), 2) / (4 * t); };
                CHECK(a.temperature > 4 && b.temperature < 5 && slope(a.temperature) > 0);
                CHECK(std::abs(slope(b.temperature)) <= tol ||
                      (slope(b.temperature) < 0 && b.temperature - a.temperature <= tol));
                CHECK(std::abs(b.level.residual) <= tol);
                std::printf("mechanical T %.17g %.17g M %.17g %.17g\n", a.temperature, b.temperature,
                            a.level.mechanical_slope, b.level.mechanical_slope);
            }
        }
    request.curve = Curve::Boyle;
    request.start = request.end = {5, 0.7};
    const auto unstable = trace_level(request, provider);
    CHECK(unstable.cause == Cause::Unstable && unstable.points.empty() &&
          unstable.rejected.front().level.mechanical_slope < 0);
    request.curve = Curve::Zeno;
    request.start = request.end = {0.5, 0.75};
    request.direction = {1, 0};
    request.upper[0] = 1.5;
    auto fold = [](double t, double r) {
        const double f = (t - 1) * (t - 1) + r - 1;
        return CharacteristicLevel{t * r * (1 + r * f), f, 0, {2 * t - 2, 1}, {}, 1 + 2 * r * f + r * r, 0};
    };
    const auto unresolved = trace_level(request, [&](double t, double r) {
        auto l = fold(t, r);
        l.gradient_error = {1, 1};
        return l;
    });
    CHECK(unresolved.cause == Cause::Resolution && unresolved.points.empty() && unresolved.last_finite);
    const auto trace = trace_level(request, fold);
    verify(trace, Cause::Bound);
    CHECK(trace.points.back().temperature == 1.5 && std::abs(trace.points.back().molar_density - 0.75) <= tol);
    for (const auto &p : trace.points)
        CHECK(std::abs(p.molar_density + std::pow(p.temperature - 1, 2) - 1) <= tol);
    request.options.max_steps = 1;
    verify(trace_level(request, fold), Cause::StepBudget);
    request.options.max_steps = 200;
    const auto gap = trace_level(request, [&](double t, double r) {
        if (t > 0.8) throw core::FluidDomainError("manufactured exclusion");
        return fold(t, r);
    });
    verify(gap, Cause::Domain);
    CHECK(gap.points.back().temperature <= 0.8 && gap.first_failure == Cause::Domain && !gap.invalid_trials.empty() &&
          gap.invalid_trials.front()[0] > 0.8);
    // Only corrected levels decide mechanical events. An interval containing zero
    // with uncertainty above the request must keep the unresolved bracket.
    const auto uncertain = trace_level(request, [&](double t, double r) {
        auto level = fold(t, r);
        if (t > 0.8) {
            level.mechanical_slope = 0;
            level.mechanical_error = 2 * tol;
        }
        return level;
    });
    verify(uncertain, Cause::Resolution);
    CHECK(uncertain.mechanical_bracket && uncertain.points.back().temperature <= 0.8);
    CHECK(uncertain.first_numerical_failure && uncertain.first_numerical_failure->residual > tol);
    request.start = request.end = {1, 1};
    auto singular = trace_level(request, [](double t, double r) {
        const double f = (t - 1) * (t - 1) + (r - 1) * (r - 1);
        return CharacteristicLevel{
            t * r * (1 + r * f), f, 0, {2 * t - 2, 2 * r - 2}, {}, 1 + 2 * r * f + r * r * (2 * r - 2), 0};
    });
    CHECK(singular.points.empty() && singular.cause == Cause::Singular && singular.last_finite);
    request.curve = Curve::Charles;
    request.end = {1, 2};
    for (double extra : {0., 1.}) {
        const auto constant = trace_level(request, [&](double t, double r) {
            return CharacteristicLevel{t * r * (1 + (t + extra) * r + t * t * r * r), -extra, 0, {}, {},
                                       1 + 2 * (t + extra) * r + 3 * t * t * r * r,   0};
        });
        CHECK(constant.points.empty() && constant.cause == (extra ? Cause::NoBracket : Cause::Singular));
    }
    Parameters gas;
    gas.ideal_gas = true;
    gas.charge_number = {0};
    gas.molar_mass_kg_per_mol = {0.016043};
    const auto ideal = trace_characteristic(HelmholtzModel(gas), request);
    CHECK(ideal.cause == Cause::NonIsolated && ideal.points.empty());
    request.curve = Curve::Amagat;
    request.start = request.end = {1, 2};
    request.direction = {0, 1};
    const auto tensile = trace_level(request, [](double t, double r) {
        const double b = (t - 1) * (t - 1) - 3;
        return CharacteristicLevel{
            t * r * (1 + b * r + r * r), 2 * t * (t - 1), 0, {4 * t - 2, 0}, {}, 1 + 2 * b * r + 3 * r * r, 0};
    });
    verify(tensile, Cause::Bound);
    CHECK(tensile.points.front().level.pressure == -2 && tensile.points.front().level.mechanical_slope == 1);
}

void gradients(const HelmholtzModel &model, const std::vector<double> &x) {
    for (auto curve : curves) {
        auto at = [&](double t, double r) {
            return model.characteristic_level(curve, t * 300, r * 10000, x, 300, 10000);
        };

        for (double density : {0., 0.5})
            for (int j : {0, 1}) {
                if (density == 0 && j == 1) continue; // radial limit uses C and C_T below
                const auto center = at(1, density);
                double previous = 0;
                for (double h : {0.001, 0.0005, 0.00025}) {
                    const auto plus = at(1 + (!j) * h, density + j * h), minus = at(1 - (!j) * h, density - j * h);
                    const double d = (plus.residual - minus.residual) / (2 * h);
                    // A centered stencil halves h, leaving one third of the last change at leading order.
                    const double truncation = std::abs(d - previous) / 3;
                    const double exact = center.gradient[j];
                    const auto check = core::difference_check("level", exact, plus.residual, minus.residual,
                                                              plus.residual_error + h * center.gradient_error[j],
                                                              minus.residual_error + h * center.gradient_error[j], h,
                                                              2 * truncation / std::abs(exact), 1);
                    std::printf("gradient %zu %d %d %.9g %.9g %.17g %.17g %.8g\n", x.size(), int(curve), j, density, h,
                                exact, d, check.ratio);
                    if (h == 0.00025) CHECK(check.status == "passed");
                    previous = d;
                }
            }
        const auto zero = at(1, 0);
        const auto virial = model.virial_coefficient_actions(300, x, 1, {});
        const double b = 1.e4 * virial.second, bt = 3.e6 * virial.second_action;
        const double c = 1.e8 * virial.third, ct = 3.e10 * virial.third_action;
        const double f = curve == Curve::Amagat ? bt : curve == Curve::Charles ? bt - b : b;
        const double gr = curve == Curve::Zeno     ? c
                          : curve == Curve::Boyle  ? 2 * c
                          : curve == Curve::Amagat ? ct
                                                   : ct - 2 * c;
        CHECK(std::abs(zero.residual - f) <= tol * std::max(1., std::abs(f)));
        CHECK(std::abs(zero.gradient[1] - gr) <= tol * std::max(1., std::abs(gr)));
        std::array<double, 3> previous{};
        for (double r : {1.e-4, 5.e-5, 2.5e-5}) {
            const auto l = at(1, r);
            const std::array errors{std::abs(l.residual - zero.residual - r * gr),
                                    std::abs(l.gradient[0] - zero.gradient[0]),
                                    std::abs(l.gradient[1] - zero.gradient[1])};
            const std::array floors{l.residual_error + zero.residual_error + r * zero.gradient_error[1],
                                    l.gradient_error[0] + zero.gradient_error[0],
                                    l.gradient_error[1] + zero.gradient_error[1]};
            std::printf("overlap %zu %d %.9g %.9g %.9g %.9g\n", x.size(), int(curve), r, errors[0], errors[1],
                        errors[2]);
            if (r < 1.e-4)
                for (int j : {0, 1, 2})
                    CHECK(errors[j] <= previous[j] * (j ? 0.75 : 0.375) + floors[j]);
            previous = errors;
        }
    }
}

void compare_section(const CharacteristicRequest &r, const CharacteristicPoint &a, const CharacteristicPoint &b) {
    const auto error = a.projected_error + b.projected_error +
                       std::numeric_limits<double>::epsilon() * ((a.temperature + b.temperature) / r.scales[0] +
                                                                 (a.molar_density + b.molar_density) / r.scales[1]);
    std::printf("refinement %d %.17g %.17g %.17g\n", int(r.curve), a.temperature - b.temperature,
                a.molar_density - b.molar_density, error);
    CHECK(std::abs(a.temperature - b.temperature) / r.scales[0] <= error);
    CHECK(std::abs(a.molar_density - b.molar_density) / r.scales[1] <= error);
}

Parameters binary_law(TemperatureLaw target, std::vector<double> coefficients) {
    auto p = properties_support::neutral_binary();
    p.temperature_law_reference_k = {300};
    p.temperature_law_slot = {{static_cast<int>(target), 1, 0}};
    p.temperature_law_term_law.resize(coefficients.size(), 0);
    p.temperature_law_term_power.resize(coefficients.size());
    std::iota(p.temperature_law_term_power.begin(), p.temperature_law_term_power.end(), 0);
    p.temperature_law_coefficient = std::move(coefficients);
    return p;
}

void record_methane(const CharacteristicTrace &trace) {
    const auto &r = trace.request;
    for (const auto &p : trace.points) {
        const auto &l = p.level;
        if (p.molar_density > 0)
            std::printf("peer %d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", int(r.curve),
                        p.temperature, p.molar_density, r.scales[1], l.residual, l.residual_error, l.gradient[0],
                        l.gradient[1], r.scales[0], r.tolerance);
    }
}

void first_face(const HelmholtzModel &model, CharacteristicRequest request, CurvePair start, CurvePair end,
                int halvings = 1) {
    // Solve directly on the first face, independently of the forward steps.
    auto face = request;
    face.start = start;
    face.end = end;
    const bool fixed_t = start[0] == end[0];
    face.direction = fixed_t ? CurvePair{-1, 0} : CurvePair{0, 1};
    const auto reference = trace_characteristic(model, face);
    verify(reference, Cause::Bound);
    CHECK(reference.points.size() == 1);
    const auto &target = reference.points.front();
    const bool methane = request.composition.size() == 1;
    if (methane) record_methane(reference);
    std::printf("direct face %.17g %.17g M %.17g E %.17g\n", target.temperature, target.molar_density,
                target.level.mechanical_slope, target.projected_error);
    CharacteristicPoint previous{};
    for (int i = 0; i <= halvings; ++i, request.options.initial_step /= 2) {
        const auto trace = trace_characteristic(model, request);
        if (methane) record_methane(trace);
        verify(trace, Cause::Bound);
        const auto &last = trace.points.back();
        CHECK(fixed_t ? last.temperature == start[0] : last.molar_density == start[1]);
        compare_section(request, last, target);
        if (i) compare_section(request, last, previous);
        previous = last;
        for (std::size_t j = 0; j < trace.accepted_steps; ++j)
            CHECK(trace.points[j].temperature >= target.temperature);
        std::printf("first face %.17g %.17g %.17g E %.17g steps %zu retries %zu evaluations %zu\n",
                    request.options.initial_step, last.temperature, last.molar_density, last.projected_error,
                    trace.accepted_steps, trace.retries, trace.evaluations);
    }
}

void first_of_three(double k, bool obscure) {
    // Newton first visits x=0.30 (same sign) or x=0.36 (a later root).
    const CurvePair seed{1, 1.99982};
    const CharacteristicRequest request{Curve::Zeno, {1}, {1, 1}, {1, 0}, {2, 2}, seed, seed,
                                        {1, 0}, {1, 1.e-6, 1, 0}};
    std::size_t work = 0;
    const auto trace = trace_level(request, [&](double t, double r) {
        ++work;
        CHECK(t >= 1 && t <= 2 && r >= 0 && r <= 2);
        const double x = t - 1, a = 0.05 - x, b = 0.10 - x, c = 0.36 - x, d = 1 + k * x;
        const double f = r - 2 + 0.1 * a * b * c * d;
        const double g = 0.1 * (a * b * c * k - (a * b + b * c + a * c) * d);
        const double error = obscure && r == 2 && std::abs(x - 0.05) <= tol ? std::abs(g) : 0;
        return CharacteristicLevel{t * r * (1 + r * f), f, 0, {g, 1}, {error, 0}, 1 + 2 * r * f + r * r, 0};
    });
    CHECK(trace.attempts == 1 && trace.retries == 0 && trace.evaluations == work);
    const auto &last = trace.points.back();
    std::printf("three crossings k %.17g obscured %d x %.17g r %.17g M %.17g E %.17g work %zu retries %zu "
                "cause %d brackets %zu rejected %zu\n", k, obscure, last.temperature - 1, last.molar_density,
                last.level.mechanical_slope, last.projected_error, work, trace.retries, int(trace.cause),
                trace.brackets.size(), trace.rejected.size());
    if (obscure) {
        CHECK(trace.cause == Cause::Transversality || trace.cause == Cause::Resolution);
        CHECK(trace.stop == ContinuationStop::budget_exhausted && trace.first_failure == trace.cause);
        CHECK(trace.points.size() == 1 && trace.accepted_steps == 0 && !trace.first_message.empty());
        CHECK(last.temperature == seed[0] && last.molar_density == seed[1]);
        CHECK(trace.last_finite && !trace.brackets.empty());
        CHECK(std::any_of(trace.rejected.begin(), trace.rejected.end(), [](const auto &p) {
            return p.molar_density == 2 && std::abs(p.temperature - 1.05) <= tol &&
                   std::abs(p.level.gradient[0]) <= p.level.gradient_error[0];
        }));
    } else {
        verify(trace, Cause::Bound);
        CHECK(trace.accepted_steps == 1 && last.molar_density == 2);
        CHECK(std::abs(last.temperature - 1.05) <= tol);
        CHECK(std::abs(last.level.mechanical_slope - 5) <= tol);
    }
}

void double_crossings() {
    for (double k : {265. / 9, 30.})
        for (bool obscure : {false, true}) first_of_three(k, obscure);
    for (double sign : {1., -1.})
        for (double offset : {0.1, 0.}) {
            // At offset zero the branch departs inward from the very face it crosses twice.
            const CurvePair seed{1, 1 - sign * 0.1 * offset * 0.6 * 0.8};
            CharacteristicRequest r{Curve::Zeno, {1}, {1, 1}, {1, sign > 0 ? 0. : 1.}, {2, sign > 0 ? 1. : 2.},
                                    seed, seed, {1, 0}, {0.95, 1.e-6, 1, 0}};
            for (bool obscure : {false, true}) {
                std::size_t work = 0;
                bool corrected_inside = false;
                const auto trace = trace_level(r, [&](double t, double rho) {
                    ++work;
                    CHECK(t >= 1 && t <= 2 && rho >= r.lower[1] && rho <= r.upper[1]);
                    const double x = t - 1, product = (x - 0.6) * (x - 0.8);
                    const double f = rho - 1 + sign * 0.1 * (x + offset) * product;
                    if (rho != 1 && x > 0 && x < 0.6 && std::abs(f) <= tol) corrected_inside = true;
                    const double g = sign * 0.1 * (product + (x + offset) * (2 * x - 1.4));
                    const double error = obscure && rho == 1 && std::abs(x - 0.6) <= tol ? std::abs(g) : 0;
                    return CharacteristicLevel{t * rho * (1 + rho * f), f, 0, {g, 1}, {error, 0},
                                               1 + 2 * rho * f + rho * rho, 0};
                });
                CHECK(trace.attempts == 1 && trace.retries == 0 && trace.evaluations == work);
                if (obscure) {
                    CHECK(trace.cause == Cause::Transversality || trace.cause == Cause::Resolution);
                    CHECK(trace.stop == ContinuationStop::budget_exhausted && trace.first_failure == trace.cause);
                    CHECK(trace.points.size() == 1 && !trace.brackets.empty() && !trace.rejected.empty());
                    CHECK(!trace.first_message.empty() && trace.accepted_steps == 0);
                    CHECK(trace.last_finite && std::abs(trace.last_finite->temperature - 1.6) <= tol);
                } else {
                    verify(trace, Cause::Bound);
                    CHECK(corrected_inside && trace.accepted_steps == 1 && trace.points.back().molar_density == 1);
                    CHECK(std::abs(trace.points.back().temperature - 1.6) <= tol);
                }
                std::printf("double crossing %.1f %.1f obscured %d T %.17g work %zu cause %d\n", sign, offset,
                            obscure, trace.points.back().temperature, work, int(trace.cause));
            }
        }
    // Depart from r=2 with positive face slopes at x=0, 1/2 and 1, but F(1) < F(1/2).
    // The second pair hides the first return at 0.8 and a re-entry at 0.99.
    const CharacteristicRequest departure{Curve::Zeno, {1}, {1, 1}, {1, 0}, {2, 2}, {1, 2}, {1, 2},
                                          {1, 0}, {1, 1.e-6, 1, 0}};
    for (bool uncertain : {false, true}) {
        std::size_t work = 0;
        const auto trace = trace_level(departure, [&](double t, double rho) {
            ++work;
            const double x = t - 1, u = x + 0.05, product = (x - 0.8) * (x - 0.99);
            const double f = rho - 2 + 0.1 * x * u * u * product;
            const double g = 0.1 * u * ((u + 2 * x) * product + x * u * (2 * x - 1.79));
            // Keep both signs resolved while the neighboring residual intervals overlap.
            const double error = uncertain && rho == 2 ? std::abs(f) / 2 : 0;
            return CharacteristicLevel{t * rho * (1 + rho * f), f, error, {g, 1}, {}, 1 + 2 * rho * f + rho * rho, 0};
        });
        CHECK(trace.attempts == 1 && trace.retries == 0 && trace.evaluations == work);
        if (uncertain) {
            CHECK(trace.stop == ContinuationStop::budget_exhausted && trace.first_failure == trace.cause);
            CHECK(trace.cause == Cause::Transversality || trace.cause == Cause::Resolution);
            CHECK(trace.points.size() == 1 && !trace.brackets.empty() && !trace.rejected.empty());
            CHECK(trace.last_finite && trace.last_finite->temperature < 1.8);
        } else {
            verify(trace, Cause::Bound);
            CHECK(trace.accepted_steps == 1 && trace.points.back().molar_density == 2);
            CHECK(std::abs(trace.points.back().temperature - 1.8) <= tol);
        }
    }
    // Z = 1 + r (r-1) c(t). On r=1, M=(t-1.2)(t-1.6) is positive at both ends.
    // The corrected midpoint must stop the trace before the later temperature face.
    const CharacteristicRequest r{Curve::Zeno, {1}, {1, 1}, {1, 0.5}, {2, 1.5}, {1, 1}, {1, 1},
                                  {1, 0}, {1, 1.e-6, 1, 0}};
    const auto trace = trace_level(r, [](double t, double rho) {
        const double c = (t - 1.2) * (t - 1.6) - 1, f = (rho - 1) * c;
        return CharacteristicLevel{t * rho * (1 + rho * f), f, 0, {(rho - 1) * (2 * t - 2.8), c}, {},
                                   1 + 2 * rho * f + rho * rho * c, 0};
    });
    verify(trace, Cause::MechanicalLimit);
    CHECK(trace.mechanical_bracket && trace.points.back().temperature < 1.2);
    const auto &limit = trace.mechanical_bracket->back();
    CHECK(limit.molar_density == 1 && limit.temperature >= 1.2 && limit.temperature <= 1.5);
    CHECK(std::abs((limit.temperature - 1.2) * (limit.temperature - 1.6)) <= tol);
    std::printf("before face T %.17g %.17g M %.17g\n", trace.points.back().temperature,
                limit.temperature, limit.level.mechanical_slope);
}

void exclusions_and_folds(const HelmholtzModel &methane) {
    CharacteristicRequest r{Curve::Amagat, {1}, {300, 10000}, {100, 0}, {300, 44000},
                            {300, 25000}, {300, 32000}, {-1, 0}, {0.5, 1.e-6, 100, 12}};
    first_face(methane, r, {100, 36000}, {100, 37500});
    // neutral_binary is methane first. The upper density face has two Zeno roots.
    first_face(HelmholtzModel(binary_law(TemperatureLaw::Kij, {0, 0.01, 0.001})),
               {Curve::Zeno, {0.9, 0.1}, {100, 10000}, {288, 0}, {291, 15852},
                {291, 15000}, {291, 15852}, {-1, 0}, {0.027, 1.e-6, 100, 12}},
               {290.45, 15852}, {290.55, 15852});

    auto cubic = binary_law(TemperatureLaw::Kij, {-0.009, -0.0168, -0.0148, -0.004});
    cubic.temperature_law_reference_k = {291};
    for (auto [lower, step] : {CurvePair{288, 0.135}, CurvePair{285.5, 0.27}})
        first_face(HelmholtzModel(cubic),
                   {Curve::Zeno, {0.9, 0.1}, {20, 10000}, {lower, 0}, {291, 15930},
                    {291, 15000}, {291, 15930}, {-1, 0}, {step, 1.e-6, 100, 12}},
                   {289.1, 15930}, {289.35, 15930}, 3);
    double_crossings();

    r.composition = {0.999, 0.001};
    r.upper = {300, 33000};
    const HelmholtzModel gap(binary_law(TemperatureLaw::Lij, {0.983, -0.018, -0.003}));
    // l_ij = 1.01 - 0.003 (T-297)^2. Both caller faces are valid, separated by l_ij >= 1.
    const double limit = 297 + std::sqrt(0.01 / 0.003);
    // The coarse step lands on a face at 290 K, or in the interior with a 270 K lower bound.
    for (auto [lower, step] : {CurvePair{270, 0.05}, CurvePair{290, 0.05}, CurvePair{290, 0.025}}) {
        r.lower = {lower, 0};
        r.options.initial_step = step;
        const auto trace = trace_characteristic(gap, r);
        verify(trace, Cause::Domain);
        CHECK(trace.first_failure == Cause::Domain && !trace.invalid_trials.empty());
        CHECK(trace.first_message.find("invalid evaluated l_ij") != std::string::npos);
        CHECK(std::abs(trace.invalid_trials.front()[0] - 297) <= limit - 297);
        for (const auto &point : trace.points) CHECK(point.temperature > limit);
        CHECK(trace.accepted_steps > 0 && trace.retries > 0);
        if (step == 0.05) CHECK(!trace.rejected.empty() && trace.rejected.front().temperature < 297);
        std::printf("law exclusion %.17g %.17g %.17g %.17g\n", lower, step, trace.points.back().temperature,
                    trace.invalid_trials.front()[0]);
    }
    // Shift the maximum down to 0.999. A loose initial enclosure alone cannot reject the step.
    r.options.initial_step = 0.05;
    const auto valid = trace_characteristic(HelmholtzModel(binary_law(TemperatureLaw::Lij, {0.972, -0.018, -0.003})), r);
    verify(valid, Cause::Bound);
    CHECK(valid.points.back().temperature == 290 && valid.attempts == 1 && valid.invalid_trials.empty());
    const auto vacuum = trace_characteristic(HelmholtzModel(binary_law(TemperatureLaw::Lij, {0.5, 0.01, 0})),
        {Curve::Zeno, r.composition, r.scales, {300, 0}, {600, 1000}, {500, 0}, {550, 0}, {0, 1}, r.options});
    CHECK(vacuum.cause == Cause::Domain && vacuum.points.empty() && !vacuum.invalid_trials.empty());
    CHECK(vacuum.invalid_trials.front()[1] == 0 && vacuum.message.find("invalid evaluated l_ij") != std::string::npos);
}

void methane(const HelmholtzModel &model) {
    auto run = [&](CharacteristicRequest r) {
        auto trace = trace_characteristic(model, r);
        record_methane(trace);
        verify(trace, Cause::Bound);
        return trace;
    };
    for (auto curve : curves) {
        const bool amagat = curve == Curve::Amagat, charles = curve == Curve::Charles;
        CharacteristicRequest r{curve,
                                {1},
                                {300, 10000},
                                {100, 0},
                                {1150, amagat ? 33000. : 1000.},
                                {amagat    ? 300.
                                 : charles ? 1000.
                                           : 500.,
                                 amagat ? 25000. : 0.},
                                {amagat    ? 300.
                                 : charles ? 1100.
                                           : 550.,
                                 amagat ? 32000. : 0.},
                                {0, 1},
                                {0.025, 1.e-6, 100, 12}};
        if (amagat) {
            r.direction = {-1, 0};
            r.lower[0] = 290;
        }
        const auto trace = run(r);
        const auto &start = trace.points.front();
        CHECK(start.temperature >= r.start[0] && start.temperature <= r.end[0]);
        CHECK(start.molar_density >= r.start[1] && start.molar_density <= r.end[1]);
        std::printf("anchor %d %.17g %.17g %.17g\n", int(curve), start.temperature, start.molar_density,
                    start.level.residual);
        r.options.initial_step /= 2;
        const auto fine = run(r);
        const auto &a = trace.points.back();
        const auto &b = fine.points.back();
        CHECK(amagat ? a.temperature == 290 && b.temperature == 290
                     : a.molar_density == 1000 && b.molar_density == 1000);
        compare_section(r, a, b);
    }
    const auto crossing = run({Curve::Charles,
                               {1},
                               {300, 10000},
                               {153.8, 21000},
                               {153.9, 23000},
                               {153.8, 21000},
                               {153.8, 23000},
                               {1, 0},
                               {0.0001, 1.e-7, 40, 10}});
    CHECK(crossing.points.size() > 2);
    for (const auto &p : {crossing.points.front(), crossing.points.back()}) {
        const double t = p.temperature;
        auto request = equilibrium_support::flash(1);
        request.temperature = FreeValue::fixed(t);
        request.pressure = FreeValue::variable();
        request.phases.push_back(equilibrium_support::phase("V", PhaseKind::Vapor, AmountSpec::pinned(0)));
        const auto compiled = compile_problem(model, request);
        const auto sat = solve_saturation(compiled);
        CHECK(sat.success && sat.molar_densities.size() == 2);
        const auto rho = sat.molar_densities.front();
        const auto density = solved_state_actions(compiled, sat,
            {{{SolvedStateObservableKind::PhaseMolarDensity, 0}}, {{1, 0, {0}, {}}}}).results.front();
        CHECK(density.action);
        const auto liquid = model.characteristic_level(Curve::Charles, t, rho, {1}, 300, 10000);
        const double transverse = liquid.gradient[0] / 300 + liquid.gradient[1] * *density.action / 10000;
        CHECK(transverse > liquid.gradient_error[0] / 300 + liquid.gradient_error[1] * std::abs(*density.action) / 10000);
        std::printf("transverse %.17g %.17g %.17g\n", t, *density.action, transverse);
        const auto state = model.state(t, rho, {1}, true);
        CHECK(state.isobaric_expansivity && state.pressure_density_derivative > 0);
        const auto on_curve = model.state(t, p.molar_density, {1}, true);
        CHECK(!on_curve.joule_thomson_coefficient && on_curve.isobaric_expansivity);
        const double slope = on_curve.pressure_density_derivative / (GAS_CONSTANT_J_PER_MOL_K * t);
        CHECK(std::abs(slope - p.level.mechanical_slope) <= tol * slope);
        CHECK(std::abs(on_curve.pressure - p.level.pressure) <= tol * on_curve.pressure);
        const double independent = (t * *on_curve.isobaric_expansivity - 1) * slope * 10000 / p.molar_density;
        CHECK(std::abs(independent) <= tol);
        const double sign = t * *state.isobaric_expansivity - 1;
        std::printf("saturation %.17g %.17g %.17g %.17g %.17g\n", t, rho, p.molar_density, sign,
                    state.pressure_density_derivative);
        CHECK((t == 153.8 && sign < 0 && p.molar_density < rho) || (t == 153.9 && sign > 0 && p.molar_density > rho));
    }
}
} // namespace
void check_characteristics() {
    analytic();
    auto p = properties_support::parameters(1);
    p.segment_count = {1};
    p.sigma_constant = {3.7039};
    p.dispersion_energy_over_k = {150.03};
    p.molar_mass_kg_per_mol = {0.016043};
    const HelmholtzModel model(p);
    methane(model);
    exclusions_and_folds(model);
    gradients(model, {1});
    gradients(HelmholtzModel(properties_support::associating_binary()), {0.25, 0.75});
}
} // namespace equilibrium_checks
