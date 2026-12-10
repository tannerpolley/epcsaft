#include "equilibrium/superancillary.hpp"

#include "core/x87_precision.hpp"
#include "equilibrium/problem.hpp"

#include <chrono>
#include <map>
#include <stdexcept>

namespace epcsaft::equilibrium {
namespace {
namespace cheb = properties::chebyshev;
using Clock = std::chrono::steady_clock;
using Errors = std::array<double, 4>;
using Stop = SuperancillaryStop;
using cheb::degree;
constexpr double eps = std::numeric_limits<double>::epsilon();

double interpolate(double a, double b, double w) { return a + w * (b - a); }

bool positive(double x) { return x > 0 && std::isfinite(x); }

EquilibriumProblem saturation_request(double temperature) {
    EquilibriumProblem request;
    request.temperature = FreeValue::fixed(temperature);
    request.pressure = FreeValue::variable();
    request.feed.values = {1.0};
    request.phases.resize(2);
    request.phases[0].name = "L";
    request.phases[1].name = "V";
    request.phases[1].kind = PhaseKind::Vapor;
    request.phases[1].amount = AmountSpec::pinned(0);
    return request;
}

using FitNodes = std::array<double, degree + 1>;
cheb::Series fit(const FitNodes& values) {
    // DCT-I on Lobatto nodes. Centering keeps a large constant from polluting the tail.
    static const auto weights = [] {
        std::array<std::array<long double, degree + 1>, degree + 1> table{};
        for (std::size_t k = 0; k <= degree; ++k)
            for (std::size_t j = 0; j <= degree; ++j) {
                const long double angle = static_cast<long double>(PI) * k * (degree - j) / degree;
                table[k][j] = std::cos(angle) * (j == 0 || j == degree ? 0.5L : 1.0L);
            }
        return table;
    }();
    cheb::Series coefficients{};
    const long double center = values[degree / 2];
    for (std::size_t k = 0; k <= degree; ++k) {
        long double sum = 0;
        for (std::size_t j = 0; j <= degree; ++j)
            sum += (values[j] - center) * weights[k][j];
        coefficients[k] = double(sum * (k == 0 || k == degree ? 1.0L : 2.0L) / degree);
    }
    coefficients[0] += double(center);
    return coefficients;
}

bool resolved_tail(const cheb::Series& coefficients, double tolerance) {
    double scale = 0;
    for (const double coefficient : coefficients) scale = std::max(scale, std::abs(coefficient));
    return std::all_of(coefficients.end() - 3, coefficients.end(),
        [&](double coefficient) { return std::abs(coefficient) <= tolerance * scale; });
}

// Replace only the constant and linear modes by the shared endpoint constraints.
// Dividing the remainder by (1-x²) lets evaluation impose those constraints exactly.
cheb::Series pressure_remainder(cheb::Series coefficients) {
    cheb::Series remainder{};
    for (std::size_t k = degree; k > 2; --k) {
        remainder[k - 2] = -4.0 * coefficients[k];
        coefficients[k - 2] -= 0.5 * remainder[k - 2];
        coefficients[k > 3 ? k - 4 : 1] += 0.25 * remainder[k - 2];
    }
    remainder[0] = -2.0 * coefficients[2];
    return remainder;
}

cheb::Series pressure_series(const cheb::Series& remainder, double lower, double upper) {
    cheb::Series c{};
    c[0] = interpolate(lower, upper, 0.5) + 0.5 * remainder[0];
    c[1] = 0.5 * (upper - lower);
    c[2] = -0.5 * remainder[0];
    for (std::size_t k = 1; k + 2 <= degree; ++k) {
        c[k] += 0.5 * remainder[k];
        c[k + 2] -= 0.25 * remainder[k];
        c[k > 1 ? k - 2 : 1] -= 0.25 * remainder[k];
    }
    return c;
}

bool within(const Errors& values, double tolerance) {
    return std::all_of(values.begin(), values.end(), [=](double x) { return x >= 0 && x <= tolerance; });
}

struct Sample final {
    std::optional<EquilibriumResult> state;
    Errors uncertainty{};
    Stop stop = Stop::DriverRefusal;
    std::string reason;
};

} // namespace

SuperancillaryReference saturation_reference_uncertainty(const CompiledSystem& compiled, const EquilibriumResult& result) {
    if (!result.success || !result.temperature || !result.pressure || !positive(*result.pressure)
        || result.molar_densities.size() != 2 || !positive(result.molar_densities[1])
        || !(result.molar_densities[0] > result.molar_densities[1]))
        return {{}, "driver did not return distinct liquid and vapor densities and positive pressure"};
    if (!result.linear_solve_diagnostics) return {{}, "driver precision estimate unavailable: " +
        (result.first_numerical_failure ? result.first_numerical_failure->cause : result.message)};
    const auto& reference = *result.linear_solve_diagnostics;
    if (!positive(reference.jacobian_inverse_norm) || !positive(reference.condition_estimate)
        || !(reference.forward_error_estimate >= 0) || !std::isfinite(reference.forward_error_estimate))
        return {{}, "unresolved two-density correction or conditioning"};

    [[maybe_unused]] const core::ScopedX87Precision precision;
    const auto& model = *compiled.model;
    const double t = *result.temperature, p = *result.pressure;
    const double density_error = std::expm1(reference.forward_error_estimate) + eps;
    double pressure_error = 0.0;
    for (std::size_t phase = 0; phase < result.molar_densities.size(); ++phase) {
        const WiderScalar rho = result.molar_densities[phase], rt = WiderScalar(GAS_CONSTANT_J_PER_MOL_K) * t;
        const auto values = model.pure_isothermal(WiderScalar(t), WiderScalar(1) / rho);
        if (!(values.pressure_density_derivative > 0 && wide_math::isfinite(values.pressure_density_derivative)
            && wide_math::isfinite(values.pressure))) return {{}, "phase pressure or positive pressure slope unavailable"};
        const WiderScalar unit = std::numeric_limits<WiderScalar>::epsilon();
        const WiderScalar floor = rt * (values.derivative.gradient_floor + unit *
            (rho + wide_math::abs(values.derivative.gradient[1]))) + unit * wide_math::abs(values.pressure);
        const double closure = double(wide_math::abs(values.pressure - WiderScalar(p)) + floor);
        const double sensitivity = double(rho * values.pressure_density_derivative);
        // The published pressure comes from the vapor root. The liquid closure
        // independently checks it and includes the rounding of the wider 1/rho.
        const double phase_error = closure + sensitivity * (phase == 1 ? density_error : double(unit));
        if (!std::isfinite(phase_error)) return {{}, "phase pressure uncertainty unavailable"};
        pressure_error = std::max(pressure_error, phase_error);
    }
    pressure_error += eps * p;

    const SolvedStateObservable pressure{SolvedStateObservableKind::Pressure};
    SolvedStateActionDirection thermal;
    thermal.temperature_k = 1.0;
    thermal.feed_amounts_mol = {0.0};
    thermal.active_parameters.resize(model.active_parameters().size());
    const auto tangent = solved_state_actions(compiled, result, {{pressure}, {thermal}});
    const auto& value = tangent.results.at(0);
    if (value.status != SolvedStateActionStatus::Available || !value.action)
        return {{}, std::string("driver pressure tangent: ") + solved_state_status_name(value.status)};
    const auto& diagnostics = tangent.diagnostics;
    if (!diagnostics.condition_estimate || !diagnostics.maximum_linear_residual)
        return {{}, "driver pressure tangent conditioning unavailable"};
    const double relative_tangent_error = 2.0 * *diagnostics.condition_estimate *
        std::max(eps, *diagnostics.maximum_linear_residual);
    const double slope = *value.action * (1.0 - relative_tangent_error);
    if (!positive(*value.action) || !positive(slope)) return {{}, "driver pressure tangent unresolved"};
    return {Errors{density_error, density_error, pressure_error / p, pressure_error / slope / t + eps}, {}};
}

double Superancillary::Interval::log_pressure(double x) const {
    return interpolate(lower_log_p, upper_log_p, (1.0 + x) * 0.5)
        + ((1.0 - x) * (1.0 + x)) * cheb::evaluate(pressure_remainder.data(), x);
}

SaturationValues Superancillary::Interval::values(double x) const {
    const double pressure = x == -1.0 ? lower_p : x == 1.0 ? upper_p
        : std::clamp(std::exp(log_pressure(x)), lower_p, upper_p);
    return {cheb::evaluate(rho_L.data(), x), std::exp(cheb::evaluate(log_rho_V.data(), x)), pressure};
}

double Superancillary::Interval::inverse(double pressure) const {
    if (pressure == lower_p) return lower_t;
    if (pressure == upper_p) return upper_t;
    const double x = cheb::inverse(std::log(pressure), lower_log_p, upper_log_p,
        [this](double u) { return log_pressure(u); },
        [this](double u) { return cheb::evaluate(pressure_slope.data(), u); });
    return interpolate(lower_t, upper_t, (1.0 + x) * 0.5);
}

SuperancillaryQuery<SaturationValues> Superancillary::at_temperature(double temperature) const {
    if (!domain_ || !(temperature >= domain_->T_min && temperature <= domain_->T_max)) return {};
    const auto interval = cheb::find_interval(intervals_, temperature, [](const auto& s) { return s.upper_t; });
    const double x = 2.0 * (temperature - interval->lower_t) / (interval->upper_t - interval->lower_t) - 1.0;
    return {interval->values(x), SuperancillaryQueryCause::Available};
}

SuperancillaryQuery<double> Superancillary::temperature_at_pressure(double pressure) const {
    if (!domain_ || !(pressure >= domain_->P_min && pressure <= domain_->P_max)) return {};
    const auto interval = cheb::find_interval(intervals_, pressure, [](const auto& s) { return s.upper_p; });
    return {interval->inverse(pressure), SuperancillaryQueryCause::Available};
}

struct SuperancillaryBuilder final {
    const HelmholtzModel& model;
    const CompiledSystem declared;
    double tolerance;
    Superancillary result;
    std::map<double, Sample> nodes;

    Sample sample(double t) {
        const auto compiled = declared.at_temperature(t);
        auto right = nodes.lower_bound(t);
        while (right != nodes.end() && !right->second.state) ++right;
        auto left = nodes.lower_bound(t);
        while (left != nodes.begin() && (left == nodes.end() || left->first >= t || !left->second.state)) --left;
        const bool use_left = left != nodes.end() && left->first < t && left->second.state
            && (right == nodes.end() || t - left->first <= right->first - t);
        const std::optional<EquilibriumResult> cold;
        const auto& start = use_left ? left->second.state : right != nodes.end() ? right->second.state : cold;
        ++result.stats_.driver_solves;
        auto solution = solve_saturation(compiled, start, true);
        Sample out;
        if (!solution.success)
            out.reason = solution.message;
        else {
            out.stop = Stop::UnresolvedReference;
            const auto reference = saturation_reference_uncertainty(compiled, solution);
            if (!reference.uncertainty) {
                out.reason = reference.cause;
            } else {
                out.uncertainty = *reference.uncertainty;
                if (within(out.uncertainty, tolerance)) {
                    out.state = std::move(solution);
                    return out;
                }
                out.reason = "reference uncertainty (relative): " + core::optional_number(out.uncertainty[0]) + ", "
                    + core::optional_number(out.uncertainty[2]) + ", " + core::optional_number(out.uncertainty[3])
                    + " (density, pressure, inverse temperature)";
            }
        }
        return out;
    }

    const Sample& node(double t) {
        auto [it, inserted] = nodes.try_emplace(t);
        if (inserted) it->second = sample(t);
        return it->second;
    }

    void refuse(Stop stop, double t, const std::string& reason) {
        result.stop_ = stop;
        result.stop_reason_ = "T = " + core::optional_number(t) + " K: " + reason;
    }

    bool admit(double lo, double hi) {
        const auto& first = node(lo);
        if (!first.state) { refuse(first.stop, lo, first.reason); return false; }
        std::array<FitNodes, 3> samples{};
        SuperancillaryErrors observed;
        SuperancillaryStats stats;
        const auto observe = [&](const Sample& ref, const Errors& discrepancy) {
            for (std::size_t k = 0; k < discrepancy.size(); ++k) {
                observed.discrepancy[k] = std::max(observed.discrepancy[k], discrepancy[k]);
                observed.reference_uncertainty[k] = std::max(observed.reference_uncertainty[k], ref.uncertainty[k]);
                observed.combined[k] = std::max(observed.combined[k], discrepancy[k] + ref.uncertainty[k]);
            }
            const auto bits = ref.state->linear_solve_diagnostics->precision_bits;
            stats.minimum_precision_bits = stats.minimum_precision_bits ? std::min(stats.minimum_precision_bits, bits) : bits;
            stats.maximum_precision_bits = std::max(stats.maximum_precision_bits, bits);
        };

        double last_t = 0.0;
        for (std::size_t j = 0; j <= degree; ++j) {
            const double t = j == 0 ? lo : j == degree ? hi :
                interpolate(lo, hi, 0.5 * (1.0 - std::cos(PI * j / degree)));
            if (!(t > last_t)) { refuse(Stop::UnresolvedInterval, t, "coincident Chebyshev nodes"); return false; }
            last_t = t;
            const auto& ref = node(t);
            if (!ref.state) { refuse(ref.stop, t, ref.reason); return false; }
            const auto& solve = *ref.state;
            samples[0][j] = solve.molar_densities[0];
            samples[1][j] = std::log(solve.molar_densities[1]);
            samples[2][j] = std::log(*solve.pressure);
            observe(ref, {});
        }

        const auto rho = fit(samples[0]), vapor = fit(samples[1]), pressure = fit(samples[2]);
        const double lower_p = *first.state->pressure, upper_p = *node(hi).state->pressure;
        const double lower_log_p = samples[2].front(), upper_log_p = samples[2].back();
        const auto remainder = pressure_remainder(pressure);
        const auto slope = cheb::derivative(pressure_series(remainder, lower_log_p, upper_log_p));
        double remainder_scale = 0;
        for (double c : remainder) remainder_scale += std::abs(c);
        auto negative_vapor = vapor;
        for (double& c : negative_vapor) c = -c;
        if (!(upper_p > lower_p && upper_log_p > lower_log_p && cheb::lower_bound(slope, degree * degree * remainder_scale) > 0
                && cheb::lower_bound(rho) > 0
                && cheb::lower_bound(vapor) > std::log(std::numeric_limits<double>::denorm_min())
                && -cheb::lower_bound(negative_vapor) < std::log(std::numeric_limits<double>::max()))) {
            refuse(Stop::UnresolvedInterval, hi, "pressure monotonicity or density positivity bound failed");
            return false;
        }
        if (!resolved_tail(rho, tolerance) || !resolved_tail(vapor, tolerance) || !resolved_tail(pressure, tolerance)) {
            refuse(Stop::UnresolvedInterval, hi, "Chebyshev coefficient tail exceeds the tolerance");
            return false;
        }

        const Superancillary::Interval interval{lo, hi, lower_p, upper_p, lower_log_p, upper_log_p,
            rho, vapor, remainder, slope};
        for (std::size_t j = 0; j < degree; ++j) {
            const double t = interpolate(lo, hi, 0.5 * (1.0 - std::cos(PI * (j + 0.5) / degree)));
            const auto& ref = node(t);
            if (!ref.state) { refuse(ref.stop, t, ref.reason); return false; }
            const auto& solve = *ref.state;
            const double p = *solve.pressure;
            if (!(p > lower_p && p < upper_p)) {
                refuse(Stop::UnresolvedInterval, t, "interior reference pressure did not lie inside the endpoint bracket");
                return false;
            }
            const auto at = interval.values(2.0 * (t - lo) / (hi - lo) - 1.0);
            const auto discrepancy = [](double a, double b) {
                return std::isfinite(a) ? std::abs(a - b) / std::abs(b) : std::numeric_limits<double>::infinity();
            };
            observe(ref, {discrepancy(at.rho_L, solve.molar_densities[0]),
                discrepancy(at.rho_V, solve.molar_densities[1]), discrepancy(at.P_sat, p),
                discrepancy(interval.inverse(p), t)});
            if (!within(observed.combined, tolerance)) {
                refuse(Stop::UnresolvedInterval, t, "interior discrepancy plus reference uncertainty exceeds the tolerance");
                return false;
            }
        }

        result.intervals_.push_back(interval);
        result.stats_.validation_points += degree;
        result.stats_.minimum_precision_bits = result.stats_.minimum_precision_bits
            ? std::min(result.stats_.minimum_precision_bits, stats.minimum_precision_bits) : stats.minimum_precision_bits;
        result.stats_.maximum_precision_bits = std::max(result.stats_.maximum_precision_bits, stats.maximum_precision_bits);
        for (std::size_t k = 0; k < observed.combined.size(); ++k) {
            result.errors_.discrepancy[k] = std::max(result.errors_.discrepancy[k], observed.discrepancy[k]);
            result.errors_.reference_uncertainty[k] = std::max(result.errors_.reference_uncertainty[k], observed.reference_uncertainty[k]);
            result.errors_.combined[k] = std::max(result.errors_.combined[k], observed.combined[k]);
        }
        return true;
    }

    bool split(double lo, double hi, std::size_t remaining) {
        if (admit(lo, hi)) return true;
        // No contiguous extension can begin at an unresolved lower endpoint.
        if (!node(lo).state || !remaining) return false;
        const double mid = interpolate(lo, hi, 0.5);
        return lo < mid && mid < hi && split(lo, mid, remaining - 1) && split(mid, hi, remaining - 1);
    }

    void build(double lower, std::optional<double> upper) {
        const auto& first = node(lower);
        if (!first.state) { refuse(first.stop, lower, first.reason); return; }
        double probe = std::min(lower * (1.0 + policy::SUPERANCILLARY_SEED_STEP.value),
            upper.value_or(std::numeric_limits<double>::max()));
        const Sample* second = &node(probe);
        for (std::size_t halves = 0; !second->state && halves < policy::SUPERANCILLARY_MAX_SPLITS.value; ++halves) {
            const double mid = interpolate(lower, probe, 0.5);
            if (!(mid > lower && mid < probe)) break;
            probe = mid;
            second = &node(probe);
        }
        if (!second->state || !(probe > lower)) {
            refuse(second->stop, probe, second->reason.empty() ? "critical seed temperatures coincide" : second->reason);
            return;
        }
        const auto& a = *first.state;
        const auto& b = *second->state;
        const double gap_a = a.molar_densities[0] - a.molar_densities[1];
        const double gap_b = b.molar_densities[0] - b.molar_densities[1];
        if (!(gap_a > gap_b)) {
            refuse(Stop::UnresolvedReference, probe, "density gap did not decrease for critical seeding");
            return;
        }
        const double fraction = gap_b * gap_b / ((gap_a - gap_b) * (gap_a + gap_b));
        EquilibriumProblem critical;
        critical.feed = declared.problem.feed;
        critical.phases.push_back(declared.problem.phases.front());
        critical.temperature = FreeValue::variable(probe + fraction * (probe - lower));
        critical.pressure = FreeValue::variable(*b.pressure);
        critical.critical = CriticalDeclaration{interpolate(interpolate(a.molar_densities[0], a.molar_densities[1], 0.5),
            interpolate(b.molar_densities[0], b.molar_densities[1], 0.5), 1.0 + fraction), {}};
        if (!positive(critical.temperature.value) || !positive(critical.critical->density_guess_mol_per_m3)) {
            refuse(Stop::UnresolvedReference, probe, "critical seed extrapolation was nonpositive or nonfinite");
            return;
        }
        ++result.stats_.driver_solves;
        const auto point = solve_equilibrium(model, critical);
        if (!point.success || !point.temperature || !point.pressure || !positive(*point.pressure)
            || !(*point.temperature > probe) || point.molar_densities.size() != 1 || !positive(point.molar_densities[0])) {
            refuse(Stop::DriverRefusal, critical.temperature.value, "critical declaration: " + point.message);
            return;
        }

        const double tc = *point.temperature;
        const double target = upper && *upper < tc ? *upper : tc * policy::SUPERANCILLARY_CRITICAL_RATIO.value;
        if (!(target > lower)) {
            refuse(Stop::CriticalLimit, lower, "lower temperature meets or exceeds the selected subcritical limit");
            return;
        }
        for (double lo = lower; lo < target;) {
            const double hi = std::min(target, interpolate(lo, tc, 0.5));
            if (!split(lo, hi, static_cast<std::size_t>(policy::SUPERANCILLARY_MAX_SPLITS.value))) break;
            lo = hi;
        }
        if (result.intervals_.empty()) return;
        const auto& bottom = result.intervals_.front();
        const auto& top = result.intervals_.back();
        result.domain_ = SuperancillaryDomain{bottom.lower_t, top.upper_t, bottom.lower_p, top.upper_p,
            tc, *point.pressure, point.molar_densities[0]};
        result.stats_.intervals = result.intervals_.size();
        if (top.upper_t == target) {
            result.stop_ = upper && *upper == target ? Stop::RequestedLimit : Stop::CriticalLimit;
            result.stop_reason_ = result.stop_ == Stop::RequestedLimit ? "requested upper temperature reached"
                : "subcritical limit reached";
        }
    }
};

Superancillary build_superancillary(const HelmholtzModel& model, double T_min,
    std::optional<double> T_max, std::optional<double> tolerance) {
    core::Scope scope("build_superancillary");
    const auto begin = Clock::now();
    const auto& params = model.parameters();
    if (params.component_count() != 1 || params.charge_number[0] != 0 || params.ideal_gas)
        throw std::invalid_argument("superancillary requires one neutral nonideal component");
    const double error = tolerance.value_or(policy::SUPERANCILLARY_RELATIVE_ERROR.value);
    if (!positive(T_min) || (T_max && (!positive(*T_max) || !(*T_max > T_min))))
        throw std::invalid_argument("superancillary requires finite 0 < T_min < T_max");
    if (!positive(error) || error > policy::SUPERANCILLARY_RELATIVE_ERROR.value)
        throw std::invalid_argument("superancillary tolerance must be positive and at most the approved relative error budget");

    SuperancillaryBuilder builder{model, compile_problem(model, saturation_request(T_min)), error, {}, {}};
    builder.build(T_min, T_max);
    builder.result.stats_.build_seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    return std::move(builder.result);
}

} // namespace epcsaft::equilibrium
