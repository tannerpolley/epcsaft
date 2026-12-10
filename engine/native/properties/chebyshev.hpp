#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace epcsaft::properties::chebyshev {

inline constexpr std::size_t degree = 16;
using Series = std::array<double, degree + 1>;

inline double evaluate(const double* coefficients, double x) {
    double a = 0.0, b = 0.0;
    for (std::size_t j = degree; j > 0; --j) {
        const double previous = a;
        a = 2.0 * x * a - b + coefficients[j];
        b = previous;
    }
    return x * a - b + coefficients[0];
}

inline Series derivative(const Series& coefficients) {
    Series slope{};
    slope[degree - 1] = 2.0 * degree * coefficients[degree];
    for (std::size_t k = degree - 1; k > 0; --k)
        slope[k - 1] = slope[k + 1] + 2.0 * k * coefficients[k];
    slope[0] *= 0.5;
    return slope;
}

inline double lower_bound(const Series& coefficients, double assembly_scale = 0.0) {
    double tail = 0.0;
    for (std::size_t k = 1; k <= degree; ++k) tail += std::abs(coefficients[k]);
    // gamma_n covers the derivative recurrence, endpoint correction, and sum.
    constexpr double operations = 4 * degree + 4;
    constexpr double unit_roundoff = std::numeric_limits<double>::epsilon();
    constexpr double gamma = operations * unit_roundoff / (1 - operations * unit_roundoff);
    return coefficients[0] - tail - gamma * (std::abs(coefficients[0]) + tail + assembly_scale);
}

template<class Intervals, class Upper>
auto find_interval(const Intervals& intervals, double target, Upper upper) {
    return std::lower_bound(intervals.begin(), intervals.end(), target,
        [upper](const auto& interval, double value) { return upper(interval) < value; });
}

// The caller has proved a positive slope and supplied an ordered bracket in [-1, 1].
template<class Evaluate, class Derivative>
double inverse(double target, double at_left, double at_right, Evaluate value, Derivative slope) {
    double left = -1.0, right = 1.0;
    double x = std::clamp(-1.0 + 2.0 * (target - at_left) / (at_right - at_left), left, right);
    for (;;) {
        const double residual = value(x) - target;
        if (residual == 0.0) return x;
        if (residual < 0.0) left = x;
        else right = x;
        const double step = x - residual / slope(x);
        if (step == x) return x;
        x = step > left && step < right ? step : left + 0.5 * (right - left);
        if (x == left || x == right) return x;
    }
}

} // namespace epcsaft::properties::chebyshev
