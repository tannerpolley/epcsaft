// Fixed-temperature extensive Helmholtz derivative probe, issue #360 B.
#pragma once

#include <algorithm>
#include <array>
#include <cstddef>

namespace epcsaft {

// The lower triangle stores ordinary second derivatives, including the diagonal.
template <std::size_t Width, bool Second>
struct PhaseJet {
    static constexpr std::size_t capacity = Width ? Width : 10;
    static constexpr std::size_t count = capacity * (capacity + 1) / 2;
    static inline thread_local std::size_t dynamic_width = 0;
    static std::size_t width() { return Width ? Width : dynamic_width; }
    static constexpr std::size_t index(std::size_t i, std::size_t j) {
        return i * (i + 1) / 2 + j;
    }

    double value = 0.0;
    std::array<double, capacity> gradient{};
    std::array<double, Second ? count : 0> hessian{};

    PhaseJet() = default;
    PhaseJet(double v) : value(v) {}
    friend bool operator==(const PhaseJet& a, const PhaseJet& b) { return a.value == b.value; }
    friend bool operator>(const PhaseJet& a, const PhaseJet& b) { return a.value > b.value; }

    bool live() const {
        const auto nonzero = [](double v) { return v != 0.0; };
        return value != 0.0 || std::any_of(gradient.begin(), gradient.begin() + width(), nonzero)
            || std::any_of(hessian.begin(), hessian.end(), nonzero);
    }

    PhaseJet& operator+=(const PhaseJet& b) {
        value += b.value;
        for (std::size_t i = 0; i < width(); ++i) gradient[i] += b.gradient[i];
        if constexpr (Second)
            for (std::size_t k = 0; k < width() * (width() + 1) / 2; ++k) hessian[k] += b.hessian[k];
        return *this;
    }
    PhaseJet& operator-=(const PhaseJet& b) {
        value -= b.value;
        for (std::size_t i = 0; i < width(); ++i) gradient[i] -= b.gradient[i];
        if constexpr (Second)
            for (std::size_t k = 0; k < width() * (width() + 1) / 2; ++k) hessian[k] -= b.hessian[k];
        return *this;
    }
    PhaseJet& operator*=(const PhaseJet& b) { return *this = *this * b; }
    PhaseJet& operator/=(const PhaseJet& b) { return *this = *this / b; }
    friend PhaseJet operator+(PhaseJet a, const PhaseJet& b) { return a += b; }
    friend PhaseJet operator-(PhaseJet a, const PhaseJet& b) { return a -= b; }
    friend PhaseJet operator-(const PhaseJet& a) { return a * -1.0; }

    friend PhaseJet operator+(PhaseJet a, double b) { a.value += b; return a; }
    friend PhaseJet operator+(double a, PhaseJet b) { b.value = a + b.value; return b; }
    friend PhaseJet operator-(PhaseJet a, double b) { a.value -= b; return a; }
    friend PhaseJet operator-(double a, const PhaseJet& b) { return a + -b; }

    friend PhaseJet operator*(const PhaseJet& a, const PhaseJet& b) {
        PhaseJet result(a.value * b.value);
        for (std::size_t i = 0; i < width(); ++i) {
            result.gradient[i] = a.value * b.gradient[i] + a.gradient[i] * b.value;
            if constexpr (Second) for (std::size_t j = 0; j <= i; ++j) {
                const auto k = index(i, j);
                result.hessian[k] = a.value * b.hessian[k] + a.hessian[k] * b.value
                    + a.gradient[i] * b.gradient[j] + a.gradient[j] * b.gradient[i];
            }
        }
        return result;
    }
    friend PhaseJet operator*(PhaseJet a, double b) {
        a.value *= b;
        for (std::size_t i = 0; i < width(); ++i) a.gradient[i] *= b;
        if constexpr (Second)
            for (std::size_t k = 0; k < width() * (width() + 1) / 2; ++k) a.hessian[k] *= b;
        return a;
    }
    friend PhaseJet operator*(double a, const PhaseJet& b) { return b * a; }

    friend PhaseJet operator/(const PhaseJet& a, const PhaseJet& b) {
        PhaseJet result(a.value / b.value);
        const auto inverse = 1.0 / b.value;
        for (std::size_t i = 0; i < width(); ++i)
            result.gradient[i] = (a.gradient[i] - result.value * b.gradient[i]) * inverse;
        if constexpr (Second) for (std::size_t i = 0; i < width(); ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                const auto k = index(i, j);
                result.hessian[k] = (a.hessian[k] - result.value * b.hessian[k]
                    - result.gradient[i] * b.gradient[j] - result.gradient[j] * b.gradient[i]) * inverse;
            }
        return result;
    }
    friend PhaseJet operator/(const PhaseJet& a, double b) {
        auto result = a * (1.0 / b);
        result.value = a.value / b;
        return result;
    }
    friend PhaseJet operator/(double a, const PhaseJet& b) { return PhaseJet(a) / b; }

    PhaseJet compose(double f, double first, double second) const {
        PhaseJet result(f);
        for (std::size_t i = 0; i < width(); ++i) {
            result.gradient[i] = first * gradient[i];
            if constexpr (Second) for (std::size_t j = 0; j <= i; ++j) {
                const auto k = index(i, j);
                result.hessian[k] = first * hessian[k] + second * gradient[i] * gradient[j];
            }
        }
        return result;
    }
};

template <typename T> inline constexpr bool is_phase_jet = false;
template <std::size_t W, bool Second> inline constexpr bool is_phase_jet<PhaseJet<W, Second>> = true;

} // namespace epcsaft
