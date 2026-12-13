#pragma once
#include "quad_base.hpp"  // before any other CppAD include
#include "equilibrium/gibbs_minimizer.hpp"
#include "one_component_two_density_inputs.hpp"
#include "properties/helmholtz_kernels.hpp"
#include "contributions/association.hpp"
#include "core/x87_precision.hpp"
#include <cppad/cppad.hpp>
#if !defined(__linux__)
#include <boost/multiprecision/cpp_bin_float.hpp>
#endif
#include <iomanip>
#include <ostream>

namespace reference_replay {
using namespace epcsaft;

struct Point {
    double t, dt, v, dv, insertion = 1, sign = -1;
};

#if defined(__linux__)
using Quad = CppAD::Quad;
#else
using Quad = boost::multiprecision::cpp_bin_float_quad;
static_assert(std::numeric_limits<Quad>::radix == 2 && std::numeric_limits<Quad>::digits == 113);
#endif

// Extensive residual energy at independent T, V, N. No pressure closure or site solve.
inline std::array<Quad, 4> ethane(const Parameters& p, Point point) {
    using Q = Quad;
    const Q t(point.t), v(point.v), dt(point.dt), dv(point.dv), R(GAS_CONSTANT_J_PER_MOL_K);
    const auto energy = [&](const auto& T, const auto& V, const auto& N) {
        using S = std::decay_t<decltype(T)>;
        const auto mapped = detail::make_tape_parameters<S>(p, {}, {});
        const auto sigma = segment_sigma(T, mapped), diameter = segment_diameter(T, mapped, sigma);
        const auto terms = residual_helmholtz(T, N / V, std::vector<S>{S(1)}, mapped, sigma, diameter, {}, {});
        return N * (terms.hard_chain + terms.dispersion);
    };
#if defined(__linux__)
    using AD = CppAD::AD<Q>;
    const std::vector<Q> x{t, v, Q(1)};
    std::vector<AD> u(x.begin(), x.end());
    CppAD::Independent(u);
    CppAD::ADFun<Q> f(u, std::vector<AD>{energy(u[0], u[1], u[2])});
    const auto g = f.Jacobian(x), h = f.Hessian(x, 0);
    const Q gn = g[2], gv = g[1], dn = h[6] * dt + h[7] * dv, dV = h[3] * dt + h[4] * dv;
    const Q log_v = CppAD::log(v);
#else
    // No libquadmath on these platforms. Polarize the extensive Hessian instead.
    using S = Taylor<2, Q>;
    const auto along = [&](Q dT, Q dV, Q dN) {
        S T(t), V(v), N(Q(1));
        T.c[1] = dT; V.c[1] = dV; N.c[1] = dN;
        return energy(T, V, N).c;
    };
    const auto n = along(0, 0, 1), vol = along(0, v, 0), path = along(dt, dv, 0);
    const Q gn = n[1], gv = vol[1] / v, dn = along(dt, dv, 1)[2] - path[2] - n[2];
    const Q dV = (along(dt, dv + v, 0)[2] - path[2] - vol[2]) / v;
    const Q log_v = scalar_log(v);
#endif
    const Q weight = Q(point.sign) * Q(point.insertion);
    return {weight * (gn - log_v), weight * (dn - dv / v) / dt,
        R * t * (1 / v - gv), R * (dt * (1 / v - gv) - t * (dv / (v * v) + dV))};
}

inline auto work(const ReferenceTaylor& value) {
    const auto& d = value.diagnostics;
    return std::array{d.site_factorizations, d.site_solves, d.pressure_factorizations, d.pressure_solves};
}

// Independent symmetric two-site propagation. K = rho_N Delta, F_a = X_a(1+K X_b)-1.
// Differentiate K(T,V,N) directly, then use the analytic 2x2 inverse and -N F_a/X_a.
inline std::array<WiderScalar, 4> methanol(Point point, const ReferenceTaylorError& error, const Parameters& p) {
    [[maybe_unused]] const core::ScopedX87Precision precision;
    using W = WiderScalar;
    using AD = CppAD::AD<double>;
    const std::vector<double> x{point.t, point.v, 1};
    std::vector<AD> q(x.begin(), x.end());
    CppAD::Independent(q);
    const auto mapped = detail::make_tape_parameters<AD>(p, {}, {});
    const auto sigma = segment_sigma(q[0], mapped), d = segment_diameter(q[0], mapped, sigma);
    const AD rho = q[2] / q[1];
    const AD delta = association_delta(q[0], rho, std::vector<AD>{1}, mapped, sigma, d)[1];
    CppAD::ADFun<double> f(q, std::vector<AD>{rho * NUMBER_DENSITY_PER_ANGSTROM3 * delta, delta});
    const auto y = f.Forward(0, x), g = f.Jacobian(x), h = f.Hessian(x, 0);
    const W k = y[0], dk = g[0] * point.dt + g[1] * point.dv;
    const W absolute_dk = k * (std::abs(point.dv / point.v) + std::abs((g[3] * point.dt + g[4] * point.dv) / y[1]));
    const auto& sites = error.sites;
    const auto& defects = error.site_defects;
    const W det = 1 + k * (sites.at(0) + sites.at(1));
    const W eps = std::numeric_limits<double>::epsilon();
    std::array<W, 2> rhs{}, e0{}, e1{}, mu{}, pressure{};
    const auto propagate = [&](int a) -> W {
        return ((1 + k * sites[a]) * rhs[a] + k * sites[a] * rhs[1 - a]) / det;
    };
    for (int a : {0, 1}) {
        const W A = sites[a], B = sites[1 - a];
        rhs[a] = std::abs(defects.at(a)) + eps * std::max(W(2), W(1 + A + k * A * B));
    }
    for (int a : {0, 1}) e0[a] = propagate(a);
    for (int a : {0, 1}) {
        const W A = sites[a], B = sites[1 - a], da = sites.at(2 + a), db = sites.at(3 - a);
        rhs[a] = std::abs(defects.at(2 + a)) + eps * (wide_math::abs(da) * (1 + k * B)
            + A * (absolute_dk * B + k * wide_math::abs(db)))
            + wide_math::abs(dk * B + k * db) * e0[a] + wide_math::abs(dk * A + k * da) * e0[1 - a];
    }
    for (int a : {0, 1}) e1[a] = propagate(a);
    for (int j : {1, 2}) {
        const W scale = j == 1 ? point.v : point.insertion;
        const W ds = scale * g[j], dts = scale * (h[3*j] * point.dt + h[3*j+1] * point.dv);
        auto& sum = j == 1 ? pressure : mu;
        for (int a : {0, 1}) {
            const W B = sites[1 - a], db = sites[3 - a];
            const W s = wide_math::abs(ds * B), st = wide_math::abs(dts * B + ds * db);
            sum[0] += s * e0[a];
            sum[1] += s * e1[a] + st * e0[a];
        }
    }
    const W rv = W(GAS_CONSTANT_J_PER_MOL_K) / point.v;
    return {mu[0], mu[1], rv * point.t * pressure[0],
        rv * (point.t * pressure[1] + std::abs(point.dt) * pressure[0])};
}

inline bool check_sites(const Parameters& p, double t, double volume, std::ostream& evidence, double norm = 1) {
    PressureActionDirection direction;
    direction.temperature = norm * t;
    ReferenceTaylorError error;
    const auto fresh = [&](ReferenceTaylorError* capture) {
        return HelmholtzModel(p).reference_taylor(t, volume, {1}, {1}, direction, 1, false, capture);
    };
    const auto control = fresh(nullptr), captured = fresh(&error);
    if (control.status != PropertyActionStatus::Available || captured.status != PropertyActionStatus::Available)
        throw std::runtime_error("methanol reference unavailable");
    const bool identical = core::bitwise_equal(control.contraction, captured.contraction)
        && core::bitwise_equal(control.volume, captured.volume) && work(control) == work(captured)
        && error.cause.empty() && error.temperature_coefficient == direction.temperature;
    const auto site = methanol({t, t, volume, captured.volume[1] / norm}, error, p);
    const std::array arithmetic{error.fixed_arithmetic[0], error.fixed_arithmetic[1],
        error.pressure_arithmetic[0], error.pressure_arithmetic[1]};
    const std::array reported{error.fixed[0], error.fixed[1], error.pressure_floor[0], error.pressure_floor[1]};
    bool passed = identical;
    for (int i = 0; i < 4; ++i) {
        const auto increment = site[i] * (i % 2 ? norm : 1);
        const double base = std::nextafter(double(arithmetic[i]), INFINITY);
        const double expected = std::nextafter(double(arithmetic[i] + increment), INFINITY);
        const bool match = std::isfinite(reported[i]) && std::isfinite(expected) && reported[i] > base
            && expected > base && std::abs(reported[i] - expected) <= 1e-10 * increment;
        passed &= match;
        evidence << std::setprecision(20) << i << ',' << base << ',' << increment << ',' << expected << ','
            << reported[i] << ',' << identical << ',' << match;
        for (const auto* value : {&control, &captured}) {
            for (double c : value->contraction) evidence << ',' << c;
            for (double v : value->volume) evidence << ',' << v;
            for (auto count : work(*value)) evidence << ',' << count;
        }
        for (double x : error.sites) evidence << ',' << x;
        for (double r : error.site_defects) evidence << ',' << r;
        evidence << '\n';
    }
    return passed;
}
}  // namespace reference_replay
