#pragma once

#include "core/parameters.hpp"
#include "core/physical_constants.hpp"
#include "core/scalar.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <sstream>
#include <vector>

namespace epcsaft {

// EqID: dipolar_integrals
inline constexpr double DIPOLE_CHAIN_CAP = 2.0;  // Gross and Vrabec (2006), p. 1196
inline constexpr double DIPOLE_PAIR_CAP = DIPOLE_CHAIN_CAP * DIPOLE_CHAIN_CAP;
inline constexpr double DIPOLE_TRIPLET_CAP = DIPOLE_PAIR_CAP * DIPOLE_CHAIN_CAP;

// Gross and Vrabec (2006) Table 1, rows n = 0..4 of the dipolar J integrals.
inline constexpr std::array<std::array<double, 5>, 3> DIPOLE_A = {{
    {0.3043504, -0.1358588, 1.4493329, 0.3556977, -2.0653308},
    {0.9534641, -1.8396383, 2.0131180, -7.3724958, 8.2374135},
    {-1.1610080, 4.5258607, 0.9751222, -12.281038, 5.9397575},
}};
inline constexpr std::array<std::array<double, 5>, 3> DIPOLE_B = {{
    {0.2187939, -1.1896431, 1.1626889, 0.0, 0.0},
    {-0.5873164, 1.2489132, -0.5085280, 0.0, 0.0},
    {3.4869576, -14.915974, 15.372022, 0.0, 0.0},
}};
inline constexpr std::array<std::array<double, 5>, 3> DIPOLE_C = {{
    {-0.0646774, 0.1975882, -0.8087562, 0.6902849, 0.0},
    {-0.9520876, 2.9924258, -2.3802636, -0.2701261, 0.0},
    {-0.6260979, 1.2924686, 1.6542783, -3.4396744, 0.0},
}};

// Gross (2005) Table 2, rows n = 0..4 of the quadrupolar J integrals.
inline constexpr std::array<std::array<double, 5>, 3> QUADRUPOLE_A = {{
    {1.2378308, 2.4355031, 1.6330905, -1.6118152, 6.9771185},
    {1.2854109, -11.465615, 22.086893, 7.4691383, -17.197772},
    {1.7942954, 0.7695103, 7.2647923, 94.486699, -77.148458},
}};
inline constexpr std::array<std::array<double, 5>, 3> QUADRUPOLE_B = {{
    {0.4542718, -4.5016264, 3.5858868, 0.0, 0.0},
    {-0.8137340, 10.064030, -10.876631, 0.0, 0.0},
    {6.8682675, -5.1732238, -17.240207, 0.0, 0.0},
}};
inline constexpr std::array<std::array<double, 5>, 3> QUADRUPOLE_C = {{
    {-0.5000437, 6.5318692, -16.014780, 14.425970, 0.0},
    {2.0002094, -6.7838658, 20.383246, -10.895984, 0.0},
    {3.1358271, 7.2475888, 3.0759478, 0.0, 0.0},
}};

template <typename Scalar, typename Fixed>
// EqID: dipolar_integrals
// Coefficient a_n(m) = t0 + (m-1)/m t1 + (m-1)(m-2)/m^2 t2.
Scalar dipolar_integral(
    const std::array<std::array<double, 5>, 3>& table,
    const std::array<std::array<double, 5>, 3>* energy_table,
    const Fixed& chain, const Fixed& reduced_energy, const Scalar& eta
) {
    const Fixed first = (chain - 1.0) / chain;
    const Fixed second = first * (chain - 2.0) / chain;
    Scalar value = Scalar(0.0);
    for (std::size_t n = table[0].size(); n-- > 0;) {
        Fixed coefficient = table[0][n] + first * table[1][n] + second * table[2][n];
        if (energy_table != nullptr) {
            const auto& b = *energy_table;
            coefficient += (b[0][n] + first * b[1][n] + second * b[2][n]) * reduced_energy;
        }
        value = value * eta + coefficient;
    }
    return value;
}

// EqID: cross_dispersion_energy
// On charts that exclude live singular directions before seeding, a fixed
// zero factor has no tangent. The like energy is linear even at zero.
template <typename Fixed>
Fixed geometric_energy(const Fixed& a, const Fixed& b, bool like, bool checked_roots) {
    if (is_taylor<Fixed> || checked_roots) {
        if (a == Fixed(0.0) || b == Fixed(0.0)) return like ? a : Fixed(0.0);
    }
    return scalar_sqrt(a * b);
}

// FeOs 0.10.1 pcsaft/eos/polar.rs, ADQ, BDQ and CDQ, transposed for dipolar_integral.
inline constexpr std::array<std::array<double, 5>, 3> DQ_A = {{
    {0.697094963, -0.633554144, 2.945509028, -1.467027314},
    {-0.673459279, -1.425899106, 4.19441392, 1.0266216},
    {0.670340770, -4.338471826, 7.234168360},
}};
inline constexpr std::array<std::array<double, 5>, 3> DQ_B = {{
    {-0.484038322, 1.970405465, -2.118572671},
    {0.67651011, -3.013867512, 0.46742656},
    {-1.167560146, 2.13488432},
}};
inline constexpr std::array<std::array<double, 5>, 3> DQ_C = {{
    {0.795009692, 3.386863396, 0.475106328},
    {-2.099579397, -5.941376392, -0.178820384},
    {},
}};

template<class Scalar>
struct PolarTerm {
    Scalar a2 = Scalar(0), a3 = Scalar(0), value = Scalar(0);
};

template<class Scalar>
struct MultipoleTerms {
    PolarTerm<Scalar> dd, qq, dq;
    Scalar total() const { return dd.value + qq.value + dq.value; }
};

template<class Fixed>
struct PolarMoments {
    std::vector<Fixed> reduced;
    std::vector<std::size_t> carriers;
    bool occupied = false;
};

// Repeated left products preserve the single-family arithmetic.
template<class Fixed>
Fixed polar_times(Fixed value, const Fixed& factor, int n) {
    for (; n > 0; --n) value = value * factor;
    return value;
}

template<class Fixed, class Moment>
PolarMoments<Fixed> polar_moments(const Fixed& temperature, const std::vector<Fixed>& x,
    const std::vector<Fixed>& sigma, const std::vector<Moment>& m, const std::vector<Moment>& moment,
    const std::vector<double>& count, int power) {
    PolarMoments<Fixed> result;
    if (moment.empty()) return result;
    const Fixed scale = Fixed(DEBYE_SQUARED_J_ANGSTROM3) / Fixed(BOLTZMANN_J_PER_K);
    result.reduced.resize(x.size(), Fixed(0));
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (count[i] == 0.0) continue;
        if constexpr (!is_taylor<Moment> && !std::is_constructible_v<double, Moment>) {
            if (IdenticalZero(moment[i])) continue;
        } else if (scalar_lead(moment[i]) == 0.0) continue;
        result.carriers.push_back(i);
        result.occupied |= scalar_lead(x[i]) > 0.0;
        result.reduced[i] = Fixed(count[i]) * moment[i] * moment[i] * scale
            / polar_times(temperature * m[i], sigma[i], power);
    }
    return result;
}

// The support is fixed for one recording, but a change of T, V or a pair
// coordinate can make a denominator singular on replay.
struct PolarGuard {
    const char* family;
    std::optional<std::size_t> entrant;

    template<class Iterator>
    std::string diagnostic(double t, double density, Iterator begin, Iterator end, double a2, double a3) const {
        std::ostringstream message;
        message.precision(17);
        message << family;
        if (entrant) message << " insertion " << *entrant;
        message << (density == 0 ? " zero polar pair coefficient: virial limit unresolved"
            : a2 == 0 ? " unresolved simultaneous zero" : " Pade pole") << " support=";
        for (; begin != end; ++begin) message << (scalar_lead(*begin) > 0.0);
        message << " T=" << t << " rho_m=" << density << " A_2=" << a2 << " A_3=" << a3 << " denominator=" << a2 - a3;
        return message.str();
    }
};

template<class Scalar>
struct PolarChecks {
    std::vector<PolarGuard> guards;
    std::vector<Scalar> orders;
};

template<class Scalar, class Fixed>
PolarTerm<Scalar> polar_pade(const char* family, const Fixed& temperature, const Scalar& r,
    const std::vector<Fixed>& x, const Scalar& b, const Scalar& c, const Scalar& second, const Scalar& third,
    bool occupied, PolarChecks<Scalar>* checks = nullptr, std::optional<std::size_t> entrant = {}) {
    const Scalar a2 = b * r * second, a3 = c * r * r * third;
    const PolarGuard guard{family, entrant};
    const auto fail = [&] {
        const auto number = [](const auto& v) {
            const auto lead = scalar_lead(v);
            if constexpr (!std::is_constructible_v<double, decltype(lead)>) return static_cast<double>(Value(Var2Par(lead)));
            else return static_cast<double>(lead);
        };
        const auto message = guard.diagnostic(number(temperature), number(r) / NUMBER_DENSITY_PER_ANGSTROM3,
            x.begin(), x.end(), number(a2), number(a3));
        if (scalar_lead(r) == 0.0) throw std::runtime_error(message);
        throw core::FluidDomainError(message);
    };
    if constexpr (is_taylor<Scalar>) {
        if (r.c[0] == 0.0) {
            const Scalar u = b * second, v = c * third;
            // At absent support take the variation of each virial, including the DDQ/DQQ triplet.
            if (!occupied) return {a2, a3, r * (u + r * v)};
            if (u.c[0] == 0.0) fail();
            return {a2, a3, r * u * u / (u - r * v)};
        }
    }
    if (!occupied) return {a2, a3, a2};
    if constexpr (!is_taylor<Scalar> && !std::is_constructible_v<double, Scalar>) {
        if (checks) {
            checks->guards.push_back(guard);
            checks->orders.insert(checks->orders.end(), {a2, a3});
            // A singular insertion has no effect on the center. Its column is
            // marked unavailable by forward_zero before any consumer reads it.
            const Scalar denominator = CondExpEq(a2, a3, Scalar(1), a2 - a3);
            return {a2, a3, a2 * a2 / denominator};
        }
    }
    if (scalar_lead(a2 - a3) == 0.0) fail();
    return {a2, a3, a2 * a2 / (a2 - a3)};
}

// EqID: dipolar_helmholtz
// EqID: quadrupolar_helmholtz
// Gross and Vrabec (2006) Eqs. 7-9 (dipole, n = 3) or Gross (2005) Eqs. 8-10 with J_3,ij = 0 (quadrupole, n = 5),
// q_i = n_i M_i^2 / (4 pi eps0 k T m_i sigma_i^n) for the moment M. The unlike energy in J2 is sqrt(eps_i eps_j)
// without k_ij. Only the dipole caps m_ij, m_ijk at 2 (GV2006 p. 1196); Gross (2005) Eqs. 18-19 do not.
template<class Scalar, class Fixed, class ParameterSet>
PolarTerm<Scalar> like_multipole(const Fixed& temperature, const Scalar& r, const Scalar& eta,
    const std::vector<Fixed>& x, const ParameterSet& parameters, const std::vector<Fixed>& sigma,
    const std::vector<Fixed>& epsilon, const PolarMoments<Fixed>& moments,
    bool quadrupole, bool checked_roots, PolarChecks<Scalar>* checks) {
    const auto& polar = moments.carriers;
    const auto& q = moments.reduced;
    const int power = quadrupole ? 5 : 3;
    const auto& m = parameters.segment_count;
    Scalar second = Scalar(0.0);
    Scalar third = Scalar(0.0);
    for (const std::size_t i : polar) {
        const Fixed volume_i = polar_times(sigma[i], sigma[i], power - 1);
        for (const std::size_t j : polar) {
            const Fixed volume_j = polar_times(sigma[j], sigma[j], power - 1);
            const Fixed sigma_ij = 0.5 * (sigma[i] + sigma[j]);
            const Fixed pair_m = m[i] * m[j];
            const Scalar j2 = dipolar_integral<Scalar, Fixed>(
                quadrupole ? QUADRUPOLE_A : DIPOLE_A, quadrupole ? &QUADRUPOLE_B : &DIPOLE_B,
                quadrupole ? scalar_sqrt(pair_m)
                    : scalar_select_less(pair_m, Fixed(DIPOLE_PAIR_CAP), scalar_sqrt(pair_m), Fixed(DIPOLE_CHAIN_CAP)),
                geometric_energy(epsilon[i], epsilon[j], i == j, checked_roots) / temperature, eta);
            Scalar pair = x[i] * x[j] * volume_i * volume_j / polar_times(sigma_ij, sigma_ij, 2 * power - 4) * q[i] * q[j] * j2;
            const auto slot = i * x.size() + j;
            if (quadrupole && !parameters.k_ij_qq_declared.empty() && parameters.k_ij_qq_declared[slot])
                pair *= Fixed(1) - parameters.k_ij_qq[slot];
            second += pair;
            for (const std::size_t k : polar) {
                const Fixed product = pair_m * m[k];
                const Fixed mean = scalar_exp(scalar_log(product) / 3.0);
                const Scalar j3 = dipolar_integral<Scalar, Fixed>(
                    quadrupole ? QUADRUPOLE_C : DIPOLE_C, nullptr,
                    quadrupole ? mean : scalar_select_less(product, Fixed(DIPOLE_TRIPLET_CAP), mean, Fixed(DIPOLE_CHAIN_CAP)),
                    Fixed(0.0), eta);
                const Fixed triplet = sigma_ij * 0.5 * (sigma[i] + sigma[k]) * 0.5 * (sigma[j] + sigma[k]);
                third += polar_times(x[i] * x[j] * x[k] * volume_i * volume_j, sigma[k], power)
                    / polar_times(triplet, triplet, power - 3) * q[i] * q[j] * q[k] * j3;
            }
        }
    }
    // EqID: dipolar_second_order
    // EqID: quadrupolar_second_order
    const Scalar b = quadrupole ? -9.0 * Scalar(PI) / 16.0 : -Scalar(PI);
    // EqID: dipolar_third_order
    // EqID: quadrupolar_third_order
    const Scalar c = quadrupole ? 9.0 * Scalar(PI) * PI / 16.0 : -4.0 * Scalar(PI) * PI / 3.0;
    return polar_pade(quadrupole ? "QQ" : "DD", temperature, r, x, b, c, second, third, moments.occupied, checks);
}

// Vrabec and Gross (2008), ordered DQ35 roles under the FeOs 0.10.1 convention (#466 Addendum 1).
template<class Scalar, class Fixed, class ParameterSet>
PolarTerm<Scalar> cross_multipole(const Fixed& temperature, const Scalar& r, const Scalar& eta,
    const std::vector<Fixed>& x, const ParameterSet& p, const std::vector<Fixed>& sigma,
    const std::vector<Fixed>& epsilon, const PolarMoments<Fixed>& d, const PolarMoments<Fixed>& q, bool checked_roots,
    PolarChecks<Scalar>* checks) {
    const auto n = x.size();
    const bool occupied = d.occupied && q.occupied;
    // On a one-class face factor out the single entrant before division. At vacuum
    // keep the original sums so the coefficient actions include the variation of V.
    const bool face = d.occupied != q.occupied && scalar_lead(r) != 0.0;
    // A density-only series on a fixed face has no entering amount.
    if constexpr (std::is_arithmetic_v<Fixed> || std::is_same_v<Fixed, WiderScalar>)
        if (face) return {};
    std::vector<Fixed> m(n);
    for (std::size_t i = 0; i < n; ++i) {
        const Fixed physical = p.segment_count[i];
        m[i] = scalar_select_less(physical, Fixed(DIPOLE_CHAIN_CAP), physical, Fixed(DIPOLE_CHAIN_CAP));
    }
    std::vector<Scalar> second(face ? n : 1, Scalar(0)), third(second);
    for (const auto i : d.carriers) for (const auto k : q.carriers) {
        const auto s = face ? (d.occupied ? k : i) : 0;
        const Fixed weight = face ? (d.occupied ? x[i] : x[k]) : x[i] * x[k];
        const Fixed ik = 0.5 * (sigma[i] + sigma[k]);
        const Scalar j2 = dipolar_integral<Scalar, Fixed>(DQ_A, &DQ_B, scalar_sqrt(m[i] * m[k]),
            geometric_energy(epsilon[i], epsilon[k], i == k, checked_roots) / temperature, eta);
        const Fixed roles = weight * d.reduced[i] * q.reduced[k];
        Scalar pair = roles * polar_times(sigma[i], sigma[i], 2) * polar_times(sigma[k], sigma[k], 4)
            / polar_times(ik, ik, 4) * j2;
        const auto slot = i * n + k;
        if (!p.k_ij_mu_q_declared.empty() && p.k_ij_mu_q_declared[slot]) pair *= Fixed(1) - p.k_ij_mu_q[slot];
        second[s] += pair;
        for (std::size_t j = 0; j < n; ++j) {
            if (!p.dipole_count[j] && !p.quadrupole_count[j]) continue;
            const Fixed middle = d.reduced[j] + 1.1937350 * q.reduced[j];
            const Fixed length = scalar_exp(scalar_log(m[i] * m[j] * m[k]) / 3.0);
            const Scalar j3 = dipolar_integral<Scalar, Fixed>(DQ_C, nullptr, length, Fixed(0), eta);
            const Fixed sizes = sigma[i] * sigma[j] * sigma[k];
            const Fixed mixed = ik * (0.5 * (sigma[i] + sigma[j])) * (0.5 * (sigma[j] + sigma[k]));
            third[s] += roles * x[j] * middle * polar_times(sizes, sizes, 3) / (mixed * mixed) * j3;
        }
    }
    const Scalar b = -9.0 * Scalar(PI) / 4.0, c = Scalar(PI) * PI;
    if (!face) return polar_pade("DQ", temperature, r, x, b, c, second[0], third[0], occupied, checks);
    PolarTerm<Scalar> result;
    for (const auto s : d.occupied ? q.carriers : d.carriers) {
        const auto term = polar_pade("DQ", temperature, r, x, b, c, second[s], third[s], true, checks, s);
        result.a2 += x[s] * term.a2;
        result.a3 += x[s] * term.a3;
        result.value += x[s] * term.value;
    }
    return result;
}

template<class Scalar, class Fixed, class ParameterSet>
MultipoleTerms<Scalar> multipole_helmholtz(const Fixed& temperature, const Scalar& r, const Scalar& eta,
    const std::vector<Fixed>& x, const ParameterSet& p, const std::vector<Fixed>& sigma, bool checked_roots = false,
    PolarChecks<Scalar>* checks = nullptr) {
    MultipoleTerms<Scalar> terms;
    if (p.dipole_moment_debye.empty() && p.quadrupole_moment_debye_angstrom.empty()) return terms;
    const std::vector<Fixed> epsilon(p.dispersion_energy_over_k.begin(), p.dispersion_energy_over_k.end());
    const auto d = polar_moments(temperature, x, sigma, p.segment_count, p.dipole_moment_debye, p.dipole_count, 3);
    const auto q = polar_moments(temperature, x, sigma, p.segment_count, p.quadrupole_moment_debye_angstrom, p.quadrupole_count, 5);
    if (!d.carriers.empty()) terms.dd = like_multipole(temperature, r, eta, x, p, sigma, epsilon, d, false, checked_roots, checks);
    if (!q.carriers.empty()) terms.qq = like_multipole(temperature, r, eta, x, p, sigma, epsilon, q, true, checked_roots, checks);
    if (!d.carriers.empty() && !q.carriers.empty())
        terms.dq = cross_multipole(temperature, r, eta, x, p, sigma, epsilon, d, q, checked_roots, checks);
    return terms;
}

}  // namespace epcsaft
