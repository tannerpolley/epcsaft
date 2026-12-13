#pragma once

#include "core/numerical_policy.hpp"
#include "core/parameters.hpp"
#include "core/physical_constants.hpp"
#include "core/scalar.hpp"
#include "core/convergence.hpp"

#include <array>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>
#include <utility>

namespace epcsaft {

// EqID: phase_helmholtz_amount_volume
// The mechanical ideal term is deliberately independent of the residual tape.
// Its caller may use an off-normalized composition chart; no normalization is
// implied here.
template <typename Scalar>
Scalar ideal_mechanical_helmholtz(
    const std::vector<Scalar>& amounts, const Scalar& volume, const Scalar& rho0,
    bool clamp_subnormal = true
) {
    if constexpr (std::is_same_v<Scalar, double>) {
        if (!(volume > 0.0) || !std::isfinite(volume)
            || !(rho0 > 0.0) || !std::isfinite(rho0))
            throw std::invalid_argument("invalid ideal mechanical scale");
    }
    Scalar result = Scalar(0.0);
    const Scalar log_scale = scalar_log(volume) + scalar_log(rho0);
    for (const Scalar& amount : amounts) {
        if constexpr (std::is_same_v<Scalar, double>) {
            if (!std::isfinite(amount) || amount < 0.0)
                throw std::invalid_argument("invalid ideal amount");
            if (amount > 0.0) {
                const double log_amount =
                    std::log(clamp_subnormal
                                 ? std::max(amount, std::numeric_limits<double>::min())
                                 : amount);
                result += amount * (log_amount - log_scale - 1.0);
            }
        } else {
            const Scalar log_amount = scalar_log(
                clamp_subnormal
                    ? scalar_select_less(
                        amount, Scalar(std::numeric_limits<double>::min()),
                        Scalar(std::numeric_limits<double>::min()), amount)
                    : amount);
            result += scalar_select_less(
                Scalar(0.0), amount,
                amount * (log_amount - log_scale - Scalar(1.0)),
                Scalar(0.0));
        }
    }
    return result;
}

// Gross and Sadowski (2001) Table 1; FeOs carries extra digits (#222).
inline constexpr std::array<double, 7> A0 = {
    0.9105631445, 0.6361281449, 2.6861347891, -26.547362491,
    97.759208784, -159.59154087, 91.297774084,
};
inline constexpr std::array<double, 7> A1 = {
    -0.3084016918, 0.1860531159, -2.5030047259, 21.419793629,
    -65.255885330, 83.318680481, -33.746922930,
};
inline constexpr std::array<double, 7> A2 = {
    -0.0906148351, 0.4527842806, 0.5962700728, -1.7241829131,
    -4.1302112531, 13.776631870, -8.6728470368,
};
inline constexpr std::array<double, 7> B0 = {
    0.7240946941, 2.2382791861, -4.0025849485, -21.003576815,
    26.855641363, 206.55133841, -355.60235612,
};
inline constexpr std::array<double, 7> B1 = {
    -0.5755498075, 0.6995095521, 3.8925673390, -17.215471648,
    192.67226447, -161.82646165, -165.20769346,
};
inline constexpr std::array<double, 7> B2 = {
    0.0976883116, -0.2557574982, -9.1558561530, 20.642075974,
    -38.804430052, 93.626774077, -29.666905585,
};

// EqID: dipolar_integrals
inline constexpr double DIPOLE_CHAIN_CAP = 2.0;  // Gross and Vrabec (2006), p. 1196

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

template <typename Scalar>
struct HelmholtzResult final {
    Scalar hard_chain;
    Scalar dispersion;
    Scalar association;
    Scalar dipolar;
    Scalar cation_mixing;
};

// Fixed: the scalar of quantities that do not depend on density (temperature and composition), so a
// density series carries only density-dependent arithmetic; the tape and double instantiations take Fixed = Scalar.
template <typename Scalar, typename Fixed>
// EqID: dispersion_polynomial
Scalar polynomial(const std::array<Fixed, 7>& coefficients, const Scalar& eta) {
    Scalar value = coefficients.back();
    for (std::size_t index = coefficients.size() - 1; index > 0; --index) {
        value = value * eta + coefficients[index - 1];
    }
    return value;
}

template <typename Scalar, typename ParameterSet>
// EqID: segment_sigma_correlation
std::vector<Scalar> segment_sigma(
    const Scalar& temperature,
    const ParameterSet& parameters, std::vector<Scalar> sigma = {}
) {
    sigma.assign(parameters.sigma_constant.begin(), parameters.sigma_constant.end());
    for (std::size_t term = 0; term < parameters.sigma_term_component.size(); ++term) {
        const std::size_t component =
            static_cast<std::size_t>(parameters.sigma_term_component[term]);
        sigma[component] += parameters.sigma_term_amplitude[term] *
            scalar_exp(Scalar(parameters.sigma_term_exponent[term]) * temperature);
    }
    return sigma;
}

// A declared charged_molecule_ion keeps self-dispersion and the Gross 2001 (A.9) diameter (Held 2014 Eqs. 21-22).
template <typename ParameterSet>
bool molecular_ion(const ParameterSet& p, std::size_t i) { return !p.molecular_ion.empty() && p.molecular_ion[i] != 0; }
template <typename ParameterSet>
bool gross_diameter(const ParameterSet& p, std::size_t i) { return p.charge_number[i] == 0 || molecular_ion(p, i); }

template <typename Scalar, typename ParameterSet>
// EqID: neutral_segment_diameter
// EqID: ionic_packing_diameter
std::vector<Scalar> segment_diameter(
    const Scalar& temperature,
    const ParameterSet& parameters,
    const std::vector<Scalar>& sigma, std::vector<Scalar> diameter = {}
) {
    diameter.resize(sigma.size());
    for (std::size_t component = 0; component < sigma.size(); ++component) {
        diameter[component] = gross_diameter(parameters, component)
            ? sigma[component] *
                (Scalar(1.0) - Scalar(0.12) * scalar_exp(
                    Scalar(-3.0)
                        * Scalar(parameters.dispersion_energy_over_k[component])
                        / temperature
                ))
            : Scalar(parameters.packing_diameter_angstrom[component]);
    }
    return diameter;
}

// EqID: packing_moments
// Density-independent composition moments, Gross and Sadowski (2001), A.8.
template <std::size_t Count = 4, typename Fixed, typename ParameterSet>
std::array<Fixed, Count> composition_moments(const std::vector<Fixed>& x,
    const ParameterSet& parameters, const std::vector<Fixed>& diameter) {
    std::array<Fixed, Count> moments{};
    if constexpr (Count == 0) return moments;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const Fixed segments = x[i] * parameters.segment_count[i];
        // EqID: mean_segment_count
        moments[0] += segments;
        Fixed power(1.0);
        for (std::size_t order = 1; order < Count; ++order) {
            power *= diameter[i];
            moments[order] += segments * power;
        }
    }
    return moments;
}

template <typename Scalar, typename Fixed>
// EqID: packing_fraction
Scalar packing_fraction_from_geometry(
    const Scalar& molar_density,
    const Fixed& moment
) {
    const Scalar eta = (Scalar(PI) / 6.0) * molar_density * NUMBER_DENSITY_PER_ANGSTROM3 * moment;
    // EqID: close_packing_fraction
    // The one fluid-domain refusal: a non-finite, non-positive or close-packed density reaches no Helmholtz or
    // association term. Model entries call it on the central double state before recording or replaying a tape.
    const auto refuse = [](const auto& density, const auto& packing) {
        if (!(density > 0.0 && packing < policy::CLOSE_PACKING_FRACTION.value))
            throw core::FluidDomainError("packing fraction outside the fluid domain");
    };
    if constexpr (std::is_floating_point_v<Scalar> || std::is_same_v<Scalar, WiderScalar>) refuse(molar_density, eta);
    else if constexpr (is_taylor<Scalar>) {
        // Analytic series may be centered at vacuum; ordinary physical states remain strictly positive.
        using wide_math::isfinite;
        if (!(scalar_lead(molar_density) >= 0.0 && isfinite(scalar_lead(molar_density))
            && scalar_lead(eta) < policy::CLOSE_PACKING_FRACTION.value))
            throw core::FluidDomainError("packing fraction outside the fluid domain");
    }
    return eta;
}

template <typename Scalar, typename ParameterSet, typename Fixed>
Scalar packing_fraction_from_geometry(const Scalar& density, const std::vector<Fixed>& x,
    const ParameterSet& p, const std::vector<Fixed>& diameter) {
    return packing_fraction_from_geometry(density, p.ideal_gas ? Fixed(0.0) : composition_moments(x, p, diameter)[3]);
}

// EqID: packing_moments
// zeta_3 comes from packing_fraction_from_geometry, the owner of the density bound.
template <typename Scalar, typename ParameterSet, typename Fixed>
std::array<Scalar, 4> packing_moments(
    const Scalar& molar_density,
    const std::vector<Fixed>& mole_fractions,
    const ParameterSet& parameters,
    const std::vector<Fixed>& diameter,
    const std::array<Fixed, 4>* prepared = nullptr
) {
    const Scalar number_density = molar_density * NUMBER_DENSITY_PER_ANGSTROM3;
    std::array<Scalar, 4> zeta;
    const auto moments = prepared ? *prepared : composition_moments(mole_fractions, parameters, diameter);
    for (std::size_t order = 0; order < 3; ++order)
        zeta[order] = (Scalar(PI) / 6.0) * number_density * moments[order];
    zeta[3] = packing_fraction_from_geometry(molar_density, moments[3]);
    return zeta;
}

// EqID: hard_sphere_contact
// Contact value at reduced diameter d_i d_j/(d_i + d_j); d_i/2 for a like pair.
template <typename Scalar, typename Fixed>
Scalar hard_sphere_contact_departure(const Fixed& reduced_diameter, const Scalar& zeta_2, const Scalar& eta) {
    const Scalar one_minus_eta = Scalar(1.0) - eta;
    return eta / one_minus_eta
        + 3.0 * reduced_diameter * zeta_2 / (one_minus_eta * one_minus_eta)
        + 2.0 * reduced_diameter * reduced_diameter * zeta_2 * zeta_2
            / (one_minus_eta * one_minus_eta * one_minus_eta);
}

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

template <typename Scalar, typename ParameterSet, typename Fixed>
// EqID: dipolar_helmholtz
// EqID: quadrupolar_helmholtz
// Gross and Vrabec (2006) Eqs. 7-9 (dipole, n = 3) or Gross (2005) Eqs. 8-10 with J_3,ij = 0 (quadrupole, n = 5),
// q_i = n_i M_i^2 / (4 pi eps0 k T m_i sigma_i^n) for the moment M. The unlike energy in J2 is sqrt(eps_i eps_j)
// without k_ij. Only the dipole caps m_ij, m_ijk at 2 (GV2006 p. 1196); Gross (2005) Eqs. 18-19 do not.
Scalar multipole_helmholtz(
    const Fixed& temperature, const Scalar& number_density, const Scalar& eta,
    const std::vector<Fixed>& x, const ParameterSet& parameters,
    const std::vector<Fixed>& sigma, const std::vector<Fixed>& epsilon, bool quadrupole, bool checked_roots
) {
    const std::size_t size = x.size();
    const Fixed scale = Fixed(DEBYE_SQUARED_J_ANGSTROM3) / Fixed(BOLTZMANN_J_PER_K);
    const auto& moment = quadrupole ? parameters.quadrupole_moment_debye_angstrom : parameters.dipole_moment_debye;
    const auto& count = quadrupole ? parameters.quadrupole_count : parameters.dipole_count;
    const int power = quadrupole ? 5 : 3;
    // value * factor^n as repeated left products, keeping the dipole's operation order.
    const auto times = [](Fixed value, const Fixed& factor, int n) {
        for (; n > 0; --n) value = value * factor;
        return value;
    };
    const auto chain = [quadrupole](const Fixed& m) {
        return quadrupole ? m : scalar_select_less(m, Fixed(DIPOLE_CHAIN_CAP), m, Fixed(DIPOLE_CHAIN_CAP));
    };
    std::vector<Fixed> q(size, Fixed(0.0));
    std::vector<std::size_t> polar;
    for (std::size_t i = 0; i < size; ++i) {
        // Active moments stay positive. Only fixed records can remove a species from the sum.
        if (count[i] == 0.0 || scalar_lead(moment[i]) == 0.0) continue;
        polar.push_back(i);
        q[i] = Fixed(count[i]) * moment[i] * moment[i] * scale / times(temperature * parameters.segment_count[i], sigma[i], power);
    }
    Scalar second = Scalar(0.0);
    Scalar third = Scalar(0.0);
    for (const std::size_t i : polar) {
        const Fixed volume_i = times(sigma[i], sigma[i], power - 1);
        for (const std::size_t j : polar) {
            const Fixed volume_j = times(sigma[j], sigma[j], power - 1);
            const Fixed sigma_ij = 0.5 * (sigma[i] + sigma[j]);
            const Scalar j2 = dipolar_integral<Scalar, Fixed>(
                quadrupole ? QUADRUPOLE_A : DIPOLE_A, quadrupole ? &QUADRUPOLE_B : &DIPOLE_B,
                chain(scalar_sqrt(parameters.segment_count[i] * parameters.segment_count[j])),
                geometric_energy(epsilon[i], epsilon[j], i == j, checked_roots) / temperature, eta);
            second += x[i] * x[j] * volume_i * volume_j / times(sigma_ij, sigma_ij, 2 * power - 4) * q[i] * q[j] * j2;
            for (const std::size_t k : polar) {
                const Scalar j3 = dipolar_integral<Scalar, Fixed>(
                    quadrupole ? QUADRUPOLE_C : DIPOLE_C, nullptr,
                    chain(scalar_exp(scalar_log(parameters.segment_count[i]
                        * parameters.segment_count[j] * parameters.segment_count[k]) / 3.0)),
                    Fixed(0.0), eta);
                const Fixed triplet = sigma_ij * 0.5 * (sigma[i] + sigma[k]) * 0.5 * (sigma[j] + sigma[k]);
                third += times(x[i] * x[j] * x[k] * volume_i * volume_j, sigma[k], power)
                    / times(triplet, triplet, power - 3) * q[i] * q[j] * q[k] * j3;
            }
        }
    }
    if constexpr (is_taylor<Scalar>) {
        if (number_density.c[0] == 0.0) {
            // At vacuum cancel density before the Padé quotient, retaining its three-body coefficient.
            const Scalar pair = (quadrupole ? -9.0 * Scalar(PI) / 16.0 : -Scalar(PI)) * second;
            const Scalar triplet = (quadrupole ? 9.0 * Scalar(PI) * PI / 16.0 : -4.0 * Scalar(PI) * PI / 3.0) * third;
            if (pair.c[0] == 0.0) {
                for (const auto i : polar)
                    if (x[i] > Fixed(0.0))
                        throw std::runtime_error("zero polar pair coefficient: virial limit unresolved");
                return number_density * pair;
            }
            return number_density * pair * pair / (pair - number_density * triplet);
        }
    }
    // EqID: dipolar_second_order
    // EqID: quadrupolar_second_order
    const Scalar a2 = (quadrupole ? -9.0 * Scalar(PI) / 16.0 : -Scalar(PI)) * number_density * second;
    // EqID: dipolar_third_order
    // EqID: quadrupolar_third_order
    const Scalar a3 = (quadrupole ? 9.0 * Scalar(PI) * PI / 16.0 : -4.0 * Scalar(PI) * PI / 3.0) * number_density * number_density * third;
    // a_polar = A2 / (1 - A3/A2). With every moment absent A2 = A3 = 0 and the Pade factor
    // is taken as its limit 1; both selected operands avoid 0/0 on the tape.
    return a2 * scalar_select_less(Scalar(0.0), a2 * a2, a2, Scalar(1.0))
        / scalar_select_less(Scalar(0.0), a2 * a2, a2 - a3, Scalar(1.0));
}

template <typename Scalar>
Scalar centered_temperature_power(const Scalar& temperature, double reference, int power) {
    Scalar basis(1.0);
    if (power > 0) {
        const Scalar shift = temperature - Scalar(reference);
        for (int p = 0; p < power; ++p) basis *= shift;
    }
    return basis;
}

// EqID: pair_parameter_temperature_law
// q(T) = a_0 + a_1 (T - T_r) + a_2 (T - T_r)^2 + a_3 (T - T_r)^3 + s (1/T - 1/T_r) of every declared law.
template <typename Fixed, typename ParameterSet>
std::vector<Fixed> temperature_law_values(const Fixed& temperature, const ParameterSet& parameters, std::vector<Fixed> values = {}) {
    values.assign(parameters.temperature_law_reference_k.size(), Fixed(0.0));
    for (std::size_t term = 0; term < parameters.temperature_law_term_law.size(); ++term) {
        const auto law = static_cast<std::size_t>(parameters.temperature_law_term_law[term]);
        const double reference = parameters.temperature_law_reference_k[law];
        const int power = parameters.temperature_law_term_power[term];
        const Fixed basis = power < 0 ? Fixed(1.0) / temperature - Fixed(1.0) / Fixed(reference)
            : centered_temperature_power(temperature, reference, power);
        values[law] += parameters.temperature_law_coefficient[term] * basis;
    }
    return values;
}

// EqID: unsymmetrical_electrostatic_mixing
// J(x)/x^2, #467 R3. Keep inactive arguments inside the overlap on replay:
// one tape serves compositions and temperatures on either side of both joins.
template<class Scalar>
Scalar scaled_mixing_integral(const Scalar& x) {
    static constexpr double low[][2] = {
        {0.16666666666666666, -0.06995171418964034},
        {0.16666666666666666, 0.0487679404017295},
        {0.10416666666666667, 0.06452750948918409},
        {0.05, 0.04185712671511063},
        {0.019849537037037037, 0.019937280444728547},
        {0.006772486772486773, 0.007736330867860822},
        {0.0020340401785714285, 0.0025642039643926293},
        {0.0005467722068251169, 0.0007462396146241693},
        {0.00013318804365560524, 0.00019420616906087372},
        {2.9684601113172543e-05, 4.5798618258637954e-05},
        {6.100847563605617e-06, 9.886365839716124e-06},
        {1.1637088103916885e-06, 1.969270787671916e-06},
        {2.0713740610754259e-07, 3.643460266820411e-07},
        {3.4566854719941776e-08, 6.295808837891707e-08},
        {5.430102556900767e-09, 1.0208271147132834e-08},
        {8.058365194738725e-10, 1.5594553565960624e-09},
        {1.1332961156963523e-10, 2.2524181855487556e-10},
        {1.514665711989585e-11, 3.0855688056287117e-11},
        {1.9286897540140395e-12, 4.020103367865961e-12},
        {2.3451451173054665e-13, 4.993852292516289e-13},
        {2.72858617922616e-14, 5.92796372318537e-14},
        {3.0435924223831218e-15, 6.738001454622174e-15},
        {3.2603777411661983e-16, 7.347144757179002e-16},
        {3.359491511388793e-17, 7.698503159319139e-17},
        {3.3345856636979086e-18, 7.763775235695179e-18},
        {3.192745360013885e-19, 7.546488618495311e-19},
        {2.9525013058020124e-20, 7.079491775749904e-20},
        {2.6401646480963323e-21, 6.4177522850378684e-21},
        {2.285413751809167e-22, 5.628452753346669e-22},
        {1.9170736769181155e-23, 4.7806675151973605e-23},
        {1.5598126368107587e-24, 3.936585808937305e-24},
        {1.2321399968214655e-25, 3.145528504408124e-25},
        {9.457427566923808e-27, 2.4411620880097197e-26},
        {7.059300823907766e-28, 1.841588387353515e-27},
        {5.128107741065547e-29, 1.3515271809876462e-28},
        {3.628045821171383e-30, 9.65645505128712e-30},
        {2.5015294897317063e-31, 6.721690630171228e-31},
        {1.682045493550691e-32, 4.561402051662062e-32},
        {1.103664721670752e-33, 3.019629582601804e-33},
        {7.070645008170682e-35, 1.9512247198548226e-34},
        {4.4253383788467914e-36, 1.2314290226622724e-35},
    };
    static constexpr double high[] = {
        -0.09676640803597256, -0.11382994278969562, 0.011094193717981373,
        0.03998507723010046, 0.006169274924227218, -0.009045721130663608,
        -0.0025028746161728124, 0.0016068866112965766, 0.00062072462214061,
        -0.0002349174881749174, -0.00012509096771555554, 2.9495381181412706e-05,
        2.0956392214324208e-05, -2.884316630461522e-06, -2.9561637245971628e-06,
        1.2239898212545301e-07, 3.4864493364544337e-07, 3.011383320752021e-08,
        -3.25670714859427e-08, -9.677582460946082e-09, 1.7261078050575585e-09,
        1.6251859729049112e-09, 1.7218864154949948e-10, -1.7678587172021628e-10,
        -7.066791419755085e-11, 6.803338321321289e-12, 1.2376159412323824e-11,
        2.3685863277772722e-12, -1.2781960516961028e-12, -7.355505323206349e-13,
        5.49428816580438e-16, 1.2198492848223617e-13, 3.453238693826164e-14,
        -1.1002865916099612e-14, -9.1252241317452e-15, -6.713759095722084e-16,
        1.4309851831375066e-15, 5.294654154837415e-16, -1.093852945227225e-16,
        -1.285923270379385e-16, -1.6263952305884875e-17, 1.9490789677071616e-17,
        8.618300778235819e-18, -1.2892492619771646e-18, -2.022686741368638e-18,
        -3.2673284304597054e-19, 3.1238604538145536e-19, 1.8344588689113506e-19,
    };
    const Scalar left(policy::ION_MIXING_JOIN_LOW.value), right(policy::ION_MIXING_JOIN_HIGH.value);
    const Scalar a = scalar_select_less(x, right, x, right);
    Scalar series(0), logarithm(0);
    for (std::size_t n = std::size(low); n-- > 0;) {
        series = series * a + low[n][1];
        logarithm = logarithm * a + low[n][0];
    }
    const Scalar lo = series - scalar_log(a) * logarithm;
    const Scalar b = scalar_select_less(x, left, left, x);
    const Scalar z4 = scalar_sqrt(left / b);
    const Scalar u = 2.0 * scalar_sqrt(scalar_sqrt(z4)) - 1.0;
    Scalar next(0), after(0);
    for (std::size_t n = std::size(high); --n > 0;) {
        const Scalar current = high[n] + 2.0 * u * next - after;
        after = next;
        next = current;
    }
    const Scalar hi = (0.25 + z4 * (high[0] + u * next - after)) / b;
    const Scalar t = scalar_log(scalar_select_less(a, left, left, a) / left) / scalar_log(right / left);
    const Scalar d = scalar_select_less(t, Scalar(0.5), t, Scalar(1) - t);
    const Scalar weight = d*d*d*d * (35.0 - d * (84.0 - d * (70.0 - 20.0*d)));
    return scalar_select_less(t, Scalar(0.5), lo + weight * (hi - lo), hi + weight * (lo - hi));
}

// EqID: unsymmetrical_electrostatic_mixing
template<class Scalar>
Scalar electrostatic_mixing(double zi, double zj, const Scalar& slope, const Scalar& strength) {
    const Scalar root = scalar_sqrt(strength);
    const auto term = [&](double product) {
        const Scalar b = (6.0 * product) * slope;
        return b * b * scaled_mixing_integral(b * root);
    };
    return (zi * zj / 4.0) * (term(zi*zj) - 0.5 * (term(zi*zi) + term(zj*zj)));
}

// EqID: cation_pair_triple_mixing_helmholtz
template <typename Scalar, typename ParameterSet>
Scalar cation_mixing_helmholtz(const std::vector<Scalar>& x, const ParameterSet& parameters,
                               const Scalar& temperature = Scalar(0)) {
    if (parameters.cation_mixing.empty()) return Scalar(0.0);
    Scalar result(0.0);
    std::vector<Scalar> laws;
    const auto& charge = parameters.charge_number;
    for (std::size_t r = 0; r < parameters.cation_mixing.size(); ++r) {
        const auto& record = parameters.cation_mixing[r];
        const auto [s, i, j, k] = record.participants;
        if (record.dry(x) && (x[i] == Scalar(0.0) || x[j] == Scalar(0.0))) continue;
        Scalar mass = parameters.molar_mass_kg_per_mol[s] * x[s];
        for (int solvent : record.additional_solvents) mass += parameters.molar_mass_kg_per_mol[solvent] * x[solvent];
        if (!(mass > Scalar(0.0))) throw core::FluidDomainError("cation mixing requires positive solvent mass");
        Scalar theta = parameters.cation_pair_mixing[r];
        if (record.unsymmetrical(charge)) {
            if (laws.empty()) laws = temperature_law_values(temperature, parameters);
            const Scalar& slope = laws[record.slope_law];
            Scalar ionic(0);
            for (std::size_t l = 0; l < charge.size(); ++l)
                if (charge[l]) ionic += x[l] * (double(charge[l]) * charge[l]);
            if (ionic > Scalar(0))
                theta += electrostatic_mixing(charge[i], charge[j], slope, ionic / (2.0 * mass));
        }
        result += 2.0 * theta * x[i] * x[j] / mass
            + parameters.cation_triple_mixing[r] * x[i] * x[j] * x[k] / (mass * mass);
    }
    return result;
}

// A declared law has at least one slot, so `size` is at least 1.
inline std::string law_domain_failure(const char* quantity, std::size_t slot, std::size_t size, double temperature) {
    size = std::max<std::size_t>(size, 1);
    return std::string("invalid evaluated ") + quantity + " for pair " + std::to_string(slot / size) + "/"
        + std::to_string(slot % size) + " at T = " + std::to_string(temperature) + " K";
}

inline bool admitted_law_value(TemperatureLaw target, double value) {
    return std::isfinite(value) && (target != TemperatureLaw::Lij || value < 1.0)
        && (target < TemperatureLaw::AssociationEnergyOverK || value >= 0.0);
}

// The law value owning `slot` (row-major over `size`, smaller index first). An evaluated value outside its
// quantity's domain is refused with its target and temperature, never clamped: finite k_ij, l_ij < 1
// (positive unlike diameter), nonnegative association energy and volume.
template <typename Fixed, typename ParameterSet>
std::optional<Fixed> temperature_law_value(const Fixed& temperature, const ParameterSet& parameters,
    const std::vector<Fixed>& laws, TemperatureLaw target, std::size_t slot, std::size_t size) {
    for (const auto& [owner, owned, law] : parameters.temperature_law_slot) {
        if (owner != static_cast<int>(target) || static_cast<std::size_t>(owned) != slot) continue;
        const Fixed& value = laws[static_cast<std::size_t>(law)];
        if constexpr (std::is_same_v<Fixed, double>) {
            if (!admitted_law_value(target, value))
                throw core::FluidDomainError(law_domain_failure(
                    target <= TemperatureLaw::Kij ? "k_ij" : target == TemperatureLaw::Lij ? "l_ij"
                    : target == TemperatureLaw::AssociationVolume ? "association_volume" : "association_energy_over_k",
                    slot, size, temperature));
        }
        return value;
    }
    return std::nullopt;
}

// k_ij or l_ij of components (i, j) at this temperature: its law, else the stored constant with the
// legacy reciprocal-temperature k_ij term in its original operation order.
template <typename Fixed, typename ParameterSet>
Fixed pair_correction(const Fixed& temperature, const ParameterSet& parameters, const std::vector<Fixed>& laws,
    TemperatureLaw target, std::size_t i, std::size_t j) {
    const std::size_t size = parameters.segment_count.size(), pair = i * size + j;
    if (!laws.empty())
        if (auto value = temperature_law_value(temperature, parameters, laws, target, std::min(i, j) * size + std::max(i, j), size))
            return *value;
    if (target == TemperatureLaw::Lij) return parameters.l_ij[pair];
    const double reference_temperature = parameters.k_ij_reference_temperature_k[pair];
    Fixed k_ij = parameters.k_ij[pair];
    if (reference_temperature > 0.0) {
        k_ij += parameters.k_ij_reciprocal_temperature_slope[pair]
            * (Fixed(1.0) / temperature - Fixed(1.0) / Fixed(reference_temperature));
    }
    return k_ij;
}

template <typename Scalar, typename = void>
inline constexpr bool has_ad_variable = false;
template <typename Scalar>
inline constexpr bool has_ad_variable<Scalar, std::void_t<decltype(Variable(std::declval<const Scalar&>()))>> = true;

// True when a parameter value is nonzero or carries a derivative (an active tape coordinate, a series direction).
template <typename Scalar>
bool scalar_live(const Scalar& value) {
    if constexpr (is_taylor<Scalar>) return std::any_of(value.c.begin(), value.c.end(), [](const auto& c) { return scalar_live(c); });
    else if constexpr (has_ad_variable<Scalar>) return Variable(value) || Value(value) != 0.0;
    else return value != 0.0;
}

// EqID: pathway_weight
// w = sigma(z) and 1 - w = sigma(-z), z = b_0 + b_alpha (alpha - 1/2) + b_T (T - 353.15 K)/(40 K), alpha = x_a / x_b.
// Both weights are formed from e = exp(-|z|) <= 1, so neither overflows and the smaller keeps its relative
// precision; the branch stays live on a tape. alpha enters only with a nonzero or active b_alpha, and is then
// refused at x_b = 0 rather than clipped.
template <typename Fixed, typename ParameterSet>
std::array<Fixed, 2> pathway_weights(const Fixed& temperature, const std::vector<Fixed>& x, const ParameterSet& parameters) {
    const auto& b = parameters.pathway_weight;
    Fixed z = b[0] + b[2] * (temperature - 353.15) / 40.0;
    if (scalar_live(b[1])) {
        const auto [numerator, denominator] = parameters.pathway_loading;
        if (!(scalar_lead(x[static_cast<std::size_t>(denominator)]) > 0.0))
            throw core::FluidDomainError("pathway weight loading undefined: zero loading-denominator amount");
        z += b[1] * (x[static_cast<std::size_t>(numerator)] / x[static_cast<std::size_t>(denominator)] - 0.5);
    }
    const Fixed e = scalar_exp(-scalar_select_less(z, Fixed(0.0), -z, z));
    const Fixed large = Fixed(1.0) / (Fixed(1.0) + e);
    const Fixed small = e / (Fixed(1.0) + e);
    return {scalar_select_less(z, Fixed(0.0), small, large), scalar_select_less(z, Fixed(0.0), large, small)};
}

template <typename Fixed>
std::pair<std::array<Fixed, 7>, std::array<Fixed, 7>> dispersion_coefficients(const Fixed& mean_segment_count) {
    // EqID: dispersion_chain_coefficients
    const Fixed chain_factor_1 =
        (mean_segment_count - 1.0) / mean_segment_count;
    const Fixed chain_factor_2 = chain_factor_1 *
        (mean_segment_count - 2.0) / mean_segment_count;
    std::array<Fixed, 7> a{};
    std::array<Fixed, 7> b{};
    for (std::size_t i = 0; i < a.size(); ++i) {
        a[i] = A0[i] + chain_factor_1 * A1[i] + chain_factor_2 * A2[i];
        b[i] = B0[i] + chain_factor_1 * B1[i] + chain_factor_2 * B2[i];
    }
    return {a, b};
}

template <typename Fixed, typename ParameterSet>
Fixed dispersion_correction(const Fixed& temperature, const ParameterSet& parameters,
    const std::vector<Fixed>& laws, const std::array<Fixed, 2>& weights, std::size_t i, std::size_t j) {
    const auto size = parameters.segment_count.size();
    Fixed k_ij = pair_correction(temperature, parameters, laws, TemperatureLaw::Kij, i, j);
    // EqID: pathway_weighted_cross_dispersion
    if (!parameters.pathway_weight.empty())
        if (auto complement = temperature_law_value(temperature, parameters, laws, TemperatureLaw::KijComplement,
                std::min(i, j) * size + std::max(i, j), size))
            k_ij = weights[0] * k_ij + weights[1] * *complement;
    return k_ij;
}

// EqID: same_sign_ionic_dispersion
inline bool dispersion_excluded(const FixedParameters& p, std::size_t i, std::size_t j) {
    return p.ionic_dispersion.is(IonicDispersion::ExcludeSameSign) && p.charge_number[i] * p.charge_number[j] > 0
        && !(molecular_ion(p, i) && molecular_ion(p, j));
}

// Energy-weighted composition-pair moments for dispersion.
template <typename Fixed, typename ParameterSet>
std::array<Fixed, 2> composition_moments(const Fixed& temperature, const std::vector<Fixed>& mole_fractions,
    const ParameterSet& parameters, const std::vector<Fixed>& sigma, bool checked_roots = false) {
    const std::size_t size = parameters.segment_count.size();
    Fixed first_moment = Fixed(0.0);
    Fixed second_moment = Fixed(0.0);
    const auto laws = temperature_law_values(temperature, parameters);
    const bool weighted = !parameters.pathway_weight.empty();
    const auto weights = weighted ? pathway_weights(temperature, mole_fractions, parameters) : std::array<Fixed, 2>{};
    for (std::size_t i = 0; i < size; ++i) {
        for (std::size_t j = 0; j < size; ++j) {
            // EqID: cross_segment_diameter
            const Fixed sigma_ij = Fixed(0.5) * (sigma[i] + sigma[j])
                * (Fixed(1.0) - pair_correction(temperature, parameters, laws, TemperatureLaw::Lij, i, j));
            const Fixed k_ij = dispersion_correction(temperature, parameters, laws, weights, i, j);
            // EqID: cross_dispersion_energy
            const Fixed epsilon_i = Fixed(parameters.dispersion_energy_over_k[i]);
            const Fixed epsilon_j = Fixed(parameters.dispersion_energy_over_k[j]);
            const Fixed epsilon_ij = dispersion_excluded(parameters, i, j)
                ? Fixed(0.0)
                : geometric_energy(epsilon_i, epsilon_j, i == j, checked_roots) * (Fixed(1.0) - k_ij);
            const Fixed weight = mole_fractions[i] * mole_fractions[j] *
                parameters.segment_count[i] * parameters.segment_count[j] *
                sigma_ij * sigma_ij * sigma_ij;
            // EqID: dispersion_first_moment
            first_moment += weight * epsilon_ij / temperature;
            // EqID: dispersion_second_moment
            second_moment += weight * epsilon_ij * epsilon_ij /
                (temperature * temperature);
        }
    }
    return {first_moment, second_moment};
}

template <typename Fixed>
struct IsothermMoments final {
    std::array<Fixed, 4> packing;
    std::pair<std::array<Fixed, 7>, std::array<Fixed, 7>> coefficients;
    std::array<Fixed, 2> pair;
};

// B_a = sum_b x_c(b) n_b X_b Delta_ab, the bonded density of every site a.
template <typename Scalar, typename ParameterSet, typename Fixed>
std::vector<Scalar> bonded_densities(
    const std::vector<Fixed>& mole_fractions,
    const ParameterSet& parameters,
    const std::vector<Scalar>& site_fractions,
    const std::vector<Scalar>& delta, std::vector<Scalar> bonded = {}
) {
    const std::size_t sites = parameters.site_component.size();
    bonded.assign(sites, Scalar(0.0));
    for (std::size_t a = 0; a < sites; ++a)
        for (std::size_t b = 0; b < sites; ++b)
            bonded[a] += mole_fractions[static_cast<std::size_t>(parameters.site_component[b])]
                * parameters.site_multiplicity[b] * site_fractions[b] * delta[a * sites + b];
    return bonded;
}

template <typename Scalar>
Scalar mass_action_residual(const Scalar& site, const Scalar& bonded_fraction) {
    return site * (Scalar(1.0) + bonded_fraction) - Scalar(1.0);
}

template <typename Scalar, typename ParameterSet, typename Fixed>
std::pair<std::vector<Scalar>, std::vector<Scalar>> association_products(const Scalar& density,
    const std::vector<Fixed>& x, const ParameterSet& p, const std::vector<Scalar>& sites,
    const std::vector<Scalar>& delta, std::pair<std::vector<Scalar>, std::vector<Scalar>> products = {}) {
    if (p.site_component.empty()) return {};
    auto& [q, residuals] = products;
    q = bonded_densities(x, p, sites, delta, std::move(q));
    residuals.resize(q.size());
    for (std::size_t a = 0; a < q.size(); ++a) {
        q[a] *= density * NUMBER_DENSITY_PER_ANGSTROM3;
        residuals[a] = mass_action_residual(sites[a], q[a]);
    }
    return products;
}

template <typename Scalar, typename ParameterSet, typename Fixed>
HelmholtzResult<Scalar> residual_helmholtz(
    const Fixed& temperature,
    const Scalar& molar_density,
    const std::vector<Fixed>& mole_fractions,
    const ParameterSet& parameters,
    const std::vector<Fixed>& sigma,
    const std::vector<Fixed>& diameter,
    const std::vector<Scalar>& site_fraction,
    const std::pair<std::vector<Scalar>, std::vector<Scalar>>& products,
    const IsothermMoments<Fixed>* prepared = nullptr, bool checked_roots = false
) {
    if (parameters.ideal_gas) return {Scalar(0), Scalar(0), Scalar(0), Scalar(0), Scalar(0)};
    const std::size_t size = parameters.segment_count.size();
    // EqID: angstrom_number_density
    const Scalar number_density = molar_density * NUMBER_DENSITY_PER_ANGSTROM3;
    // EqID: mean_segment_count
    const auto packing = prepared ? prepared->packing : composition_moments(mole_fractions, parameters, diameter);
    const Fixed& mean_segment_count = packing[0];
    const Fixed ratio = packing[2] / packing[3];
    const Fixed shape = ratio * ratio * (packing[2] / packing[0]);
    const Fixed contact_shape = packing[1] * packing[2] / (packing[0] * packing[3]);
    const Scalar eta = packing_fraction_from_geometry(molar_density, packing[3]);
    const Scalar zeta_2 = (Scalar(PI) / 6.0) * number_density * packing[2];
    const Scalar one_minus_eta = Scalar(1.0) - eta;
    // EqID: hard_sphere_helmholtz
    const Scalar hard_sphere = 3.0 * contact_shape * eta / one_minus_eta
        + shape * eta / (one_minus_eta * one_minus_eta) + (shape - 1.0) * scalar_log1p(-eta);

    // EqID: hard_chain_helmholtz
    Scalar hard_chain = mean_segment_count * hard_sphere;
    for (std::size_t i = 0; i < size; ++i) {
        hard_chain -= mole_fractions[i] * (parameters.segment_count[i] - 1.0) *
            scalar_log1p(hard_sphere_contact_departure(diameter[i] / Fixed(2.0), zeta_2, eta));
    }

    const auto coefficients = prepared ? prepared->coefficients : dispersion_coefficients(mean_segment_count);
    const auto& [a, b] = coefficients;
    // EqID: dispersion_integral_one
    const Scalar integral_1 = polynomial(a, eta);
    // EqID: dispersion_integral_two
    const Scalar integral_2 = polynomial(b, eta);
    const Scalar eta_2 = eta * eta;
    const Scalar eta_3 = eta_2 * eta;
    const Scalar eta_4 = eta_3 * eta;
    // EqID: dispersion_compressibility_factor
    const Scalar c1 = Scalar(1.0) /
        (Scalar(1.0) +
         mean_segment_count * (8.0 * eta - 2.0 * eta_2) /
             (one_minus_eta * one_minus_eta * one_minus_eta * one_minus_eta) +
         (1.0 - mean_segment_count) *
             (20.0 * eta - 27.0 * eta_2 + 12.0 * eta_3 - 2.0 * eta_4) /
             ((one_minus_eta * (Scalar(2.0) - eta)) *
              (one_minus_eta * (Scalar(2.0) - eta))));

    const auto moments = prepared ? prepared->pair : composition_moments(temperature, mole_fractions, parameters, sigma, checked_roots);
    const auto& [first_moment, second_moment] = moments;
    // EqID: dispersion_helmholtz
    const Scalar dispersion =
        -2.0 * Scalar(PI) * number_density * integral_1 * first_moment -
        PI * number_density * mean_segment_count * c1 * integral_2 * second_moment;

    // Optional: an undeclared polar family leaves the dipole and quadrupole arrays empty.
    Scalar dipolar = Scalar(0.0);
    const bool quadrupole = !parameters.quadrupole_moment_debye_angstrom.empty();
    if (quadrupole || !parameters.dipole_moment_debye.empty()) {
        const std::vector<Fixed> epsilon(
            parameters.dispersion_energy_over_k.begin(), parameters.dispersion_energy_over_k.end());
        dipolar = multipole_helmholtz(
            temperature, number_density, eta, mole_fractions, parameters, sigma, epsilon, quadrupole, checked_roots);
    }

    // EqID: association_helmholtz
    // EqID: pathway_weighted_association_helmholtz
    // EqID: symmetric_reactive_site_correction
    // A declared block weighs each stationary site summand by w or 1 - w; a corrected site keeps (1 - X) of its
    // summand: omega_2 = 1 - X removes -X ell of the reactive site, off the root too.
    const bool blocks = !parameters.site_pathway.empty() || !parameters.site_correction.empty();
    const auto weights = parameters.pathway_weight.empty() ? std::array<Fixed, 2>{}
        : pathway_weights(temperature, mole_fractions, parameters);
    Scalar association = Scalar(0.0);
    for (std::size_t site = 0; site < site_fraction.size(); ++site) {
        const std::size_t component =
            static_cast<std::size_t>(parameters.site_component[site]);
        Scalar term = mole_fractions[component] *
            parameters.site_multiplicity[site] *
            (-scalar_log1p(products.first[site]) + site_fraction[site] * products.first[site] / 2.0
                + (scalar_log1p(products.second[site]) - products.second[site]));
        if (blocks) {
            if (!parameters.site_correction.empty() && parameters.site_correction[site]) term -= site_fraction[site] * term;
            if (!parameters.site_pathway.empty() && parameters.site_pathway[site])
                term *= weights[static_cast<std::size_t>(parameters.site_pathway[site] - 1)];
        }
        association += term;
    }
    return {hard_chain, dispersion, association, dipolar, cation_mixing_helmholtz(mole_fractions, parameters, temperature)};
}

// EqID: residual_helmholtz
// N a_res in one addition order, shared by the tape, the density series and the wider replay so they agree to the
// last bit; the electrostatic terms come from supported_electrostatics. Cation mixing enters only when declared.
template <typename Total, typename Scalar, typename ParameterSet>
auto extensive_residual_helmholtz(const Total& total, const HelmholtzResult<Scalar>& terms, const Scalar& screening,
    const Scalar& born, const ParameterSet& parameters) {
    auto result = total * (terms.hard_chain + terms.dispersion + screening + born + terms.association + terms.dipolar);
    if (!parameters.cation_mixing.empty()) result += total * terms.cation_mixing;
    return result;
}

// EqExclude: error-estimate gradient
// g_a = d(N a_assoc)/dX_a of the declared blocks (algorithms.md, association energy error estimate): the stationary
// part -beta_a N x nu F_a / X_a and, for a corrected site R, h = d(-beta_R N X_R ell_R)/dX with
// d ell/dX|_q = x nu (q/2 - F/X) and d ell/dq = -x nu X/2 exactly, off the root too.
template <typename Scalar, typename ParameterSet, typename Fixed>
std::vector<Scalar> association_site_gradient(const Scalar& total, const Scalar& density, const std::vector<Fixed>& x,
    const ParameterSet& parameters, const std::vector<Scalar>& sites, const std::vector<Scalar>& delta,
    const std::array<Fixed, 2>& weights) {
    const auto [q, residuals] = association_products(density, x, parameters, sites, delta);
    const std::size_t count = sites.size();
    std::vector<Scalar> gradient(count, Scalar(0.0));
    for (std::size_t a = 0; a < count; ++a) {
        const Fixed beta = parameters.site_pathway.empty() || !parameters.site_pathway[a] ? Fixed(1.0)
            : weights[static_cast<std::size_t>(parameters.site_pathway[a] - 1)];
        const Scalar scale = beta * total * x[static_cast<std::size_t>(parameters.site_component[a])] * parameters.site_multiplicity[a];
        gradient[a] -= scale * residuals[a] / sites[a];
        if (parameters.site_correction.empty() || !parameters.site_correction[a]) continue;
        gradient[a] -= scale * (-scalar_log1p(q[a]) + sites[a] * q[a] + scalar_log1p(residuals[a]) - Scalar(2.0) * residuals[a]);
        for (std::size_t b = 0; b < count; ++b)
            gradient[b] += scale * sites[a] * sites[a] / 2.0 * density * NUMBER_DENSITY_PER_ANGSTROM3
                * x[static_cast<std::size_t>(parameters.site_component[b])] * parameters.site_multiplicity[b] * delta[a * count + b];
    }
    return gradient;
}

}  // namespace epcsaft
