#pragma once

#include "core/numerical_policy.hpp"
#include "core/parameters.hpp"
#include "core/physical_constants.hpp"
#include "core/scalar.hpp"
#include "core/convergence.hpp"
#include "contributions/multipole.hpp"
#include "contributions/charge_graph.hpp"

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

// Select the index space outside the numerical loops. Ordinary segment counts
// and energies retain their active scalar type and their original operation order.
template<bool Grouped, class P>
struct SegmentView {
    const P& p;
    static constexpr bool grouped = Grouped;
    std::size_t size() const {
        if constexpr (Grouped) return p.groups->rows.size();
        else return p.segment_count.size();
    }
    std::size_t owner(std::size_t i) const {
        if constexpr (Grouped) return p.groups->rows[i].component;
        else return i;
    }
    const auto& count(std::size_t i) const {
        if constexpr (Grouped) return p.groups->rows[i].m;
        else return p.segment_count[i];
    }
    const auto& energy(std::size_t i) const {
        if constexpr (Grouped) return p.groups->rows[i].epsilon;
        else return p.dispersion_energy_over_k[i];
    }
    std::size_t site(std::size_t a) const {
        if constexpr (Grouped) return p.groups->site_rows[a];
        else return p.site_component[a];
    }
};

template<class P, class F>
decltype(auto) with_segments(const P& p, F apply) {
    if (p.groups) return apply(SegmentView<true, P>{p});
    return apply(SegmentView<false, P>{p});
}

template <typename Scalar, typename ParameterSet>
// EqID: segment_sigma_correlation
std::vector<Scalar> segment_sigma(
    const Scalar& temperature,
    const ParameterSet& parameters, std::vector<Scalar> sigma = {}
) {
    if (parameters.groups) {
        sigma.resize(parameters.groups->rows.size());
        for (std::size_t i = 0; i < sigma.size(); ++i) sigma[i] = Scalar(parameters.groups->rows[i].sigma);
        return sigma;
    }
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
    with_segments(parameters, [&](auto rows) {
        for (std::size_t i = 0; i < sigma.size(); ++i) {
            diameter[i] = gross_diameter(parameters, rows.owner(i))
                ? sigma[i] * (Scalar(1.0) - Scalar(0.12) * scalar_exp(Scalar(-3.0) * Scalar(rows.energy(i)) / temperature))
                : Scalar(parameters.packing_diameter_angstrom[rows.owner(i)]);
        }
    });
    return diameter;
}

// EqID: packing_moments
// Density-independent composition moments, Gross and Sadowski (2001), A.8.
template <std::size_t Count = 4, typename Fixed, typename ParameterSet>
std::array<Fixed, Count> composition_moments(const std::vector<Fixed>& x,
    const ParameterSet& parameters, const std::vector<Fixed>& diameter) {
    std::array<Fixed, Count> moments{};
    if constexpr (Count == 0) return moments;
    with_segments(parameters, [&](auto rows) {
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const Fixed segments = x[rows.owner(i)] * rows.count(i);
            // EqID: mean_segment_count
            moments[0] += segments;
            Fixed power(1.0);
            for (std::size_t order = 1; order < Count; ++order) {
                power *= diameter[i];
                moments[order] += segments * power;
            }
        }
        // Signed row contributions need not give a positive thermal volume.
        // Test the density-independent moments so the analytic vacuum remains valid.
        if constexpr (rows.grouped && Count >= 4) {
            using Lead = decltype(scalar_lead(moments[0]));
            if constexpr (std::is_floating_point_v<Lead> || std::is_same_v<Lead, WiderScalar>) {
                for (const auto index : {0, 3}) {
                    const auto value = scalar_lead(moments[index]);
                    if (!(wide_math::isfinite(value) && value > 0.0))
                        throw core::FluidDomainError("invalid grouped packing moment M0 or M3");
                }
            }
        }
    });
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

// EqID: vapor_safe_ion_mixing
template<class Scalar>
Scalar mixing_polynomial(const Scalar& a) {
    return a*a*a*a * (126.0 - a * (420.0 - a * (540.0 - a * (315.0 - 70.0*a))));
}

// EqID: unsymmetrical_electrostatic_mixing
// J(x)/x^2, #467 R3. Keep inactive arguments inside the overlap on replay:
// one tape serves compositions and temperatures on either side of both joins.
template<class Scalar>
Scalar scaled_mixing_integral(const Scalar& x, bool local = false) {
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
    const Scalar weight = local ? d * mixing_polynomial(d) : d*d*d*d * (35.0 - d * (84.0 - d * (70.0 - 20.0*d)));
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

// EqID: vapor_safe_ion_mixing
// The beta integral divided by u^p. Keep both arms finite on tape replay.
template<class Scalar>
Scalar liquid_mixing_kernel(const Scalar& u, int p) {
    const Scalar one(1);
    const Scalar a = scalar_select_less(u, one, u, one);
    const Scalar b = one / scalar_select_less(u, one, one, u);
    const Scalar polynomial = p == 1 ? mixing_polynomial(a)
        : a*a*a*a * (210.0 - a * (720.0 - a * (945.0 - a * (560.0 - 126.0*a))));
    return scalar_select_less(u, one, polynomial, p == 1 ? b : b*b);
}

// EqID: local_electrostatic_mixing
template<class Fixed, class Scalar>
Scalar mixing_ionic_density(const std::vector<Fixed>& x, const std::vector<int>& charge, const Scalar& rho) {
    Fixed sum(0);
    for (std::size_t i = 0; i < charge.size(); ++i) if (charge[i]) sum += x[i] * (double(charge[i]) * charge[i]);
    return rho * sum * 0.5;
}

// EqID: local_electrostatic_mixing
template<class Scalar>
Scalar local_electrostatic_mixing(double zi, double zj, const Scalar& length, const Scalar& ionic) {
    const Scalar safe = scalar_select_less(Scalar(0), ionic, ionic, Scalar(1));
    const Scalar scale = (8.0 * PI * AVOGADRO_PER_MOL) * length;
    const Scalar kappa = scalar_sqrt(scale * safe);
    const auto q = [&](double product) {
        return product * product * scale * length * length * scaled_mixing_integral(product * length * kappa, true);
    };
    const Scalar theta = (zi*zj / 4.0) * (q(zi*zj) - 0.5 * (q(zi*zi) + q(zj*zj)));
    return scalar_select_less(Scalar(0), ionic, theta, Scalar(0));
}

// EqID: cation_pair_triple_mixing_helmholtz
// EqID: vapor_safe_ion_mixing
template <typename Fixed, typename ParameterSet, typename Scalar = Fixed>
Scalar cation_mixing_helmholtz(const std::vector<Fixed>& x, const ParameterSet& parameters,
    const Fixed& temperature = Fixed(0), const Scalar& rho = Scalar(0), const Scalar& local_bjerrum_m = Scalar(0),
    const std::vector<Fixed>& diameter = {}, const Fixed& ratio = Fixed(0),
    const Scalar& zeta_2 = Scalar(0), const Scalar& eta = Scalar(0)) {
    Scalar result(0.0);
    std::vector<Fixed> laws;
    const auto& charge = parameters.charge_number;
    std::size_t offset = 0;
    for (std::size_t r = 0; r < parameters.cation_mixing.size(); ++r) {
        const auto& record = parameters.cation_mixing[r];
        const auto [s, i, j, k] = record.participants;
        const auto first = offset;
        offset += record.triple_count();
        const bool legacy = record.kernel == IonMixingKernel::Legacy;
        if (legacy && record.dry(x) && (x[i] == Fixed(0.0) || x[j] == Fixed(0.0))) continue;
        Fixed mass = parameters.molar_mass_kg_per_mol[s] * x[s];
        for (int solvent : record.additional_solvents) mass += parameters.molar_mass_kg_per_mol[solvent] * x[solvent];
        Fixed theta = parameters.cation_pair_mixing[r];
        if (legacy) {
            if (!(mass > Fixed(0.0))) throw core::FluidDomainError("cation mixing requires positive solvent mass");
            if (record.unsymmetrical(charge)) {
                if (laws.empty()) laws = temperature_law_values(temperature, parameters);
                const Fixed& slope = laws[record.slope_law];
                Fixed ionic(0);
                for (std::size_t l = 0; l < charge.size(); ++l)
                    if (charge[l]) ionic += x[l] * (double(charge[l]) * charge[l]);
                if (ionic > Fixed(0))
                    theta += electrostatic_mixing(charge[i], charge[j], slope, ionic / (2.0 * mass));
            }
            result += Scalar(2.0 * theta * x[i] * x[j] / mass
                + parameters.cation_triple_mixing[first] * x[i] * x[j] * x[k] / (mass * mass));
            continue;
        }
        const Scalar u = rho * mass / record.reference_density_kg_per_m3;
        const Scalar scaled = rho / record.reference_density_kg_per_m3;
        Scalar pair, triple;
        if (record.kernel == IonMixingKernel::L) {
            pair = liquid_mixing_kernel(u, 1);
            triple = liquid_mixing_kernel(u, 2);
        } else {
            const Scalar v = 2.0 * u / (1.0 + u);
            pair = v*v*v*v;
            if (record.contact == IonMixingContact::Additive) {
                const Fixed b = diameter[i] * diameter[j] / (diameter[i] + diameter[j]);
                const Fixed ref(record.reference_packing_fraction);
                pair *= (1.0 + hard_sphere_contact_departure(b, zeta_2, eta))
                    / (1.0 + hard_sphere_contact_departure(b, ref * ratio, ref));
            }
            triple = pair;
        }
        Fixed psi(0);
        for (std::size_t l = 0; l < record.counter_ions.size(); ++l)
            psi += x[record.counter_ions[l]] * parameters.cation_triple_mixing[first + l];
        Scalar energy = 2.0 * scaled * theta * pair + scaled * scaled * triple * psi;
        if (record.unsymmetrical(charge)) {
            const Scalar h = scalar_select_less(u, Scalar(1), u * liquid_mixing_kernel(u, 1), Scalar(1));
            energy += 2.0 * rho * h * local_electrostatic_mixing(double(charge[i]), double(charge[j]),
                local_bjerrum_m, mixing_ionic_density(x, charge, rho));
        }
        result += x[i] * x[j] * energy;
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
    return p.ionic_dispersion.is(IonicDispersion::ExcludeSameSign) && static_cast<long long>(p.charge_number[i]) * p.charge_number[j] > 0
        && !(molecular_ion(p, i) && molecular_ion(p, j));
}

// EqID: cross_dispersion_energy
// Rehner Eq. 26 scales both orientations, including intramolecular pairs.
inline double group_dispersion_energy(const SegmentGroups& g, std::size_t i, std::size_t j, double k) {
    const auto& a = g.rows[i];
    const auto& b = g.rows[j];
    const auto energy = geometric_energy(a.epsilon, b.epsilon, i == j, true) * (1.0 - k);
    if (g.phi.empty() || (g.phi[a.component] == 1.0 && g.phi[b.component] == 1.0)) return energy;
    return energy * std::sqrt(g.phi[a.component] * g.phi[b.component]);
}

// Energy-weighted composition-pair moments for dispersion.
template <typename Fixed, typename ParameterSet>
std::array<Fixed, 2> composition_moments(const Fixed& temperature, const std::vector<Fixed>& mole_fractions,
    const ParameterSet& parameters, const std::vector<Fixed>& sigma, bool checked_roots = false) {
    Fixed first_moment = Fixed(0.0);
    Fixed second_moment = Fixed(0.0);
    with_segments(parameters, [&](auto rows) {
        const auto laws = temperature_law_values(temperature, parameters);
        const auto weights = !parameters.pathway_weight.empty()
            ? pathway_weights(temperature, mole_fractions, parameters) : std::array<Fixed, 2>{};
        for (std::size_t i = 0; i < rows.size(); ++i) {
            for (std::size_t j = 0; j < rows.size(); ++j) {
                Fixed sigma_ij, epsilon_ij;
                // EqID: cross_segment_diameter
                // EqID: cross_dispersion_energy
                if constexpr (rows.grouped) {
                    if (dispersion_excluded(parameters, rows.owner(i), rows.owner(j))) continue;
                    const auto pair = parameters.groups->pair(i, j);
                    sigma_ij = Fixed(0.5) * (sigma[i] + sigma[j]) * (Fixed(1.0) - Fixed(pair.l));
                    epsilon_ij = Fixed(group_dispersion_energy(*parameters.groups, i, j, pair.k));
                } else {
                    sigma_ij = Fixed(0.5) * (sigma[i] + sigma[j])
                        * (Fixed(1.0) - pair_correction(temperature, parameters, laws, TemperatureLaw::Lij, i, j));
                    const auto kij = dispersion_correction(temperature, parameters, laws, weights, i, j);
                    epsilon_ij = dispersion_excluded(parameters, i, j) ? Fixed(0.0)
                        : geometric_energy(Fixed(rows.energy(i)), Fixed(rows.energy(j)), i == j, checked_roots)
                            * (Fixed(1.0) - kij);
                }
                const Fixed weight = mole_fractions[rows.owner(i)] * mole_fractions[rows.owner(j)] *
                    rows.count(i) * rows.count(j) * sigma_ij * sigma_ij * sigma_ij;
                // EqID: dispersion_first_moment
                first_moment += weight * epsilon_ij / temperature;
                // EqID: dispersion_second_moment
                second_moment += weight * epsilon_ij * epsilon_ij / (temperature * temperature);
            }
        }
    });
    return {first_moment, second_moment};
}

template <typename Fixed>
struct IsothermMoments final {
    std::array<Fixed, 4> packing;
    std::pair<std::array<Fixed, 7>, std::array<Fixed, 7>> coefficients;
    std::array<Fixed, 2> pair;
    std::vector<ChargedContact<Fixed>> contacts{};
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
    const IsothermMoments<Fixed>* prepared = nullptr, bool checked_roots = false,
    PolarChecks<Scalar>* polar_checks = nullptr, const Scalar& local_bjerrum_m = Scalar(0),
    const Scalar* bjerrum = nullptr, const Scalar* inverse_length = nullptr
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
    with_segments(parameters, [&](auto rows) {
        const auto subtract = [&](std::size_t i, const auto& count, const Fixed& reduced) {
            hard_chain -= mole_fractions[rows.owner(i)] * count *
                scalar_log1p(hard_sphere_contact_departure(reduced, zeta_2, eta));
        };
        if constexpr (rows.grouped) {
            for (const auto& [i, j, count] : parameters.groups->bonds)
                subtract(i, count, i == j ? diameter[i] / Fixed(2.0)
                    : diameter[i] * diameter[j] / (diameter[i] + diameter[j]));
        } else {
            for (std::size_t i = 0; i < size; ++i)
                subtract(i, rows.count(i) - 1.0, diameter[i] / Fixed(2.0));
        }
    });

    if (parameters.charged_chain() && bjerrum) {
        const auto add = [&](const auto& contacts) {
            hard_chain += charged_bond_energy(contacts, *bjerrum, *inverse_length, msa_screening(parameters.electrolyte_form));
        };
        if (prepared) add(prepared->contacts);
        else add(charged_contacts(parameters, mole_fractions, diameter));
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

    const auto polar = [&](const std::vector<Fixed>& molecular_sigma) {
        return multipole_helmholtz(temperature, number_density, eta, mole_fractions, parameters,
            molecular_sigma, checked_roots, polar_checks).total();
    };
    const Scalar dipolar = parameters.groups && !parameters.dipole_moment_debye.empty()
        ? polar(std::vector<Fixed>(parameters.sigma_constant.begin(), parameters.sigma_constant.end())) : polar(sigma);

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
    return {hard_chain, dispersion, association, dipolar, cation_mixing_helmholtz(mole_fractions, parameters,
        temperature, molar_density, local_bjerrum_m, diameter, ratio, zeta_2, eta)};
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
