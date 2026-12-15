#pragma once

#include "core/numerical_policy.hpp"
#include "core/parameters.hpp"
#include "core/physical_constants.hpp"
#include "core/scalar.hpp"
#include "contributions/helmholtz.hpp"
#include "contributions/msa.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace epcsaft {

template<class S>
S composition_total(const std::vector<S>& amounts, const Parameters& p) {
    if (!local_field_permittivity(p.permittivity_form))
        return std::accumulate(amounts.begin(), amounts.end(), S(0));
    S total(0);
    // Descending IDs preserve the water/sodium/chloride reference summation.
    for (auto i = p.local_field_order.rbegin(); i != p.local_field_order.rend(); ++i) total += amounts[*i];
    return total;
}

template <class ParameterSet>
bool uses_solvent_ratio(const ParameterSet& parameters) {
    const auto form = parameters.permittivity_form;
    if (solvent_weighted_permittivity(form)) return parameters.permittivity_solvent_normalized;
    return form.is(PermittivityForm::IonSuppression) || form.is(PermittivityForm::ComponentMixing)
        || form.is(PermittivityForm::DensityTemperature) || density_temperature_ion_suppression(form);
}

template <class ParameterSet>
inline bool dielectric_solvent_component(
    std::size_t component,
    const ParameterSet& parameters
) {
    if (local_field_permittivity(parameters.permittivity_form)) return parameters.charge_number[component] == 0;
    if (solvent_weighted_permittivity(parameters.permittivity_form))
        return parameters.permittivity_solvent[component] != 0;
    const auto& terms = parameters.permittivity_term_component;
    return parameters.charge_number[component] == 0 && (density_temperature_permittivity(parameters.permittivity_form)
        || parameters.permittivity_form.is(PermittivityForm::DipolarPerturbation)
        || parameters.relative_permittivity[component] > 0.0
        || std::find(terms.begin(), terms.end(), static_cast<int>(component)) != terms.end());
}

template <typename Scalar, class ParameterSet>
// EqID: component_permittivity_temperature_polynomial
std::vector<Scalar> component_relative_permittivities(
    const Scalar& temperature,
    const ParameterSet& parameters
) {
    std::vector<Scalar> values(
        parameters.relative_permittivity.begin(),
        parameters.relative_permittivity.end()
    );
    for (std::size_t term = 0;
         term < parameters.permittivity_term_component.size(); ++term) {
        const std::size_t component = static_cast<std::size_t>(
            parameters.permittivity_term_component[term]
        );
        const int power = parameters.permittivity_term_power[term];
        const Scalar coefficient(parameters.permittivity_term_coefficient[term]);
        // EqID: component_permittivity_reciprocal_temperature
        values[component] += power == -1 ? coefficient / temperature
            : coefficient * centered_temperature_power(temperature, parameters.permittivity_reference_temperature_k[component], power);
    }
    return values;
}

template <typename Scalar>
struct ElectrolyteResult final {
    Scalar bulk_relative_permittivity;
    Scalar screening;
    Scalar bjerrum_length{}, inverse_length{}, msa_coupling{};  // Å, Å⁻¹, c P_n in Å⁻²
    Scalar susceptibility{};
};

struct EPC_EXCEPTION BulkPermittivityDomainError final : std::domain_error {
    using std::domain_error::domain_error;
};

template <typename Scalar>
Scalar permittivity_primal(const Scalar& value) { return value; }

template <typename Base>
Base permittivity_primal(const CppAD::AD<Base>& value) { return Value(Var2Par(value)); }

template <typename Scalar>
void require_positive_permittivity_operand(const Scalar& value, const char* cause) {
    using wide_math::isfinite;
    const auto primal = permittivity_primal(scalar_lead(value));
    if (!(primal > 0.0) || !isfinite(primal)) throw BulkPermittivityDomainError(cause);
}

template <typename Scalar, typename ParameterSet>
Scalar ion_suppression_denominator(const std::vector<Scalar>& mole_fractions, const ParameterSet& parameters) {
    const auto form = parameters.permittivity_form;
    if (!form.is(PermittivityForm::IonSuppression) && !density_temperature_ion_suppression(form)) return Scalar(1.0);
    Scalar sum = Scalar(0.0);
    for (std::size_t i = 0; i < mole_fractions.size(); ++i)
        if (parameters.charge_number[i] != 0) sum += mole_fractions[i] * parameters.ion_suppression_coefficient[i];
    return Scalar(1.0) + sum;
}

template <class Fixed, class ParameterSet>
std::pair<Fixed, Fixed> weighted_permittivity_terms(const std::vector<Fixed>& relative_permittivity,
    const std::vector<Fixed>& mole_fractions, const ParameterSet& parameters) {
    const auto form = parameters.permittivity_form;
    // EqID: solvent_mole_weighted_bulk_permittivity
    // EqID: full_species_mole_weighted_bulk_permittivity
    const bool full = form.is(PermittivityForm::FullSpeciesMoleWeighting);
    // EqID: solvent_volume_weighted_bulk_permittivity
    const bool volume_weighted = volume_weighted_permittivity(form);
    const bool suppressed = form.is(PermittivityForm::SolventVolumeWeightingIonSuppression);
    const auto count = mole_fractions.size();
    Fixed numerator{}, denominator{}, suppression{};
    for (std::size_t i = 0; i < count; ++i) {
        if (!full && !parameters.permittivity_solvent[i]) continue;
        const Fixed weight = volume_weighted
            ? mole_fractions[i] * parameters.solvent_molar_volume_m3_per_mol[i] : mole_fractions[i];
        numerator += weight * relative_permittivity[i];
        if (!full) denominator += weight;
        if (suppressed) {
            for (std::size_t j = 0; j < count; ++j)
                if (parameters.charge_number[j] != 0)
                    suppression += weight * mole_fractions[j] * parameters.ion_solvent_suppression_coefficient[i * count + j];
        }
    }
    if (!uses_solvent_ratio(parameters)) return {numerator, Fixed(1.0)};
    if (!(permittivity_primal(scalar_lead(denominator)) > 0.0))
        throw core::FluidDomainError("permittivity has no solvent denominator");
    // EqID: mixed_solvent_ion_suppressed_bulk_permittivity
    return {numerator / denominator, suppressed ? Fixed(1.0) + suppression / denominator : Fixed(1.0)};
}

// EqID: iapws_r8_97_orientation_factor
inline constexpr double IAPWS_CRITICAL_MOLAR_DENSITY = 322.0 / 0.018015268;

template<class S>
std::array<S, 11> iapws_orientation_coefficients(const S& temperature) {
    if (!(permittivity_primal(scalar_lead(temperature)) > 228))
        throw BulkPermittivityDomainError("IAPWS R8-97 requires T > 228 K");
    constexpr double n[] = {0.978224486826, -0.957771379375, 0.237511794148, 0.714692244396,
        -0.298217036956, -0.108863472196, 0.0949327488264, -0.00980469816509,
        0.0000165167634970, 0.0000937359795772, -0.000000000123179218720};
    constexpr int i[] = {1, 1, 1, 2, 3, 3, 4, 5, 6, 7, 10};
    constexpr double j[] = {0.25, 1, 2.5, 1.5, 1.5, 2.5, 2, 2, 5, 0.5, 10};
    std::array<S, 11> p{};
    p[0] = S(1);
    const S log_tau = scalar_log(S(647.096) / temperature);
    for (int h = 0; h < 11; ++h) p[i[h]] += n[h] * scalar_exp(j[h] * log_tau);
    p[1] += 0.00196096504426 * scalar_exp(-1.2 * scalar_log(temperature / 228.0 - S(1)));
    return p;
}

template<class S> struct LocalFieldResponse { S epsilon, q; };

// EqID: local_field_dielectric_response
template<bool Enclose = false, class S>
LocalFieldResponse<S> local_field_root(const S& a, const S& b) {
    const S c = a + 9.0 * b, gap = S(1) - b, shift = c - S(3);
    const S radical = scalar_sqrt(shift * shift + 8.0 * gap * c);
    const S large = (shift + radical) / (4.0 * gap);
    if constexpr (Enclose) return {S(1) + large, large};
    else {
        // Even an inactive division must be finite during CppAD Forward sweeps.
        const S denominator = scalar_select_less(c, S(3), radical - shift, S(1));
        const S q = scalar_select_less(c, S(3), 2.0 * c / denominator, large);
        return {S(1) + q, q};
    }
}

template<bool Enclose = false, class S, class Fixed, class P>
LocalFieldResponse<S> local_field_response(const Fixed& t, const S& rho, const std::vector<Fixed>& x, const P& p) {
    using wide_math::isfinite;
    const auto lead = [](const auto& value) { return permittivity_primal(scalar_lead(value)); };
    const bool common = p.local_field_reduction == LocalFieldReduction::CommonReducedDensity;
    const auto& order = p.local_field_order;
    const auto n = x.size();
    std::vector<S> partial(n), u(n);
    S total{}, a{}, b{}, cross{};
    bool susceptible = false;
    if constexpr (!Enclose) {
        require_positive_permittivity_operand(t, "invalid local-field temperature");
        if (!(lead(rho) >= 0 && isfinite(lead(rho)))) throw BulkPermittivityDomainError("invalid local-field density");
    }
    for (auto i : order) {
        if constexpr (!Enclose) {
            if (!(lead(x[i]) >= 0 && isfinite(lead(x[i])))) throw BulkPermittivityDomainError("invalid local-field fraction");
            if (lead(rho) > 0 && lead(x[i]) > 0 && (p.local_field_polarizability[i] > 0 || p.local_field_dipole[i] > 0))
                susceptible = true;
        }
        partial[i] = rho * x[i];
        b += partial[i] * (AVOGADRO_PER_MOL * p.local_field_polarizability[i] / (3 * VACUUM_PERMITTIVITY_F_PER_M));
        if (!p.charge_number[i]) {
            u[i] = partial[i] * p.local_field_reducing_volume[i];
            total += u[i];
        }
    }
    if constexpr (!Enclose)
        if (!(lead(b) >= 0 && lead(b) < 1)) throw BulkPermittivityDomainError("local-field B outside [0,1)");
    // EqID: common_reduced_density_mixing
    if (common) {
        const S inverse = S(1) / (S(1) + total);
        for (std::size_t k = 0; k < n; ++k) for (auto l = k + 1; l < n; ++l) {
            const auto i = order[k], j = order[l], slot = i*n + j;
            if (p.local_field_cross_even[slot] == 0 && p.local_field_cross_odd[slot] == 0) continue;
            const S d = (u[j] - u[i]) * inverse;
            cross += 16.0 * u[i] * u[j] * inverse * inverse * (S(p.local_field_cross_even[slot]) + p.local_field_cross_odd[slot] * d);
        }
    }
    for (auto i : order) {
        const auto law = p.local_field_orientation_law[i];
        if (law == OrientationLaw::None) continue;
        S g{};
        if (law == OrientationLaw::IapwsR897) {
            const auto poly = iapws_orientation_coefficients(t);
            const S delta = (common ? total / p.local_field_reducing_volume[i] : partial[i]) / IAPWS_CRITICAL_MOLAR_DENSITY;
            g = S(poly.back());
            for (int k = 9; k >= 0; --k) g = g * delta + S(poly[k]);
            if (common) g *= scalar_exp(cross);
        } else {
            // EqID: reduced_density_orientation_factor
            const auto& y = common ? total : u[i];
            const Fixed thermal = p.local_field_e[i] * (Fixed(p.local_field_reference_temperature[i]) / t - Fixed(1));
            g = scalar_exp(y * (S(Fixed(p.local_field_b[i]) + thermal) + p.local_field_d[i] * y) + cross);
        }
        if constexpr (!Enclose) require_positive_permittivity_operand(g, "invalid local-field orientation factor");
        // EqID: local_field_ion_suppression
        S denominator(1);
        if (local_field_ion_suppression(p.permittivity_form))
            for (auto j : order) if (p.charge_number[j]) denominator += partial[j] * p.local_field_suppression_volume[i*n+j];
        const double mu = p.local_field_dipole[i];
        a += partial[i] * (AVOGADRO_PER_MOL * mu * mu / (VACUUM_PERMITTIVITY_F_PER_M * BOLTZMANN_J_PER_K))
             * g / (denominator * t);
    }
    if constexpr (!Enclose)
        if (!(lead(a) >= 0 && isfinite(lead(a)))) throw BulkPermittivityDomainError("invalid local-field A");
    const auto response = local_field_root<Enclose>(a, b);
    if constexpr (!Enclose) {
        const auto q = lead(response.q);
        if (!isfinite(q) || !(susceptible ? q > 0 : q == 0) || !isfinite(lead(response.epsilon)))
            throw BulkPermittivityDomainError("invalid local-field susceptibility");
    }
    return response;
}

enum class PermittivityUse { State, DensityBoundary };

template <PermittivityUse Use = PermittivityUse::State, typename Scalar, class ParameterSet, typename Fixed>
Scalar bulk_relative_permittivity(
    const Fixed& temperature,
    const Scalar& molar_density,
    const std::vector<Fixed>& mole_fractions,
    const ParameterSet& parameters
) {
    const auto form = parameters.permittivity_form;
    if (local_field_permittivity(form)) return local_field_response(temperature, molar_density, mole_fractions, parameters).epsilon;
    // EqID: arithmetic_density_correlated_bulk_permittivity
    if (form.is(PermittivityForm::DensityTemperatureArithmetic)) {
        Fixed coefficient = Fixed(0.0);
        for (std::size_t i = 0; i < mole_fractions.size(); ++i)
            if (parameters.charge_number[i] == 0)
                coefficient += mole_fractions[i] * parameters.dielectric_volume_m3_per_mol[i]
                    * (parameters.dielectric_temperature_k[i] / temperature - Fixed(1.0));
        return Scalar(1.0) + molar_density * coefficient;
    }
    if (parameters.permittivity_form.is(PermittivityForm::DipolarPerturbation)) {
        const Scalar number_density_angstrom3 = molar_density * NUMBER_DENSITY_PER_ANGSTROM3;
        Scalar effective_dipolar_density = Scalar(0.0);
        Fixed dipolar_correlation = Fixed(0.0);
        for (std::size_t component = 0; component < mole_fractions.size(); ++component) {
            const Fixed& fraction = mole_fractions[component];
            // EqID: effective_dipolar_density
            effective_dipolar_density += number_density_angstrom3 * fraction
                * (
                    Fixed(parameters.dipole_scaling_debye2[component])
                        * DEBYE_SQUARED_J_ANGSTROM3 / (BOLTZMANN_J_PER_K * temperature)
                    + Fixed(3.0) * parameters.polarizability_scaling_angstrom3[component]
                );
            // EqID: dipolar_correlation_integral
            dipolar_correlation += fraction
                * parameters.correlation_integral_parameter[component];
        }
        // EqID: effective_dipolar_density
        const Scalar y_effective = (4.0 * Scalar(PI) / 9.0)
            * effective_dipolar_density;
        // EqID: dipolar_correlation_integral
        const Scalar integral = Scalar(1.0) + dipolar_correlation
            * (scalar_exp(-y_effective) - Scalar(1.0));
        // EqID: dipolar_perturbation_bulk_permittivity
        return Scalar(1.0) + Scalar(3.0) * y_effective
            * (
                Scalar(1.0) + y_effective
                + ((17.0 / 16.0) * integral - Scalar(1.0))
                    * y_effective * y_effective
            );
    }
    const auto relative_permittivity = component_relative_permittivities(temperature, parameters);
    if (solvent_weighted_permittivity(form) || form.is(PermittivityForm::FullSpeciesMoleWeighting)) {
        const auto [numerator, factor] = weighted_permittivity_terms(relative_permittivity, mole_fractions, parameters);
        if (!form.is(PermittivityForm::SolventVolumeWeightingIonSuppression)) return numerator;
        require_positive_permittivity_operand(factor, "invalid permittivity suppression denominator");
        const Fixed bulk = numerator / factor;
        require_positive_permittivity_operand(bulk, "invalid bulk relative permittivity");
        return bulk;
    }
    Fixed solvent_mass{}, dielectric_mass{}, solvent_fraction{}, ion_dielectric{};
    Fixed dielectric_volume{}, dielectric_temperature{};
    std::size_t solvent = 0, solvent_count = 0;
    for (std::size_t component = 0; component < mole_fractions.size(); ++component) {
        const Fixed& fraction = mole_fractions[component];
        if (dielectric_solvent_component(component, parameters)) {
            solvent = component;
            ++solvent_count;
            solvent_fraction += fraction;
            const Fixed mass = fraction * parameters.molar_mass_kg_per_mol[component];
            solvent_mass += mass;
            dielectric_mass += mass * relative_permittivity[component];
            dielectric_volume += fraction
                * parameters.dielectric_volume_m3_per_mol[component];
            dielectric_temperature += fraction
                * parameters.dielectric_temperature_k[component];
        } else if (parameters.charge_number[component] != 0) {
            ion_dielectric += fraction * relative_permittivity[component];
        }
    }

    if (density_temperature_permittivity(parameters.permittivity_form)) {
        const bool suppressed = density_temperature_ion_suppression(parameters.permittivity_form);
        if (suppressed) require_positive_permittivity_operand(solvent_fraction, "invalid permittivity solvent fraction");
        // EqID: density_correlation_mixed_parameters
        const Fixed mixed_volume = dielectric_volume / solvent_fraction;
        const Fixed mixed_temperature = dielectric_temperature / solvent_fraction;
        // EqID: density_correlated_bulk_permittivity
        const Scalar susceptibility = molar_density * solvent_fraction * mixed_volume
            * (mixed_temperature / temperature - Fixed(1.0));
        if (!suppressed) return Scalar(1.0) + susceptibility;
        // EqID: ion_suppressed_density_correlated_bulk_permittivity
        const Fixed denominator = ion_suppression_denominator(mole_fractions, parameters);
        require_positive_permittivity_operand(denominator, "invalid permittivity suppression denominator");
        // EqID: susceptibility_suppressed_density_correlated_bulk_permittivity
        const bool quotient = parameters.permittivity_form.is(PermittivityForm::DensityTemperatureIonSuppression);
        const Scalar bulk = quotient ? (Scalar(1.0) + susceptibility) / denominator
                                     : Scalar(1.0) + susceptibility / denominator;
        // The interval search needs the sign at a trial endpoint to locate the admissible side.
        if constexpr (Use == PermittivityUse::State)
            require_positive_permittivity_operand(bulk, "invalid bulk relative permittivity");
        return bulk;
    }

    if (parameters.permittivity_form.is(PermittivityForm::ComponentMixing)) {
        // EqID: component_mixed_bulk_permittivity
        if (std::none_of(parameters.charge_number.begin(), parameters.charge_number.end(),
                         [](int charge) { return charge == 0; }))
            return ion_dielectric;
        if (solvent_count == 1 && solvent_mass == Fixed(0.0))
            return mole_fractions[solvent] * relative_permittivity[solvent] + ion_dielectric;
        // EqID: salt_free_solvent_permittivity
        return dielectric_mass / solvent_mass * solvent_fraction + ion_dielectric;
    }

    // EqID: salt_free_solvent_permittivity
    const Fixed salt_free_permittivity = dielectric_mass / solvent_mass;
    if (parameters.permittivity_form.is(PermittivityForm::IonSuppression)) {
        // EqID: ion_suppressed_bulk_permittivity
        // Covers ion-specific suppression directly, ion-fraction
        // suppression with alpha equal for every ion, and solvent-only
        // with alpha = 0.
        return salt_free_permittivity / ion_suppression_denominator(mole_fractions, parameters);
    }
    throw std::invalid_argument("no permittivity form selected");
}

template <typename Scalar>
// EqID: debye_finite_size_chi
Scalar finite_size_chi(const Scalar& reduced, bool use_series) {
    if (use_series) {
        // chi = sum_k 3 (-r)^k / (k + 3), Horner through k = 24 (see SCREENING_SERIES_SWITCH).
        Scalar sum = Scalar(0.0);
        for (int k = 24; k >= 0; --k) sum = sum * (-reduced) + 3.0 / (k + 3);
        return sum;
    }
    return 3.0
        * (scalar_log(Scalar(1.0) + reduced) - reduced
           + 0.5 * reduced * reduced)
        / (reduced * reduced * reduced);
}

template <typename Fixed, class ParameterSet>
Fixed msa_contact_diameter(const std::vector<Fixed>& sigma, const ParameterSet& parameters, std::size_t i) {
    const auto& declared = parameters.msa_diameter_angstrom;
    return declared.empty() ? sigma[i] : Fixed(declared[i]);
}

template <typename Scalar, typename Fixed>
Scalar bjerrum_length_angstrom(const Fixed& temperature, const Scalar& bulk_permittivity) {
    return Scalar(ELEMENTARY_CHARGE_C * ELEMENTARY_CHARGE_C
        / (4.0 * PI * VACUUM_PERMITTIVITY_F_PER_M * BOLTZMANN_J_PER_K * ANGSTROM_M))
        / (bulk_permittivity * temperature);
}

template<class Base>
void require_ebeling_domain(const Base& b) {
    if (!(b >= 0.0 && b <= policy::EBELING_MAX_B.value))
        throw core::FluidDomainError("ion-pair Ebeling b outside [0,30]: " + std::to_string(double(b)));
}

// EqID: ion_pair_association_strength
// Silva et al. (2026), Eq. 24, per particle. Factor b^4/4! out of the positive series.
template <class Scalar>
Scalar ebeling_volume(const Scalar& b, const Scalar& a) {
    require_ebeling_domain(permittivity_primal(scalar_lead(b)));
    const Scalar square = b * b;
    Scalar sum{};
    for (int m = int(policy::EBELING_LAST_M.value); m >= 2; --m)
        sum = Scalar(1.0) / Scalar(2 * m - 3) + sum * square / Scalar((2 * m + 1) * (2 * m + 2));
    return Scalar(PI / 3.0) * a * a * a * square * square * sum;
}

template<class S>
void require_bimsa_contact(const S& g, const S& b, const S& bd) {
    const auto contact = permittivity_primal(scalar_lead(g));
    using wide_math::isfinite;
    if (!(contact >= 1 && isfinite(contact)))
        throw core::FluidDomainError("symmetric-bimsa requires finite g >= 1");
    const auto coupling = permittivity_primal(scalar_lead(b));
    require_ebeling_domain(coupling);
    const auto screened = permittivity_primal(scalar_lead(bd));
    if (!(screened > 0 && screened <= coupling))
        throw core::FluidDomainError("symmetric-bimsa requires 0 < b_D <= b");
}

template<class S, class Fixed, class ParameterSet>
BiMsaInputs<S> bimsa_inputs(const Fixed& t, const S& rho, const std::vector<Fixed>& x, const ParameterSet& p,
                           const S& epsilon, const S& length, const std::vector<Fixed>* sigma = nullptr) {
    require_positive_permittivity_operand(epsilon, "symmetric-bimsa permittivity");
    require_positive_permittivity_operand(length, "symmetric-bimsa Bjerrum length");
    const auto edge = std::find(p.association_active.begin(), p.association_active.end(), ASSOCIATION_ION_PAIR_EDGE);
    const auto slot = std::size_t(edge - p.association_active.begin());
    const auto i = p.site_component.at(slot / p.site_count()), j = p.site_component.at(slot % p.site_count());
    const S d(p.msa_diameter_angstrom[i]), a(p.contact_distance_angstrom[slot]);
    const S ni = rho * NUMBER_DENSITY_PER_ANGSTROM3 * x[i], nj = rho * NUMBER_DENSITY_PER_ANGSTROM3 * x[j];
    if (!msa_positive_delta(permittivity_primal(scalar_lead(msa_ion_volume(ni, d) + msa_ion_volume(nj, d)))))
        throw core::FluidDomainError("symmetric-bimsa ion packing requires positive Delta");
    const auto diameter = segment_diameter(t, p, sigma ? *sigma : segment_sigma(t, p));
    const auto zeta = packing_moments(rho, x, p, diameter);
    const auto reduced = diameter[i]*diameter[j]/(diameter[i]+diameter[j]);
    const S g = S(1) + hard_sphere_contact_departure(reduced, zeta[2], zeta[3]);
    const S lambda = -S(p.charge_number[i]) * S(p.charge_number[j]) * length;
    require_bimsa_contact(g, lambda/a, lambda/d);
    return {ni, nj, lambda, d, ebeling_volume(lambda/a, a)*g};
}

template <typename Scalar, class ParameterSet, typename Fixed>
ElectrolyteResult<Scalar> electrolyte_contribution(
    const Fixed& temperature,
    const Scalar& molar_density,
    const std::vector<Fixed>& mole_fractions,
    const std::vector<double>& reference_mole_fractions,
    const ParameterSet& parameters,
    const std::vector<Fixed>* segment_sizes = nullptr,
    bool ion_free_regular_part = false
) {
    const bool local = local_field_permittivity(parameters.permittivity_form);
    if (!local && std::none_of(parameters.charge_number.begin(), parameters.charge_number.end(), [](int z) { return z != 0; }))
        return {};
    // EqID: ionic_strength_charge_sum
    const auto composition_sums = [&](const auto& fractions) {
        using Value = typename std::decay_t<decltype(fractions)>::value_type;
        Value mass{}, charge_square{};
        for (std::size_t i = 0; i < fractions.size(); ++i) {
            const int z = parameters.charge_number[i];
            if (dielectric_solvent_component(i, parameters)) mass += fractions[i] * parameters.molar_mass_kg_per_mol[i];
            else if (z != 0) charge_square += fractions[i] * z * z;
        }
        return std::pair{mass, charge_square};
    };
    const auto reference_sums = composition_sums(reference_mole_fractions);
    const auto& [reference_mass, reference_charge] = reference_sums;
    if (!local && reference_charge == 0.0 && reference_mass == 0.0) return {};
    const auto response = local
        ? local_field_response(temperature, molar_density, mole_fractions, parameters)
        : LocalFieldResponse<Scalar>{bulk_relative_permittivity(temperature, molar_density, mole_fractions, parameters), Scalar(0)};
    const auto& bulk_permittivity = response.epsilon;
    const auto& q = response.q;
    Fixed charge_square_sum{};
    if (reference_charge != 0.0) {
        const auto [mass, charge] = [&] {
            if constexpr (std::is_same_v<Fixed, double>) {
                if (&mole_fractions == &reference_mole_fractions) return reference_sums;
            }
            return composition_sums(mole_fractions);
        }();
        charge_square_sum = charge;
        if constexpr (std::is_same_v<Scalar, double>)
            if (!ion_only_permittivity(parameters.permittivity_form) && (!(mass > 0.0) || !std::isfinite(mass)))
                throw core::FluidDomainError("electrolyte state has no solvent mass");
    }
    if constexpr (std::is_same_v<Scalar, double>) {
        if (!(bulk_permittivity > 0.0) || !std::isfinite(bulk_permittivity))
            throw core::FluidDomainError("bulk relative permittivity is nonpositive");
    }
    const bool pairing = !parameters.contact_distance_angstrom.empty();
    const auto bjerrum = [&] { return bjerrum_length_angstrom(temperature, bulk_permittivity); };
    if (!ion_free_regular_part && (reference_charge == 0.0 ||
        (std::is_same_v<Scalar, double> && permittivity_primal(scalar_lead(charge_square_sum)) == 0.0)))
        return {bulk_permittivity, Scalar(0.0), pairing ? bjerrum() : Scalar(0.0), {}, {}, q};

    const bool msa = msa_screening(parameters.electrolyte_form);
    if (msa || reference_charge == 0.0) {
        const Scalar number_density = molar_density * NUMBER_DENSITY_PER_ANGSTROM3;
        if (permittivity_primal(scalar_lead(number_density)) == 0.0)
            return {bulk_permittivity, Scalar(0.0), pairing ? bjerrum() : Scalar(0.0), {}, {}, q};
        const auto evaluated = msa && parameters.msa_diameter_angstrom.empty() && !segment_sizes
            ? segment_sigma(temperature, parameters) : std::vector<Fixed>{};
        const auto& sigma = segment_sizes ? *segment_sizes : evaluated;
        const Scalar bjerrum_length = bjerrum();
        if (reference_charge == 0.0) {
            // Quadratic terms after the universal Debye limiting term. In DH, chi(r)=1-3r/4+O(r²).
            // In MSA the O(I) correction to gamma cancels in the energy at the leading screening root.
            Fixed charge_square{}, size_moment{}, charge_size{};
            for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
                const int z = parameters.charge_number[i];
                if (z == 0) continue;
                const auto charge = mole_fractions[i] * z;
                const Fixed size = msa ? msa_contact_diameter(sigma, parameters, i) : Fixed(parameters.debye_huckel_diameter_angstrom[i]);
                charge_square += charge * z;
                size_moment += charge * z * size;
                if (msa) charge_size += charge * size;
            }
            return {bulk_permittivity, (PI * number_density * bjerrum_length)
                * (bjerrum_length * charge_square * size_moment - 0.5 * charge_size * charge_size), bjerrum_length, {}, {}, q};
        }
        std::vector<Scalar> inputs{bjerrum_length};
        for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
            if (parameters.charge_number[i] == 0) continue;
            inputs.push_back(number_density * mole_fractions[i]);
            inputs.emplace_back(msa_contact_diameter(sigma, parameters, i));
            inputs.emplace_back(static_cast<double>(parameters.charge_number[i]));
        }
        if (parameters.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa)) {
            const auto external = bimsa_inputs(temperature, molar_density, mole_fractions, parameters,
                                               bulk_permittivity, bjerrum_length, segment_sizes);
            const Scalar u = bimsa_root(external);
            const Scalar energy = msa_helmholtz_density(msa_gamma(inputs), inputs) + bimsa_screening_change(u, external);
            return {bulk_permittivity, energy / number_density, bjerrum_length, u / external[3], {}, q};
        }
        const Scalar gamma = msa_gamma(inputs);
        Scalar coupling{};
        const Scalar energy = msa_helmholtz_density(gamma, inputs, &coupling) / number_density;
        return {bulk_permittivity, energy, bjerrum_length, gamma, coupling, q};
    }

    // EqID: debye_screening_parameter
    const Scalar kappa = scalar_sqrt(
        molar_density * AVOGADRO_PER_MOL
        * ELEMENTARY_CHARGE_C * ELEMENTARY_CHARGE_C * charge_square_sum
        / (VACUUM_PERMITTIVITY_F_PER_M * bulk_permittivity
           * BOLTZMANN_J_PER_K * temperature)
    );
    Scalar weighted_chi = Scalar(0.0);
    for (std::size_t component = 0; component < mole_fractions.size(); ++component) {
        const int charge = parameters.charge_number[component];
        if (charge == 0) {
            continue;
        }
        const Fixed diameter_m = ANGSTROM_M * parameters.debye_huckel_diameter_angstrom[component];
        const Scalar reduced = kappa * diameter_m;
        const Scalar chi = scalar_select_less(reduced, Scalar(policy::SCREENING_SERIES_SWITCH.value),
            finite_size_chi(reduced, true), finite_size_chi(reduced, false));
        weighted_chi += mole_fractions[component] * charge * charge * chi;
    }
    // EqID: debye_huckel_helmholtz
    const Scalar debye_huckel = -kappa * ELEMENTARY_CHARGE_C
        * ELEMENTARY_CHARGE_C * weighted_chi
        / (12.0 * Scalar(PI) * VACUUM_PERMITTIVITY_F_PER_M
           * bulk_permittivity * BOLTZMANN_J_PER_K * temperature);
    if (!pairing && !parameters.charged_chain()) return {bulk_permittivity, debye_huckel, {}, {}, {}, q};
    return {bulk_permittivity, debye_huckel, bjerrum(), kappa * ANGSTROM_M, {}, q};
}

template<class S>
S ion_pair_coupling(const S& zz, const S& length, const S& distance) {
    return -zz * length / distance;
}

template <class Scalar, class Fixed, class ParameterSet>
Scalar ion_pair_strength(const ElectrolyteResult<Scalar>& electro, const Scalar& contact,
                         const std::vector<Fixed>& sigma, const ParameterSet& p, std::size_t slot) {
    const auto i = p.site_component[slot / p.site_count()], j = p.site_component[slot % p.site_count()];
    const Scalar a(p.contact_distance_angstrom[slot]);
    const Scalar zz = Scalar(p.charge_number[i]) * Scalar(p.charge_number[j]);
    const Scalar b = ion_pair_coupling(zz, electro.bjerrum_length, a);
    const Scalar volume = ebeling_volume(b, a);
    const auto& inverse = electro.inverse_length;
    if (!msa_screening(p.electrolyte_form)) {
        const Scalar reduced = inverse * a;
        return volume * contact * scalar_exp(-b * reduced / (Scalar(1.0) + reduced));
    }
    // The MSA contact is independent of the fitted Ebeling distance.
    const Scalar di(msa_contact_diameter(sigma, p, i)), dj(msa_contact_diameter(sigma, p, j));
    if (p.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa)) {
        const Scalar bd = -zz * electro.bjerrum_length / di;
        require_bimsa_contact(contact, b, bd);
        return volume * contact * bimsa_contact_ratio(inverse * di, bd);
    }
    const auto q = [&](int component, const Scalar& d) {
        return (Scalar(p.charge_number[component]) - electro.msa_coupling * d * d) / (Scalar(1.0) + inverse * d);
    };
    return volume * contact * scalar_exp(-electro.bjerrum_length * (q(i, di) * q(j, dj) - zz)
                                       / ((di + dj) * Scalar(0.5)));
}

}  // namespace epcsaft
