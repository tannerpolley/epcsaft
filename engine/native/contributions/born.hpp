#pragma once

#include "core/convergence.hpp"
#include "core/parameters.hpp"
#include "core/physical_constants.hpp"
#include "core/scalar.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <vector>

namespace epcsaft {

template <typename Scalar, class ParameterSet, typename Fixed>
Scalar born_radial_charging_work(std::size_t component, const ParameterSet& parameters,
    const Fixed& mixture_solvation, const Scalar& bulk_relative_permittivity) {
    const int charge = parameters.charge_number[component];
    if (charge == 0) return Scalar(0.0);
    const Fixed ionic_region_relative_permittivity = Fixed(parameters.ionic_region_relative_permittivity);
    const Fixed born_diameter = parameters.born_diameter_angstrom[component] * ANGSTROM_M;
    // EqID: born_outer_shell_diameter
    const Fixed outer_shell_diameter = born_diameter
        * (Fixed(1.0) + parameters.born_c_shell * (mixture_solvation - Fixed(1.0)) / std::abs(charge));
    if constexpr (std::is_same_v<Scalar, double>) {
        if (!(outer_shell_diameter > 0.0) || !std::isfinite(outer_shell_diameter))
            throw core::FluidDomainError("Born outer-shell diameter is nonpositive");
    }
    // EqID: born_radial_charging_work
    return Scalar(charge) * charge
        * ((Scalar(1.0) - Scalar(1.0) / bulk_relative_permittivity) / outer_shell_diameter
           + parameters.born_c_dielectric
               * (Scalar(1.0) - Scalar(1.0) / ionic_region_relative_permittivity)
               * (Scalar(1.0) / born_diameter - Scalar(1.0) / outer_shell_diameter));
}

template <typename Scalar, class ParameterSet, typename Fixed>
Scalar born_contribution(
    const Fixed& temperature, const std::vector<Fixed>& mole_fractions,
    const ParameterSet& parameters, const Scalar& bulk_relative_permittivity
) {
    if (!born_charging(parameters.electrolyte_form)) return Scalar(0.0);

    Fixed fraction_sum = Fixed(0.0);
    Fixed weighted_solvation = Fixed(0.0);
    const auto& membership = parameters.born_solvation_membership;
    for (std::size_t component = 0; component < mole_fractions.size(); ++component) {
        if (!membership.empty() && !membership[component]) continue;
        fraction_sum += mole_fractions[component];
        weighted_solvation += mole_fractions[component] * Fixed(parameters.solvation_factor[component]);
    }
    if (!membership.empty()) {
        // A solvent-free, ion-free phase uses the unexpanded Born shell for ion insertion.
        if constexpr (std::is_arithmetic_v<Fixed> || std::is_same_v<Fixed, WiderScalar> || is_taylor<Fixed>) {
            if (fraction_sum == Fixed(0.0)) weighted_solvation = fraction_sum = Fixed(1.0);
        } else {
            weighted_solvation = CondExpEq(fraction_sum, Fixed(0.0), Fixed(1.0), weighted_solvation);
            fraction_sum = CondExpEq(fraction_sum, Fixed(0.0), Fixed(1.0), fraction_sum);
        }
    }
    if constexpr (std::is_same_v<Scalar, double>) {
        if (!(fraction_sum > 0.0) || !std::isfinite(weighted_solvation))
            throw core::FluidDomainError("invalid solvation-factor mixture");
    }
    const Fixed mixture_solvation = weighted_solvation / fraction_sum;
    Scalar radial_work = Scalar(0.0);
    for (std::size_t component = 0; component < mole_fractions.size(); ++component) {
        const int charge = parameters.charge_number[component];
        if (charge == 0) continue;
        radial_work += mole_fractions[component] * born_radial_charging_work(
            component, parameters, mixture_solvation, bulk_relative_permittivity);
    }
    // EqID: born_residual_helmholtz
    return -Scalar(ELEMENTARY_CHARGE_C) * ELEMENTARY_CHARGE_C * radial_work
        / (4.0 * Fixed(PI) * VACUUM_PERMITTIVITY_F_PER_M * BOLTZMANN_J_PER_K * temperature);
}

// EqID: gas_safe_born_charging_work
template<class S, class Fixed, class P>
S born_contribution(const Fixed& t, const S& density, const std::vector<Fixed>& x, const P& p,
                    const S& epsilon, const S& q) {
    if (p.born_work_form == BornWorkForm::Legacy) return born_contribution(t, x, p, epsilon);
    const S direct = q / epsilon;
    S work{};
    for (auto i : p.local_field_order) {
        const int z = p.charge_number[i];
        if (!z) continue;
        S response = direct;
        if (p.born_work_form == BornWorkForm::C1Shell) {
            // EqID: born_competing_shell_charging_work
            S numerator{}, denominator(1);
            for (auto j : p.local_field_order) if (!p.charge_number[j]) {
                const auto slot = i * x.size() + j;
                const S loading = density * x[j] * p.born_shell_loading_volume[slot];
                numerator += loading * p.born_shell_thickness[slot];
                denominator += loading;
            }
            const S h = numerator / denominator, inner = p.born_shell_dielectric_fraction * q;
            response = (direct + h * (inner / (S(1) + inner))) / (S(1) + h);
        }
        work += response * x[i] * z * z / (p.born_diameter_angstrom[i] * ANGSTROM_M);
    }
    return -S(ELEMENTARY_CHARGE_C) * ELEMENTARY_CHARGE_C * work
        / (4.0 * Fixed(PI) * VACUUM_PERMITTIVITY_F_PER_M * BOLTZMANN_J_PER_K * t);
}

}  // namespace epcsaft
