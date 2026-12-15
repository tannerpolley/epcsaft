#pragma once

#include "contributions/born.hpp"
#include "contributions/electrolyte.hpp"
#include "contributions/helmholtz.hpp"
#include "properties/helmholtz_model.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>

namespace epcsaft::detail {

inline const char* reference_failure(const std::exception& error) {
    if (dynamic_cast<const std::runtime_error*>(&error) || dynamic_cast<const std::domain_error*>(&error)
        || dynamic_cast<const core::FluidDomainError*>(&error)) return error.what();
    throw;
}

template <class ParameterSet>
bool charged_support(const std::vector<double>& composition, const ParameterSet& parameters) {
    for (std::size_t i = 0; i < composition.size(); ++i)
        if (composition[i] > 0.0 && parameters.charge_number[i] != 0) return true;
    return false;
}

// At I=0 the correction contains x_b sqrt(I). Only transverse actions
// involving a present bond or a moving bond at second or higher order fail.
template<class Touches>
bool charged_bond_derivative_admissible(const Parameters& p, const std::vector<double>& x,
                                        std::size_t order, Touches touches) {
    if (!order || !p.charged_chain() || charged_support(x, p)) return true;
    for (std::size_t i = 0; i < x.size(); ++i) {
        if (!p.charge_number[i] || !touches(i)) continue;
        for (const auto& chain : p.charge_graph->chains) {
            if (!x[chain.component] && (order < 2 || !touches(chain.component))) continue;
            for (std::size_t j = 0; j < chain.links.size(); ++j)
                if (chain.links[j].charged_bond && chain.centers[j].numerator && chain.centers[j + 1].numerator)
                    return false;
        }
        break;
    }
    return true;
}

inline void require_charge_derivatives(const Parameters& p, const std::vector<double>& x, std::size_t order,
                                       const std::vector<std::size_t>* support = nullptr) {
    const auto touches = [support](std::size_t i) {
        return !support || std::find(support->begin(), support->end(), i) != support->end();
    };
    if (!charged_bond_derivative_admissible(p, x, order, touches))
        throw core::FluidDomainError("charged bond ionic insertion is singular at zero ionic strength");
}

template <typename Fixed>
struct SegmentGeometry final { std::vector<Fixed> sigma, diameter; };

// Segment sigma and the temperature-dependent diameter, admitted finite and positive (series by their lead value).
template <typename Fixed, class ParameterSet>
SegmentGeometry<Fixed> admitted_segment_geometry(const Fixed& temperature, const ParameterSet& parameters,
    SegmentGeometry<Fixed> result = {}) {
    const auto require_positive = [](const std::vector<Fixed>& values, const char* message) {
        if (!std::all_of(values.begin(), values.end(), [](const Fixed& value) {
                using wide_math::isfinite;
                const auto lead = scalar_lead(value);
                return isfinite(lead) && lead > 0.0; }))
            throw core::FluidDomainError(message);
    };
    result.sigma = segment_sigma(temperature, parameters, std::move(result.sigma));
    require_positive(result.sigma, "invalid sigma correlation");
    result.diameter = segment_diameter(temperature, parameters, result.sigma, std::move(result.diameter));
    require_positive(result.diameter, "invalid segment diameter");
    return result;
}

double local_field_density_cap(double temperature, double cap, const std::vector<double>& composition,
                               const Parameters& parameters, std::optional<core::Convergence>* gap = nullptr);

// EqID: density_upper_bound
inline double density_upper_bound(double temperature, double coefficient, const std::vector<double>& composition,
    const std::vector<double>& sigma, const Parameters& parameters, std::optional<core::Convergence>* gap = nullptr) {
    if (!(std::isfinite(coefficient) && coefficient > 0.0)) throw core::FluidDomainError("invalid packing coefficient");
    const double pcsaft = policy::CLOSE_PACKING_FRACTION.value / coefficient;
    const bool local = local_field_permittivity(parameters.permittivity_form);
    if (!msa_screening(parameters.electrolyte_form))
        return local ? local_field_density_cap(temperature, pcsaft, composition, parameters, gap) : pcsaft;
    double packing = 0.0;
    for (std::size_t i = 0; i < composition.size(); ++i)
        if (parameters.charge_number[i] != 0) packing += msa_ion_volume(composition[i], msa_contact_diameter(sigma, parameters, i));
    const double cap = packing > 0.0 ? std::min(pcsaft, (6.0 / PI) / (packing * NUMBER_DENSITY_PER_ANGSTROM3)) : pcsaft;
    return local ? local_field_density_cap(temperature, cap, composition, parameters, gap) : cap;
}

template <typename Scalar, class ParameterSet, typename Fixed>
std::pair<ElectrolyteResult<Scalar>, Scalar> supported_electrostatics(const Fixed& temperature,
    const Scalar& density,
    const std::vector<Fixed>& composition, const std::vector<double>& reference,
    const ParameterSet& parameters, const std::vector<Fixed>* sigma = nullptr, bool ion_free_regular_part = false) {
    const auto electrolyte = electrolyte_contribution(temperature, density, composition, reference, parameters, sigma, ion_free_regular_part);
    return {electrolyte, charged_support(reference, parameters)
        ? born_contribution(temperature, density, composition, parameters, electrolyte.bulk_relative_permittivity, electrolyte.susceptibility) : Scalar(0)};
}

inline double pressure_permittivity_derivative(const HelmholtzModel& model, double t, double rho,
    const std::vector<double>& x, const std::vector<double>& gradient, std::size_t a, double rho_a) {
    const double v = 1 / rho;
    if (!gradient.empty()) return gradient[2 + x.size() + a] - gradient[1] * v * v * rho_a;
    std::vector<double> direction(model.active_parameters().size());
    direction[a] = 1;
    std::vector<std::vector<double>> composition;
    for (double xi : x) composition.push_back({xi, 0.0});
    return model.bulk_relative_permittivity_series({t, 0.0}, {rho, rho_a}, composition, direction)[1];
}

template<typename Scalar>
inline ParameterRecord<Scalar> make_tape_parameters(
    const Parameters& parameters,
    const std::vector<ActiveParameter>& active,
    const std::vector<Scalar>& coordinates
) {
    ParameterRecord<Scalar> result;
    for (std::size_t family = 0; family < PARAMETER_FAMILY_COUNT; ++family) {
        const auto item = static_cast<ParameterFamily>(family);
        const auto source = family_values(parameters, item);
        const auto target = family_values(result, item, source.second);
        for (std::size_t i = 0; i < source.second; ++i) target.first[i] = Scalar(source.first[i]);
    }
    for (std::size_t i = 0; !coordinates.empty() && i < active.size(); ++i) {
        auto* values = family_values(result, active[i].family).first;
        for (const auto index : active[i].indices) values[index] = coordinates[i];
    }
    static_cast<FixedParameters&>(result) = parameters;
    if constexpr (std::is_same_v<Scalar, double>) validate_bimsa(result);
    return result;
}

// EqIDs packing_fraction and neutral_segment_diameter: the packing coefficient of composition x at T with its
// per-component terms and T derivative. No admission: callers own the packing domain.
template <typename Base>
PackingTermsValues<Base> packing_terms(const Parameters& model_parameters, Base temperature,
                                       const std::vector<Base>& composition) {
    const auto& parameters = [&]() -> decltype(auto) {
        if constexpr (std::is_same_v<Base, double>) return model_parameters;
        else return make_tape_parameters<Base>(model_parameters, {}, {});
    }();
    if (parameters.ideal_gas) {
        PackingTermsValues<Base> result;
        result.coefficient = 1.0; // q is log inverse unit-amount volume; composition and T partials vanish.
        result.component.assign(composition.size(), 0.0);
        return result;
    }
    Taylor<1, Base> thermal(temperature);
    thermal.c[1] = 1;
    const auto diameter = segment_diameter(thermal, parameters, segment_sigma(thermal, parameters));
    PackingTermsValues<Base> result;
    result.component.resize(composition.size());
    const Base scale = (Base(PI) / Base(6.0)) * Base(NUMBER_DENSITY_PER_ANGSTROM3);
    with_segments(parameters, [&](auto rows) {
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto [d, dt] = diameter[i].c;
            const auto c = rows.owner(i);
            const Base factor = scale * composition[c] * rows.count(i);
            const Base contribution = factor * d * d * d;
            if constexpr (rows.grouped) result.component[c] += contribution;
            else result.component[c] = contribution;
            result.coefficient += contribution;
            result.temperature_derivative += factor * 3.0 * d * d * dt;
        }
        if constexpr (rows.grouped) {
            using wide_math::isfinite;
            if (!(isfinite(result.coefficient) && result.coefficient > 0.0))
                throw core::FluidDomainError("invalid grouped packing coefficient");
        }
    });
    return result;
}

}  // namespace epcsaft::detail
