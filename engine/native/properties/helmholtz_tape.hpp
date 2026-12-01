#pragma once

#include "core/bitwise_equal.hpp"
#include "contributions/association.hpp"
#include "contributions/born.hpp"
#include "contributions/electrolyte.hpp"
#include "contributions/helmholtz.hpp"
#include "properties/helmholtz_model.hpp"

#include <cppad/cppad.hpp>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numeric>
#include <stdexcept>
#include <utility>
#include <vector>

namespace epcsaft::detail {

using AD = CppAD::AD<double>;

struct RecordingOwner final {
    bool active = true;
    ~RecordingOwner() { if (active) AD::abort_recording(); }
};

using TapeParameters = ParameterRecord<AD>;

template <class ParameterSet>
bool charged_support(const std::vector<double>& composition, const ParameterSet& parameters) {
    for (std::size_t i = 0; i < composition.size(); ++i)
        if (composition[i] > 0.0 && parameters.charge_number[i] != 0) return true;
    return false;
}

template <typename Fixed>
struct SegmentGeometry final { std::vector<Fixed> sigma, diameter; };

// Segment sigma and the temperature-dependent diameter, admitted finite and positive (series by their lead value).
template <typename Fixed, class ParameterSet>
SegmentGeometry<Fixed> admitted_segment_geometry(const Fixed& temperature, const ParameterSet& parameters,
    SegmentGeometry<Fixed> result = {}) {
    const auto require_positive = [](const std::vector<Fixed>& values, const char* message) {
        if (!std::all_of(values.begin(), values.end(), [](const Fixed& value) {
                const auto lead = scalar_lead(value);
                return wide_math::isfinite(lead) && lead > 0.0; }))
            throw core::FluidDomainError(message);
    };
    result.sigma = segment_sigma(temperature, parameters, std::move(result.sigma));
    require_positive(result.sigma, "invalid sigma correlation");
    result.diameter = segment_diameter(temperature, parameters, result.sigma, std::move(result.diameter));
    require_positive(result.diameter, "invalid segment diameter");
    return result;
}

// EqID: density_upper_bound
inline double density_upper_bound(double coefficient, const std::vector<double>& composition,
    const std::vector<double>& sigma, const Parameters& parameters) {
    if (!(std::isfinite(coefficient) && coefficient > 0.0)) throw core::FluidDomainError("invalid packing coefficient");
    const double pcsaft = policy::CLOSE_PACKING_FRACTION.value / coefficient;
    if (!msa_screening(parameters.electrolyte_form)) return pcsaft;
    double packing = 0.0;
    for (std::size_t i = 0; i < composition.size(); ++i)
        if (parameters.charge_number[i] != 0) packing += msa_ion_volume(composition[i], sigma[i]);
    return packing > 0.0 ? std::min(pcsaft, (6.0 / PI) / (packing * NUMBER_DENSITY_PER_ANGSTROM3)) : pcsaft;
}

template <typename Scalar, class ParameterSet, typename Fixed>
std::pair<ElectrolyteResult<Scalar>, Scalar> supported_electrostatics(const Fixed& temperature,
    const Scalar& density,
    const std::vector<Fixed>& composition, const std::vector<double>& reference,
    const ParameterSet& parameters, const std::vector<Fixed>* sigma = nullptr) {
    const auto electrolyte = electrolyte_contribution(temperature, density, composition, reference, parameters, sigma);
    return {electrolyte, charged_support(reference, parameters)
        ? born_contribution(temperature, composition, parameters, electrolyte.bulk_relative_permittivity) : Scalar(0)};
}

template<typename Scalar = AD>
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
    for (std::size_t i = 0; !coordinates.empty() && i < active.size(); ++i)
        for (const auto index : active[i].indices) family_values(result, active[i].family).first[index] = coordinates[i];
    static_cast<FixedParameters&>(result) = parameters;
    return result;
}

struct HelmholtzTape final {
    CppAD::ADFun<double> function, site_equations;
    PredicateSignature predicates;
    std::size_t regular_count = 0, site_count = 0, ideal_offset = 0;
    bool residual_available = true, ideal_available = false;
    std::vector<double> site_values;
    std::vector<double> zero_point, zero_value;
    const HelmholtzModel* quotient_model = nullptr;

    static std::unique_ptr<HelmholtzTape> record(
        const HelmholtzModel& model,
        const std::vector<double>& point,
        const std::vector<double>& site_fractions,
        PredicateSignature predicates,
        const std::vector<IdealCorrelation>& ideal_correlations = {},
        double ideal_pressure = 0.0,
        bool include_residual = true,
        bool reference_insertion = false
    ) {
        const auto& parameters = model.parameters();
        const std::size_t components = parameters.component_count();
        const std::size_t point_size = point.size();
        const std::size_t sites_count = include_residual ? site_fractions.size() : 0;
        double total_value = 0.0;
        for (std::size_t component = 0; component < components; ++component) {
            total_value += point[2 + component];
        }
        std::vector<double> reference_composition;
        reference_composition.reserve(components);
        for (std::size_t component = 0; component < components; ++component) {
            reference_composition.push_back(point[2 + component] / total_value);
        }
        std::vector<AD> independent(point.begin(), point.end());
        if (include_residual) {
            independent.insert(independent.end(), site_fractions.begin(), site_fractions.end());
        }
        CppAD::Independent(independent);
        RecordingOwner recording;

        std::vector<AD> amounts(
            independent.begin() + 2,
            independent.begin() + 2 + static_cast<std::ptrdiff_t>(components)
        );
        AD total = AD(0.0);
        for (const AD& amount : amounts) {
            total += amount;
        }
        AD density = total / independent[1];
        std::vector<AD> composition;
        composition.reserve(components);
        for (const AD& amount : amounts) {
            composition.push_back(amount / total);
        }
        std::vector<AD> dependent;
        if (include_residual) {
            const std::vector<AD> sites(
                independent.end() - static_cast<std::ptrdiff_t>(sites_count), independent.end());
            const auto tape_parameters = make_tape_parameters(
                parameters, model.active_parameters(),
                std::vector<AD>(
                    independent.begin() + 2 + static_cast<std::ptrdiff_t>(components),
                    independent.begin() + static_cast<std::ptrdiff_t>(point_size)));
            const auto sigma = segment_sigma(independent[0], tape_parameters);
            const auto diameter = segment_diameter(independent[0], tape_parameters, sigma);
            auto [electrolyte, born] = supported_electrostatics(
                independent[0], density,
                composition, reference_composition, tape_parameters, &sigma);
            // EqIDs born_residual_helmholtz, reference_single_insertion_taylor: DH is zero;
            // retain the Born first insertion only on the separate ion-free reference tape.
            if (reference_insertion) born = born_contribution(independent[0], composition,
                tape_parameters, electrolyte.bulk_relative_permittivity);
            const auto delta = parameters.ideal_gas ? std::vector<AD>{} : association_delta(
                independent[0], density, composition, tape_parameters, sigma,
                diameter);
            const auto products = association_products(density, composition, tape_parameters, sites, delta);
            const auto& residuals = products.second;
            dependent.push_back(extensive_residual_helmholtz(total, residual_helmholtz(independent[0], density, composition,
                tape_parameters, sigma, diameter, sites, products), electrolyte.screening, born, parameters));
            dependent.insert(dependent.end(), residuals.begin(), residuals.end());
        }
        if (!ideal_correlations.empty()) {
            std::vector<bool> supported;
            supported.reserve(components);
            for (std::size_t i = 0; i < components; ++i) {
                supported.push_back(point[2 + i] > 0.0);
            }
            const auto ideal = evaluate_ideal_mixture(
                ideal_correlations, ideal_pressure, independent[0], density,
                composition, supported);
            dependent.insert(dependent.end(), {
                ideal.enthalpy, ideal.internal_energy, ideal.entropy,
                ideal.isobaric_heat_capacity, ideal.isochoric_heat_capacity});
        }
        auto result = std::make_unique<HelmholtzTape>();
        result->function = CppAD::ADFun<double>(independent, dependent);
        recording.active = false;
        result->function.optimize("no_cumulative_sum_op");
        result->predicates = std::move(predicates);
        if (include_residual && density_temperature_ion_suppression(parameters.permittivity_form))
            result->quotient_model = &model;
        result->regular_count = point_size;
        result->site_count = sites_count;
        result->ideal_offset = include_residual ? 1 + sites_count : 0;
        result->residual_available = include_residual;
        result->ideal_available = !ideal_correlations.empty();
        result->site_values = include_residual ? site_fractions : std::vector<double>{};
        return result;
    }

    const std::vector<double>& forward_zero(const std::vector<double>& point, std::size_t* forward_count = nullptr) {
        if (!core::bitwise_equal(zero_point, point)) {
            if (quotient_model) {
                const auto& parameters = quotient_model->parameters();
                const auto& active = quotient_model->active_parameters();
                const auto end = point.begin() + 2 + parameters.component_count();
                std::vector<double> composition(point.begin() + 2, end);
                const double total = std::accumulate(composition.begin(), composition.end(), 0.0);
                for (auto& x : composition) x /= total;
                const auto evaluate = [&](const Parameters& mapped) {
                    return bulk_relative_permittivity(point[0], total / point[1], composition, mapped);
                };
                if (regular_count == 2 + parameters.component_count()) evaluate(parameters);
                else evaluate(make_tape_parameters<double>(parameters, active, {end, point.begin() + regular_count}));
            }
            zero_point.clear();
            zero_value = function.Forward(0, point);
            zero_point = point;
            if (forward_count != nullptr) ++*forward_count;
        }
        return zero_value;
    }

    // Project the recorded model onto its site equations. The implicit solve needs
    // their coefficients before the energy at the corrected sites can be evaluated.
    void prepare_site_equations(const std::vector<double>& point) {
        if (site_equations.Domain()) return;
        auto lifted = function.base2ad();
        std::vector<AD> variables(point.begin(), point.end());
        CppAD::Independent(variables);
        RecordingOwner recording;
        const auto y = lifted.Forward(0, variables);
        site_equations.Dependent(variables, std::vector<AD>(y.begin() + 1, y.begin() + 1 + site_count));
        recording.active = false;
        site_equations.optimize("no_cumulative_sum_op");
    }

    std::vector<double> implicit_taylor(
        const std::vector<std::vector<double>>& regular_coefficients,
        std::size_t order,
        const AssociationJacobian* factorization = nullptr,
        std::size_t* solve_count = nullptr,
        std::size_t* forward_count = nullptr,
        double* coefficient_residual = nullptr,
        std::vector<std::vector<double>>* output_prefix = nullptr,
        std::vector<double>* site_coefficients = nullptr, std::vector<double>* right_coefficients = nullptr,
        const AssociationAction* association = nullptr, std::size_t first_order = 0, std::size_t paths = 1
    ) {
        for (std::size_t path = 0; path < paths; ++path) core::CalculationWork::energy_evaluation();
        core::Scope scope("implicit_taylor"), evaluation("evaluate");
        scope.probe("derivative_order", static_cast<double>(order));
        const std::size_t input_count = regular_count + site_count;
        std::vector<double> input(input_count), output;
        if (output_prefix != nullptr) output_prefix->resize(first_order);
        if (site_coefficients) site_coefficients->resize(first_order * site_count);
        if (right_coefficients) right_coefficients->resize(first_order * site_count);
        // Without U, callers may consume only the site-independent Ideal outputs.
        // The site equations determine one coefficient at a time. Once these are known,
        // the scalar energy tape can propagate all orders in one traversal.
        const bool pack = paths == 1 && first_order == 0 && order > 1 && site_count && factorization;
        const auto orders = order + 1;
        std::vector<double> coefficients(pack ? input_count * orders : 0);
        std::vector<double> scales(pack && coefficient_residual ? orders : 0, 1.0);
        const auto save_input = [&](std::size_t k) {
            for (std::size_t i = 0; i < input_count; ++i) coefficients[i * orders + k] = input[i];
        };
        for (std::size_t current = first_order; current <= order; ++current) {
            input.assign(current ? paths * input_count : input_count, 0.0);
            std::copy(regular_coefficients[current].begin(), regular_coefficients[current].end(), input.begin());
            if (!current) {
                std::copy(site_values.begin(), site_values.end(), input.begin() + regular_count);
                output = forward_zero(input, forward_count);
                if (pack) save_input(0);
                if (order && site_count && factorization) {
                    prepare_site_equations(input);
                    site_equations.Forward(0, input);
                    if (forward_count) ++*forward_count;
                }
                if (output_prefix != nullptr) output_prefix->push_back(output);
                if (site_coefficients) site_coefficients->insert(site_coefficients->end(), input.begin() + regular_count, input.end());
                if (right_coefficients) for (std::size_t a = 0; a < site_count; ++a) right_coefficients->push_back(-output[1+a]);
                continue;
            }
            const auto forward = [&](auto& tape) {
                if (forward_count) ++*forward_count;
                return paths == 1 ? tape.Forward(current, input) : tape.Forward(current, paths, input);
            };
            const bool solve_sites = site_count && factorization;
            const auto known = forward(solve_sites ? site_equations : function);
            const std::size_t offset = solve_sites ? 0 : 1;
            for (std::size_t path = 0; site_count && factorization && path < paths; ++path) {
                const auto rhs = [&](std::size_t s) { return -known[(offset + s) * paths + path]; };
                const auto put = [&](std::size_t s, double v) { input[(regular_count + s) * paths + path] = v; };
                if (current == 1 && association && association->tangent(rhs, put)) continue;
                Eigen::VectorXd right(site_count);
                for (std::size_t s = 0; s < site_count; ++s) right[s] = rhs(s);
                const Eigen::VectorXd coefficient = factorization->solve(right);
                for (std::size_t s = 0; s < site_count; ++s) put(s, coefficient[s]);
                if (solve_count) ++*solve_count;
            }
            if (solve_sites) {
                if (current < order && std::any_of(input.begin() + regular_count * paths, input.end(), [](double x) { return x != 0.0; }))
                    forward(site_equations);
                if (pack) {
                    save_input(current);
                    if (coefficient_residual)
                        for (double value : known)
                            scales[current] = std::isfinite(value) ? std::max(scales[current], std::abs(value))
                                                                  : std::numeric_limits<double>::infinity();
                } else output = forward(function);
            } else output = known;
            if (!pack && output_prefix) output_prefix->push_back(output);
            if (site_coefficients) site_coefficients->insert(site_coefficients->end(), input.begin() + regular_count, input.end());
            if (right_coefficients) for (std::size_t a = 0; a < site_count; ++a) right_coefficients->push_back(-known[offset+a]);
            for (std::size_t path = 0; !pack && coefficient_residual && site_count && factorization && path < paths; ++path) {
                double scale = 1.0;
                for (std::size_t site = 0; site < site_count; ++site)
                    scale = std::max(scale, std::abs(known[(offset + site) * paths + path]));
                for (std::size_t site = 0; site < site_count; ++site) {
                    const auto index = (1 + site) * paths + path;
                    const double residual = std::isfinite(known[(offset + site) * paths + path])
                        && std::isfinite(output[index])
                        ? std::abs(output[index]) / scale
                        : std::numeric_limits<double>::infinity();
                    *coefficient_residual = std::max(*coefficient_residual, residual);
                }
            }
        }
        if (pack) {
            const auto values = function.Forward(order, coefficients);
            if (forward_count) ++*forward_count;
            output.resize(function.Range());
            for (std::size_t k = 1; k <= order; ++k) {
                if (output_prefix || k == order)
                    for (std::size_t i = 0; i < output.size(); ++i) output[i] = values[i * orders + k];
                if (output_prefix) output_prefix->push_back(output);
                if (coefficient_residual) for (std::size_t site = 0; site < site_count; ++site) {
                    const double coefficient = values[(1 + site) * orders + k];
                    const double residual = std::isfinite(scales[k]) && std::isfinite(coefficient)
                        ? std::abs(coefficient) / scales[k] : std::numeric_limits<double>::infinity();
                    *coefficient_residual = std::max(*coefficient_residual, residual);
                }
            }
        }
        return output;
    }
};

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
    const auto sigma = segment_sigma(temperature, parameters);
    const auto diameter = segment_diameter(temperature, parameters, sigma);
    const auto diameter_t = segment_diameter_temperature_derivative(temperature, parameters, sigma);
    PackingTermsValues<Base> result;
    result.component.resize(composition.size());
    const Base scale = (Base(PI) / Base(6.0)) * Base(NUMBER_DENSITY_PER_ANGSTROM3);
    for (std::size_t i = 0; i < composition.size(); ++i) {
        result.component[i] = scale * composition[i] * parameters.segment_count[i]
            * diameter[i] * diameter[i] * diameter[i];
        result.coefficient += result.component[i];
        result.temperature_derivative += scale * composition[i]
            * parameters.segment_count[i] * 3.0 * diameter[i] * diameter[i] * diameter_t[i];
    }
    return result;
}

}  // namespace epcsaft::detail
