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
#include <array>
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
    for (std::size_t i = 0; !coordinates.empty() && i < active.size(); ++i) {
        auto* values = family_values(result, active[i].family).first;
        for (const auto index : active[i].indices) values[index] = coordinates[i];
    }
    static_cast<FixedParameters&>(result) = parameters;
    return result;
}

struct HelmholtzTape final {
    enum Contribution { HardChain, Dispersion, Association, Screening, Born, Dipolar, CationMixing, Permittivity, ContributionCount };
    using Contributions = std::array<double, ContributionCount>;

    CppAD::ADFun<double> function, site_equations;
    PredicateSignature predicates;
    std::size_t regular_count = 0, site_count = 0, ideal_offset = 0, contribution_offset = 0;
    bool residual_available = true, ideal_available = false;
    std::vector<double> site_values;
    std::vector<double> zero_point, zero_value, site_zero_point;
    std::vector<double> taylor_input, packed_input, residual_scales;
    const HelmholtzModel* quotient_model = nullptr;

    static std::unique_ptr<HelmholtzTape> record(
        const HelmholtzModel& model,
        const std::vector<double>& point,
        const std::vector<double>& site_fractions,
        PredicateSignature predicates,
        const IdealIntervals& ideal_correlations = {},
        double ideal_pressure = 0.0,
        bool include_residual = true,
        bool reference_insertion = false
    ) {
        const auto& p = model.parameters();
        const auto components = p.component_count(), width = point.size();
        const auto sites = include_residual ? site_fractions.size() : 0;
        const bool contributions = include_residual && !reference_insertion;
        const bool thermal = !ideal_correlations.empty();
        const auto begin = point.begin() + 2, end = begin + components;
        const double amount = std::accumulate(begin, end, 0.0);
        std::vector<double> reference(begin, end);
        for (auto& x : reference) x /= amount;

        std::vector<AD> input(point.begin(), point.end()), output;
        if (include_residual) input.insert(input.end(), site_fractions.begin(), site_fractions.end());
        CppAD::Independent(input);
        RecordingOwner recording;
        std::vector<AD> x(input.begin() + 2, input.begin() + 2 + components);
        const AD total = std::accumulate(x.begin(), x.end(), AD(0));
        const AD temperature = input[0], density = total / input[1];
        for (auto& value : x) value /= total;
        if (include_residual) {
            const auto mapped = make_tape_parameters(p, model.active_parameters(),
                std::vector<AD>(input.begin() + 2 + components, input.begin() + width));
            const auto sigma = segment_sigma(temperature, mapped), diameter = segment_diameter(temperature, mapped, sigma);
            auto [electro, born] = supported_electrostatics(temperature, density, x, reference, mapped, &sigma);
            if (reference_insertion) born = born_contribution(temperature, x, mapped, electro.bulk_relative_permittivity);
            const std::vector<AD> fractions(input.begin() + width, input.end());
            const auto strength = p.ideal_gas ? std::vector<AD>{} : association_delta(temperature, density, x, mapped, sigma, diameter);
            const auto products = association_products(density, x, mapped, fractions, strength);
            const auto terms = residual_helmholtz(temperature, density, x, mapped, sigma, diameter, fractions, products);
            output.push_back(extensive_residual_helmholtz(total, terms, electro.screening, born, p));
            output.insert(output.end(), products.second.begin(), products.second.end());
            if (contributions) output.insert(output.end(), {terms.hard_chain, terms.dispersion, terms.association,
                electro.screening, born, terms.dipolar, terms.cation_mixing, electro.bulk_relative_permittivity});
        }
        const auto ideal_offset = output.size();
        if (thermal) {
            std::vector<bool> supported;
            for (double value : reference) supported.push_back(value > 0.0);
            const auto ideal = evaluate_ideal_mixture(ideal_correlations, ideal_pressure, temperature, density, x, supported);
            output.insert(output.end(), {ideal.enthalpy, ideal.internal_energy, ideal.entropy,
                ideal.isobaric_heat_capacity, ideal.isochoric_heat_capacity});
        }
        auto tape = std::make_unique<HelmholtzTape>();
        tape->function.Dependent(input, output);
        recording.active = false;
        tape->function.optimize("no_cumulative_sum_op");
        tape->predicates = std::move(predicates);
        tape->regular_count = width;
        tape->site_count = sites;
        tape->residual_available = include_residual;
        tape->ideal_available = thermal;
        tape->ideal_offset = ideal_offset;
        tape->contribution_offset = contributions ? 1 + sites : 0;
        if (include_residual) tape->site_values = site_fractions;
        if (include_residual && density_temperature_ion_suppression(p.permittivity_form)) tape->quotient_model = &model;
        return tape;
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

    Contributions contribution_values() const {
        Contributions result;
        std::copy_n(zero_value.begin() + contribution_offset, result.size(), result.begin());
        return result;
    }

    std::vector<double> contribution_gradient(Contribution contribution, std::vector<double>& weights) {
        weights.assign(function.Range(), 0.0);
        weights[contribution_offset + contribution] = 1.0;
        return function.Reverse(1, weights);
    }

    void forward_sites_zero(const std::vector<double>& point, std::size_t* forward_count) {
        if (core::bitwise_equal(site_zero_point, point)) return;
        if (!site_equations.Domain()) {
            // Project onto the site equations needed before the corrected energy.
            auto lifted = function.base2ad();
            std::vector<AD> variables(point.begin(), point.end());
            CppAD::Independent(variables);
            RecordingOwner recording;
            const auto y = lifted.Forward(0, variables);
            site_equations.Dependent(variables, std::vector<AD>(y.begin() + 1, y.begin() + 1 + site_count));
            recording.active = false;
            site_equations.optimize("no_cumulative_sum_op");
        }
        site_zero_point.clear();
        site_equations.Forward(0, point);
        site_zero_point = point;
        if (forward_count) ++*forward_count;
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
        const auto width = regular_count + site_count, orders = order + 1;
        const bool lift = site_count && factorization;
        const bool packed = lift && paths == 1 && order > 1 && first_order == 0;
        auto& input = taylor_input;
        auto& coefficients = packed_input;
        auto& scales = residual_scales;
        if (packed) coefficients.resize(width * orders);
        scales.resize(orders * paths);
        if (output_prefix) output_prefix->resize(first_order);
        if (site_coefficients) site_coefficients->resize(first_order * site_count);
        if (right_coefficients) right_coefficients->resize(first_order * site_count);
        std::vector<double> output;
        const auto save = [&](std::size_t degree) {
            for (std::size_t i = 0; i < width; ++i) coefficients[i * orders + degree] = input[i];
        };
        const auto check = [&](std::size_t degree) {
            if (!coefficient_residual || !lift || !degree) return;
            for (std::size_t lane = 0; lane < paths; ++lane) for (std::size_t a = 0; a < site_count; ++a) {
                const double defect = output[(1 + a) * paths + lane], scale = scales[degree * paths + lane];
                const auto residual = std::isfinite(defect) && std::isfinite(scale) ? std::abs(defect) / scale : INFINITY;
                *coefficient_residual = std::max(*coefficient_residual, residual);
            }
        };
        for (std::size_t k = first_order; k <= order; ++k) {
            input.assign(k ? width * paths : width, 0.0);
            std::copy(regular_coefficients[k].begin(), regular_coefficients[k].end(), input.begin());
            std::vector<double> known;
            if (!k) {
                std::copy(site_values.begin(), site_values.end(), input.begin() + regular_count);
                output = forward_zero(input, forward_count);
                if (lift && order) forward_sites_zero(input, forward_count);
                if (right_coefficients) right_coefficients->insert(right_coefficients->end(),
                    output.begin() + 1, output.begin() + 1 + site_count);
            } else {
                const auto forward = [&](auto& tape) {
                    if (forward_count) ++*forward_count;
                    return paths == 1 ? tape.Forward(k, input) : tape.Forward(k, paths, input);
                };
                known = forward(lift ? site_equations : function);
                if (lift) {
                    Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>> rows(
                        known.data(), site_count, paths);
                    const auto store = [&](std::size_t a, double v) { input[regular_count + a] = v; };
                    if (!(paths == 1 && k == 1 && association && association->tangent(
                        [&](std::size_t a) { return -known[a]; }, store))) {
                        const Eigen::MatrixXd solved = factorization->solve(-rows);
                        for (std::size_t a = 0; a < site_count; ++a)
                            for (std::size_t lane = 0; lane < paths; ++lane)
                                input[(regular_count + a) * paths + lane] = solved(a, lane);
                        if (solve_count) ++*solve_count;
                    }
                    if (coefficient_residual) for (std::size_t lane = 0; lane < paths; ++lane)
                        scales[k * paths + lane] = rows.col(lane).allFinite() ? std::max(1.0, rows.col(lane).cwiseAbs().maxCoeff()) : INFINITY;
                    if (k < order && std::any_of(input.begin() + regular_count * paths, input.end(), [](double v) { return v != 0; }))
                        forward(site_equations);
                }
                if (right_coefficients) {
                    const auto start = known.begin() + (lift ? 0 : paths);
                    right_coefficients->insert(right_coefficients->end(), start, start + site_count * paths);
                }
                if (!packed) output = lift ? forward(function) : std::move(known);
            }
            if (right_coefficients) {
                const auto count = site_count * (k ? paths : 1);
                for (auto it = right_coefficients->end() - count; it != right_coefficients->end(); ++it) *it = -*it;
            }
            if (site_coefficients) site_coefficients->insert(site_coefficients->end(),
                input.begin() + regular_count * (k ? paths : 1), input.end());
            if (packed) save(k);
            if (!k || !packed) {
                check(k);
                if (output_prefix) output_prefix->push_back(output);
            }
        }
        if (packed) {
            const auto values = function.Forward(order, coefficients);
            if (forward_count) ++*forward_count;
            for (std::size_t k = 1; k <= order; ++k) {
                for (std::size_t i = 0; i < output.size(); ++i) output[i] = values[i * orders + k];
                check(k);
                if (output_prefix) output_prefix->push_back(output);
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
