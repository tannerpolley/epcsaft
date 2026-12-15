#pragma once

#include "core/bitwise_equal.hpp"
#include "contributions/association.hpp"
#include "contributions/msa_tape.hpp"
#include "properties/helmholtz_kernels.hpp"

#include <cppad/cppad.hpp>

#include <Eigen/Core>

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

namespace epcsaft {

template<> inline CppAD::AD<double> bimsa_root(const BiMsaInputs<CppAD::AD<double>>& inputs);

class BiMsaScreeningAtomic final : public CppAD::atomic_four<double> {
    // Property actions require up to five energy coefficients (third action of Cv).
    template<class Base>
    static auto unpack(const CppAD::vector<Base>& x, std::size_t up) {
        BiMsaInputs<Taylor<5, Base>> inputs;
        for (std::size_t i = 0; i < inputs.size(); ++i)
            for (std::size_t j = 0; j <= up; ++j) inputs[i].c[j] = x[i*(up+1)+j];
        return inputs;
    }

    template<class Base>
    static bool coefficients(std::size_t low, std::size_t up, const CppAD::vector<Base>& x, CppAD::vector<Base>& y) {
        Taylor<5, Base> u;
        if (up >= u.c.size()) return false;
        for (std::size_t i = 0; i < low; ++i) u.c[i] = y[i];
        bimsa_coefficients(unpack(x, up), u, low, up);
        for (std::size_t i = low; i <= up; ++i) y[i] = u.c[i];
        return true;
    }

public:
    BiMsaScreeningAtomic() : atomic_four("bimsa_screening") {}

    bool for_type(std::size_t, const CppAD::vector<CppAD::ad_type_enum>& x,
                  CppAD::vector<CppAD::ad_type_enum>& y) override {
        y[0] = *std::max_element(x.begin(), x.end());
        return true;
    }
    bool rev_depend(std::size_t, const CppAD::vector<bool>&, CppAD::vector<bool>& x,
                    const CppAD::vector<bool>& y) override {
        for (std::size_t i = 0; i < x.size(); ++i) x[i] = y[0];
        return true;
    }
    bool forward(std::size_t, const CppAD::vector<bool>&, std::size_t low, std::size_t up,
                 const CppAD::vector<double>& x, CppAD::vector<double>& y) override {
        return coefficients(low, up, x, y);
    }
    bool forward(std::size_t, const CppAD::vector<bool>&, std::size_t low, std::size_t up,
                 const CppAD::vector<CppAD::AD<double>>& x, CppAD::vector<CppAD::AD<double>>& y) override {
        return coefficients(low, up, x, y);
    }
    bool reverse(std::size_t, const CppAD::vector<bool>& selected, std::size_t up, const CppAD::vector<double>& x,
                 const CppAD::vector<double>& y, CppAD::vector<double>& dx, const CppAD::vector<double>& dy) override {
        Taylor<5> u;
        if (up >= u.c.size()) return false;
        for (std::size_t i = 0; i <= up; ++i) u.c[i] = y[i];
        const auto inputs = unpack(x, up);
        const auto& [p, m, lambda, d, k] = inputs;
        const auto f = bimsa_field(u, inputs);
        // At fixed u, W dq = Delta (r- dp + r+ dm) + r+ r- dDelta.
        // Transpose the convolution with each implicit derivative -R_i/R_u.
        const auto h = 1.0+u, factor = f.root/(2.0*f.slope);
        const auto bond = factor/(f.mobile*f.discriminant);
        const auto exponent = -u*(2.0+u)/(h*h*d);
        // Compute the larger free density by addition, then the smaller by mass action.
        const auto free_p = scalar_select_less(p, m, p/(1.0 + f.delta*(f.free_mean + (m-p)/2.0)),
                                               f.free_mean + (p-m)/2.0);
        const auto free_m = m/(1.0+f.delta*free_p);
        const BiMsaInputs<Taylor<5>> partial{
            factor*h/(2.0*f.mobile) - bond*f.delta*free_m,
            factor*h/(2.0*f.mobile) - bond*f.delta*free_p,
            factor/lambda - bond*f.bonds*exponent,
            (2.0*factor + bond*f.bonds*lambda*exponent)/d,
            -bond*free_p*free_m*bimsa_contact_ratio(u, lambda/d)};
        for (std::size_t i = 0; i < partial.size(); ++i)
            for (std::size_t j = 0; j <= up; ++j) {
                double sum = 0;
                if (selected[i])
                    for (std::size_t r = j; r <= up; ++r) sum += dy[r]*partial[i].c[r-j];
                dx[i*(up+1)+j] = sum;
            }
        return true;
    }
};

inline BiMsaScreeningAtomic& bimsa_screening_atomic() {
    static auto* const atomic = new BiMsaScreeningAtomic;
    return *atomic;
}

template<> inline CppAD::AD<double> bimsa_root(const BiMsaInputs<CppAD::AD<double>>& inputs) {
    std::vector<CppAD::AD<double>> result(1);
    bimsa_screening_atomic()(std::vector<CppAD::AD<double>>(inputs.begin(), inputs.end()), result);
    return result.front();
}

}  // namespace epcsaft

namespace epcsaft::detail {

using AD = CppAD::AD<double>;

struct RecordingOwner final {
    bool active = true;
    ~RecordingOwner() { if (active) AD::abort_recording(); }
};

struct HelmholtzTape final {
    enum Contribution { HardChain, Dispersion, Association, Screening, Born, Dipolar, CationMixing, Permittivity, ContributionCount };
    using Contributions = std::array<double, ContributionCount>;

    CppAD::ADFun<double> function, site_equations;
    PredicateSignature predicates;
    std::size_t regular_count = 0, site_count = 0, ideal_offset = 0, contribution_offset = 0;
    bool residual_available = true, ideal_available = false, ion_free_insertion = false;
    std::vector<double> site_values;
    std::vector<double> zero_point, zero_value, site_zero_point;
    std::vector<double> taylor_input, packed_input, residual_scales;
    std::vector<PolarGuard> polar_guards;
    std::vector<std::size_t> unresolved_insertions;
    std::size_t polar_offset = 0, components = 0;

    bool unresolved(std::size_t component) const {
        return std::find(unresolved_insertions.begin(), unresolved_insertions.end(), component) != unresolved_insertions.end();
    }

    const HelmholtzModel* permittivity_domain_model = nullptr;

    // Record and replay the same residual, electrostatic support and site equations.
    template<class S>
    static auto residual_outputs(const Parameters& p, const S& temperature, const S& density, const S& total,
        const std::vector<S>& x, const std::vector<double>& reference, const ParameterRecord<S>& mapped,
        const std::vector<S>& fractions, bool reference_insertion, bool ion_free, bool checked_roots,
        PolarChecks<S>* polar = nullptr) {
        struct Outputs {
            S energy;
            std::array<S, ContributionCount> terms;
            std::vector<S> strength;
            std::pair<std::vector<S>, std::vector<S>> products;
        };
        const auto sigma = segment_sigma(temperature, mapped), diameter = segment_diameter(temperature, mapped, sigma);
        auto [electro, born] = supported_electrostatics(temperature, density, x, reference, mapped, &sigma, ion_free);
        if (reference_insertion || ion_free)
            born = born_contribution(temperature, density, x, mapped, electro.bulk_relative_permittivity, electro.susceptibility);
        auto strength = p.ideal_gas ? std::vector<S>{} : association_delta(temperature, density, x, mapped, sigma, diameter,
            p.contact_distance_angstrom.empty() ? nullptr : &electro);
        auto products = association_products(density, x, mapped, fractions, strength);
        S local_bjerrum_m(0);
        if (p.local_mixing()) {
            const auto& eps = electro.bulk_relative_permittivity;
            local_bjerrum_m = bjerrum_length_angstrom(temperature, scalar_select_less(S(0), eps, eps, S(1))) * S(ANGSTROM_M);
        }
        const auto terms = residual_helmholtz<S, ParameterRecord<S>, S>(temperature, density, x, mapped,
            sigma, diameter, fractions, products, nullptr, checked_roots, polar, local_bjerrum_m,
            &electro.bjerrum_length, &electro.inverse_length);
        return Outputs{extensive_residual_helmholtz(total, terms, electro.screening, born, p),
            {terms.hard_chain, terms.dispersion, terms.association, electro.screening, born, terms.dipolar,
                terms.cation_mixing, electro.bulk_relative_permittivity}, std::move(strength), std::move(products)};
    }

    // Unrestricted callers may contract every amount column. Model paths
    // restricting the tape to admitted actions check their actual directions.
    enum class Domain { Unrestricted, Projected };
    static std::unique_ptr<HelmholtzTape> record(
        const HelmholtzModel& model,
        const std::vector<double>& point,
        const std::vector<double>& site_fractions,
        PredicateSignature predicates,
        const IdealIntervals& ideal_correlations = {},
        double ideal_pressure = 0.0,
        bool include_residual = true,
        bool reference_insertion = false,
        bool ion_free_insertion = false,
        bool checked_roots = false, Domain domain = Domain::Unrestricted
    ) {
        const auto& p = model.parameters();
        const auto components = p.component_count(), width = point.size();
        const auto sites = include_residual ? site_fractions.size() : 0;
        const bool contributions = include_residual && !reference_insertion;
        const bool thermal = !ideal_correlations.empty();
        const auto begin = point.begin() + 2, end = begin + components;
        std::vector<double> reference(begin, end);
        const double amount = composition_total(reference, p);
        for (auto& x : reference) x /= amount;

        if (include_residual && p.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa) && end != point.end())
            (void)make_tape_parameters<double>(p, model.active_parameters(), {end, point.end()});
        if (include_residual && domain == Domain::Unrestricted) require_charge_derivatives(p, reference, 2);
        if (include_residual && p.groups) {
            const auto geometry = admitted_segment_geometry(point[0], p);
            (void)packing_fraction_from_geometry(amount / point[1], reference, p, geometry.diameter);
        }
        std::vector<AD> input(point.begin(), point.end()), output;
        if (include_residual) input.insert(input.end(), site_fractions.begin(), site_fractions.end());
        PolarChecks<AD> polar;
        CppAD::Independent(input);
        RecordingOwner recording;
        std::vector<AD> x(input.begin() + 2, input.begin() + 2 + components);
        const AD total = composition_total(x, p);
        const AD temperature = input[0], density = total / input[1];
        for (auto& value : x) value /= total;
        if (include_residual) {
            const auto mapped = make_tape_parameters(p, model.active_parameters(),
                std::vector<AD>(input.begin() + 2 + components, input.begin() + width));
            const std::vector<AD> fractions(input.begin() + width, input.end());
            auto evaluated = residual_outputs(p, temperature, density, total, x, reference, mapped, fractions,
                reference_insertion, ion_free_insertion, checked_roots, &polar);
            output.push_back(evaluated.energy);
            const auto& residuals = evaluated.products.second;
            output.insert(output.end(), residuals.begin(), residuals.end());
            if (contributions) output.insert(output.end(), evaluated.terms.begin(), evaluated.terms.end());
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
        tape->polar_offset = output.size();
        tape->components = components;
        tape->polar_guards = std::move(polar.guards);
        output.insert(output.end(), polar.orders.begin(), polar.orders.end());
        tape->function.Dependent(input, output);
        recording.active = false;
        tape->function.optimize("no_cumulative_sum_op");
        tape->predicates = std::move(predicates);
        tape->regular_count = width;
        tape->site_count = sites;
        tape->residual_available = include_residual;
        tape->ideal_available = thermal;
        tape->ion_free_insertion = ion_free_insertion;
        tape->ideal_offset = ideal_offset;
        tape->contribution_offset = contributions ? 1 + sites : 0;
        if (include_residual) tape->site_values = site_fractions;
        if (include_residual && (p.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa)
            || local_field_permittivity(p.permittivity_form) || density_temperature_ion_suppression(p.permittivity_form)
            || p.permittivity_form.is(PermittivityForm::SolventVolumeWeightingIonSuppression)))
            tape->permittivity_domain_model = &model;
        return tape;
    }

    const std::vector<double>& forward_zero(const std::vector<double>& point, std::size_t* forward_count = nullptr) {
        if (!core::bitwise_equal(zero_point, point)) {
            if (permittivity_domain_model) {
                const auto& parameters = permittivity_domain_model->parameters();
                const auto end = point.begin() + 2 + parameters.component_count();
                std::vector<double> composition(point.begin() + 2, end);
                const double total = composition_total(composition, parameters);
                for (auto& x : composition) x /= total;
                bool has_electrolyte_support = charged_support(composition, parameters);
                for (std::size_t i = 0; i < composition.size() && !has_electrolyte_support; ++i)
                    has_electrolyte_support = composition[i] > 0.0 && dielectric_solvent_component(i, parameters);
                const bool bimsa = parameters.electrolyte_form.is(ElectrolyteForm::SymmetricBiMsa);
                if (bimsa || has_electrolyte_support || local_field_permittivity(parameters.permittivity_form)) {
                    const auto evaluate = [&](const Parameters& mapped) {
                        const double rho = total / point[1];
                        const auto epsilon = bulk_relative_permittivity(point[0], rho, composition, mapped);
                        if (bimsa) (void)bimsa_inputs(point[0], rho, composition, mapped, epsilon,
                            bjerrum_length_angstrom(point[0], epsilon));
                    };
                    const auto& active = permittivity_domain_model->active_parameters();
                    if (regular_count == 2 + parameters.component_count()) {
                        if (bimsa) validate_bimsa(parameters);
                        evaluate(parameters);
                    }
                    else evaluate(make_tape_parameters<double>(parameters, active, {end, point.begin() + regular_count}));
                }
            }
            zero_point.clear();
            zero_value = function.Forward(0, point);
            unresolved_insertions.clear();
            for (std::size_t i = 0; i < polar_guards.size(); ++i) {
                const auto& guard = polar_guards[i];
                const double a2 = zero_value[polar_offset + 2*i], a3 = zero_value[polar_offset + 2*i + 1];
                if (a2 != a3) continue;
                if (guard.entrant) unresolved_insertions.push_back(*guard.entrant);
                else {
                    const auto begin = point.begin() + 2, end = begin + components;
                    throw core::FluidDomainError(guard.diagnostic(point[0], std::accumulate(begin, end, 0.0) / point[1],
                        begin, end, a2, a3));
                }
            }
            if (forward_count != nullptr) ++*forward_count;
            zero_point = point;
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
        if (forward_count) ++*forward_count;
        site_zero_point = point;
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
                    auto result = paths == 1 ? tape.Forward(k, input) : tape.Forward(k, paths, input);
                    if (forward_count) ++*forward_count;
                    return result;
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

}  // namespace epcsaft::detail
