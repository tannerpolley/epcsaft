#include "properties/thermochemistry.hpp"

#include "core/numerical_policy.hpp"
#include "core/physical_constants.hpp"
#include "core/trace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace epcsaft {
namespace {

void validate_composition(const std::vector<double>& composition) {
    if (!all_finite(composition) || !std::all_of(composition.begin(), composition.end(), [](double value) { return value >= 0.0; })) throw std::invalid_argument("invalid thermochemistry composition");
    if (std::abs(std::accumulate(composition.begin(), composition.end(), 0.0) - 1.0)
        > policy::COMPOSITION_SUM_TOLERANCE.value)
        throw std::invalid_argument("invalid thermochemistry composition sum");
}
void validate_correlation(const ReactionLogPolynomial& law, double temperature) {
    if (!all_finite(std::array{law.a, law.b, law.c, law.d, law.e, law.f,
            law.reference_temperature, law.temperature_min, law.temperature_max})
        || law.reference_temperature <= 0.0 || law.temperature_min <= 0.0 || law.temperature_max < law.temperature_min)
        throw std::invalid_argument("invalid reaction correlation");
    if (law.standard_state_id.empty()) throw std::invalid_argument("missing standard-state identity");
    if (!std::isfinite(temperature) || temperature < law.temperature_min || temperature > law.temperature_max)
        throw std::invalid_argument("temperature outside reaction correlation; T=" + std::to_string(temperature)
            + " K; interval=[" + std::to_string(law.temperature_min) + "," + std::to_string(law.temperature_max) + "] K");
}

std::optional<double> representable_exponential(double logarithm) {
    const double value = std::exp(logarithm);
    return std::isfinite(value) && value > 0.0 ? std::optional<double>(value) : std::nullopt;
}

}  // namespace

void validate_thermochemistry(const ThermochemistryRecord& record, std::size_t component_count) {
    if (!std::isfinite(record.standard_pressure) || record.standard_pressure <= 0.0)
        throw std::invalid_argument("invalid thermochemistry standard pressure");
    if (record.component_intervals.size() != component_count)
        throw std::invalid_argument("thermochemistry component order");
    // An empty list declares a species without an ideal-gas record (reaction-completed calorics).
    for (const auto& intervals : record.component_intervals)
        if (!intervals.empty()) validate_ideal_intervals(intervals);
    if (!record.formation_references.empty() && record.formation_references.size() != component_count)
        throw std::invalid_argument("formation reference component order");
    for (const auto& anchor : record.formation_references) {
        if (!anchor) continue;
        if (anchor->reference_state.empty() || !std::isfinite(anchor->reference_temperature)
            || anchor->reference_temperature <= 0.0)
            throw std::invalid_argument("formation reference requires a source state and positive anchor temperature");
        if ((anchor->enthalpy_offset && (!std::isfinite(*anchor->enthalpy_offset) || anchor->enthalpy_basis == CaloricBasis::Declared))
            || (anchor->entropy_offset && (!std::isfinite(*anchor->entropy_offset) || anchor->entropy_basis == CaloricBasis::Declared)))
            throw std::invalid_argument("formation offset requires a finite value and a declared curve basis");
    }
}

const char* caloric_basis_name(CaloricBasis basis) {
    if (basis == CaloricBasis::Formation) return "Formation";
    if (basis == CaloricBasis::NonFormation) return "NonFormation";
    return "Declared";
}

std::string caloric_basis_context(std::size_t species, CaloricBasis basis, CaloricQuantity quantity) {
    const char* name = quantity == CaloricQuantity::Enthalpy ? "enthalpy" :
        quantity == CaloricQuantity::Entropy ? "entropy" : "Gibbs energy";
    return "species " + std::to_string(species) + " " + name + " on " + caloric_basis_name(basis) + " basis: ";
}

// EqID: formation_caloric_projection
CaloricOffsets caloric_offsets(const ThermochemistryRecord& record, std::size_t i, CaloricBasis basis, CaloricQuantity quantity) {
    if (basis == CaloricBasis::Declared) return {};
    const auto* anchor = record.formation_references.empty() ? nullptr : &record.formation_references[i];
    const auto shift = [&](CaloricQuantity term) {
        const auto context = caloric_basis_context(i, basis, term);
        if (!anchor || !*anchor) throw std::invalid_argument(context + "missing formation reference declaration");
        const bool enthalpy = term == CaloricQuantity::Enthalpy;
        const auto curve = enthalpy ? (*anchor)->enthalpy_basis : (*anchor)->entropy_basis;
        if (curve == basis) return 0.0;
        if (curve == CaloricBasis::Declared) throw std::invalid_argument(context + "untagged thermal curve");
        const auto offset = enthalpy ? (*anchor)->enthalpy_offset : (*anchor)->entropy_offset;
        if (!offset) throw std::invalid_argument(context + "missing formation offset");
        return basis == CaloricBasis::Formation ? *offset : -*offset;
    };
    return {quantity == CaloricQuantity::Entropy ? 0.0 : shift(CaloricQuantity::Enthalpy),
            quantity == CaloricQuantity::Enthalpy ? 0.0 : shift(CaloricQuantity::Entropy)};
}

IdealPropertiesEvaluation evaluate_ideal_properties(
    const ThermochemistryRecord& record, double temperature, double molar_density,
    const std::vector<double>& mole_fractions
) {
    if (record.component_intervals.size() != mole_fractions.size())
        throw std::invalid_argument("thermochemistry component order");
    if (!std::isfinite(temperature) || temperature <= 0.0 || !std::isfinite(molar_density) || molar_density <= 0.0)
        throw std::invalid_argument("invalid ideal state");
    validate_composition(mole_fractions);
    auto selected = select_ideal_intervals(record, temperature);
    std::vector<bool> supported;
    for (std::size_t i = 0; i < mole_fractions.size(); ++i) {
        supported.push_back(mole_fractions[i] > 0.0);
        if (!supported[i]) selected[i] = nullptr;
    }
    const auto status = ideal_coverage(record, selected, [&](std::size_t i) { return supported[i]; });
    if (status != ThermochemistryStatus::Available) return {std::nullopt, status};
    try {
        const auto result = evaluate_ideal_mixture(
            selected, record.standard_pressure, temperature, molar_density,
            mole_fractions, supported);
        if (!all_finite(std::array{result.enthalpy, result.internal_energy, result.entropy,
                result.isobaric_heat_capacity, result.isochoric_heat_capacity}))
            return {std::nullopt, ThermochemistryStatus::Nonfinite};
        return {result, ThermochemistryStatus::Available};
    } catch (const std::domain_error&) { return {std::nullopt, ThermochemistryStatus::Nonfinite}; }
}

ReactionProperties evaluate_reaction_properties(const ReactionLogPolynomial& correlation, double temperature) {
    validate_correlation(correlation, temperature);
    const double ln_k = reaction_log_value(correlation, temperature);
    const double derivative = reaction_log_value(correlation, temperature, 1);
    const double second = reaction_log_value(correlation, temperature, 2);
    const double third = reaction_log_value(correlation, temperature, 3);
    const double enthalpy = GAS_CONSTANT_J_PER_MOL_K * temperature * temperature * derivative;
    if (!all_finite(std::array{ln_k, derivative, enthalpy, second, third}))
        throw std::domain_error("nonfinite reaction properties");
    return {ln_k, derivative, enthalpy, second, third, representable_exponential(ln_k), correlation.standard_state_id};
}

ReactionThermochemistry reaction_thermochemistry_density(
    const ThermochemistryRecord& record, const std::vector<double>& stoichiometry, double temperature
) {
    core::Scope scope("reaction_thermochemistry_density");
    validate_thermochemistry(record, stoichiometry.size());
    if (!std::isfinite(temperature) || temperature <= 0.0 || !all_finite(stoichiometry))
        throw std::invalid_argument("invalid reaction thermochemistry request");
    ReactionThermochemistry result;
    Taylor<3> T(temperature), gp(0.0);
    T.c[1] = 1.0;
    double delta_nu = 0.0, hp = 0.0, cp = 0.0;
    for (std::size_t i = 0; i < stoichiometry.size(); ++i) {
        if (stoichiometry[i] == 0.0) continue;
        const auto* interval = ideal_interval(record.component_intervals[i], temperature);
        if (interval == nullptr) {
            result.status = record.component_intervals[i].empty() ? ThermochemistryStatus::MissingRecord : ThermochemistryStatus::OutsideInterval;
            result.cause = std::string(record.component_intervals[i].empty() ? "MissingRecord" : "OutsideInterval")
                + ": component " + std::to_string(i) + " at T=" + std::to_string(temperature) + " K";
            return result;
        }
        const auto thermal = evaluate_ideal_correlation(interval->correlation, T, record.standard_pressure);
        if (!std::isfinite(thermal.h.c[0]) || !std::isfinite(thermal.s.c[0]) || !std::isfinite(thermal.cp.c[0])) {
            result.status = ThermochemistryStatus::Nonfinite;
            result.cause = "Nonfinite: component " + std::to_string(i) + " at T=" + std::to_string(temperature) + " K";
            return result;
        }
        gp += stoichiometry[i] * (thermal.h - T * thermal.s);
        hp += stoichiometry[i] * thermal.h.c[0];
        cp += stoichiometry[i] * thermal.cp.c[0];
        delta_nu += stoichiometry[i];
    }
    const auto rt = GAS_CONSTANT_J_PER_MOL_K * T;
    // EqID: standard_pressure_density_conversion, rho0 = 1 mol/m3.
    const auto g = gp + delta_nu * rt * scalar_log(rt / record.standard_pressure);
    result.gibbs = g.c[0]; result.enthalpy = hp - delta_nu * rt.c[0];
    result.heat_capacity = cp - delta_nu * GAS_CONSTANT_J_PER_MOL_K;
    result.pressure_gibbs = gp.c[0]; result.ln_k_pressure = -gp.c[0] / rt.c[0]; result.ln_k_density = -g.c[0] / rt.c[0];
    result.gibbs_derivatives = {g.c[0], g.c[1], 2 * g.c[2], 6 * g.c[3]};
    if (!all_finite(std::array{result.enthalpy, result.heat_capacity, result.ln_k_pressure, result.ln_k_density})
        || !all_finite(result.gibbs_derivatives)) {
        result.status = ThermochemistryStatus::Nonfinite; result.cause = "Nonfinite reaction thermochemistry at T=" + std::to_string(temperature) + " K";
        return result;
    }
    result.k_pressure = representable_exponential(result.ln_k_pressure);
    result.k_density = representable_exponential(result.ln_k_density);
    result.status = ThermochemistryStatus::Available;
    return result;
}

}  // namespace epcsaft
