#include "properties/helmholtz_model.hpp"

#include "core/exact_zero_dot.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"
#include "core/x87_precision.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace epcsaft {

namespace {

// Status and message of a neutral-reference declaration; NonNeutralDeclaration when its solvent, pure reference
// species, solute ratios or reaction carry net charge.
struct DeclarationCheck final {
    NeutralReferenceStatus status = NeutralReferenceStatus::Available;
    std::string message;
    double solvent_mass = 0.0;
};

DeclarationCheck check_neutral_reference_declaration(
    const Parameters& parameters,
    const NeutralReferenceDeclaration& declaration,
    const std::vector<double>& stoichiometry
) {
    const auto invalid = [](const char* message) { return DeclarationCheck{NeutralReferenceStatus::InvalidDeclaration, message}; };
    const auto charged = [](const char* message) { return DeclarationCheck{NeutralReferenceStatus::NonNeutralDeclaration, message}; };
    const std::size_t components = parameters.component_count();
    if (!declaration.solvent_index.has_value()
        || *declaration.solvent_index >= components
        || declaration.solute_molality_ratios.size() != components
        || !std::isfinite(declaration.standard_molality_mol_per_kg)
        || declaration.standard_molality_mol_per_kg <= 0.0
        || stoichiometry.size() != components) {
        return invalid("invalid neutral reference declaration");
    }
    if (!declaration.species_reference.empty()) {
        if (declaration.species_reference.size() != components)
            return invalid("species reference size");
        for (std::size_t i = 0; i < components; ++i) {
            const auto choice = declaration.species_reference[i];
            if (choice != SpeciesReference::InfiniteDilution && choice != SpeciesReference::PureLiquid
                && choice != SpeciesReference::PureGas)
                return invalid("species reference convention");
            if (choice != SpeciesReference::InfiniteDilution && parameters.charge_number[i] != 0)
                return charged("pure reference species is charged");
        }
    }
    const std::size_t solvent = *declaration.solvent_index;
    if (parameters.charge_number[solvent] != 0) {
        return charged("neutral reference solvent is charged");
    }
    const auto& molar_masses = parameters.molar_mass_kg_per_mol;
    const double solvent_mass = molar_masses[solvent];
    if (!std::isfinite(solvent_mass) || solvent_mass <= 0.0) {
        return invalid("neutral reference solvent has invalid molar mass");
    }
    for (std::size_t component = 0; component < components; ++component) {
        const double ratio = declaration.solute_molality_ratios[component];
        if (!std::isfinite(ratio)
            || (component == solvent ? ratio != 0.0 : ratio <= 0.0)) {
            return invalid("invalid neutral reference solute ratio");
        }
        if (!std::isfinite(stoichiometry[component]))
            return invalid("invalid neutral reference stoichiometry");
    }
    const std::vector<double> charges(parameters.charge_number.begin(), parameters.charge_number.end());
    if (!core::exact_zero_dot(declaration.solute_molality_ratios, charges))
        return charged("neutral reference solute ratios are not charge neutral");
    if (!core::exact_zero_dot(stoichiometry, charges))
        return charged("neutral reference reaction is not charge neutral");
    return {NeutralReferenceStatus::Available, {}, solvent_mass};
}

void add_reference_work(PropertyActionDiagnostics& total, const PropertyActionDiagnostics& part, bool earlier = false) {
    total.site_factorizations += part.site_factorizations;
    total.site_solves += part.site_solves;
    total.pressure_factorizations += part.pressure_factorizations;
    total.pressure_solves += part.pressure_solves;
    total.thermal_evaluations += part.thermal_evaluations;
    total.recordings += part.recordings;
    total.directional_paths += part.directional_paths;
    total.forward_sweeps += part.forward_sweeps;
    core::retain_first(total.first_numerical_failure, part.first_numerical_failure, earlier);
}

struct ColumnRequest final {
    std::size_t temperature = 0;
    std::size_t pressure = 0;
    std::optional<std::size_t> parameter{};
    std::optional<std::size_t> second_parameter{};
};

class ReferenceRequest final {
public:
    ReferenceRequest(const HelmholtzModel& model, double temperature, ColumnRequest column,
        const std::vector<double>& values)
        : order_(column.temperature + column.pressure + bool(column.parameter) + bool(column.second_parameter)),
          temperature_order_(column.temperature), pressure_order_(column.pressure), temperature_scale_(std::pow(temperature, int(column.temperature))) {
        const std::array slots{column.parameter, column.second_parameter};
        for (std::size_t k = 0; k < slots.size(); ++k) if (slots[k]) {
            const auto& active = model.active_parameters()[*slots[k]];
            theta_scale_[k] = std::max(active.family == ParameterFamily::DielectricVolume ? 1.0e-3 : 1.0,
                std::abs(values[*slots[k]]));
        }
        // Polarization fixes the first sign and includes the zero directions in the normalization.
        count_ = order_ ? std::size_t(1) << (order_ - 1) : 1;
        if (count_ > paths_.size()) throw std::invalid_argument("reference path");
        for (std::size_t mask = 0; mask < count_; ++mask) {
            auto& path = paths_[mask];
            for (std::size_t j = 0; j < column.temperature; ++j)
                path.direction.temperature += sign(mask, j) * temperature;
            for (std::size_t k = 0; k < slots.size(); ++k) if (slots[k]) {
                const auto& active = model.active_parameters()[*slots[k]];
                path.direction.parameter.push_back({active.family, active.indices,
                    sign(mask, column.temperature + column.pressure + k) * theta_scale_[k]});
            }
            for (std::size_t j = 0; j < order_; ++j) path.weight *= sign(mask, j);
        }
    }

    ResidualEnergyAction evaluate(const HelmholtzModel& model, double temperature, const State& state,
        const std::vector<double>& composition, const std::vector<double>& insertion, bool dilute,
        ReferenceTaylorBatch& batch) const {
        ResidualEnergyAction result;
        if (!state.at(model.identity(), temperature, composition) || !std::isfinite(state.molar_density)
            || state.molar_density <= 0 || !std::isfinite(state.pressure_density_derivative)
            || state.pressure_density_derivative <= 0) {
            result.status = PropertyActionStatus::DensityUnavailable;
            return result;
        }
        const double pressure = state.pressure_density_derivative * state.molar_density;
        const double scale = temperature_scale_ * std::pow(pressure, int(pressure_order_)) * theta_scale_[0] * theta_scale_[1];
        double contraction = 0.0;
        for (std::size_t mask = 0; mask < count_; ++mask) {
            const auto& path = paths_[mask];
            auto direction = path.direction;
            for (std::size_t k = 0; k < pressure_order_; ++k) direction.pressure += sign(mask, temperature_order_ + k) * pressure;
            if (mask && direction.temperature == 0.0 && direction.pressure == 0.0 && direction.parameter.empty()) continue;
            const auto series = model.reference_taylor(temperature, 1.0 / state.molar_density, composition,
                insertion, direction, order_, dilute, nullptr, &batch);
            result.status = series.status;
            auto& diagnostics = result.diagnostics;
            const auto& part = series.diagnostics;
            add_reference_work(diagnostics, part);
            diagnostics.pressure_density_derivative = part.pressure_density_derivative;
            diagnostics.association_residual = std::max(diagnostics.association_residual, part.association_residual);
            diagnostics.pressure_residual = std::max(diagnostics.pressure_residual, part.pressure_residual);
            diagnostics.site_rank = part.site_rank;
            diagnostics.site_pivot_ratio = std::max(diagnostics.site_pivot_ratio, part.site_pivot_ratio);
            if (series.status != PropertyActionStatus::Available) return result;
            contraction += path.weight * series.contraction[order_];
        }
        result.action = contraction / (double(count_) * scale);
        if (!std::isfinite(*result.action)) {
            result.action.reset();
            result.status = PropertyActionStatus::Nonfinite;
        }
        return result;
    }

private:
    static int sign(std::size_t mask, std::size_t index) {
        return index && (mask & (std::size_t(1) << (index - 1))) ? -1 : 1;
    }
    struct Path final {
        PressureActionDirection direction;
        double weight = 1.0;
    };
    std::size_t order_, temperature_order_, pressure_order_, count_;
    double temperature_scale_;
    std::array<double, 2> theta_scale_{1.0, 1.0};
    std::array<Path, 8> paths_;
};

}  // namespace

ResidualEnergyAction reference_partial_from_state(const HelmholtzModel& model, double temperature,
    const std::vector<double>& composition, const std::vector<double>& stoichiometry,
    std::size_t temperature_order, std::size_t pressure_order,
    std::optional<std::size_t> parameter, const State& state, bool infinite_dilution, ReferenceTaylorBatch* batch,
    std::optional<std::size_t> second_parameter) {
    ReferenceTaylorBatch local{model.identity()};
    return ReferenceRequest(model, temperature, {temperature_order, pressure_order, parameter, second_parameter},
        parameter || second_parameter ? model.active_parameter_values() : std::vector<double>{})
        .evaluate(model, temperature, state, composition, stoichiometry, infinite_dilution, batch ? *batch : local);
}

struct NeutralReferenceTrace final {
    double pressure = 0.0;
    std::size_t solvent_index = 0;
    State state;
    struct Pure final {
        std::optional<State> state;
        std::string cause;
    };
    std::vector<Pure> pure;
};

namespace {

struct ReferenceInsertion final {
    const State* state;
    std::vector<double> amounts;
    bool dilute;
};

std::vector<ReferenceInsertion> reference_insertions(const NeutralReferenceTrace& trace,
    const std::vector<double>& amounts, bool retain_zero = false) {
    auto dilute = amounts;
    for (std::size_t i = 0; i < trace.pure.size(); ++i)
        if (trace.pure[i].state) dilute[i] = 0.0;
    std::vector<ReferenceInsertion> insertions;
    if ((retain_zero && trace.pure.empty()) || std::any_of(dilute.begin(), dilute.end(), [](double v) { return v != 0.0; }))
        insertions.push_back({&trace.state, std::move(dilute), true});
    for (std::size_t i = 0; i < trace.pure.size(); ++i) {
        if (!trace.pure[i].state || amounts[i] == 0.0) continue;
        std::vector<double> insertion(amounts.size(), 0.0);
        insertion[i] = amounts[i];
        insertions.push_back({&*trace.pure[i].state, std::move(insertion), false});
    }
    return insertions;
}

}  // namespace

void reference_errors(const HelmholtzModel& model, double temperature, const std::vector<double>& nu,
    NeutralReferenceReactionDiagnostic& diagnostic, bool temperature_error) {
    const auto refuse = [&](std::string cause) { diagnostic.numerical_error = {NAN, NAN}; diagnostic.numerical_error_cause = std::move(cause); };
    try {
        if (!diagnostic.trace) return refuse("reference state unavailable");
        [[maybe_unused]] const core::ScopedX87Precision precision;
        const auto& trace = *diagnostic.trace;
        diagnostic.numerical_error = {0.0, 0.0};
        std::array<WiderScalar, 2> replayed_sum{};
        ReferenceTaylorBatch batch{model.identity()};
        const ReferenceRequest pressure(model, temperature, {0, 1}, {});
        const ReferenceRequest mixed(model, temperature, {1, 1}, {});
        const auto accumulate = [&](const State& state, const std::vector<double>& composition,
            const std::vector<double>& insertion, bool dilute) -> const char* {
            ReferenceTaylorError constant_error, error;
            PressureActionDirection direction; direction.temperature = temperature;
            const auto constant = model.reference_taylor(temperature, 1 / state.molar_density, composition, insertion, {}, 0, dilute, &constant_error, &batch);
            const auto value = model.reference_taylor(temperature, 1 / state.molar_density, composition, insertion, direction, 1, dilute, &error, &batch);
            if (constant.status != PropertyActionStatus::Available || value.status != PropertyActionStatus::Available)
                return "reference error column unavailable";
            const auto cp = pressure.evaluate(model, temperature, state, composition, insertion, dilute, batch);
            if (!cp.action) return "reference pressure sensitivity unavailable";
            double b0 = wide_math::abs(error.pressure[0] - trace.pressure) + error.pressure_floor[0]
                + std::numeric_limits<double>::epsilon() * wide_math::abs(trace.pressure);
            if (state.density_convergence && state.density_convergence->floor)
                b0 += *state.density_convergence->floor * GAS_CONSTANT_J_PER_MOL_K * temperature * state.molar_density;
            diagnostic.numerical_error[0] += constant_error.fixed[0] + wide_math::abs(*cp.action) * b0;
            replayed_sum[0] += constant.contraction[0];
            if (!temperature_error) return nullptr;
            const auto ctp = mixed.evaluate(model, temperature, state, composition, insertion, dilute, batch);
            if (!ctp.action) return "reference pressure sensitivity unavailable";
            const double b1 = wide_math::abs(error.pressure[1]) + error.pressure_floor[1];
            diagnostic.numerical_error[1] += (error.fixed[1] + wide_math::abs(*cp.action) * b1) / wide_math::abs(error.temperature_coefficient)
                + wide_math::abs(*ctp.action) * b0;
            replayed_sum[1] += static_cast<WiderScalar>(value.contraction[1]) / temperature;
            return nullptr;
        };
        for (const auto& [state, insertion, dilute] : reference_insertions(trace, nu))
            if (const auto cause = accumulate(*state, state->composition, insertion, dilute)) return refuse(cause);
        if (!diagnostic.terminal_contraction || (temperature_error && !diagnostic.terminal_contraction_temperature_derivative))
            return refuse("reference consumed center unavailable");
        diagnostic.numerical_error[0] = static_cast<double>(diagnostic.numerical_error[0] + wide_math::abs(static_cast<WiderScalar>(*diagnostic.terminal_contraction) - replayed_sum[0]));
        if (temperature_error) diagnostic.numerical_error[1] = static_cast<double>(diagnostic.numerical_error[1] + wide_math::abs(static_cast<WiderScalar>(*diagnostic.terminal_contraction_temperature_derivative) - replayed_sum[1]));
        if (temperature_error && diagnostic.observed_temperature_derivative_change) diagnostic.numerical_error[1] += wide_math::abs(*diagnostic.observed_temperature_derivative_change);
        for (double e : diagnostic.numerical_error) if (!wide_math::isfinite(e) || e < 0) return refuse("nonfinite reference error");
        diagnostic.numerical_error_cause.clear();
    } catch (const std::exception& error) { refuse(error.what()); }
}

namespace {

struct NeutralReferenceTraceResult final {
    std::shared_ptr<const NeutralReferenceTrace> trace;
    NeutralReferenceStatus status = NeutralReferenceStatus::Nonfinite;
    std::string message;
};

State pure_reference_state(const HelmholtzModel& model, double temperature, double pressure,
    const std::vector<double>& composition, DensityBranch branch) {
    const bool gas = branch == DensityBranch::Vapor;
    auto state = model.state_at_pressure(temperature, pressure, composition, branch, {}, false, true);
    if (!(state.pressure_density_derivative > 0.0))
        throw std::runtime_error("nonpositive pure-reference pressure slope");
    const auto refuse = [gas](const std::string& cause) {
        throw std::runtime_error(std::string(gas ? "vapor" : "liquid")
            + " branch not established by the finite search: " + cause);
    };
    if (const auto cause = state.density_loop.density_reference_refusal(state.density_branch, state.molar_density, branch)) {
        if (state.density_loop.last_negative_slope_density) throw std::runtime_error(*cause);
        refuse("single stable root across the mechanical loop");
    }
    if (state.density_side() == properties::DensitySide::NoLoopEvidence) {
        // One stable root serves the declared branch unless it lies past the mechanical
        // loop. The ALG-DENSITY solve grid finds the folds; a stable root is already sided
        // against an unrefined fold sign bracket, so no refinement or time budget is requested.
        const auto [lower, upper] = properties::density_search_domain(temperature, pressure,
            model.molar_density_upper_bound(temperature, composition));
        DensityDiagnosticRequest request;
        request.nodes = properties::log_nodes(std::log(lower), std::log(upper),
            static_cast<std::size_t>(policy::DENSITY_BRACKET_INTERVALS.value));
        request.refine = false;
        request.max_seconds = std::nullopt;
        const auto loop = model.density_diagnostics(temperature, pressure, composition, request);
        const auto limit = loop.spinodals.empty() ? std::nullopt
            : std::optional(gas ? loop.spinodals.front().upper : loop.spinodals.back().lower);
        const auto side = properties::DensityLoopWitnesses{limit, {}, {}}.density_side(DensityBranch::Unspecified, state.molar_density);
        if (!loop.unresolved.empty() || properties::reported_density_branch(side) ==
            (gas ? DensityBranch::Liquid : DensityBranch::Vapor))
            refuse(loop.unresolved.empty() ? "single stable root across the mechanical loop" : loop.unresolved.front().cause);
    }
    return state;
}

NeutralReferenceTraceResult build_neutral_reference_trace(const HelmholtzModel& model, double temperature, double pressure,
    const NeutralReferenceDeclaration& declaration, std::optional<double> solvent_anchor, const std::vector<bool>& consumed) try {
    core::Scope scope("neutral_reference_trace");
    if (!std::isfinite(pressure) || pressure <= 0.0)
        return {{}, NeutralReferenceStatus::InvalidDeclaration, "neutral reference temperature or pressure is invalid"};
    const auto count = model.parameters().component_count();
    NeutralReferenceTrace trace;
    trace.pressure = pressure;
    trace.solvent_index = *declaration.solvent_index;
    std::vector<double> solvent(count);
    solvent[trace.solvent_index] = 1.0;
    try {
        trace.state = properties::close_density(model, temperature, pressure,
            solvent, DensityBranch::Liquid, solvent_anchor, true);
    } catch (const std::exception& error) {
        return {{}, NeutralReferenceStatus::DensityUnavailable, std::string("neutral reference density unavailable: ") + error.what()};
    }
    const auto& state = trace.state;
    const bool unique_root = state.density_branch == DensityBranch::Unspecified && state.stable_root_count.value_or(0) == 1;
    if (state.density_branch != DensityBranch::Liquid && !unique_root)
        return {{}, NeutralReferenceStatus::BranchChange, "neutral reference left the liquid branch"};
    if (!properties::regular_density(state.molar_density, state.pressure_density_derivative, state.density_convergence))
        return {{}, NeutralReferenceStatus::DensityUnavailable, "neutral reference state has invalid density response"};
    for (std::size_t i = 0; i < declaration.species_reference.size(); ++i) {
        const auto choice = declaration.species_reference[i];
        if (choice == SpeciesReference::InfiniteDilution || (i == trace.solvent_index && choice == SpeciesReference::PureLiquid)) continue;
        if (trace.pure.empty()) trace.pure.resize(count);
        if (!consumed[i]) continue;
        auto& pure = trace.pure[i];
        std::vector<double> composition(count);
        composition[i] = 1.0;
        try {
            pure.state = pure_reference_state(model, temperature, pressure, composition,
                choice == SpeciesReference::PureGas ? DensityBranch::Vapor : DensityBranch::Liquid);
        } catch (const std::exception& error) {
            pure.cause = "pure reference species " + std::to_string(i) + ": " + error.what();
        }
    }
    return {std::make_shared<const NeutralReferenceTrace>(std::move(trace)), NeutralReferenceStatus::Available, {}};
} catch (const std::exception& error) {
    return {{}, NeutralReferenceStatus::Nonfinite, error.what()};
}

ResidualEnergyAction reference_partial_from_trace(const HelmholtzModel& model, double temperature,
    const std::vector<ReferenceInsertion>& insertions, const ReferenceRequest& request, ReferenceTaylorBatch& batch) {
    ResidualEnergyAction result;
    result.status = PropertyActionStatus::Available;
    result.action = 0.0;
    for (const auto& [state, amounts, dilute] : insertions) {
        auto partial = request.evaluate(model, temperature, *state, state->composition, amounts, dilute, batch);
        if (!partial.action || dilute) {
            add_reference_work(partial.diagnostics, result.diagnostics, true);
            result = std::move(partial);
            if (!result.action) return result;
        } else {
            add_reference_work(result.diagnostics, partial.diagnostics);
            *result.action += *partial.action;
        }
    }
    if (!std::isfinite(*result.action)) {
        result.action.reset();
        result.status = PropertyActionStatus::Nonfinite;
    }
    return result;
}

// EqID: reference_single_insertion_taylor; each requested column uses the same solvent closure.
NeutralReferenceReactionDiagnostic::Derivative reference_column(const HelmholtzModel& model, double temperature,
    const std::vector<ReferenceInsertion>& insertions, ColumnRequest request, const std::vector<double>& values,
    ReferenceTaylorBatch& batch, bool fixed_pressure = false) {
    const auto [a, b, parameter, second] = request;
    NeutralReferenceReactionDiagnostic::Derivative column;
    column.temperature_order = a;
    column.pressure_order = b;
    column.parameter = parameter;
    column.second_parameter = second;
    if (b && fixed_pressure) {
        column.value = 0.0;
        return column;
    }
    core::Scope scope("reference_column");
    try {
        const auto partial = reference_partial_from_trace(model, temperature, insertions,
            ReferenceRequest(model, temperature, request, values), batch);
        column.value = partial.action;
        column.diagnostics = partial.diagnostics;
        column.action_status = partial.status;
        if (!column.value) column.message = "reference action status " + std::to_string(int(partial.status));
    } catch (const std::exception& error) { column.message = error.what(); }
    return column;
}

NeutralReferenceReactionDiagnostic neutral_reference_from_trace(
    const HelmholtzModel& model,
    double temperature,
    const ReactionReference& reference,
    std::size_t pressure_order, std::size_t temperature_order, const std::vector<std::size_t>& parameter_jets,
    bool temperature_parameter_jets, const NeutralReferenceTrace& trace,
    const std::vector<ReferenceInsertion>& insertions, const std::vector<double>& values, ReferenceTaylorBatch& batch
) {
    // EqID: reference_single_insertion_taylor; raw partials at the ion-free solvent state.
    NeutralReferenceReactionDiagnostic result;
    result.solver_options = model.solver_options();
    result.reference_pressure_pa = trace.pressure;
    try {
        const bool solvent_consumed = !insertions.empty() && insertions.front().dilute
            && std::any_of(insertions.front().amounts.begin(), insertions.front().amounts.end(),
                [](double v) { return v != 0.0; });
        if (const auto cause = solvent_consumed ? properties::liquid_reference_refusal(trace.state) : std::nullopt) {
            result.status = NeutralReferenceStatus::DensityUnavailable;
            result.message = "neutral reference solvent species " + std::to_string(trace.solvent_index) + ": " + *cause;
            return result;
        }
        const auto value = reference_partial_from_trace(model, temperature, insertions,
            ReferenceRequest(model, temperature, {}, values), batch);
        result.terminal_contraction = value.action;
        result.diagnostics = value.diagnostics;
        result.density_convergence = trace.state.density_convergence;
        if (!value.action) {
            result.message = "neutral reference insertion unavailable: " + std::to_string(int(value.status));
            return result;
        }
        const auto admit = [&](std::size_t a, std::size_t b, std::optional<std::size_t> parameter) {
            return result.lower_derivatives.emplace_back(reference_column(model, temperature, insertions, {a, b, parameter}, values, batch)).value;
        };
        using Diagnostic = NeutralReferenceReactionDiagnostic;
        const bool fixed_pressure = reference.reference_pressure_pa.has_value();
        if (temperature_order)
            result.terminal_contraction_temperature_derivative = admit(1, 0, {});
        if (temperature_order > 1)
            result.terminal_contraction_temperature_second_derivative = admit(2, 0, {});
        const auto pressure_column = [&](std::size_t a, std::size_t b, std::optional<double> Diagnostic::*output, bool requested) {
            if (fixed_pressure) result.*output = 0.0;
            else if (requested) result.*output = admit(a, b, {});
        };
        pressure_column(1, 1, &Diagnostic::terminal_contraction_temperature_pressure_derivative, temperature_order && pressure_order > 1);
        // One entry per active coordinate; an unrequested coordinate stays empty.
        const std::size_t active = parameter_jets.empty() ? 0 : model.active_parameters().size();
        result.terminal_contraction_parameter_derivative.resize(active);
        result.terminal_contraction_temperature_parameter_derivative.resize(temperature_parameter_jets ? active : 0);
        for (const auto a : parameter_jets) {
            result.terminal_contraction_parameter_derivative[a] = admit(0, 0, a);
            if (temperature_parameter_jets)
                result.terminal_contraction_temperature_parameter_derivative[a] = admit(1, 0, a);
        }
        pressure_column(0, 1, &Diagnostic::terminal_contraction_pressure_derivative, pressure_order > 0);
        pressure_column(0, 2, &Diagnostic::terminal_contraction_pressure_second_derivative, pressure_order > 1);
        result.status = NeutralReferenceStatus::Available;
        return result;
    } catch (const std::invalid_argument& error) {
        result.status = NeutralReferenceStatus::InvalidDeclaration;
        result.message = error.what();
        return result;
    } catch (const std::exception& error) {
        result.message = error.what();
        return result;
    }
}

}  // namespace

std::vector<double> formula_composition(
    const std::vector<double>& solvent_fractions,
    const Parameters& parameters,
    const std::array<std::size_t, 2>& ion_indices,
    const std::array<int, 2>& stoichiometry,
    double molality, const std::optional<std::vector<double>>& finite_solute_molalities, double* declared_solute_ratio
) {
    // EqID: formula_unit_composition
    const auto& molar_masses = parameters.molar_mass_kg_per_mol;
    const auto& charges = parameters.charge_number;
    if (solvent_fractions.size() != molar_masses.size()
        || solvent_fractions.size() != charges.size()
        || ion_indices[0] >= solvent_fractions.size()
        || ion_indices[1] >= solvent_fractions.size()
        || ion_indices[0] == ion_indices[1]
        || stoichiometry[0] <= 0 || stoichiometry[1] <= 0
        || !std::isfinite(molality) || molality <= 0.0) {
        throw std::invalid_argument("invalid reference composition inputs: need one solvent fraction per component, two "
            "distinct ions, positive stoichiometry and finite molality > 0 (got molality " + core::optional_number(molality) + ")");
    }
    if (charges[ion_indices[0]] == 0 || charges[ion_indices[1]] == 0
        || static_cast<std::int64_t>(stoichiometry[0]) * charges[ion_indices[0]]
            + static_cast<std::int64_t>(stoichiometry[1]) * charges[ion_indices[1]] != 0) {
        throw std::invalid_argument("reference formula must be charge neutral with two ions");
    }
    double fraction_sum = 0.0;
    double solvent_mass = 0.0;
    double solvent_charge = 0.0;
    for (std::size_t component = 0; component < solvent_fractions.size(); ++component) {
        if (!std::isfinite(solvent_fractions[component])
            || solvent_fractions[component] < 0.0
            || !std::isfinite(molar_masses[component])
            || (solvent_fractions[component] > 0.0 && molar_masses[component] <= 0.0)) {
            throw std::invalid_argument("invalid reference solvent fractions");
        }
        fraction_sum += solvent_fractions[component];
        solvent_mass += solvent_fractions[component] * molar_masses[component];
        solvent_charge += solvent_fractions[component] * charges[component];
    }
    if (std::abs(fraction_sum - 1.0) > policy::COMPOSITION_SUM_TOLERANCE.value
        || solvent_fractions[ion_indices[0]] != 0.0
        || solvent_fractions[ion_indices[1]] != 0.0
        || !(solvent_mass > 0.0) || !std::isfinite(solvent_mass)
        || std::abs(solvent_charge) > policy::COMPOSITION_SUM_TOLERANCE.value) {
        throw std::invalid_argument("invalid reference solvent composition or molar mass");
    }
    std::vector<double> composition(solvent_fractions.size(), 0.0);
    if (!finite_solute_molalities) {
        const double formula_ions = static_cast<double>(stoichiometry[0]) + stoichiometry[1];
        if (declared_solute_ratio) *declared_solute_ratio = solvent_mass * molality * formula_ions;
        const double solvent_moles = 1.0 / solvent_mass, total_moles = solvent_moles + molality * formula_ions;
        for (std::size_t i = 0; i < composition.size(); ++i)
            composition[i] = solvent_fractions[i] * solvent_moles / total_moles;
        composition[ion_indices[0]] = stoichiometry[0] * molality / total_moles;
        composition[ion_indices[1]] = stoichiometry[1] * molality / total_moles;
        return composition;
    }
    const auto& m = *finite_solute_molalities;
    const auto pure = std::find(solvent_fractions.begin(), solvent_fractions.end(), 1.0);
    if (m.size() != composition.size() || pure == solvent_fractions.end()
        || std::count_if(solvent_fractions.begin(), solvent_fractions.end(), [](double x) { return x != 0.0; }) != 1)
        throw std::invalid_argument("full solute molalities require one pure solvent and one entry per component");
    const auto solvent = static_cast<std::size_t>(pure - solvent_fractions.begin());
    if (charges[solvent] != 0 || m[solvent] != 0.0)
        throw std::invalid_argument("full solute molalities require an uncharged solvent with zero solute molality");
    double total = 0.0, charge = 0.0;
    for (std::size_t i = 0; i < m.size(); ++i) {
        if (!std::isfinite(m[i]) || m[i] < 0.0)
            throw std::invalid_argument("full solute molalities must be finite and nonnegative");
        total += m[i];
        charge += m[i] * charges[i];
    }
    const double solute_ratio = solvent_mass * total, denominator = 1.0 + solute_ratio;
    const std::size_t cation = charges[ion_indices[0]] > 0 ? 0 : 1;
    if (!std::isfinite(denominator) || !std::isfinite(charge)
        || m[ion_indices[0]] <= 0.0 || m[ion_indices[1]] <= 0.0
        || std::abs(solvent_mass * charge / denominator) > policy::COMPOSITION_SUM_TOLERANCE.value
        || std::abs(solvent_mass * (m[ion_indices[cation]] - stoichiometry[cation] * molality) / denominator)
            > policy::COMPOSITION_SUM_TOLERANCE.value)
        throw std::invalid_argument("full solute molalities must be neutral and match the selected formula cation molality");
    if (declared_solute_ratio) *declared_solute_ratio = solute_ratio;
    composition[solvent] = 1.0 / denominator;
    for (std::size_t i = 0; i < m.size(); ++i)
        if (i != solvent) composition[i] = solvent_mass * m[i] / denominator;
    return composition;
}

double reaction_reference_log_scale(
    const HelmholtzModel& model,
    const NeutralReferenceDeclaration& declaration,
    const std::vector<double>& stoichiometry
) {
    const auto check = check_neutral_reference_declaration(model.parameters(), declaration, stoichiometry);
    if (check.status != NeutralReferenceStatus::Available) throw std::invalid_argument(check.message);
    const double solvent_mass = check.solvent_mass;
    double solute_stoichiometry = 0.0;
    const std::size_t solvent = *declaration.solvent_index;
    for (std::size_t component = 0; component < stoichiometry.size(); ++component)
        if (component != solvent) solute_stoichiometry += stoichiometry[component];
    const double scale = solute_stoichiometry
        * std::log(solvent_mass * declaration.standard_molality_mol_per_kg);
    if (!std::isfinite(scale)) throw std::invalid_argument("nonfinite neutral reference scale");
    return scale;
}

std::optional<std::vector<NeutralReferenceReactionDiagnostic>> HelmholtzModel::stored_references(
    const std::vector<double>& inputs, std::size_t first, std::size_t last) const {
    std::lock_guard<std::mutex> lock(mutex_);
    for (const auto& [stored, result] : references_) {
        bool covers = stored.size() == inputs.size();
        for (std::size_t i = 0; covers && i < inputs.size(); ++i)
            covers = first <= i && i < last ? inputs[i] <= stored[i] : core::bitwise_equal(inputs[i], stored[i]);
        if (covers) return result;
    }
    return std::nullopt;
}

// 256 entries keep a fit evaluation's repeated start-pressure requests (largest reuse gap 130 stores,
// #449); a bubble solve's moving pressure only cycles the FIFO.
void HelmholtzModel::store_references(std::vector<double> inputs, const std::vector<NeutralReferenceReactionDiagnostic>& result) const {
    std::lock_guard<std::mutex> lock(mutex_);
    if (references_.size() == 256) references_.pop_front();
    references_.emplace_back(std::move(inputs), result);
}

std::vector<NeutralReferenceReactionDiagnostic> reaction_references(
    const HelmholtzModel& model,
    double temperature,
    double system_pressure,
    const NeutralReferenceDeclaration& declaration,
    const std::vector<std::vector<double>>& stoichiometries,
    const std::vector<ReactionReference>& references,
    std::size_t pressure_order,
    std::optional<double> solvent_anchor,
    std::size_t temperature_order,
    const std::vector<std::size_t>& parameter_jets,
    std::size_t reference_order,
    std::vector<std::vector<NeutralReferenceReactionDiagnostic::Derivative>>* species_values,
    const std::vector<std::size_t>& pair_coordinates,
    bool temperature_parameter_jets
) {
    core::Scope scope("reaction_references");
    temperature_parameter_jets = temperature_parameter_jets && temperature_order > 0 && !parameter_jets.empty();
    if (reference_order > 4) throw std::invalid_argument("reference derivative order");
    if (scope.on()) {
        scope.probe("reference_inputs", {temperature, system_pressure, double(pressure_order),
            double(temperature_order), double(parameter_jets.size()), double(solvent_anchor.has_value()), solvent_anchor.value_or(0.0)});
        scope.probe("reference_declaration", {double(declaration.solvent_index.has_value()),
            double(declaration.solvent_index.value_or(0)), declaration.standard_molality_mol_per_kg});
        scope.probe("reference_ratios", declaration.solute_molality_ratios);
        scope.observe([&] { scope.probe("active_parameter_values", model.active_parameter_values()); });
    }
    if (stoichiometries.size() != references.size())
        throw std::invalid_argument("neutral reference batch size");
    // Every input of this pure function of the model, segment sizes first so the flat key is unambiguous.
    std::vector<double> inputs{temperature, system_pressure, double(solvent_anchor.has_value()),
        solvent_anchor.value_or(0.0), double(pressure_order), double(temperature_order)};
    const std::size_t active = model.active_parameters().size();
    for (std::size_t a = 0; a < active; ++a)
        inputs.push_back(double(std::binary_search(parameter_jets.begin(), parameter_jets.end(), a)));
    inputs.insert(inputs.end(), {double(reference_order), double(temperature_parameter_jets),
        double(declaration.solvent_index.has_value()), double(declaration.solvent_index.value_or(0)),
        declaration.standard_molality_mol_per_kg, double(declaration.solute_molality_ratios.size()),
        double(declaration.species_reference.size()), double(stoichiometries.size())});
    inputs.insert(inputs.end(), declaration.solute_molality_ratios.begin(), declaration.solute_molality_ratios.end());
    for (const auto species : declaration.species_reference) inputs.push_back(double(species));
    inputs.push_back(double(pair_coordinates.size()));
    for (const auto coordinate : pair_coordinates) inputs.push_back(double(coordinate));
    for (std::size_t row = 0; row < stoichiometries.size(); ++row) {
        inputs.push_back(double(stoichiometries[row].size()));
        inputs.insert(inputs.end(), stoichiometries[row].begin(), stoichiometries[row].end());
        inputs.insert(inputs.end(), {double(references[row].reference_pressure_pa.has_value()),
            references[row].reference_pressure_pa.value_or(0.0), double(references[row].source_basis)});
    }
    inputs.push_back(double(species_values != nullptr));
    auto stored = model.stored_references(inputs, 4, species_values ? 4 : 8 + active);
    if (stored && !species_values) return std::move(*stored);
    if (species_values) species_values->resize(stoichiometries.size());
    if (!stored) scope.probe("reference_cache_miss", 1.0);
    ReferenceTaylorBatch preparation{model.identity()};
    const auto values = parameter_jets.empty() && pair_coordinates.empty() ? std::vector<double>{} : model.active_parameter_values();
    std::vector<std::pair<double, NeutralReferenceTraceResult>> cache;
    const auto species_columns = [&](std::size_t row, const NeutralReferenceReactionDiagnostic& diagnostic) {
        if (!species_values) return;
        auto& columns = (*species_values)[row];
        columns.resize(stoichiometries[row].size());
        if (diagnostic.status != NeutralReferenceStatus::Available) {
            for (auto& column : columns) column.message = diagnostic.message;
            return;
        }
        const auto& trace = *diagnostic.trace;
        std::vector<double> insertion(columns.size(), 0.0);
        for (std::size_t i = 0; i < columns.size(); ++i) {
            if (i < trace.pure.size() && !trace.pure[i].cause.empty()) {
                columns[i].message = trace.pure[i].cause;
                columns[i].action_status = PropertyActionStatus::DensityUnavailable;
                continue;
            }
            insertion[i] = 1.0;
            columns[i] = reference_column(model, temperature, reference_insertions(trace, insertion), {}, values, preparation);
            insertion[i] = 0.0;
        }
    };
    if (stored) {
        for (std::size_t row = 0; row < stored->size(); ++row) species_columns(row, (*stored)[row]);
        return std::move(*stored);
    }
    std::vector<NeutralReferenceReactionDiagnostic> result(stoichiometries.size());
    for (auto& diagnostic : result) diagnostic.solver_options = model.solver_options();
    if (!std::isfinite(temperature) || temperature <= 0.0
        || !std::isfinite(system_pressure) || system_pressure <= 0.0) {
        for (auto& diagnostic : result) {
            diagnostic.status = NeutralReferenceStatus::InvalidDeclaration;
            diagnostic.message = "neutral reference temperature or system pressure is invalid";
        }
        return result;
    }
    std::vector<DeclarationCheck> admission;
    admission.reserve(stoichiometries.size());
    for (const auto& amounts : stoichiometries)
        admission.push_back(check_neutral_reference_declaration(model.parameters(), declaration, amounts));
    const auto pressure_at = [&](std::size_t row) { return references[row].reference_pressure_pa.value_or(system_pressure); };
    for (std::size_t row = 0; row < stoichiometries.size(); ++row) {
        auto& diagnostic = result[row];
        const auto& reference = references[row];
        if (admission[row].status != NeutralReferenceStatus::Available) {
            diagnostic.status = admission[row].status;
            diagnostic.message = std::move(admission[row].message);
            continue;
        }
        const double pressure = pressure_at(row);
        const auto pressure_derivatives = reference.reference_pressure_pa ? 0 : pressure_order;
        auto found = std::find_if(cache.begin(), cache.end(), [&](const auto& item) {
            return core::bitwise_equal(item.first, pressure);
        });
        if (scope.on()) scope.probe("reference_row", {double(row), pressure,
            double(reference.reference_pressure_pa.has_value()), double(reference.source_basis), double(pressure_derivatives), double(found != cache.end())});
        if (found == cache.end()) {
            std::vector<bool> consumed(stoichiometries[row].size(), species_values != nullptr);
            if (!declaration.species_reference.empty() && !species_values)
                for (std::size_t i = row; i < stoichiometries.size(); ++i)
                    if (admission[i].status == NeutralReferenceStatus::Available && core::bitwise_equal(pressure, pressure_at(i)))
                        for (std::size_t j = 0; j < consumed.size(); ++j)
                            if (stoichiometries[i][j] != 0.0) consumed[j] = true;
            cache.push_back({pressure, build_neutral_reference_trace(model, temperature, pressure, declaration, solvent_anchor, consumed)});
            found = std::prev(cache.end());
        }
        if (!found->second.trace) {
            diagnostic.reference_pressure_pa = pressure;
            diagnostic.status = found->second.status;
            diagnostic.message = found->second.message;
            continue;
        }
        const auto& trace = *found->second.trace;
        for (std::size_t i = 0; i < trace.pure.size(); ++i) {
            if (stoichiometries[row][i] == 0.0 || trace.pure[i].cause.empty()) continue;
            diagnostic.message = trace.pure[i].cause;
            break;
        }
        if (!diagnostic.message.empty()) {
            diagnostic.reference_pressure_pa = pressure;
            diagnostic.status = NeutralReferenceStatus::DensityUnavailable;
            continue;
        }
        if (!trace.pure.empty() && reference.source_basis == ReferenceSourceBasis::CommonMolalityInfiniteDilution) {
            diagnostic.status = NeutralReferenceStatus::UnsupportedSourceBasis;
            diagnostic.message = "mixed species references require raw mole fractions; common molality is not qualified";
            continue;
        }
        const auto insertions = reference_insertions(trace, stoichiometries[row], true);
        diagnostic = neutral_reference_from_trace(model, temperature, reference,
            pressure_derivatives, temperature_order, parameter_jets, temperature_parameter_jets, trace, insertions, values, preparation);
        diagnostic.trace = found->second.trace;
        diagnostic.solvent_density = trace.state.molar_density;
        species_columns(row, diagnostic);
        const auto append = [&](ColumnRequest request, std::string coordinates = {}) {
            auto column = reference_column(model, temperature, insertions, request, values, preparation,
                reference.reference_pressure_pa.has_value());
            if (!column.value) column.message = "reaction " + std::to_string(row) + " C_" + std::to_string(request.temperature)
                + std::to_string(request.pressure) + coordinates + ": " + column.message;
            diagnostic.derivatives.push_back(std::move(column));
        };
        for (std::size_t c = 0; c <= std::size_t(!parameter_jets.empty()); ++c)
            for (std::size_t d = 2; d <= reference_order; ++d)
                for (std::size_t b = 0; b <= std::min(pressure_order, d - c); ++b) {
                    if (d == 2 && !(c && b)) continue;  // existing lower slopes keep their admitted owner
                    const auto a = d - b - c;
                    if (!c) append({a, b});
                    else for (std::size_t coordinate = 0; coordinate < active; ++coordinate)
                        if (std::binary_search(parameter_jets.begin(), parameter_jets.end(), coordinate))
                            append({a, b, coordinate}, " coordinate " + std::to_string(coordinate));
                }
        // Coordinate pairs consume order zero even when higher derivatives were not requested.
        for (std::size_t i = 0; i < pair_coordinates.size(); ++i)
            for (std::size_t j = i; j < pair_coordinates.size(); ++j)
                for (std::size_t d = 0; d + 2 <= std::max<std::size_t>(reference_order, 2); ++d)
                    for (std::size_t b = 0; b <= std::min(pressure_order, d); ++b)
                        append({d - b, b, pair_coordinates[i], pair_coordinates[j]},
                            " coordinates " + std::to_string(pair_coordinates[i]) + "," + std::to_string(pair_coordinates[j]));
    }
    model.store_references(std::move(inputs), result);
    if (species_values) for (std::size_t row = 0; row < result.size(); ++row)
        if ((*species_values)[row].empty()) species_columns(row, result[row]);
    return result;
}

SpeciesActivities species_activities(const std::vector<double>& composition, const State* state,
    const std::vector<NeutralReferenceReactionDiagnostic::Derivative>& references,
    const Parameters* parameters, const NeutralReferenceDeclaration* declaration, ReferenceSourceBasis basis) {
    SpeciesActivities result;
    if (declaration) {
        result.solvent_index = declaration->solvent_index;
        result.standard_molality_mol_per_kg = declaration->standard_molality_mol_per_kg;
    }
    result.log_activities.resize(composition.size()); result.activities.resize(composition.size());
    result.causes.resize(composition.size());
    for (std::size_t i = 0; i < composition.size(); ++i) {
        try {
            if (!references.empty() && !references.at(i).value) {
                result.causes[i] = "species reference unavailable: " + references[i].message;
                continue;
            }
            const double standard = references.empty() ? 0.0 : *references[i].value;
            double log_concentration = std::log(composition[i]);
            if (declaration && basis == ReferenceSourceBasis::CommonMolalityInfiniteDilution && i != *declaration->solvent_index)
                log_concentration -= std::log(parameters->molar_mass_kg_per_mol[*declaration->solvent_index]
                    * declaration->standard_molality_mol_per_kg);
            const double value = composition[i] == 0.0 ? -INFINITY : state ? (std::log(state->molar_density / 1.0)
                + require_component_property(state->residual_chemical_potential_over_rt.at(i)) - standard) + log_concentration
                : log_concentration;
            if (std::isnan(value) || value == INFINITY) { result.causes[i] = "nonfinite log activity"; continue; }
            result.log_activities[i] = value;
            const double activity = state ? std::exp(value) : composition[i];
            if (!std::isfinite(activity) || (activity == 0.0 && composition[i] > 0.0))
                result.causes[i] = "activity exponentiation overflow or underflow";
            else result.activities[i] = activity;
        } catch (const std::exception& error) { result.causes[i] = error.what(); }
    }
    return result;
}

std::vector<HenryConstant> henry_constants(const HelmholtzModel& model, double temperature, double pressure,
    const std::vector<double>& solvent_fractions, const std::vector<std::size_t>& solute_indices) {
    core::Scope scope("henry_constants");
    const auto& parameters = model.parameters();
    const std::size_t components = parameters.component_count();
    const auto solvent = std::size_t(std::find(solvent_fractions.begin(), solvent_fractions.end(), 1.0)
        - solvent_fractions.begin());
    auto solutes = solute_indices;
    std::sort(solutes.begin(), solutes.end());
    if (solvent_fractions.size() != components || solvent == components
        || std::count(solvent_fractions.begin(), solvent_fractions.end(), 0.0) != std::ptrdiff_t(components - 1)
        || solutes.empty() || solutes.back() >= components
        || std::adjacent_find(solutes.begin(), solutes.end()) != solutes.end()
        || std::binary_search(solutes.begin(), solutes.end(), solvent))
        throw std::invalid_argument("henry constants need one pure solvent and distinct known solutes");
    std::vector<HenryConstant> result(solutes.size());
    for (std::size_t row = 0; row < solutes.size(); ++row) result[row].component_index = solutes[row];
    // A charge-balanced pair of ion slots passes the ratio validation; Henry admits all-neutral models only.
    if (std::any_of(parameters.charge_number.begin(), parameters.charge_number.end(), [](int z) { return z != 0; })) {
        for (auto& henry : result) {
            henry.status = NeutralReferenceStatus::NonNeutralDeclaration;
            henry.message = "henry constants require an all-neutral model";
        }
        return result;
    }
    NeutralReferenceDeclaration declaration{solvent, std::vector<double>(components, 1.0), 1.0, {}};
    declaration.solute_molality_ratios[solvent] = 0.0;
    std::vector<std::vector<double>> rows(solutes.size(), std::vector<double>(components, 0.0));
    for (std::size_t row = 0; row < solutes.size(); ++row) rows[row][solutes[row]] = 1.0;
    const auto references = reaction_references(model, temperature, pressure, declaration, rows,
        std::vector<ReactionReference>(rows.size()), 0);
    for (std::size_t row = 0; row < solutes.size(); ++row) {
        auto& henry = result[row];
        const auto& reference = references[row];
        henry.raw_log_reference = reference.terminal_contraction;
        henry.status = reference.status;
        henry.message = reference.message;
        if (!reference.terminal_contraction) continue;
        // EqID: henry_constant_px
        const double value = GAS_CONSTANT_J_PER_MOL_K * temperature * std::exp(*reference.terminal_contraction);
        if (std::isfinite(value) && value > 0.0) henry.henry_constant_px = value;
        else {
            henry.status = NeutralReferenceStatus::Nonfinite;
            henry.message = "henry constant transform is nonfinite or zero";
        }
    }
    return result;
}

NeutralReferenceReactionDiagnostic reaction_reference(
    const HelmholtzModel& model,
    double temperature,
    double system_pressure,
    const NeutralReferenceDeclaration& declaration,
    const std::vector<double>& stoichiometry,
    const ReactionReference& reference
) {
    return reaction_references(
        model, temperature, system_pressure, declaration,
        {stoichiometry}, {reference}).front();
}

InfiniteDilutionReference solvent_reference(const HelmholtzModel& model, double temperature, double pressure,
    const std::vector<double>& fractions, std::optional<double> density) {
    InfiniteDilutionReference result;
    result.solver_options = model.solver_options();
    result.model = model.identity(); result.temperature = temperature; result.pressure = pressure;
    result.solvent_fractions = fractions;
    const auto& parameters = model.parameters();
    double sum = 0.0;
    std::size_t solvent = fractions.size(), occupied = 0;
    for (std::size_t i = 0; i < fractions.size(); ++i) {
        if (!std::isfinite(fractions[i]) || fractions[i] < 0.0) {
            result.solvent_cause = "PureSolventUnavailable: invalid solvent fractions"; return result;
        }
        sum += fractions[i];
        if (fractions[i] > 0.0) { solvent = i; ++occupied; }
    }
    if (fractions.size() != parameters.component_count() || occupied != 1
        || std::abs(sum - 1.0) > policy::COMPOSITION_SUM_TOLERANCE.value
        || parameters.charge_number[solvent] != 0
        || !std::isfinite(parameters.molar_mass_kg_per_mol[solvent]) || parameters.molar_mass_kg_per_mol[solvent] <= 0.0) {
        result.solvent_cause = "PureSolventUnavailable: require one neutral solvent with positive molar mass"; return result;
    }
    std::vector<double> pure(fractions.size(), 0.0);
    pure[solvent] = 1.0;
    try {
        result.pure_solvent_state = properties::close_density(model, temperature, pressure, pure, DensityBranch::Liquid, density);
        const auto& state = *result.pure_solvent_state;
        if (const auto cause = properties::liquid_reference_refusal(state)) result.solvent_cause = "VaporSideState: pure solvent: " + *cause;
        else if (!properties::regular_density(state.molar_density, state.pressure_density_derivative, state.density_convergence))
            result.solvent_cause = "DensityUnavailable: pure solvent regularity";
        else {
            result.solvent_status = PropertyActionStatus::Available;
            if (state.log_fugacity_coefficient) result.pure_solvent_log_fugacity = (*state.log_fugacity_coefficient)[solvent];
            return result;
        }
    } catch (const std::runtime_error& error) {
        if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error)) result.solvent_convergence = failure->record;
        result.solvent_cause = "DensityUnavailable: pure solvent: " + std::string(error.what());
    }
    result.solvent_status = PropertyActionStatus::DensityUnavailable;
    return result;
}

SolventActivity solvent_activity(const HelmholtzModel& model, double temperature, double pressure,
    const std::vector<double>& composition, const InfiniteDilutionReference& reference, std::optional<State> finite,
    std::optional<double> formula_solute_ratio) {
    SolventActivity result;
    const std::size_t columns = model.active_parameters().size();
    result.solvent_activity_parameter_derivative.resize(columns);
    result.osmotic_parameter_derivative.resize(columns);
    result.parameter_status.assign(columns, PropertyActionStatus::CentralPropertyUnavailable);
    result.parameter_cause.resize(columns);
    if (reference.model != model.identity() || !core::bitwise_equal(reference.temperature, temperature)
        || !core::bitwise_equal(reference.pressure, pressure)
        || !(reference.solver_options == model.solver_options()) || reference.solvent_fractions.size() != composition.size()) {
        result.cause = "SolventReferenceMismatch"; return result;
    }
    if (reference.solvent_status != PropertyActionStatus::Available || !reference.pure_solvent_state) {
        if (reference.solvent_status != PropertyActionStatus::Available) result.status = reference.solvent_status;
        result.cause = reference.solvent_cause.empty() ? "PureSolventUnavailable: missing pure reference" : reference.solvent_cause;
        result.state.density_convergence = reference.solvent_convergence; return result;
    }
    const auto solvent = std::size_t(std::max_element(reference.solvent_fractions.begin(), reference.solvent_fractions.end()) - reference.solvent_fractions.begin());
    model.validate_electroneutrality(composition);
    std::vector<double> pure_composition(composition.size());
    pure_composition.at(solvent) = 1;
    if (!reference.pure_solvent_state->closed_at(model.identity(), temperature, pressure, pure_composition)) {
        result.cause = "SolventReferenceMismatch"; return result;
    }
    double solute = 0.0;
    for (std::size_t i = 0; i < composition.size(); ++i) if (i != solvent) solute += composition[i];
    if (composition[solvent] <= 0.0) { result.cause = "PureSolventUnavailable: zero solvent fraction"; return result; }
    const auto& pure = *reference.pure_solvent_state;
    // Preserve the one-salt declaration's particle ratio without a round trip through mole fractions.
    const double D = formula_solute_ratio.value_or(solute / composition[solvent]);
    if (D == 0.0) {
        result.osmotic_cause = "OsmoticUndefinedPureSolvent";
        result.osmotic_coefficient = core::Stop::converged_to_floor;
        result.state = pure; result.solvent_activity = 1.0; result.status = PropertyActionStatus::Available;
        result.parameter_status.assign(columns, PropertyActionStatus::Available);
        result.solvent_activity_parameter_derivative.assign(columns, 0.0); return result;
    }
    try {
        if (finite && (!finite->closed_at(model.identity(), temperature, pressure, composition)
            || finite->log_fugacity_parameter_derivative.size() != columns * composition.size())) finite.reset();
        result.state = finite ? std::move(*finite) : properties::close_density(model, temperature, pressure, composition, DensityBranch::Liquid, std::nullopt);
    } catch (const std::runtime_error& error) {
        result.status = PropertyActionStatus::DensityUnavailable;
        result.cause = "DensityUnavailable: mixture: " + std::string(error.what());
        if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error)) result.state.density_convergence = failure->record;
        return result;
    }
    const auto& state = result.state;
    if (const auto cause = properties::liquid_reference_refusal(state)) { result.cause = "VaporSideState: mixture: " + *cause; return result; }
    if (!properties::regular_density(state.molar_density, state.pressure_density_derivative, state.density_convergence)) {
        result.status = PropertyActionStatus::DensityUnavailable; result.cause = "DensityUnavailable: mixture regularity"; return result;
    }
    // EqID: practical_osmotic_coefficient; extensive Helmholtz Euler identity at common pressure.
    [[maybe_unused]] const core::ScopedX87Precision precision;
    WiderScalar chemical_difference = static_cast<WiderScalar>(state.residual_helmholtz) - pure.residual_helmholtz;
    chemical_difference += pressure / (GAS_CONSTANT_J_PER_MOL_K * temperature)
        * ((static_cast<WiderScalar>(pure.molar_density) - state.molar_density) / (state.molar_density * static_cast<WiderScalar>(pure.molar_density)));
    for (std::size_t i = 0; i < composition.size(); ++i) if (i != solvent && composition[i] > 0.0)
        chemical_difference -= composition[i] * (static_cast<WiderScalar>(require_component_property(state.residual_chemical_potential_over_rt[i]))
            - require_component_property(pure.residual_chemical_potential_over_rt[solvent]));
    chemical_difference /= composition[solvent];
    const double L = -wide_math::log1p(D) + static_cast<double>(chemical_difference)
        + wide_math::log1p((state.molar_density - pure.molar_density) / pure.molar_density);
    const double activity = wide_math::exp(L);
    if (!wide_math::isfinite(L) || !wide_math::isfinite(activity)) { result.status = PropertyActionStatus::Nonfinite; result.cause = "Nonfinite: solvent activity"; return result; }
    result.solvent_activity = activity; result.status = PropertyActionStatus::Available;
    result.parameter_status.assign(columns, PropertyActionStatus::Available);
    const bool admitted = D / model.parameters().molar_mass_kg_per_mol[solvent] >= policy::OSMOTIC_MOLALITY_FLOOR.value;
    if (admitted) result.osmotic_coefficient = -L / D;
    else {
        result.osmotic_coefficient = core::Stop::converged_to_floor;
        result.osmotic_cause = "OsmoticMolalityFloor";
    }
    // EqID: electrolyte_activity_parameter_derivative; physical coordinates at fixed T/P/x.
    for (std::size_t a = 0; a < columns; ++a) {
        const auto index = solvent * columns + a;
        const auto f = state.log_fugacity_parameter_derivative.at(index), p = pure.log_fugacity_parameter_derivative.at(index);
        if (f && p && std::isfinite(*f - *p)) {
            result.solvent_activity_parameter_derivative[a] = *result.solvent_activity * (*f - *p);
            if (admitted) result.osmotic_parameter_derivative[a] = -(*f - *p) / D;
        } else {
            result.parameter_status[a] = !f ? state.component_property_status[solvent] : !p ? pure.component_property_status[solvent] : PropertyActionStatus::Nonfinite;
            result.parameter_cause[a] = !f ? "mixture solvent fugacity column unavailable" : "pure solvent fugacity column unavailable or nonfinite";
        }
    }
    return result;
}

InfiniteDilutionReference infinite_dilution_reference(
    const HelmholtzModel& model, double temperature, double pressure,
    const std::vector<double>& solvent_fractions, const std::array<std::size_t, 2>& ion_indices,
    const std::array<int, 2>& stoichiometry,
    std::optional<double> solvent_density
) {
    core::Scope scope("infinite_dilution_reference");
    // Reuse the finite-composition declaration checks without evaluating a finite state.
    (void)formula_composition(solvent_fractions, model.parameters(), ion_indices, stoichiometry, 1.0);
    for (std::size_t i = 0; i < solvent_fractions.size(); ++i)
        if (solvent_fractions[i] > 0.0 && model.parameters().charge_number[i] != 0)
            throw IonicReferenceBackground("IonicReferenceBackground: infinite dilution requires an ion-free solvent");
    InfiniteDilutionReference result;
    result.solver_options = model.solver_options();
    result.model = model.identity(); result.temperature = temperature; result.pressure = pressure;
    result.solvent_fractions = solvent_fractions; result.ion_indices = ion_indices;
    result.solvent_state = properties::close_density(model, temperature, pressure,
        solvent_fractions, DensityBranch::Liquid, solvent_density);
    const auto& state = *result.solvent_state;
    if (const auto cause = properties::liquid_reference_refusal(state)) throw std::runtime_error(*cause);
    if (!properties::regular_density(state.molar_density, state.pressure_density_derivative, state.density_convergence))
        throw std::runtime_error("DensityUnavailable: infinite-dilution solvent regularity");
    const auto values = model.active_parameter_values();
    result.parameter_derivative.resize(values.size());
    ReferenceTaylorBatch batch{model.identity()};
    const auto column = [&](const ReferenceRequest& request, std::size_t ion) {
        std::vector<double> insertion(solvent_fractions.size());
        insertion[ion_indices[ion]] = 1.0;
        return request.evaluate(model, temperature, state, solvent_fractions, insertion, true, batch);
    };
    const ReferenceRequest central(model, temperature, {}, values);
    for (std::size_t i = 0; i < ion_indices.size(); ++i) {
        const auto value = column(central, i);
        if (!value.action) throw std::runtime_error("infinite-dilution insertion unavailable: " + std::to_string(int(value.status)));
        // L_i = ln(rho/rho0) + b_i; ln(phi_i) = L_i - ln(P/(RT rho0)).
        result.log_fugacity[i] = *value.action - std::log(pressure / (GAS_CONSTANT_J_PER_MOL_K * temperature));
        result.diagnostics[i] = value.diagnostics;
    }
    for (std::size_t a = 0; a < values.size(); ++a) {
        const ReferenceRequest request(model, temperature, {0, 0, a}, values);
        for (std::size_t i = 0; i < ion_indices.size(); ++i) result.parameter_derivative[a][i] = column(request, i);
    }
    if (std::count_if(solvent_fractions.begin(), solvent_fractions.end(), [](double x) { return x > 0.0; }) == 1) {
        const auto solvent = std::size_t(std::max_element(solvent_fractions.begin(), solvent_fractions.end()) - solvent_fractions.begin());
        result.pure_solvent_state = state;
        result.solvent_status = PropertyActionStatus::Available;
        if (state.log_fugacity_coefficient) result.pure_solvent_log_fugacity = (*state.log_fugacity_coefficient)[solvent];
    }
    return result;
}

bool InfiniteDilutionReference::matches(const HelmholtzModel& producer, double t, double p, const std::vector<double>& solvent) const {
    const auto closed = [&](const State& state) { return state.closed_at(producer.identity(), t, p, solvent); };
    return model == producer.identity() && core::bitwise_equal(temperature, t) && core::bitwise_equal(pressure, p)
        && core::bitwise_equal(solvent_fractions, solvent) && solver_options == producer.solver_options()
        && solvent_state && closed(*solvent_state) && (!pure_solvent_state || closed(*pure_solvent_state));
}

ElectrolyteActivity electrolyte_activity(
    const HelmholtzModel& model,
    double temperature,
    double pressure,
    const std::vector<double>& solvent_fractions,
    const std::array<std::size_t, 2>& ion_indices,
    const std::array<int, 2>& stoichiometry,
    double molality,
    const InfiniteDilutionReference& reference, std::optional<double> finite_density,
    const std::optional<std::vector<double>>& finite_solute_molalities,
    std::vector<double>* returned_composition
) {
    core::Scope scope("electrolyte_activity");
    if (!reference.ion_indices) throw std::invalid_argument("IonicReferenceUnavailable: solvent-only reference");
    if (*reference.ion_indices != ion_indices)
        throw std::invalid_argument("electrolyte activity ordered ion indices do not match the reference");
    double solute_ratio = 0.0;
    auto composition = formula_composition(
        solvent_fractions,
        model.parameters(),
        ion_indices,
        stoichiometry,
        molality, finite_solute_molalities, &solute_ratio
    );
    if (!reference.matches(model, temperature, pressure, solvent_fractions))
        throw std::invalid_argument("electrolyte reference model, temperature, pressure or solvent mismatch");
    ElectrolyteActivity result;
    result.solver_options = model.solver_options();
    result.reference_solvent_fractions = reference.solvent_fractions;
    result.state = properties::close_density(model, temperature, pressure, composition, DensityBranch::Liquid, finite_density);
    if (const auto cause = properties::liquid_reference_refusal(result.state)) throw std::runtime_error(*cause);
    const auto& state = result.state;
    if (!state.log_fugacity_coefficient) throw std::runtime_error("reference fugacity is unavailable");
    const std::array<double, 2> log_fugacity{
        require_component_property((*state.log_fugacity_coefficient)[ion_indices[0]]),
        require_component_property((*state.log_fugacity_coefficient)[ion_indices[1]])};
    // EqIDs single_ion_activity_coefficient, reaction_activity_quotient: retain log differences.
    // EqID: single_ion_activity_coefficient
    const double first = log_fugacity[0] - reference.log_fugacity[0];
    const double second = log_fugacity[1] - reference.log_fugacity[1];
    const double coefficient_sum = static_cast<double>(stoichiometry[0]) + stoichiometry[1];
    // EqID: mean_ionic_activity_coefficient
    const double mean_log_x = (
        stoichiometry[0] * first + stoichiometry[1] * second
    ) / coefficient_sum;
    // EqID: molality_activity_conversion
    const double mean_log_m = mean_log_x - std::log(1.0 + solute_ratio);
    result.single_ion = {std::exp(first), std::exp(second)};
    result.mean_ionic_mole_fraction_scale = std::exp(mean_log_x);
    result.mean_ionic_log_molality_scale = mean_log_m;
    result.mean_ionic_molality_scale = std::exp(mean_log_m);
    if (reference.pure_solvent_state && !finite_solute_molalities && molality < policy::OSMOTIC_MOLALITY_FLOOR.value)
        result.osmotic_coefficient = core::Stop::converged_to_floor;
    else if (reference.pure_solvent_state) {
        auto water = solvent_activity(model, temperature, pressure, composition, reference, std::move(result.state),
            solute_ratio);
        result.state = std::move(water.state);
        if (!water.solvent_activity) throw std::runtime_error(water.cause);
        result.osmotic_coefficient = water.osmotic_coefficient;
        for (const auto& column : water.osmotic_parameter_derivative)
            result.osmotic_parameter_derivative.push_back(require_component_property(column));
    }
    const std::size_t columns = model.active_parameters().size();
    for (std::size_t a = 0; a < columns; ++a) {
        // EqID: electrolyte_activity_parameter_derivative
        const auto& ref = reference.parameter_derivative.at(a);
        const auto g = [&](std::size_t i) { return require_component_property(state.log_fugacity_parameter_derivative.at(i * columns + a)); };
        auto action = !ref[0].action ? ref[0] : ref[1];
        if (ref[0].action && ref[1].action) {
            action.action = result.mean_ionic_molality_scale * (stoichiometry[0] * (g(ion_indices[0]) - *ref[0].action)
                + stoichiometry[1] * (g(ion_indices[1]) - *ref[1].action)) / coefficient_sum;
            if (!std::isfinite(*action.action)) { action.action.reset(); action.status = PropertyActionStatus::Nonfinite; }
        }
        result.mean_ionic_parameter_derivative.push_back(action);
    }
    if (returned_composition) *returned_composition = std::move(composition);
    return result;
}

ElectrolyteInputAction electrolyte_input_action(const HelmholtzModel& model, double temperature, double pressure,
    const std::vector<double>& solvent, const std::array<std::size_t, 2>& ions, const std::array<int, 2>& stoichiometry,
    double molality, const InfiniteDilutionReference& reference, const ElectrolyteActivity& activity,
    const ElectrolyteInputDirection& direction) {
    ElectrolyteInputAction result;
    if (!reference.matches(model, temperature, pressure, solvent))
        throw std::invalid_argument("electrolyte reference model, temperature, pressure or solvent mismatch");
    if (!(activity.solver_options == model.solver_options()))
        throw std::invalid_argument("electrolyte input solver options do not match the model");
    result.solver_options = model.solver_options();
    const std::size_t count = model.parameters().component_count();
    const auto sidx = static_cast<std::size_t>(std::max_element(solvent.begin(), solvent.end()) - solvent.begin());
    if (std::count(solvent.begin(), solvent.end(), 1.0) != 1) {
        result.message = "input actions require one pure solvent"; return result;
    }
    const double mass = model.parameters().molar_mass_kg_per_mol[sidx];
    const double nu = double(stoichiometry[0] + stoichiometry[1]), s = nu * mass * molality;
    const double ds = nu * mass * direction.molality;
    auto composition = formula_composition(solvent, model.parameters(), ions, stoichiometry, molality);
    if (!activity.state.closed_at(model.identity(), temperature, pressure, composition))
        throw std::invalid_argument("electrolyte input activity state mismatch");
    PressureActionDirection finite{direction.temperature, direction.pressure, std::vector<double>(count, 0.0), {}};
    finite.composition[sidx] = -nu * mass * direction.molality / ((1.0 + s) * (1.0 + s));
    for (std::size_t i = 0; i < 2; ++i)
        finite.composition[ions[i]] = stoichiometry[i] * mass * direction.molality / ((1.0 + s) * (1.0 + s));
    const auto actions = model.pressure_actions(temperature, pressure, composition, DensityBranch::Liquid,
        {PropertyObservable::LogFugacityCoefficient}, {finite}, activity.state.molar_density);
    core::retain_first(result.first_numerical_failure, actions.diagnostics.first_numerical_failure);
    if (actions.density_status != PropertyActionStatus::Available) {
        result.refusal_convergence = actions.density_convergence;
        result.status = actions.density_status;
        result.message = actions.density_message;
        return result;
    }
    const std::array components{ions[0], ions[1], sidx};
    std::array<double, 3> dg{}, offsets{};
    for (std::size_t i = 0; i < components.size(); ++i) {
        const auto found = std::find_if(actions.results.begin(), actions.results.end(),
            [&](const auto& action) { return action.component == components[i]; });
        if (found == actions.results.end() || found->status != PropertyActionStatus::Available || !found->action) {
            result.status = found == actions.results.end() ? PropertyActionStatus::CentralPropertyUnavailable : found->status;
            result.message = "unavailable electrolyte log-fugacity input action";
            return result;
        }
        dg[i] = *found->action;
    }
    if (direction.temperature != 0.0 || direction.pressure != 0.0) {
        const PressureActionDirection d{direction.temperature, direction.pressure, {}, {}};
        ReferenceTaylorBatch batch{model.identity()};
        std::vector<double> insertion(count);
        for (std::size_t i = 0; i < components.size(); ++i) {
            const bool pure = i == ions.size();
            const auto& state = pure ? reference.pure_solvent_state : reference.solvent_state;
            const char* cause = pure ? "pure solvent input action unavailable" : "reference input action unavailable";
            if (!state) {
                result.message = cause;
                return result;
            }
            insertion[components[i]] = 1.0;
            const auto series = model.reference_taylor(temperature, 1.0 / state->molar_density,
                solvent, insertion, d, 1, true, nullptr, &batch);
            insertion[components[i]] = 0.0;
            core::retain_first(result.first_numerical_failure, series.diagnostics.first_numerical_failure);
            if (series.status != PropertyActionStatus::Available) {
                result.status = series.status;
                result.message = cause;
                return result;
            }
            offsets[i] = series.contraction[1] - direction.pressure / pressure + direction.temperature / temperature;
            if (!pure) result.reference_column[i] = offsets[i];
        }
    }
    double mean = -ds / (1.0 + s);
    for (std::size_t i = 0; i < 2; ++i) mean += stoichiometry[i] * (dg[i] - result.reference_column[i]) / nu;
    result.mean_ionic = activity.mean_ionic_molality_scale * mean;
    if (activity.osmotic_coefficient && std::holds_alternative<double>(*activity.osmotic_coefficient))
        result.osmotic = -(finite.composition[sidx] / composition[sidx] + dg.back() - offsets.back()
            + std::get<double>(*activity.osmotic_coefficient) * ds) / s;
    result.status = std::isfinite(result.mean_ionic) ? PropertyActionStatus::Available : PropertyActionStatus::Nonfinite;
    return result;
}

}  // namespace epcsaft
