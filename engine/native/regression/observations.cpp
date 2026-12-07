#include "regression/observations.hpp"

#include "core/bitwise_equal.hpp"
#include "core/linear_error.hpp"
#include "core/numerical_policy.hpp"
#include "core/retained.hpp"
#include "core/trace.hpp"
#include "equilibrium/gibbs_minimizer.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "properties/thermochemistry.hpp"
#include <Eigen/LU>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <set>
#include <sstream>
#include <numeric>
#include <new>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>

namespace epcsaft::regression {

struct ObservationPredictor {
    const Prediction* capped_seed;
    decltype(predict) run;
};

void set_previous_initial(ReferenceCache& cache, const Prediction* previous) {
    cache.previous_initial = previous ? previous->initial_heat_endpoint : nullptr;
}
void clear_pressures(ReferenceCache& cache) { cache.pressures.clear(); }

namespace {

using equilibrium::SolvedStateObservable;
using Kind = equilibrium::SolvedStateObservableKind;
using Operation = equilibrium::RefusedOperation;
using equilibrium::DriverLimits;

std::optional<DriverLimits> recovery_work(const DriverLimits* allowance) {
    if (!allowance) return {};
    constexpr auto unbounded_iterations = std::numeric_limits<std::size_t>::max();
    constexpr auto local_cap = static_cast<std::size_t>(policy::EQUILIBRIUM_RECOVERY_WORK.value);
    const bool bounded = allowance->iterations != unbounded_iterations;
    const auto remaining = allowance->iterations - std::min(allowance->consumed, allowance->iterations);
    auto work = DriverLimits::recovery_allowance(allowance->deadline, bounded ? remaining : local_cap);
    work.attempt_iterations = allowance->attempt_iterations;
    const auto scaled = [&](std::size_t cap) {
        const auto ratio = cap / local_cap;
        return bounded ? std::min(remaining, unbounded_iterations / ratio) * ratio : cap;
    };
    work.evaluation_cap = scaled(work.evaluation_cap); work.hessian_cap = scaled(work.hessian_cap);
    return work;
}

void charge_recovery(const DriverLimits& allowance, const DriverLimits& used) {
    allowance.consumed += used.consumed; allowance.evaluations += used.evaluations;
    allowance.hessian_calls += used.hessian_calls; allowance.attempts += used.attempts;
    allowance.deny(used.refused);
}

void require(bool condition, const char* what) {
    if (!condition) throw std::invalid_argument(std::string("observation ") + what);
}

SolvedStateObservable observable(Kind kind, std::size_t phase, std::size_t component = 0) {
    SolvedStateObservable result;
    result.kind = kind;
    result.phase = phase;
    result.component = component;
    return result;
}

double mean_molar_mass(const Parameters& parameters, const double* composition, bool& missing) {
    double result = 0.0;
    for (std::size_t i = 0; i < parameters.component_count(); ++i) {
        const double mass = parameters.molar_mass_kg_per_mol[i];
        if (composition[i] > 0.0 && !(mass > 0.0)) missing = true;
        result += composition[i] * mass;
    }
    return result;
}

void finish(Prediction& prediction, const Observation& observation, double value) {
    if (!std::isfinite(value)) {
        prediction.status = ObservationStatus::Nonfinite;
        prediction.message = "the predicted value is not finite";
        return;
    }
    prediction.value = value;  // an independently valid value survives an unavailable residual
    prediction.status = ObservationStatus::Available;
    prediction.residual = residual(observation, value, prediction.status);
    if (prediction.status == ObservationStatus::Nonfinite) prediction.message = "the residual is not finite";
}

bool same_pressure_point(const Observation& a, const Observation& b) {
    return core::bitwise_equal(std::array{a.temperature, a.pressure}, std::array{b.temperature, b.pressure})
        && core::bitwise_equal(a.composition, b.composition) && a.branch == b.branch;
}
enum class Endpoint { Initial, Final, Feed };

const char* endpoint_name(Endpoint endpoint) {
    constexpr const char* names[] = {"initial", "final", "feed"};
    return names[static_cast<std::size_t>(endpoint)];
}

void select_heat_endpoint(Observation& row, Endpoint endpoint, const equilibrium::EquilibriumProblem* final_request = nullptr) {
    row.kind = endpoint == Endpoint::Feed ? ObservationKind::FeedEnthalpy : ObservationKind::SystemEnthalpy;
    if (endpoint == Endpoint::Final) row.problem = final_request ? *final_request : row.final_problem;
    row.form = ResidualForm::Difference;
    row.scale = 1.0;
    row.observed = 0.0;
}

bool same_heat_endpoint(const Observation& a, const Observation& b, bool feed) {
    return feed ? same_pressure_point(a, b) && a.mass_basis == b.mass_basis : same_state(a, b);
}

template <typename Result>
bool heat_refused(Result& endpoint, Endpoint kind, std::optional<core::Convergence>& first) {
    core::retain_first(endpoint.first_numerical_failure, first, true);
    core::retain_first(first, endpoint.first_numerical_failure);
    if (endpoint.status == ObservationStatus::Available) return false;
    std::string prefix = std::string(endpoint_name(kind)) + ":";
    if constexpr (std::is_same_v<Result, Prediction>) {
        if (!endpoint.refused_operation && endpoint.status == ObservationStatus::ThermochemistryUnavailable)
            endpoint.refused_operation = Operation::thermochemistry;
        prefix += std::string(observation_status_name(endpoint.status)) + ": ";
    }
    endpoint.message = prefix + endpoint.message;
    return true;
}

}  // namespace

const char* observation_status_name(ObservationStatus status) noexcept {
    constexpr const char* names[] = {"not_evaluated", "available", "reference_unavailable", "density_unavailable",
        "central_solve_unavailable", "topology_event", "missing_molar_mass", "thermochemistry_unavailable",
        "nonpositive_log_argument", "action_unavailable", "nonfinite", "inadmissible_trial", "held_species"};
    const auto index = static_cast<std::size_t>(status);
    return index < std::size(names) ? names[index] : "unknown";
}

std::optional<double> residual(const Observation& observation, double value, ObservationStatus& status) {
    double result = 0.0;
    if (observation.form == ResidualForm::Difference) {
        result = (value - observation.observed) / observation.scale;
    } else if (observation.kind == ObservationKind::LogLinear) {
        result = value - std::log(observation.observed);
    } else if (!(value > 0.0) || !(observation.observed > 0.0)) {
        status = ObservationStatus::NonpositiveLogArgument;
        return std::nullopt;
    } else {
        // log1p keeps full accuracy near unity; the difference of logarithms covers the dynamic
        // range where the ratio itself would overflow or underflow.
        const double gap = value - observation.observed;
        result = std::abs(gap) < policy::LOG_RATIO_NEAR_UNITY.value * observation.observed
            ? std::log1p(gap / observation.observed) : std::log(value) - std::log(observation.observed);
    }
    if (std::isfinite(result)) return result;
    status = ObservationStatus::Nonfinite;
    return std::nullopt;
}

double residual_slope(const Observation& observation, double value) {
    if (observation.form == ResidualForm::Difference) return 1.0 / observation.scale;
    return observation.kind == ObservationKind::LogLinear ? 1.0 : 1.0 / value;
}

Observation pressure_reference_row(const Observation& observation) {
    auto reference = observation;
    reference.kind = ObservationKind::EquilibriumPressure;
    reference.problem = *observation.pressure_reference;
    reference.pressure_reference.reset();
    return reference;
}

static bool formula_activity(ObservationKind kind) {
    return kind == ObservationKind::MeanIonicActivityCoefficient || kind == ObservationKind::OsmoticCoefficient;
}

static bool same_electrolyte_inputs(const Observation& left, const Observation& right) {
    return same_pressure_point(left, right) && core::bitwise_equal(left.molality, right.molality)
            && left.ion_indices == right.ion_indices && left.stoichiometry == right.stoichiometry
            && core::bitwise_equal(left.reference_composition, right.reference_composition)
            && left.finite_solute_molalities.has_value() == right.finite_solute_molalities.has_value()
            && (!left.finite_solute_molalities
                || core::bitwise_equal(*left.finite_solute_molalities, *right.finite_solute_molalities));
}

bool same_state(const Observation& left, const Observation& right) {
    if (left.countercurrent || right.countercurrent) return false;
    if (left.kind == ObservationKind::Stability || right.kind == ObservationKind::Stability) return false;
    if (electrolyte_observation(left.kind) || electrolyte_observation(right.kind)) {
        return electrolyte_observation(left.kind) && electrolyte_observation(right.kind)
            && (left.kind == right.kind || (formula_activity(left.kind) && formula_activity(right.kind) && left.molality > 0.0))
            && same_electrolyte_inputs(left, right);
    }
    // Pressure closures stay singletons; equilibrium projection and residual metadata do not select physics.
    if (pressure_closed(left.kind) || pressure_closed(right.kind)
        || left.kind == ObservationKind::LogEquilibriumConstant || right.kind == ObservationKind::LogEquilibriumConstant
        || addition(left.kind) || addition(right.kind)) return false;
    if (left.kind == ObservationKind::PhaseSolventActivity || right.kind == ObservationKind::PhaseSolventActivity)
        if (left.kind != right.kind || left.phase != right.phase || left.species != right.species) return false;
    return equilibrium::same_problem_state(left.problem, right.problem);
}

namespace {

struct ElectrolyteOperands final {
    std::optional<State> state, reference_state;
    std::optional<InfiniteDilutionReference> reference, second_reference;
    std::optional<ElectrolyteActivity> activity;
};

struct ElectrolyteRefusal final {
    ObservationStatus status;
    std::string message;
    std::optional<core::Convergence> convergence, refusal, first_failure;
};

using ElectrolyteOutcome = std::variant<ElectrolyteOperands, ElectrolyteRefusal>;

struct ElectrolyteKey final {
    struct Request { const HelmholtzModel& model; const Observation& row; bool input_actions = false; };
    using Entry = core::Retained<ElectrolyteKey, ElectrolyteOutcome>;
    std::shared_ptr<const char> producer;
    Observation row;

    bool matches(const Request& request) const { return producer == request.model.identity() && same_state(row, request.row); }

    static bool admits(const Request& request, const ElectrolyteOutcome& outcome) {
        const auto* operands = std::get_if<ElectrolyteOperands>(&outcome);
        if (!operands) return true;
        const auto& row = request.row;
        if (request.input_actions)
            return formula_activity(row.kind)
                && row.molality > 0.0 && operands->reference && operands->activity;
        switch (row.kind) {
        case ObservationKind::BulkRelativePermittivity:
            return operands->state && (row.reference_composition.empty() || operands->reference_state);
        case ObservationKind::MeanIonicActivityCoefficient:
            return operands->reference && (row.molality > 0.0 ? operands->activity.has_value()
                : row.molality == 0.0 && (!row.finite_solute_molalities || std::all_of(row.finite_solute_molalities->begin(),
                    row.finite_solute_molalities->end(), [](double molality) { return molality == 0.0; })));
        case ObservationKind::OsmoticCoefficient: return operands->reference && operands->activity;
        case ObservationKind::MixtureOsmoticCoefficient: return operands->activity.has_value();
        case ObservationKind::SolvationGibbsEnergy:
        case ObservationKind::TransferGibbsEnergy:
            return operands->reference && (row.kind == ObservationKind::SolvationGibbsEnergy || operands->second_reference)
                && row.species.size() == 1 && (row.species[0] == row.ion_indices[0] || row.species[0] == row.ion_indices[1]);
        default: return false;
        }
    }

    static Entry publish(const HelmholtzModel& model, const Observation& row, ElectrolyteOutcome value) {
        return Entry::publish({model.identity(), row}, std::move(value));
    }
    static auto resolve(const Entry& entry, const Request& request) { return entry.resolve(request); }

};

}  // namespace

class Prediction::ElectrolyteCenter final {
    ElectrolyteKey::Entry entry_;
public:
    ElectrolyteCenter(const HelmholtzModel& model, const Observation& row, ElectrolyteOutcome value)
        : entry_(ElectrolyteKey::publish(model, row, std::move(value))) {}
    auto resolve(const ElectrolyteKey::Request& request) const { return ElectrolyteKey::resolve(entry_, request); }
};

static auto electrolyte_outcome(const HelmholtzModel& model, const Observation& row, const Prediction& result, bool input_actions = false) {
    return result.electrolyte_center ? result.electrolyte_center->resolve({model, row, input_actions}) : nullptr;
}

bool validate_declaration(const Observation& observation, const HelmholtzModel& model) {
    const auto components = model.parameters().component_count();
    if (observation.kind == ObservationKind::Stability) {
        require(observation.form == ResidualForm::Difference && observation.observed == 0.0, "zero Difference stability requirement");
        require(observation.stability_options.mode == equilibrium::DiscoveryMode::Full
            && !observation.stability_options.evaluate_supplied_trials && !observation.stability_options.prepared_trials, "Full optimized stability trials");
        require(!observation.problem.pressure.free && std::all_of(observation.problem.phases.begin(), observation.problem.phases.end(),
            [](const auto& p) { return p.kind == equilibrium::PhaseKind::Liquid; }), "declared liquid parent at fixed pressure");
        require(std::isfinite(observation.pressure_ratio) && observation.pressure_ratio > 0.0, "positive pressure ratio");
        if (observation.pressure_reference) { auto reference = pressure_reference_row(observation); (void)validate_declaration(reference, model); }
    }
    require(!observation.problem.spinodal && !observation.final_problem.spinodal, "without spinodal conditions");
    require(!observation.problem.discovery && !observation.final_problem.discovery, "declared phases");
    // A solid has no caloric record and stability trials refuse it; composition and density kinds read the fluid phases.
    const auto k = observation.kind;
    require(observation.final_problem.solids.empty() && (observation.problem.solids.empty() || k == ObservationKind::PhaseMoleFraction
        || k == ObservationKind::PhaseAmountRatio || k == ObservationKind::PartialPressure || k == ObservationKind::PhaseDensity
        || k == ObservationKind::LogLinear),
        "solids only for phase mole fraction, amount ratio, partial pressure, phase density or log-linear");
    require(observation.solvent.has_value() == (k == ObservationKind::PhaseSoluteActivity)
        && (!observation.negative_log10 || observation.solvent), "solute activity reference");
    require((k == ObservationKind::LogLinear) == !observation.log_terms.empty(), "log-linear terms");
    require((k == ObservationKind::CountercurrentConcentration) == observation.countercurrent.has_value(), "countercurrent stages");
    if (k == ObservationKind::PhaseSoluteActivity)
        require(observation.form == ResidualForm::Difference, "solute log activity uses Difference");
    if (k == ObservationKind::LogLinear) for (const auto& [weight, term] : observation.log_terms) {
        require(std::isfinite(weight) && weight != 0.0 && term.log_terms.empty() && term.kind != ObservationKind::LogLinear
            && term.kind != ObservationKind::Stability && term.kind != ObservationKind::LogEquilibriumConstant
            && !addition(term.kind) && !pressure_closed(term.kind) && !electrolyte_observation(term.kind) && !term.countercurrent
            && equilibrium::same_problem_state(observation.problem, term.problem),
            "log-linear terms must select positive quantities of one solved problem");
        (void)validate_declaration(term, model);
    }
    require(k != ObservationKind::PhaseBulkRelativePermittivity || model.parameters().permittivity_form.declared(),
        "bulk relative permittivity requires a declared permittivity form");
    require(observation.site.has_value() == (k == ObservationKind::AssociationSiteFraction),
        "association site selector is required for association site fraction only");
    require(std::isfinite(observation.observed), "observed value");
    require(k != ObservationKind::AssociationSiteFraction || (observation.observed >= 0.0 && observation.observed <= 1.0),
        "association site fraction target in [0, 1]");
    require(observation.form != ResidualForm::LogRatio || observation.observed > 0.0, "positive LogRatio observation");
    require(observation.form == ResidualForm::LogRatio
            || (std::isfinite(observation.scale) && observation.scale > 0.0), "scale");
    require(!observation.mass_basis || observation.kind == ObservationKind::Density
            || observation.kind == ObservationKind::PhaseDensity, "mass basis is defined only for a density");
    if (observation.countercurrent) {
        const auto& linked = *observation.countercurrent;
        const auto finite = [&](const auto& row) { return row.size() == components
            && std::all_of(row.begin(), row.end(), [](double v) { return std::isfinite(v); }); };
        require(!linked.stages.empty() && linked.fixed_feeds.size() == linked.stages.size()
            && std::all_of(linked.fixed_feeds.begin(), linked.fixed_feeds.end(), finite), "countercurrent fixed feed for every stage");
        require(std::isfinite(linked.volume_m3) && linked.volume_m3 > 0.0 && std::isfinite(linked.link_tolerance)
            && linked.link_tolerance > 0.0 && linked.max_sweeps > 0, "countercurrent positive volume, link tolerance and sweep budget");
        const auto& charges = model.parameters().charge_number;
        for (const auto* transfer : {&linked.aqueous_transfer, &linked.organic_transfer}) {
            require(transfer->size() == components, "countercurrent transfer width");
            for (const auto& column : *transfer) {
                require(finite(column), "countercurrent finite transfer column");
                double charge = 0.0, magnitude = 0.0;
                for (std::size_t j = 0; j < components; ++j) {
                    charge += column[j] * charges[j];
                    magnitude += std::abs(column[j]);
                }
                require(std::isfinite(magnitude) && std::abs(charge) <= policy::COMPOSITION_SUM_TOLERANCE.value * magnitude,
                    "countercurrent electroneutral transfer column");
            }
        }
        for (const auto& stage : linked.stages) {
            require(stage.topology_declared && !stage.discovery && !stage.spinodal && !stage.critical && !stage.envelope
                && !stage.loading && !stage.azeotrope && stage.solids.empty() && !stage.prescribed_liquid_composition
                && !stage.temperature.free && !stage.pressure.free && !stage.temperature.absent && !stage.pressure.absent
                && !stage.enthalpy_j && !stage.entropy_j_per_k && !stage.volume_m3 && !stage.internal_energy_j
                && stage.feed.kind == equilibrium::FeedKind::Amounts && stage.phases.size() == 2
                && stage.phases[0].name != stage.phases[1].name
                && std::all_of(stage.phases.begin(), stage.phases.end(), [](const auto& phase) {
                    return phase.kind == equilibrium::PhaseKind::Liquid && phase.is_free() && phase.support_declared
                        && !phase.support.empty() && phase.declared_composition_guess;
                }), "countercurrent stage needs fixed T/P, a molar feed and two declared liquid phases with starts");
        }
        const auto& support = linked.stages.back().phases.front().support;
        require(observation.species.size() == 1 && std::find(support.begin(), support.end(), observation.species[0]) != support.end(),
            "countercurrent terminal component must be in the aqueous support");
        return false;
    }
    require(!observation.finite_solute_molalities || observation.kind == ObservationKind::MeanIonicActivityCoefficient,
            "full solute molalities require mean ionic activity");
    if (observation.finite_solute_molalities)
        (void)formula_composition(observation.composition, model.parameters(), observation.ion_indices,
            observation.stoichiometry, observation.molality, observation.finite_solute_molalities);
    if (electrolyte_observation(observation.kind)) {
        require(std::isfinite(observation.temperature) && observation.temperature > 0.0
            && std::isfinite(observation.pressure) && observation.pressure > 0.0, "positive finite T/P");
        require(observation.branch == DensityBranch::Liquid && observation.composition.size() == components, "liquid composition");
        require(std::isfinite(observation.molality) && observation.molality >= 0.0, "molality");
        if (observation.kind == ObservationKind::BulkRelativePermittivity) {
            const auto admit = [&](const auto& x) {
                require(x.size() == components && std::all_of(x.begin(), x.end(), [](double v) { return std::isfinite(v) && v >= 0.0; })
                    && std::abs(std::accumulate(x.begin(), x.end(), 0.0) - 1.0) <= policy::COMPOSITION_SUM_TOLERANCE.value, "permittivity composition");
            };
            admit(observation.composition);
            if (!observation.reference_composition.empty()) admit(observation.reference_composition);
        } else if (observation.kind == ObservationKind::MixtureOsmoticCoefficient) {
            model.validate_electroneutrality(observation.composition);
            const auto& parameters = model.parameters();
            std::size_t solvents = 0, solvent = 0;
            double solute = 0.0;
            for (std::size_t i = 0; i < components; ++i) if (observation.composition[i] > 0.0) {
                if (parameters.charge_number[i] == 0) { ++solvents; solvent = i; } else solute += observation.composition[i];
            }
            require(solvents == 1 && solute / (observation.composition[solvent] * parameters.molar_mass_kg_per_mol[solvent])
                >= policy::OSMOTIC_MOLALITY_FLOOR.value, "osmotic domain: one neutral solvent, solute molality above the floor");
        } else {
            (void)formula_composition(observation.composition, model.parameters(), observation.ion_indices, observation.stoichiometry, 1.0);
            if (observation.kind == ObservationKind::OsmoticCoefficient)
                require(observation.molality >= policy::OSMOTIC_MOLALITY_FLOOR.value
                    && std::count_if(observation.composition.begin(), observation.composition.end(), [](double x) { return x > 0.0; }) == 1, "osmotic domain");
            if (observation.kind == ObservationKind::SolvationGibbsEnergy || observation.kind == ObservationKind::TransferGibbsEnergy)
                require(observation.species.size() == 1 && (observation.species[0] == observation.ion_indices[0]
                    || observation.species[0] == observation.ion_indices[1]), "selected ion");
            if (observation.kind == ObservationKind::TransferGibbsEnergy)
                (void)formula_composition(observation.reference_composition, model.parameters(), observation.ion_indices, observation.stoichiometry, 1.0);
        }
        return false;
    }
    if (observation.kind == ObservationKind::LogEquilibriumConstant) {
        require(!observation.problem.temperature.free && !observation.problem.temperature.absent && std::isfinite(observation.problem.temperature.value)
            && observation.problem.temperature.value > 0.0 && observation.form == ResidualForm::Difference, "ln K needs fixed positive T and Difference");
        validate(CoordinateSet{{{{}, 0.0, 1.0, -HUGE_VAL, HUGE_VAL, ReactionCoordinate{observation.reaction}}}}, model.parameters(), {observation}, model.thermochemistry());
        return false;
    }
    if (observation.kind == ObservationKind::SaturationCappedAdditionEnthalpy) {
        require(observation.form == ResidualForm::Difference, "capped addition uses Difference");
        require(std::isfinite(observation.basis_amount) && observation.basis_amount > 0
            && std::isfinite(observation.loading_cap) && observation.loading_cap > 0, "positive basis and cap");
        require(observation.composition.size() == components
            && std::count(observation.composition.begin(), observation.composition.end(), 1.0) == 1
            && std::count(observation.composition.begin(), observation.composition.end(), 0.0) == components - 1, "pure added feed");
    }
    if (pressure_closed(observation.kind) || observation.kind == ObservationKind::AdditionEnthalpy) {
        require(std::isfinite(observation.temperature) && observation.temperature > 0.0, "temperature");
        require(std::isfinite(observation.pressure) && observation.pressure > 0.0, "pressure");
        require(observation.composition.size() == components, "composition");
        if (observation.kind != ObservationKind::AdditionEnthalpy) return false;
    }
    return true;
}

static void validate_compiled(const Observation& observation, const HelmholtzModel& model,
    const equilibrium::CompiledSystem* prepared, const equilibrium::CompiledSystem* final_prepared = nullptr) {
    if (observation.kind == ObservationKind::SaturationCappedAdditionEnthalpy) {
        const auto seed = equilibrium::compile_problem(model, observation.final_problem);
        const auto initial = equilibrium::compile_problem(model, observation.problem);
        require(!observation.problem.temperature.free && !observation.problem.pressure.free
            && observation.problem.temperature.value == observation.temperature && observation.problem.pressure.value == observation.pressure
            && !observation.final_problem.temperature.free && observation.final_problem.temperature.value == observation.temperature
            && observation.final_problem.pressure.free && seed.pinned_count == 1, "isobaric initial and bubble endpoint");
        auto fixed = observation; fixed.kind = ObservationKind::AdditionEnthalpy;
        const auto species = std::find(observation.composition.begin(), observation.composition.end(), 1.0) - observation.composition.begin();
        require(model.parameters().charge_number[species] == 0, "neutral added feed");
        fixed.feed_amount = seed.n_feed[species] - initial.n_feed[species];
        validate(fixed, model, &initial);
        return;
    }
    std::optional<equilibrium::CompiledSystem> owned;
    const auto& compiled = prepared ? *prepared : owned.emplace(equilibrium::compile_problem(model, observation.problem));
    if (observation.kind == ObservationKind::AdditionEnthalpy) {
        require(std::isfinite(observation.feed_amount) && observation.feed_amount > 0.0, "feed amount");
        std::optional<equilibrium::CompiledSystem> owned_final;
        const auto& final = final_prepared ? *final_prepared : owned_final.emplace(equilibrium::compile_problem(model, observation.final_problem));
        require(compiled.problem.reactions.size() == final.problem.reactions.size(), "endpoint reaction count");
        for (std::size_t r = 0; r < compiled.problem.reactions.size(); ++r)
            require(same_reaction(compiled.problem.reactions[r], final.problem.reactions[r]), "endpoint reaction declaration");
        require(compiled.problem.source_reference == final.problem.source_reference, "endpoint source reference");
        for (std::size_t i = 0; i < model.parameters().component_count(); ++i)
            require(std::abs(final.n_feed[i] - compiled.n_feed[i] - observation.feed_amount * observation.composition[i])
                <= policy::ADDITION_MATERIAL_BALANCE.value * std::max({1.0, std::abs(final.n_feed[i]), std::abs(compiled.n_feed[i])}),
                ("material balance component " + std::to_string(i)).c_str());
        return;
    }
    if (observation.kind == ObservationKind::EquilibriumIsobaricHeatCapacity) {
        require(compiled.admits_apparent_cp(), "apparent Cp requires driven T/P or free T with a fixed-P enthalpy target");
        return;
    }
    if (observation.kind == ObservationKind::LogLinear) {
        for (const auto& [weight, term] : observation.log_terms) validate_compiled(term, model, &compiled);
        return;
    }
    require(observation.phase < compiled.problem.phases.size(), "phase index");
    if (observation.kind == ObservationKind::AssociationSiteFraction)
        equilibrium::validate_phase_site(model.parameters(), compiled.problem.phases[observation.phase], observation.site);
    if (observation.kind == ObservationKind::PhaseSolventActivity) {
        require(!compiled.problem.temperature.free && !compiled.problem.pressure.free, "solvent activity requires fixed T/P");
        require(compiled.problem.phases[observation.phase].kind == equilibrium::PhaseKind::Liquid, "liquid solvent activity");
        require(observation.species.size() == 1 && observation.species[0] < model.parameters().component_count(), "one solvent species");
        const auto solvent = observation.species[0];
        require(model.parameters().charge_number[solvent] == 0 && model.parameters().molar_mass_kg_per_mol[solvent] > 0.0, "neutral solvent with molar mass");
        require(std::isfinite(observation.analytical_solute_molality) && observation.analytical_solute_molality >= 0.0, "analytical solute molality");
    }
    if (observation.kind == ObservationKind::PhaseSoluteActivity) {
        const auto solvent = *observation.solvent;
        const auto& phase = compiled.problem.phases[observation.phase];
        const auto& parameters = model.parameters();
        require(!compiled.problem.temperature.free && !compiled.problem.pressure.free, "solute activity requires fixed T/P");
        require(phase.kind == equilibrium::PhaseKind::Liquid && solvent < parameters.component_count()
            && std::find(phase.support.begin(), phase.support.end(), solvent) != phase.support.end()
            && parameters.charge_number[solvent] == 0 && parameters.molar_mass_kg_per_mol[solvent] > 0.0,
            "solute activity requires a supported neutral liquid solvent with molar mass");
        require(observation.species.size() == 1 && observation.species[0] != solvent, "one species distinct from its reference solvent");
    }
    if (observation.kind != ObservationKind::PhaseMoleFraction && observation.kind != ObservationKind::PartialPressure
        && observation.kind != ObservationKind::PhaseAmountRatio && observation.kind != ObservationKind::PhaseSolventActivity
        && observation.kind != ObservationKind::PhaseSoluteActivity && observation.kind != ObservationKind::PhaseConcentration) return;
    for (const auto& [phase, species_set] : {std::pair{observation.phase, observation.species},
             std::pair{observation.denominator_phase, observation.kind == ObservationKind::PhaseAmountRatio
                 ? observation.denominator_species : observation.species}}) {
        require(phase < compiled.problem.phases.size(), "denominator phase index");
        require(!species_set.empty(), "species set is empty");
        const auto& support = compiled.problem.phases[phase].support;
        std::set<std::size_t> seen;
        for (const auto species : species_set) {
            require(seen.insert(species).second, "species repeated");
            require(std::find(support.begin(), support.end(), species) != support.end(), "species outside the phase support");
        }
        if (observation.kind != ObservationKind::PhaseAmountRatio) break;
    }
}

void validate(const Observation& observation, const HelmholtzModel& model, const equilibrium::CompiledSystem* prepared) {
    if (!validate_declaration(observation, model)) return;
    if (observation.kind == ObservationKind::Stability && observation.pressure_reference) {
        auto reference = pressure_reference_row(observation); validate_compiled(reference, model, nullptr);
    }
    validate_compiled(observation, model, prepared);
}

static Prediction unavailable_solve(Prediction result, const std::exception& failure,
    ObservationStatus status = ObservationStatus::CentralSolveUnavailable, const char* operation = "prediction solve") {
    result.status = status;
    if (const auto* record = dynamic_cast<const core::ConvergenceFailure*>(&failure))
        result.convergence = result.refusal_convergence = record->record;
    retain_density_failure(result.first_numerical_failure, failure, operation);
    result.message = failure.what();
    return result;
}

static double stage_amount(const equilibrium::EquilibriumResult& stage, std::size_t phase, std::size_t species, std::size_t components) {
    return stage.amounts[phase] * stage.mole_fractions[phase * components + species];
}

template <typename Visit>
static void countercurrent_links(const Countercurrent& stages, std::size_t stage, Visit visit) {
    if (stage > 0) visit(stage - 1, 0, stages.aqueous_transfer);
    if (stage + 1 < stages.stages.size()) visit(stage + 1, 1, stages.organic_transfer);
}

static Prediction predict_countercurrent(const HelmholtzModel& model, const Observation& row, const Prediction* prior,
    std::chrono::steady_clock::time_point deadline) {
    const auto& linked = *row.countercurrent;
    const auto count = linked.stages.size(), components = model.parameters().component_count();
    auto center = std::make_shared<Prediction::CountercurrentCenter>();
    center->declaration = linked;
    center->compiled.resize(count);
    center->solved.resize(count);
    Prediction result;
    result.countercurrent = center;
    result.unit = "mol/m^3";
    const DriverLimits limits{std::numeric_limits<std::size_t>::max(), deadline};
    const auto solve_stage = [&](std::size_t i, const std::vector<double>& feed) {
        const auto label = "countercurrent stage " + std::to_string(i + 1) + ": ";
        try {
            auto problem = linked.stages[i];
            problem.feed.values = feed;
            limits.check();
            auto compiled = equilibrium::compile_problem(model, problem);
            auto solved = equilibrium::try_solve_compiled(compiled, center->solved[i], nullptr, &limits);
            core::retain_first(result.first_numerical_failure, solved.first_numerical_failure);
            if (solved.failure) std::rethrow_exception(solved.failure);
            center->solved[i] = std::move(solved);
            const auto& state = *center->solved[i];
            if (state.success && state.has_state() && state.phase_count == 2 && state.topology_event == equilibrium::TopologyEvent::None
                && state.amounts[0] > 0.0 && state.amounts[1] > 0.0) {
                center->compiled[i] = std::move(compiled);
                return true;
            }
            result.status = state.topology_event == equilibrium::TopologyEvent::None
                ? ObservationStatus::CentralSolveUnavailable : ObservationStatus::TopologyEvent;
            result.message = label + state.solver_status + ": " + state.message;
            result.refusal_convergence = equilibrium::solve_refusal(state);
        } catch (const std::exception& failure) {
            const bool runtime = dynamic_cast<const std::runtime_error*>(&failure);
            if (!runtime && !dynamic_cast<const std::invalid_argument*>(&failure) && !dynamic_cast<const std::domain_error*>(&failure)) throw;
            result = unavailable_solve(std::move(result), failure,
                runtime ? ObservationStatus::CentralSolveUnavailable : ObservationStatus::InadmissibleTrial);
            result.message = label + result.message;
        }
        result.refused_operation = Operation::central_solve;
        if (!result.refusal_convergence) result.refusal_convergence = core::refusal(result.message);
        limits.retain_denial(*result.refusal_convergence);
        core::retain_first(result.first_numerical_failure, *result.refusal_convergence);
        return false;
    };
    if (prior && prior->status == ObservationStatus::Available && prior->countercurrent
        && prior->countercurrent->solved.size() == count)
        center->solved = prior->countercurrent->solved;
    else if (count > 1)
        for (std::size_t i = 0; i < count; ++i)
            if (!solve_stage(i, linked.stages[i].feed.values)) return result;
    const auto linked_feed = [&](std::size_t i) {
        auto feed = linked.fixed_feeds[i];
        countercurrent_links(linked, i, [&](std::size_t from, std::size_t phase, const auto& map) {
            for (auto j : linked.stages[from].phases[phase].support) {
                const double amount = stage_amount(*center->solved[from], phase, j, components);
                for (std::size_t k = 0; k < components; ++k) feed[k] += map[j][k] * amount;
            }
        });
        return feed;
    };
    core::Convergence closure;
    auto criterion = policy::COUNTERCURRENT_LINK_TOLERANCE;
    criterion.value = linked.link_tolerance;
    closure.criterion = std::make_shared<const policy::Tolerance>(criterion);
    std::size_t worst_stage = 0;
    for (std::size_t sweep = 0; sweep < linked.max_sweeps; ++sweep) {
        for (std::size_t i = 0; i < count; ++i)
            if (!solve_stage(i, linked_feed(i))) return result;
        closure.iterations = sweep + 1;
        closure.residual = 0.0;
        for (std::size_t i = 0; i < count; ++i) {
            const auto feed = linked_feed(i);
            for (std::size_t j = 0; j < components; ++j) {
                const double discrepancy = std::abs(feed[j] - center->compiled[i]->n_feed[j]);
                const double error = std::isfinite(discrepancy) ? discrepancy : INFINITY;
                if (error > closure.residual) { closure.residual = error; worst_stage = i; }
            }
        }
        closure.stop = core::classify(closure.residual, criterion, {}, {}, closure.iterations == linked.max_sweeps);
        if (closure.stop == core::Stop::converged) {
            result.convergence = closure;
            result.requested_tolerance_met = true;
            finish(result, row, stage_amount(*center->solved.back(), 0, row.species[0], components) / linked.volume_m3);
            return result;
        }
        if (closure.stop == core::Stop::nonfinite) break;
    }
    result.message = closure.cause = "countercurrent stage " + std::to_string(worst_stage + 1)
        + (closure.stop == core::Stop::nonfinite ? ": nonfinite feed link discrepancy"
                                                 : ": feed links exceed the declared tolerance");
    if (closure.stop == core::Stop::budget_exhausted) closure.limit = core::WorkLimit::iterations;
    result.refusal_convergence = result.convergence = closure;
    result.requested_tolerance_met = false;
    result.status = ObservationStatus::CentralSolveUnavailable;
    result.refused_operation = Operation::central_solve;
    core::retain_first(result.first_numerical_failure, closure);
    return result;
}

Prediction predict_validated(const HelmholtzModel& model, const Observation& observation,
    std::shared_ptr<const equilibrium::PreparedSuppliedTrials> supplied, const Prediction* start,
    const equilibrium::EquilibriumWorkLimits* limits, std::vector<std::string> component_ids) {
    using Clock = std::chrono::steady_clock;
    const auto kind = observation.kind;
    const bool restartable = kind == ObservationKind::EquilibriumPressure
        || (kind == ObservationKind::PartialPressure && observation.problem.pressure.free)
        || kind == ObservationKind::EquilibriumIsobaricHeatCapacity || kind == ObservationKind::SaturationCappedAdditionEnthalpy;
    if ((start || limits) && !restartable) throw std::invalid_argument("prediction kind does not accept a start or work limits");
    if (supplied && observation.kind != ObservationKind::Stability)
        throw std::invalid_argument("supplied stability trials require a stability observation");
    std::optional<equilibrium::DriverLimits> work;
    if (limits) {
        if (limits->attempts || limits->attempt_seconds) throw std::invalid_argument("prediction does not read attempts or attempt_seconds");
        auto deadline = Clock::time_point::max();
        const auto now = Clock::now();
        if (limits->seconds) {
            if (!std::isfinite(*limits->seconds) || *limits->seconds < 0.0)
                throw std::invalid_argument("work seconds must be finite and nonnegative");
            if (*limits->seconds < std::chrono::duration<double>(deadline - now).count())
                deadline = now + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(*limits->seconds));
        }
        work = equilibrium::DriverLimits{limits->iterations.value_or(std::numeric_limits<std::size_t>::max()), deadline};
        if (limits->attempt_iterations) {
            if (*limits->attempt_iterations > static_cast<std::size_t>(std::numeric_limits<int>::max()))
                throw std::invalid_argument("attempt_iterations exceeds the Ipopt option range");
            work->attempt_iterations = *limits->attempt_iterations;
        }
    }
    Prediction result;
    try {
        validate(observation, model);
        if (start && start->status != ObservationStatus::Available) throw std::invalid_argument("start: unavailable prediction");
        if (start && !start->solved) throw std::invalid_argument("start: prediction carries no solved state (worker replies omit it)");
        if (start && start->component_ids != component_ids) throw std::invalid_argument("start: component order differs");
        result = predict(model, observation, {}, {}, nullptr, nullptr, nullptr, false,
            Clock::time_point::max(), {}, true, start, work ? &*work : nullptr);
    } catch (const std::domain_error& failure) {
        result = unavailable_solve({}, failure);
        result.refused_operation = Operation::declaration;
    }
    if (restartable) {
        result.component_ids = std::move(component_ids);
        if (result.status != ObservationStatus::Available) {
            if (!result.refused_operation) result.refused_operation = result.status == ObservationStatus::ThermochemistryUnavailable
                ? Operation::thermochemistry : Operation::observation_form;
            if (!result.refusal_convergence) result.refusal_convergence = core::refusal(result.message);
        }
    }
    if (supplied) {
        result.supplied_stability = std::make_shared<equilibrium::StabilityReport>();
        auto& report = *result.supplied_stability;
        if (!result.solved) report.message = result.message;
        else std::tie(report, result.supplied_available) = equilibrium::supplied_trial_measure(
            *result.compiled, *result.solved, supplied, observation.stability_options.standard_uncertainty_over_rt);
    }
    return result;
}

static bool admits_solved_prediction(const HelmholtzModel& model, const Observation& observation, const Prediction& result) {
    if (!result.solved || !result.solved->has_state() || result.solved->model_identity != model.identity() || !result.compiled
        || result.compiled->model != &model || !result.solved_request || result.solved_request != result.compiled->source_request()
        || !equilibrium::same_result_origin(*result.compiled, *result.solved)
        || !result.compiled->source_compiled_as(*result.solved->declaration)) return false;
    if (observation.kind != ObservationKind::Stability || !observation.pressure_reference)
        return equilibrium::same_solved_problem(*result.solved_request, observation.problem);
    const auto& reference = result.pressure_reference;
    if (!reference || !reference->value || !reference->solved_request
        || !core::bitwise_equal(result.reference_pressure_ratio, observation.pressure_ratio)
        || !equilibrium::same_problem_state(*reference->solved_request, *observation.pressure_reference)) return false;
    auto effective = observation.problem;
    effective.pressure.value = observation.pressure_ratio * *reference->value;
    return equilibrium::same_solved_problem(*result.solved_request, effective);
}

static std::optional<double> row_density(const HelmholtzModel& model, const Observation& row, const std::optional<State>& state) {
    if (state && state->closed_at(model.identity(), row.temperature, row.pressure, row.composition)
        && state->requested_density_branch == row.branch) return state->molar_density;
    return {};
}

Prediction ObservationPredictor::run(
    const HelmholtzModel& model, const Observation& observation,
    const std::optional<equilibrium::EquilibriumResult>& start,
    std::optional<equilibrium::CompiledSystem> prepared, ReferenceCache* references,
    const Prediction* previous, const HelmholtzModel* previous_model, bool same_parameters,
    std::chrono::steady_clock::time_point deadline, const std::vector<const Observation*>& admission, bool recover_bubble,
    const Prediction* earlier, const equilibrium::DriverLimits* limits
) {
    if (references) references->bind(model);
    if (observation.countercurrent) return predict_countercurrent(model, observation, previous, deadline);
    core::Scope density_scope("fit_density_anchor");
    const auto prior = [&](const State* old, const auto& x, const auto& old_x, DensityBranch branch) -> std::optional<double> {
        if (!old || !previous_model || !(model.solver_options() == previous_model->solver_options()) || !core::bitwise_equal(x, old_x) || branch == DensityBranch::Unspecified
            || !properties::regular_density(old->molar_density, old->pressure_density_derivative, old->density_convergence)) return std::nullopt;
        if (!same_parameters) {
            const auto witness = old->density_loop.outer(branch);
            const double w = policy::DENSITY_ANCHOR_LOG_WINDOW.value;
            const double lower = observation.pressure / (GAS_CONSTANT_J_PER_MOL_K * observation.temperature)
                * policy::DENSITY_LOWER_FRACTION.value;
            const double upper = model.molar_density_upper_bound(observation.temperature, x) * policy::DENSITY_UPPER_FRACTION.value;
            if (!witness || !std::isfinite(*witness) || !(*witness > lower && *witness < upper)
                || !(branch == DensityBranch::Liquid ? old->molar_density * std::exp(-w) > *witness
                                                     : old->molar_density * std::exp(w) < *witness)) return std::nullopt;
            try {
                const double slope = model.state(observation.temperature, *witness, x).pressure_density_derivative;
                density_scope.probe("witness", {*witness, slope});
                if (!std::isfinite(slope) || !(slope < 0.0)) return std::nullopt;
            } catch (const std::runtime_error& error) {
                density_scope.probe("witness_ineligible", {*witness}, 0, error.what());
                return std::nullopt;
            }
        }
        density_scope.probe("eligible", old->molar_density);
        return old->molar_density;
    };
    const auto accepted = [&](State& state, const State* old, std::optional<double> anchor) {
        if (!anchor || state.stable_root_count) return;  // An external anchor was retried cold.
        state.density_loop = old->density_loop;
        density_scope.probe("accepted", state.molar_density);
    };
    const auto close = [&](const auto& x, const State* old) {
        const auto anchor = prior(old, x, x, observation.branch);
        auto state = properties::close_density(model, observation.temperature, observation.pressure, x, observation.branch, anchor);
        accepted(state, old, anchor);
        return state;
    };
    if (electrolyte_observation(observation.kind)) {
        Prediction result;
        const auto refuse = [&](Prediction failure) {
            failure.electrolyte_center = std::make_shared<const Prediction::ElectrolyteCenter>(model, observation,
                ElectrolyteRefusal{failure.status, failure.message, failure.convergence, failure.refusal_convergence, failure.first_numerical_failure});
            return failure;
        };
        result.solver_options = observation.problem.solver_options.resolved(model.solver_options());
        try {
            if (observation.kind == ObservationKind::BulkRelativePermittivity) {
                result.state = close(observation.composition, previous && previous->state ? &*previous->state : nullptr);
                if (!observation.reference_composition.empty()) result.reference_state = close(observation.reference_composition,
                    previous && previous->reference_state ? &*previous->reference_state : nullptr);
            } else if (observation.kind == ObservationKind::MixtureOsmoticCoefficient) {
                std::vector<double> water(observation.composition.size(), 0.0);
                for (std::size_t i = 0; i < water.size(); ++i)
                    if (observation.composition[i] > 0.0 && model.parameters().charge_number[i] == 0) water[i] = 1.0;
                const State* pure = previous && previous->reference && previous->reference->pure_solvent_state ? &*previous->reference->pure_solvent_state : nullptr;
                const auto anchor = prior(pure, water, water, DensityBranch::Liquid);
                result.reference = solvent_reference(model, observation.temperature, observation.pressure, water, anchor);
                if (result.reference->pure_solvent_state) accepted(*result.reference->pure_solvent_state, pure, anchor);
                auto activity = solvent_activity(model, observation.temperature, observation.pressure, observation.composition, *result.reference,
                    close(observation.composition, previous && previous->activity ? &previous->activity->state : nullptr));
                if (!activity.solvent_activity) {
                    result.status = ObservationStatus::ReferenceUnavailable; result.message = activity.cause;
                    core::retain_failure(result.first_numerical_failure, activity.cause, "prediction"); return refuse(std::move(result));
                }
                result.activity.emplace();
                result.activity->state = std::move(activity.state);
                result.activity->osmotic_coefficient = activity.osmotic_coefficient;
                for (const auto& column : activity.osmotic_parameter_derivative) result.activity->osmotic_parameter_derivative.push_back(column.value_or(NAN));
            } else {
                ReferenceCache local;
                auto& cache = (references ? *references : local).infinite_dilution;
                const auto reference = [&](const auto& x, const InfiniteDilutionReference* old) {
                    auto key = observation;
                    key.finite_solute_molalities.reset();
                    key.composition = x; key.molality = 0.0; key.reference_composition.clear();
                    for (const auto& entry : cache)
                        if (same_electrolyte_inputs(key, entry.first)) return entry.second;
                    const State* solvent = old && old->solvent_state ? &*old->solvent_state : nullptr;
                    const auto anchor = prior(solvent, x, x, DensityBranch::Liquid);
                    auto value = infinite_dilution_reference(model, key.temperature, key.pressure, x,
                        key.ion_indices, key.stoichiometry, anchor);
                    accepted(*value.solvent_state, solvent, anchor);
                    cache.emplace_back(key, value);
                    return value;
                };
                result.reference = reference(observation.composition, previous && previous->reference ? &*previous->reference : nullptr);
                if (observation.kind == ObservationKind::TransferGibbsEnergy) result.second_reference = reference(observation.reference_composition,
                    previous && previous->second_reference ? &*previous->second_reference : nullptr);
                if (formula_activity(observation.kind) && observation.molality > 0.0) {
                    const auto x = formula_composition(observation.composition, model.parameters(), observation.ion_indices, observation.stoichiometry, observation.molality, observation.finite_solute_molalities);
                    const auto old_x = previous_model ? formula_composition(observation.composition, previous_model->parameters(),
                        observation.ion_indices, observation.stoichiometry, observation.molality, observation.finite_solute_molalities) : x;
                    const State* old = previous && previous->activity ? &previous->activity->state : nullptr;
                    const auto anchor = prior(old, x, old_x, DensityBranch::Liquid);
                    result.activity = electrolyte_activity(model, observation.temperature, observation.pressure,
                        observation.composition, observation.ion_indices, observation.stoichiometry, observation.molality, *result.reference, anchor, observation.finite_solute_molalities);
                    accepted(result.activity->state, old, anchor);
                }
            }
            result.electrolyte_center = std::make_shared<const Prediction::ElectrolyteCenter>(model, observation,
                ElectrolyteOperands{result.state, result.reference_state, result.reference, result.second_reference, result.activity});
            project_prediction(model, observation, result);
        } catch (const std::bad_alloc&) {
            throw;
        } catch (const std::exception& error) {
            return refuse(unavailable_solve(std::move(result), error, observation.kind == ObservationKind::BulkRelativePermittivity
                ? ObservationStatus::DensityUnavailable : ObservationStatus::ReferenceUnavailable, "prediction"));
        }
        return result;
    }
    if (prepared) {
        auto request = observation.problem;
        request.solver_options = request.solver_options.resolved(model.solver_options());
        if (prepared->eos_identity != model.identity() || !equilibrium::same_problem_state(prepared->problem, request)
            || !prepared->source_compiled_as(prepared->declaration()))
            prepared.reset();
    }
    if (observation.kind == ObservationKind::SaturationCappedAdditionEnthalpy) {
        validate(observation, model, prepared ? &*prepared : nullptr);
        const auto initial = equilibrium::compile_problem(model, observation.problem);
        if (earlier) {
            if (auto reason = equilibrium::start_difference(earlier->solved, initial); !reason.empty())
                throw std::invalid_argument("start: " + reason);
            if (!earlier->saturation) throw std::invalid_argument("start: loading search unavailable");
        }
        equilibrium::AffineLoading affine{initial.n_feed, observation.composition,
            observation.loading_bounds[0], observation.loading_bounds[1], 0, observation.pressure};
        for (auto& value : affine.direction) value *= observation.basis_amount;
        auto work = recovery_work(limits);
        if (work) work->attempt_cap = policy::EQUILIBRIUM_RECOVERY_WORK.value;
        auto search = std::make_shared<equilibrium::SaturationSearch>(equilibrium::search_loading(
            model, observation.final_problem, affine, observation.loading_grid, work ? &*work : nullptr,
            deadline, observation.loading_cap, earlier ? earlier->saturation.get() : nullptr));
        if (work) charge_recovery(*limits, *work);
        Prediction seed; seed.saturation = search; seed.first_numerical_failure = search->first_numerical_failure;
        if (!search->complete || !search->causes.empty()) {
            seed.status = ObservationStatus::CentralSolveUnavailable;
            seed.refusal_convergence = search->refusal_convergence; seed.refused_operation = search->refused_operation;
            for (const auto& cause : search->causes) seed.message += "saturation:" + cause + ";";
            return seed;
        }
        seed.endpoint_loading = observation.loading_cap;
        seed.cap_branch = "source_cap";
        if (search->accepted) {
            const auto& state = search->candidates[*search->accepted].state;
            const auto compiled = equilibrium::compile_problem(model, *state.declaration);
            seed.saturation_loading = state.coordinates[compiled.loading_column()];
            if (*seed.saturation_loading <= observation.loading_cap) {
                seed.endpoint_loading = seed.saturation_loading;
                seed.cap_branch = *seed.saturation_loading == observation.loading_cap ? "switch" : "saturation_cap";
            }
        }
        seed.added_amount = observation.basis_amount * *seed.endpoint_loading;
        auto fixed = observation; fixed.kind = ObservationKind::AdditionEnthalpy; fixed.feed_amount = *seed.added_amount;
        fixed.final_problem = observation.problem; fixed.final_problem.feed.kind = equilibrium::FeedKind::Amounts;
        fixed.final_problem.feed.values = initial.n_feed;
        for (std::size_t i = 0; i < observation.composition.size(); ++i) fixed.final_problem.feed.values[i] += fixed.feed_amount * fixed.composition[i];
        auto result = ObservationPredictor{&seed}.run(model, fixed, earlier ? earlier->solved : start, std::move(prepared), references, nullptr,
            nullptr, false, deadline, {}, false, earlier, limits);
        result.saturation = search; result.saturation_loading = seed.saturation_loading;
        result.endpoint_loading = seed.endpoint_loading; result.added_amount = seed.added_amount; result.cap_branch = seed.cap_branch;
        core::retain_first(result.first_numerical_failure, seed.first_numerical_failure, true);
        return result;
    }
    if (observation.kind == ObservationKind::AdditionEnthalpy) {
        auto item = observation;
        select_heat_endpoint(item, Endpoint::Initial);
        std::optional<equilibrium::CompiledSystem> final_prepared;
        if (!admission.empty()) {
            if (!prepared) prepared = equilibrium::compile_problem(model, observation.problem);
            final_prepared = equilibrium::compile_problem(model, observation.final_problem);
            for (const auto* row : admission) validate_compiled(*row, model, &*prepared, &*final_prepared);
        }
        const auto endpoint = [&](bool feed, std::shared_ptr<const char>& identity) {
            const bool share = references && !capped_seed && (feed || !start || references->previous_initial);
            const auto seed = !feed && start && share ? references->previous_initial : nullptr;
            if (share) for (const auto& e : references->heat)
                if (e.feed == feed && e.start == seed && same_heat_endpoint(e.row, item, feed)
                    && e.center.status == ObservationStatus::Available && e.center.value.has_value()) {
                    identity = e.identity;
                    return e.center;
                }
            auto value = feed ? predict(model, item) : predict(model, item, start, std::move(prepared),
                nullptr, nullptr, nullptr, false, deadline, {}, false, nullptr, limits);
            if (share && value.status == ObservationStatus::Available) {
                identity = std::make_shared<const char>();
                references->heat.push_back({feed, item, identity, seed, value, {}});
            }
            return value;
        };
        std::shared_ptr<const char> initial_identity;
        auto initial = endpoint(false, initial_identity);
        initial.initial_heat_endpoint = std::move(initial_identity);
        if (heat_refused(initial, Endpoint::Initial, initial.first_numerical_failure)) return initial;
        select_heat_endpoint(item, Endpoint::Final);
        auto compiled = final_prepared ? std::move(*final_prepared) : equilibrium::compile_problem(model, item.problem);
        const auto& a = initial.compiled->problem.phases;
        const auto& b = compiled.problem.phases;
        const bool compatible = a.size() == b.size() && std::equal(a.begin(), a.end(), b.begin(),
            [](const auto& x, const auto& y) { return x.kind == y.kind && x.support == y.support; });
        Prediction final;
        if (capped_seed && capped_seed->cap_branch != "source_cap") {
            final.solved = capped_seed->saturation->candidates[*capped_seed->saturation->accepted].state;
            final.compiled = equilibrium::compile_problem(model, *final.solved->declaration);
            final.solved_request = final.compiled->source_request();
            auto saturated = item; saturated.problem = *final.solved_request;
            project_prediction(model, saturated, final);
        } else {
            const auto seed = earlier && equilibrium::start_difference(earlier->final_solved, compiled).empty()
                ? earlier->final_solved : (compatible ? initial.solved : std::nullopt);
            final = predict(model, item, seed, std::move(compiled),
                nullptr, nullptr, nullptr, false, deadline, {}, false, nullptr, limits);
        }
        if (heat_refused(final, Endpoint::Final, initial.first_numerical_failure)) return final;
        select_heat_endpoint(item, Endpoint::Feed);
        auto feed = endpoint(true, initial.feed_heat_endpoint);
        if (heat_refused(feed, Endpoint::Feed, initial.first_numerical_failure)) return feed;
        initial.enthalpy_difference = *final.value - *initial.value;
        finish(initial, observation, *initial.enthalpy_difference / observation.feed_amount - *feed.value);
        initial.unit = "J/mol";
        initial.final_caloric_center = std::move(final.caloric_center);
        initial.final_solved = std::move(final.solved); initial.final_compiled = std::move(final.compiled);
        initial.final_solved_request = std::move(final.solved_request);
        return initial;
    }
    Prediction result;
    result.solver_options = observation.problem.solver_options.resolved(model.solver_options());
    result.compiled = std::move(prepared);
    const auto& parameters = model.parameters();
    if (pressure_closed(observation.kind)) {
        result.unit = observation.kind == ObservationKind::FeedEnthalpy ? "J/mol"
            : observation.kind == ObservationKind::IsobaricHeatCapacity ? "J/(mol K)"
            : observation.mass_basis ? "kg/m^3" : "mol/m^3";
        State state;
        try {
            state = close(observation.composition, previous && previous->state ? &*previous->state : nullptr);
        } catch (const std::runtime_error& failure) {
            result.refused_operation = Operation::density_closure;
            return unavailable_solve(std::move(result), failure, ObservationStatus::DensityUnavailable, "prediction density");
        }
        result.convergence = state.density_convergence;
        core::retain_first(result.first_numerical_failure, state.first_numerical_failure);
        result.branch = state.density_branch;
        result.stable_root_count = state.stable_root_count;
        std::optional<double> caloric = state.total_isobaric_heat_capacity;
        auto thermal_status = state.thermochemistry_status;
        if (observation.kind == ObservationKind::FeedEnthalpy) {
            ThermochemistryRecord record;
            std::vector<double> support;
            if (model.thermochemistry()) {
                record.standard_pressure = model.thermochemistry()->standard_pressure;
                for (std::size_t i = 0; i < observation.composition.size(); ++i) if (observation.composition[i] > 0.0) {
                    support.push_back(observation.composition[i]);
                    record.component_intervals.push_back(model.thermochemistry()->component_intervals[i]);
                }
                const auto ideal = evaluate_ideal_properties(record, observation.temperature, state.molar_density, support);
                caloric = ideal.value ? std::optional<double>(ideal.value->enthalpy + state.residual_enthalpy) : std::nullopt;
                thermal_status = ideal.status;
            } else { caloric.reset(); thermal_status = ThermochemistryStatus::MissingRecord; }
        }
        if (observation.kind != ObservationKind::Density && !caloric) {
            result.status = ObservationStatus::ThermochemistryUnavailable;
            result.message = thermal_status == ThermochemistryStatus::MissingRecord ? "missing_record"
                : thermal_status == ThermochemistryStatus::OutsideInterval ? "outside_interval" : "nonfinite";
            return result;
        }
        bool missing_mass = false;
        const double mass = observation.mass_basis ? mean_molar_mass(parameters, observation.composition.data(), missing_mass) : 1.0;
        if (missing_mass) {
            result.status = ObservationStatus::MissingMolarMass;
        } else {
            finish(result, observation, caloric && observation.kind != ObservationKind::Density ? *caloric : state.molar_density * mass);
            result.state = std::move(state);
        }
        return result;
    }
    if (observation.kind == ObservationKind::LogEquilibriumConstant) {
        result.unit = "1";
        for (const auto& r : observation.problem.reactions) if (r.name == observation.reaction)
            finish(result, observation, r.correlation ? evaluate_reaction_properties(*r.correlation, observation.problem.temperature.value).ln_k : std::log(*r.equilibrium_constant));
        return result;
    }
    equilibrium::EquilibriumResult solved;
    std::optional<core::Convergence> recovery_refusal;
    auto operation = Operation::declaration;
    auto problem = observation.problem;
    try {
        if (observation.kind == ObservationKind::Stability && observation.pressure_reference) {
            auto reference = pressure_reference_row(observation);
            if (references) for (const auto& entry : references->pressures)
                if (same_state(reference, entry.first)) {
                    result.pressure_reference = std::make_shared<Prediction>(entry.second);
                    break;
                }
            if (result.pressure_reference && !admission.empty()) validate_compiled(reference, model, &*result.pressure_reference->compiled);
            if (!result.pressure_reference) {
                result.pressure_reference = std::make_shared<Prediction>(predict(model, reference, {}, {}, nullptr, nullptr, nullptr, false, deadline,
                    admission.empty() ? std::vector<const Observation*>{} : std::vector<const Observation*>{&reference}, recover_bubble));
                if (references && result.pressure_reference->value) references->pressures.emplace_back(reference, *result.pressure_reference);
            }
            if (!result.pressure_reference->value) {
                result.status = ObservationStatus::CentralSolveUnavailable;
                result.message = "pressure reference: " + result.pressure_reference->message;
                result.refusal_convergence = result.pressure_reference->refusal_convergence;
                core::retain_first(result.first_numerical_failure, result.pressure_reference->first_numerical_failure);
                core::retain_failure(result.first_numerical_failure, result.message, "prediction solve"); return result;
            }
            result.reference_pressure_ratio = observation.pressure_ratio;
            problem.pressure.value = result.reference_pressure_ratio * *result.pressure_reference->value;
            result.compiled.reset();
        }
        if (!result.compiled) result.compiled = equilibrium::compile_problem(model, problem);
        for (const auto* row : admission) validate_compiled(*row, model, &*result.compiled);
        if (earlier)
            if (auto reason = equilibrium::start_difference(earlier->solved, *result.compiled); !reason.empty())
                throw std::invalid_argument("start: " + reason);
        operation = Operation::central_solve;
        solved = equilibrium::try_solve_compiled(*result.compiled, earlier ? earlier->solved : start, nullptr, limits);
        if (solved.failure) std::rethrow_exception(solved.failure);
        if (!solved.success && !earlier && recover_bubble && observation.kind == ObservationKind::EquilibriumPressure && result.compiled->has_reaction) {
            auto work = recovery_work(limits);
            solved = equilibrium::recover_from_source(*result.compiled, std::move(solved), work ? &*work : nullptr, &recovery_refusal);
            if (work) charge_recovery(*limits, *work);
        }
    } catch (const std::exception& failure) {
        if (!dynamic_cast<const std::runtime_error*>(&failure) && !dynamic_cast<const std::domain_error*>(&failure)) throw;
        result = unavailable_solve(std::move(result), failure);
        result.refused_operation = operation;
        if (solved.limit_record) result.refusal_convergence = std::move(solved.limit_record);
        if (limits) {
            if (!result.refusal_convergence) result.refusal_convergence = core::refusal(result.message);
            limits->retain_denial(*result.refusal_convergence);
        }
        return result;
    }
    result.convergence = solved.convergence;
    core::retain_first(result.first_numerical_failure, solved.first_numerical_failure);
    if (!solved.success) core::retain_first(result.first_numerical_failure, solved.convergence);
    result.requested_tolerance_met = solved.requested_tolerance_met;
    result.message = solved.solver_status + ": " + solved.message;
    const bool topology_event = solved.topology_event != equilibrium::TopologyEvent::None;
    if (topology_event || !solved.success || !solved.has_state()) {
        result.refused_operation = recovery_refusal ? Operation::source_recovery : operation;
        result.refusal_convergence = recovery_refusal.value_or(equilibrium::solve_refusal(solved));
        if (limits) limits->retain_denial(*result.refusal_convergence);
        result.status = topology_event ? ObservationStatus::TopologyEvent : ObservationStatus::CentralSolveUnavailable;
        if (!topology_event && recover_bubble && observation.kind == ObservationKind::EquilibriumPressure)
            result.solved = std::move(solved);
        return result;
    }
    // A declared free solid absent at the solved state is a phase-set change, never a fit value.
    for (std::size_t s = 0; s < observation.problem.solids.size(); ++s)
        if (observation.problem.solids[s].amount.kind == equilibrium::AmountKind::Free && !(solved.solid_amounts.at(s) > 0.0)) {
            result.status = ObservationStatus::TopologyEvent;
            result.refused_operation = operation;
            result.refusal_convergence = solved.convergence;
            result.message = "solid " + observation.problem.solids[s].name + " is absent at the solved state";
            return result;
        }
    result.solved = std::move(solved);
    result.solved_request = result.compiled->source_request();
    project_prediction(model, observation, result);
    return result;
}

Prediction predict(
    const HelmholtzModel& model, const Observation& observation,
    const std::optional<equilibrium::EquilibriumResult>& start,
    std::optional<equilibrium::CompiledSystem> prepared, ReferenceCache* references,
    const Prediction* previous, const HelmholtzModel* previous_model, bool same_parameters,
    std::chrono::steady_clock::time_point deadline, const std::vector<const Observation*>& admission, bool recover_bubble,
    const Prediction* earlier, const equilibrium::DriverLimits* limits
) {
    return ObservationPredictor{}.run(model, observation, start, std::move(prepared), references, previous, previous_model, same_parameters,
        deadline, admission, recover_bubble, earlier, limits);
}

static void project_electrolyte(const Observation& observation, const ElectrolyteOutcome* outcome, Prediction& result) {
    result.value.reset();
    result.residual.reset();
    if (!outcome) {
        result.status = ObservationStatus::CentralSolveUnavailable;
        result.message = "electrolyte prediction model or observation mismatch";
        return;
    }
    if (const auto* refusal = std::get_if<ElectrolyteRefusal>(outcome)) {
        result.status = refusal->status;
        result.message = refusal->message;
        result.convergence = refusal->convergence;
        result.refusal_convergence = refusal->refusal;
        result.first_numerical_failure = refusal->first_failure;
        return;
    }
    const auto& operands = std::get<ElectrolyteOperands>(*outcome);
    double value = 0.0;
    result.message.clear();
    result.unit = "1";
    switch (observation.kind) {
    case ObservationKind::BulkRelativePermittivity:
        value = operands.state->bulk_relative_permittivity;
        if (operands.reference_state) value /= operands.reference_state->bulk_relative_permittivity;
        break;
    case ObservationKind::MeanIonicActivityCoefficient: value = observation.molality == 0.0 ? 1.0 : operands.activity->mean_ionic_molality_scale; break;
    case ObservationKind::OsmoticCoefficient:
    case ObservationKind::MixtureOsmoticCoefficient:
        if (!operands.activity->osmotic_coefficient || !std::holds_alternative<double>(*operands.activity->osmotic_coefficient)) {
            result.status = ObservationStatus::ActionUnavailable; result.message = "osmotic precision floor or missing pure solvent"; return;
        }
        value = std::get<double>(*operands.activity->osmotic_coefficient); break;
    default:
        result.unit = "J/mol";
        const auto ion = observation.species[0] == observation.ion_indices[0] ? 0 : 1;
        value = GAS_CONSTANT_J_PER_MOL_K * observation.temperature * (operands.reference->log_fugacity[ion]
            - (operands.second_reference ? operands.second_reference->log_fugacity[ion] : 0.0));
    }
    finish(result, observation, value);
}

static bool project_solvent_reference(const HelmholtzModel& model, const equilibrium::EquilibriumResult& solved,
    std::size_t solvent, Prediction& result) {
    std::vector<double> pure(model.parameters().component_count(), 0.0);
    pure[solvent] = 1.0;
    if (!result.reference || result.reference->model != model.identity()
        || !core::bitwise_equal(result.reference->temperature, *solved.temperature)
        || !core::bitwise_equal(result.reference->pressure, *solved.pressure)
        || !core::bitwise_equal(result.reference->solvent_fractions, pure))
        result.reference = solvent_reference(model, *solved.temperature, *solved.pressure, pure);
    const auto& reference = *result.reference;
    if (reference.pure_solvent_state)
        core::retain_first(result.first_numerical_failure, reference.pure_solvent_state->first_numerical_failure);
    if (reference.solvent_status == PropertyActionStatus::Available && reference.pure_solvent_state) return true;
    result.status = ObservationStatus::ReferenceUnavailable;
    result.message = reference.solvent_cause;
    result.refusal_convergence = reference.solvent_convergence;
    core::retain_first(result.first_numerical_failure, reference.solvent_convergence);
    return false;
}

static double activity_log_scale(const Observation& observation) {
    return observation.negative_log10 ? -1.0 / std::log(10.0) : 1.0;
}

enum class ProjectionRule { Sum, Product, Ratio, Fraction };

struct ProjectionOperand {
    SolvedStateObservable observable;
    double center;
    double weight = 1.0;
    std::size_t slot = 0;
};

struct SolvedProjection {
    const char* unit = "1";
    ProjectionRule rule = ProjectionRule::Sum;
    std::vector<ProjectionOperand> operands;
    std::size_t split = 0;  // first term of the second sum, or numerator index for a phase fraction
    bool missing_mass = false;

    template <typename Column>
    std::array<double, 2> sums(Column column) const {
        std::array<double, 2> result{};
        for (std::size_t i = 0; i < operands.size(); ++i) {
            const auto group = (rule == ProjectionRule::Product || rule == ProjectionRule::Ratio) && i >= split;
            const double term = column(i) * operands[i].weight;
            result[group] += term;
            if (rule == ProjectionRule::Fraction && i == split) result[1] = term;
        }
        if (rule == ProjectionRule::Fraction) std::swap(result[0], result[1]);
        return result;
    }

    std::array<double, 2> centers() const {
        return sums([&](std::size_t i) { return operands[i].center; });
    }

    double value() const {
        const auto [a, b] = centers();
        if (rule == ProjectionRule::Product) return a * b;
        if (rule == ProjectionRule::Ratio || rule == ProjectionRule::Fraction) return a / b;
        return a;
    }

    double action(const std::array<double, 2>& center, const std::vector<double>& column) const {
        const auto [da, db] = sums([&](std::size_t i) { return column[i]; });
        const auto [a, b] = center;
        if (rule == ProjectionRule::Product) return da * b + a * db;
        if (rule == ProjectionRule::Ratio || rule == ProjectionRule::Fraction) return (da * b - a * db) / (b * b);
        return da;
    }
};

static SolvedProjection solved_projection(const Observation& row, const equilibrium::EquilibriumResult& solved,
    const Parameters& parameters) {
    SolvedProjection projection;
    const auto phase = row.phase;
    const auto components = parameters.component_count();
    const auto fraction = [&](std::size_t p, std::size_t i) { return solved.mole_fractions[p * components + i]; };
    const auto add = [&](Kind kind, std::size_t p, double value, std::size_t i = 0, double weight = 1.0) {
        projection.operands.push_back({observable(kind, p, i), value, weight});
    };
    switch (row.kind) {
    case ObservationKind::EquilibriumPressure:
        projection.unit = "Pa";
        add(Kind::Pressure, 0, *solved.pressure);
        break;
    case ObservationKind::EquilibriumTemperature:
        projection.unit = "K";
        add(Kind::Temperature, 0, *solved.temperature);
        break;
    case ObservationKind::PhaseMoleFraction:
    case ObservationKind::PhaseConcentration:
    case ObservationKind::PartialPressure:
        for (const auto i : row.species) add(Kind::PhaseMoleFraction, phase, fraction(phase, i), i);
        if (row.kind != ObservationKind::PhaseMoleFraction) {
            const bool pressure = row.kind == ObservationKind::PartialPressure;
            projection.unit = pressure ? "Pa" : "mol/m^3";
            projection.rule = ProjectionRule::Product;
            projection.split = projection.operands.size();
            if (pressure) add(Kind::Pressure, 0, *solved.pressure);
            else add(Kind::PhaseMolarDensity, phase, solved.molar_densities[phase]);
        }
        break;
    case ObservationKind::PhaseDensity:
        projection.unit = row.mass_basis ? "kg/m^3" : "mol/m^3";
        add(Kind::PhaseMolarDensity, phase, solved.molar_densities[phase]);
        if (row.mass_basis) {
            projection.rule = ProjectionRule::Product;
            projection.split = 1;
            for (std::size_t i = 0; i < components; ++i) {
                const double x = fraction(phase, i);
                const double mass = parameters.molar_mass_kg_per_mol[i];
                if (x > 0.0 && !(mass > 0.0)) projection.missing_mass = true;
                add(Kind::PhaseMoleFraction, phase, x, i, mass);
            }
        }
        break;
    case ObservationKind::PhaseAmountRatio: {
        projection.rule = ProjectionRule::Ratio;
        const auto amounts = [&](std::size_t p, const auto& species) {
            for (const auto i : species)
                add(Kind::PhaseComponentAmount, p, solved.amounts[p] * fraction(p, i), i);
        };
        amounts(phase, row.species);
        projection.split = projection.operands.size();
        amounts(row.denominator_phase, row.denominator_species);
        break;
    }
    case ObservationKind::PhaseFraction:
        projection.rule = ProjectionRule::Fraction;
        projection.split = phase;
        for (std::size_t p = 0; p < solved.phase_count; ++p) add(Kind::PhaseAmount, p, solved.amounts[p]);
        break;
    case ObservationKind::SystemEnthalpy: add(Kind::SystemEnthalpy, 0, 0.0); break;
    case ObservationKind::EquilibriumIsobaricHeatCapacity: add(Kind::EquilibriumIsobaricHeatCapacity, 0, 0.0); break;
    case ObservationKind::PhaseSoluteActivity:
    case ObservationKind::PhaseSolventActivity:
        add(Kind::PhaseLogActivity, phase, 0.0, row.species[0]);
        break;
    case ObservationKind::PhaseBulkRelativePermittivity: add(Kind::PhaseBulkRelativePermittivity, phase, 0.0); break;
    case ObservationKind::AssociationSiteFraction:
        projection.operands.push_back({{Kind::AssociationSiteFraction, phase, 0, {}, row.site}, 0.0});
        break;
    default: break;
    }
    return projection;
}

static void project_solved(const HelmholtzModel& model, const Observation& observation, Prediction& result,
    const equilibrium::EquilibriumResult& solved, const equilibrium::CompiledSystem& compiled) {
    const auto& parameters = model.parameters();
    const auto components = parameters.component_count();
    const auto phase = observation.phase;
    const double* fractions = solved.mole_fractions.data() + phase * components;
    const auto held = [&](std::size_t p, const std::vector<std::size_t>& species) {
        if (std::count_if(solved.held_species.begin(), solved.held_species.end(), [&](const auto& cell) {
            return cell.phase == p && std::find(species.begin(), species.end(), cell.species) != species.end();
        }) != static_cast<std::ptrdiff_t>(species.size())) return false;
        result.status = ObservationStatus::HeldSpecies;
        result.message = "phase " + compiled.problem.phases[p].name + " holds species";
        for (const auto i : species) result.message += " " + std::to_string(i);
        return true;
    };
    const auto projection = solved_projection(observation, solved, parameters);
    const auto central_action = [&](bool caloric) {
        equilibrium::SolvedStateActionDirection zero;
        zero.feed_amounts_mol.resize(components);
        zero.active_parameters.resize(model.active_parameters().size());
        const auto& property = projection.operands.front().observable;
        return caloric && model.solver_options().nested_solve
            ? equilibrium::solved_state_first_actions(compiled, solved, {property}, {zero},
                &result.caloric_center).front().results.front()
            : equilibrium::solved_state_actions(compiled, solved, {{property}, {zero}}).results.front();
    };
    double value = 0.0;
    switch (observation.kind) {
    case ObservationKind::EquilibriumIsobaricHeatCapacity:
    case ObservationKind::SystemEnthalpy: {
        const auto entry = central_action(true);
        if (!entry.value) {
            result.status = entry.status == equilibrium::SolvedStateActionStatus::MissingThermochemistry
                || entry.status == equilibrium::SolvedStateActionStatus::OutsideInterval
                || entry.status == equilibrium::SolvedStateActionStatus::ReferenceUnavailable
                ? ObservationStatus::ThermochemistryUnavailable : ObservationStatus::ActionUnavailable;
            result.refused_operation = result.status == ObservationStatus::ActionUnavailable
                ? Operation::solved_state_action : Operation::thermochemistry;
            result.refusal_convergence = entry.refusal;
            result.message = std::string(equilibrium::solved_state_status_name(entry.status)) + ": " + entry.diagnostic_message.value_or("");
            return;
        }
        value = *entry.value;
        result.unit = entry.unit;
        break;
    }
    case ObservationKind::PhaseSolventActivity:
    case ObservationKind::PhaseSoluteActivity: {
        if (held(phase, observation.species)) return;
        const auto species = observation.species[0];
        const auto solvent = observation.solvent.value_or(species);
        if (!project_solvent_reference(model, solved, solvent, result)) return;
        const auto& reference = *result.reference;
        const auto entry = central_action(false);
        if (entry.property_diagnostics) core::retain_first(result.first_numerical_failure, entry.property_diagnostics->first_numerical_failure);
        if (!entry.value) {
            result.status = ObservationStatus::ActionUnavailable;
            result.message = entry.diagnostic_message.value_or("solved solvent log activity unavailable"); return;
        }
        if (observation.kind == ObservationKind::PhaseSoluteActivity) {
            std::vector<double> insertion(components, 0.0);
            insertion[species] = 1.0;
            const auto offset = reference_partial_from_state(model, *solved.temperature, reference.solvent_fractions,
                insertion, 0, 0, std::nullopt, *reference.pure_solvent_state, true);
            core::retain_first(result.first_numerical_failure, offset.diagnostics.first_numerical_failure);
            if (!offset.action) {
                result.status = ObservationStatus::ReferenceUnavailable;
                result.message = "infinite-dilution solute reference unavailable";
                result.refusal_convergence = offset.diagnostics.first_numerical_failure;
                return;
            }
            result.unit = "1";
            // EqID: reaction_activity_quotient, common molality with the 1 mol/kg standard.
            value = activity_log_scale(observation) * (*entry.value - *offset.action
                - std::log(parameters.molar_mass_kg_per_mol[solvent]));
            break;
        }
        if (!reference.pure_solvent_log_fugacity) {
            result.status = ObservationStatus::ReferenceUnavailable;
            result.message = "pure solvent log fugacity unavailable"; return;
        }
        value = std::exp(*entry.value - *reference.pure_solvent_log_fugacity
            - std::log(*solved.pressure / (GAS_CONSTANT_J_PER_MOL_K * *solved.temperature)));
        result.unit = "1";
        result.analytical_osmotic_coefficient.reset();
        result.analytical_osmotic_cause.clear();
        if (!(value > 0.0) || !std::isfinite(value)) {
            result.status = ObservationStatus::Nonfinite; result.message = "nonfinite or nonpositive solvent activity"; return;
        }
        if (observation.analytical_solute_molality > 0.0)
            result.analytical_osmotic_coefficient = -std::log(value)
                / (parameters.molar_mass_kg_per_mol[solvent] * observation.analytical_solute_molality);
        else result.analytical_osmotic_cause = "OsmoticUndefinedPureSolvent";
        break;
    }
    case ObservationKind::LogLinear:
        result.unit = "1";
        for (const auto& [coefficient, term] : observation.log_terms) {
            Prediction operand;
            project_solved(model, term, operand, solved, compiled);
            core::retain_first(result.first_numerical_failure, operand.first_numerical_failure);
            if (!operand.value) {
                result.status = operand.status;
                result.message = operand.message;
                result.refusal_convergence = operand.refusal_convergence;
                return;
            }
            if (!(*operand.value > 0.0)) {
                result.status = ObservationStatus::NonpositiveLogArgument;
                result.message = "log-linear term is nonpositive";
                return;
            }
            value += coefficient * std::log(*operand.value);
        }
        break;
    case ObservationKind::AssociationSiteFraction: {
        result.unit = projection.unit;
        try {
            const auto evaluated = equilibrium::phase_site_values(model, solved, phase);
            core::retain_first(result.first_numerical_failure, evaluated.first_numerical_failure);
            value = evaluated.site_fractions.at(*observation.site);
        } catch (const core::ConvergenceFailure& failure) {
            result = unavailable_solve(std::move(result), failure);
            return;
        }
        break;
    }
    case ObservationKind::PhaseBulkRelativePermittivity: {
        std::vector<std::vector<double>> composition;
        for (std::size_t i = 0; i < components; ++i) composition.push_back({fractions[i]});
        value = model.bulk_relative_permittivity_series({*solved.temperature}, {solved.molar_densities[phase]}, composition)[0];
        result.unit = "1";
        break;
    }
    case ObservationKind::PhaseMoleFraction:
    case ObservationKind::PhaseConcentration:
    case ObservationKind::PartialPressure:
    case ObservationKind::PhaseAmountRatio:
        if (held(phase, observation.species) || (observation.kind == ObservationKind::PhaseAmountRatio
            && held(observation.denominator_phase, observation.denominator_species))) return;
        [[fallthrough]];
    default:
        result.unit = projection.unit;
        value = projection.value();
        break;
    }
    if (projection.missing_mass) result.status = ObservationStatus::MissingMolarMass;
    else finish(result, observation, value);
}

void project_prediction(const HelmholtzModel& model, const Observation& observation, Prediction& result) {
    if (electrolyte_observation(observation.kind)) {
        project_electrolyte(observation, electrolyte_outcome(model, observation, result).get(), result);
        return;
    }
    if (pressure_closed(observation.kind) || observation.kind == ObservationKind::LogEquilibriumConstant
        || addition(observation.kind)) return;
    result.value.reset();
    result.residual.reset();
    if (!admits_solved_prediction(model, observation, result)) {
        result.stability.reset();
        result.reference.reset();
        result.caloric_center.reset();
        result.analytical_osmotic_coefficient.reset();
        result.status = ObservationStatus::CentralSolveUnavailable;
        result.message = "central solved state unavailable";
        return;
    }
    if (observation.kind == ObservationKind::Stability) {
        result.stability = std::make_shared<equilibrium::StabilityMeasure>(
            equilibrium::stability_measure(*result.compiled, *result.solved, observation.stability_options));
        for (auto& trial : result.stability->report.trials) {
            trial.optimizer.prepared_endpoint.reset();
            trial.optimizer.optimizer_state.reset();
        }
        result.unit = "1";
        if (!result.stability->available) {
            result.status = ObservationStatus::CentralSolveUnavailable; result.message = result.stability->cause; return; }
        finish(result, observation, *result.stability->value); return;
    }
    project_solved(model, observation, result, *result.solved, *result.compiled);
}

// Independent columns share the density closure and pressure-center coefficients.
static PredictionGradient pressure_gradient(
    const HelmholtzModel& model, const Observation& row, const Prediction& prediction,
    const std::vector<ObservationInputDirection>& inputs = {}, std::size_t reaction_columns = 0
) {
    if (prediction.status != ObservationStatus::Available)
        return {{}, prediction.status, prediction.message, {}, prediction.first_numerical_failure};
    const auto& parameters = model.parameters();
    const auto& active = model.active_parameters();
    const bool density = row.kind == ObservationKind::Density;
    const auto center = row_density(model, row, prediction.state);
    const auto anchor = row.branch != DensityBranch::Unspecified && center
        && properties::regular_density(*center, prediction.state->pressure_density_derivative,
            prediction.state->density_convergence) ? center : std::nullopt;
    bool missing_mass = false;
    const double mass = row.mass_basis ? mean_molar_mass(parameters, row.composition.data(), missing_mass) : 1.0;
    PredictionGradient gradient;
    std::vector<PressureActionDirection> directions;
    directions.reserve(std::max(active.size(), inputs.size()));
    for (const bool measured : {false, true}) {
        directions.clear();
        if (measured) {
            gradient.value.resize(active.size() + reaction_columns, 0.0);
            for (const auto& input : inputs)
                directions.push_back({input.state.temperature_k, input.state.pressure_pa, input.state.feed_amounts_mol, {}});
        } else {
            for (const auto& parameter : active)
                directions.push_back({0.0, 0.0, std::vector<double>(parameters.component_count()),
                    {{parameter.family, parameter.indices, 1.0}}});
        }
        if (directions.empty()) continue;
        core::Scope scope("fit_density_column");
        // Feed endpoints are never measured-input rows in the fitter. Preserve the group API's input observable.
        const std::vector<PropertyObservable> requested = density ? std::vector<PropertyObservable>{}
            : std::vector{!measured && row.kind == ObservationKind::FeedEnthalpy
                ? PropertyObservable::ResidualEnthalpy : PropertyObservable::TotalIsobaricHeatCapacity};
        const auto evaluate = [&](const std::vector<PressureActionDirection>& columns, std::optional<double> start) {
            return model.pressure_first_actions(row.temperature, row.pressure, row.composition, row.branch, requested, columns, start);
        };
        // An anchored closure can refuse before any other parameter column is needed.
        const bool probe = !measured && anchor && directions.size() > 1;
        auto batches = probe ? evaluate({directions.front()}, anchor) : evaluate(directions, measured ? center : anchor);
        const auto& first = batches.front();
        core::retain_first(gradient.first_numerical_failure, first.diagnostics.first_numerical_failure);
        if (!measured && anchor && !first.density_structure_refused) {
            const bool retry = first.density_status != PropertyActionStatus::Available || !first.molar_density
                || !properties::regular_density(*first.molar_density, first.diagnostics.pressure_density_derivative, first.density_convergence);
            if (retry) {
                if (first.density_convergence) scope.finish(*first.density_convergence);
                scope.probe("anchor_failure", {*anchor}, 0, first.density_status == PropertyActionStatus::Available
                    ? "target density regularity unavailable or exceeds w/100" : !first.density_message.empty() ? first.density_message.c_str()
                    : equilibrium::solved_state_status_name(equilibrium::solved_state_status(first.density_status)));
            }
            if (probe || retry) batches = evaluate(directions, retry ? std::nullopt : anchor);
        }
        for (std::size_t k = 0; k < batches.size(); ++k) {
            const auto& batch = batches[k];
            core::retain_first(gradient.first_numerical_failure, batch.diagnostics.first_numerical_failure);
            const auto status = batch.density_status != PropertyActionStatus::Available || density
                ? batch.density_status : batch.results.front().status;
            if (batch.density_structure_refused || status != PropertyActionStatus::Available) {
                if (measured || batch.density_status != PropertyActionStatus::Available || batch.density_structure_refused)
                    gradient.refusal_convergence = batch.density_convergence;
                gradient.message = measured ? "pressure input action: " + batch.density_message
                    : equilibrium::solved_state_status_name(equilibrium::solved_state_status(status));
                if (!measured && batch.density_status != PropertyActionStatus::Available && !batch.density_message.empty())
                    gradient.message += ": " + batch.density_message;
                gradient.value.clear();
                return gradient;
            }
            double value = (density ? batch.density_action.front() : *batch.results.front().action) * mass;
            if (measured && row.mass_basis) {
                const auto& composition = directions[k].composition;
                value += *batch.molar_density * std::inner_product(composition.begin(), composition.end(),
                    parameters.molar_mass_kg_per_mol.begin(), 0.0);
            }
            if (measured && !std::isfinite(value)) {
                gradient.value.clear();
                return gradient;
            }
            gradient.value.push_back(value);
        }
    }
    gradient.status = ObservationStatus::Available;
    return gradient;
}

PredictionGradient differentiate(
    const HelmholtzModel& model, const Observation& observation, const Prediction& prediction
) {
    if (electrolyte_observation(observation.kind)) {
        const auto outcome = electrolyte_outcome(model, observation, prediction);
        if (!outcome)
            return {{}, ObservationStatus::ActionUnavailable, "electrolyte prediction model or observation mismatch"};
        Prediction projection;
        project_electrolyte(observation, outcome.get(), projection);
        if (projection.status != ObservationStatus::Available)
            return {{}, projection.status, projection.message, {}, projection.first_numerical_failure, projection.refusal_convergence};
        const auto& operands = std::get<ElectrolyteOperands>(*outcome);
        PredictionGradient gradient;
        const auto width = model.active_parameters().size();
        for (std::size_t a = 0; a < width; ++a) {
            double value = 0.0;
            ResidualEnergyAction action;
            if (observation.kind == ObservationKind::BulkRelativePermittivity) {
                const auto column = [&](const State& state, const char* endpoint) {
                    const auto entry = a < state.permittivity_parameter_derivative.size()
                        ? state.permittivity_parameter_derivative[a] : std::optional<double>{};
                    if (a >= state.permittivity_parameter_derivative.size()) action.status = PropertyActionStatus::CentralPropertyUnavailable;
                    if (entry) return entry;
                    const auto field = "permittivity_parameter_derivative[" + std::to_string(a) + "]";
                    for (const auto& [name, cause] : state.unavailable_properties) if (name == field) action.status = cause;
                    if (gradient.message.empty()) gradient.message = std::string(endpoint) + ": " + field;
                    core::retain_first(action.diagnostics.first_numerical_failure, state.first_numerical_failure);
                    return entry;
                };
                const auto sample = column(*operands.state, "sample");
                const auto reference = operands.reference_state && sample ? column(*operands.reference_state, "reference") : std::optional(0.0);
                value = sample && reference ? operands.reference_state
                    ? (*sample - (operands.state->bulk_relative_permittivity / operands.reference_state->bulk_relative_permittivity) * *reference)
                        / operands.reference_state->bulk_relative_permittivity : *sample : NAN;
            } else if (observation.kind == ObservationKind::MeanIonicActivityCoefficient) {
                if (observation.molality > 0.0) {
                    action = operands.activity->mean_ionic_parameter_derivative.at(a);
                    value = action.action.value_or(NAN);
                }
            } else if (observation.kind == ObservationKind::OsmoticCoefficient || observation.kind == ObservationKind::MixtureOsmoticCoefficient)
                value = operands.activity->osmotic_parameter_derivative.at(a);
            else {
                const auto ion = observation.species[0] == observation.ion_indices[0] ? 0 : 1;
                const auto column = operands.reference->parameter_derivative.at(a)[ion];
                const auto ref = operands.second_reference ? operands.second_reference->parameter_derivative.at(a)[ion]
                    : ResidualEnergyAction{0.0, PropertyActionStatus::Available, {}};
                action = !column.action || !operands.second_reference ? column : ref;
                value = column.action && ref.action ? GAS_CONSTANT_J_PER_MOL_K * observation.temperature * (*column.action - *ref.action) : NAN;
            }
            if (std::isfinite(value)) { action.action = value; action.status = PropertyActionStatus::Available; }
            else if (action.action || action.status == PropertyActionStatus::Nonfinite) {
                action.action.reset(); action.status = PropertyActionStatus::Nonfinite;
            }
            core::retain_first(gradient.first_numerical_failure, action.diagnostics.first_numerical_failure);
            gradient.parameter_actions.push_back(action);
            gradient.value.push_back(value);
        }
        gradient.status = ObservationStatus::Available;
        for (const auto& action : gradient.parameter_actions) if (!action.action) {
            gradient.status = ObservationStatus::ActionUnavailable;
            if (gradient.message.empty()) gradient.message = "electrolyte column: native action cause " + std::to_string(int(action.status));
            break;
        }
        return gradient;
    }
    if (prediction.status != ObservationStatus::Available)
        return {{}, prediction.status, prediction.message, {}, prediction.first_numerical_failure};
    if (!pressure_closed(observation.kind))
        return differentiate_group(model, {&observation}, prediction).front();
    return pressure_gradient(model, observation, prediction);
}

static std::vector<ReactionCoordinate> reaction_coordinates(const CoordinateSet& coordinates) {
    std::vector<ReactionCoordinate> reactions;
    for (const auto& c : coordinates.coordinates) if (c.reaction) reactions.push_back(*c.reaction);
    return reactions;
}

static std::vector<equilibrium::SolvedStateActionDirection> parameter_directions(
    const equilibrium::EquilibriumProblem& problem, const std::vector<ReactionCoordinate>& reactions,
    std::size_t active_width, std::size_t components) {
    const std::size_t parameter_width = active_width + reactions.size();
    // One unit direction per active parameter at one shared center (one factorization, one reference ladder).
    std::vector<equilibrium::SolvedStateActionDirection> directions(parameter_width);
    for (std::size_t k = 0; k < parameter_width; ++k) {
        directions[k].feed_amounts_mol.assign(components, 0.0);
        directions[k].active_parameters.assign(active_width, 0.0);
        if (k < active_width) directions[k].active_parameters[k] = 1.0;
        else {
            directions[k].reaction_coefficients.assign(problem.reactions.size(), {});
            const auto& target = reactions[k - active_width];
            for (std::size_t j = 0; j < problem.reactions.size(); ++j)
                if (const double multiplier = target.multiplier(problem.reactions[j].name); multiplier != 0.0) {
                    auto& coefficients = directions[k].reaction_coefficients[j];
                    coefficients = reaction_direction(target);
                    for (auto& coefficient : coefficients) coefficient *= multiplier;
                }
            directions[k].solid_log_k.assign(problem.solids.size(), 0.0);
            for (std::size_t s = 0; s < problem.solids.size(); ++s)
                if (const double multiplier = target.multiplier(problem.solids[s].name); multiplier != 0.0) {
                    const auto d = reaction_direction(target);
                    const auto& law = problem.solids[s].correlation;
                    directions[k].solid_log_k[s] = multiplier * reaction_log_value(ReactionLogPolynomial{d[0], d[1], d[2], d[3],
                        law ? law->reference_temperature : 1.0, 0, 0, {}}, problem.temperature.value);
                }
        }
    }
    return directions;
}

static PredictionGradient differentiate_countercurrent(const HelmholtzModel& model, const Observation& row, const Prediction& prediction,
    const CoordinateSet& coordinates, const std::vector<ObservationInputDirection>& inputs) {
    PredictionGradient result;
    result.central_value = prediction.value;
    if (!inputs.empty() || prediction.status != ObservationStatus::Available || !prediction.countercurrent) {
        result.message = inputs.empty() ? "countercurrent central state unavailable" : "countercurrent input actions are not declared";
        return result;
    }
    const auto& linked = *row.countercurrent;
    const auto& center = *prediction.countercurrent;
    const auto components = model.parameters().component_count(), count = linked.stages.size();
    const auto& declared = center.declaration;
    if (center.solved.front()->model_identity != model.identity() || count != declared.stages.size()
        || linked.fixed_feeds != declared.fixed_feeds || linked.aqueous_transfer != declared.aqueous_transfer
        || linked.organic_transfer != declared.organic_transfer
        || !std::equal(linked.stages.begin(), linked.stages.end(), declared.stages.begin(), equilibrium::same_problem_state)) {
        result.message = "countercurrent prediction model or stage declarations differ";
        return result;
    }
    const auto active = model.active_parameters().size();
    const auto reactions = reaction_coordinates(coordinates);
    const auto width = active + reactions.size();
    result.status = ObservationStatus::Available;
    if (width == 0) return result;
    const auto at = [components](std::size_t stage, std::size_t phase, std::size_t species) {
        return static_cast<Eigen::Index>((stage * 2 + phase) * components + species);
    };
    const auto dimension = at(count, 0, 0);
    Eigen::MatrixXd jacobian = Eigen::MatrixXd::Identity(dimension, dimension);
    Eigen::MatrixXd right = Eigen::MatrixXd::Zero(dimension, static_cast<Eigen::Index>(width));
    for (std::size_t i = 0; i < count; ++i) {
        const auto& problem = center.compiled[i]->problem;
        auto directions = parameter_directions(problem, reactions, active, components);
        std::vector<Eigen::Index> columns;
        countercurrent_links(linked, i, [&](std::size_t from, std::size_t phase, const auto& map) {
            for (auto j : center.compiled[from]->problem.phases[phase].support) {
                if (std::all_of(map[j].begin(), map[j].end(), [](double v) { return v == 0.0; })) continue;
                equilibrium::SolvedStateActionDirection direction;
                direction.feed_amounts_mol = map[j];
                direction.active_parameters.assign(active, 0.0);
                directions.push_back(std::move(direction));
                columns.push_back(at(from, phase, j));
            }
        });
        std::vector<SolvedStateObservable> amounts;
        for (std::size_t phase = 0; phase < 2; ++phase)
            for (auto j : problem.phases[phase].support) amounts.push_back(observable(Kind::PhaseComponentAmount, phase, j));
        const auto batches = equilibrium::solved_state_first_actions(*center.compiled[i], *center.solved[i], amounts, directions);
        for (std::size_t d = 0; d < directions.size(); ++d) {
            for (std::size_t a = 0; a < amounts.size(); ++a) {
                const auto& action = batches[d].results[a];
                if (!action.action || !std::isfinite(*action.action) || action.status != equilibrium::SolvedStateActionStatus::Available) {
                    result.status = ObservationStatus::ActionUnavailable;
                    result.message = "countercurrent stage " + std::to_string(i + 1) + " action: "
                        + action.diagnostic_message.value_or(equilibrium::solved_state_status_name(action.status));
                    result.refusal_convergence = result.first_numerical_failure = action.refusal;
                    return result;
                }
                const auto r = at(i, amounts[a].phase, amounts[a].component);
                if (d < width) right(r, static_cast<Eigen::Index>(d)) = *action.action;
                else jacobian(r, columns[d - width]) -= *action.action;
            }
        }
    }
    // s = S(b + M s, q): the assembled Jacobian is I - S_f M; right contains S_q.
    const auto refuse = [&](std::string cause, core::Stop stop) {
        result.value.clear();
        result.status = ObservationStatus::ActionUnavailable;
        result.message = "countercurrent action: " + cause;
        result.refusal_convergence = core::refusal(result.message);
        result.refusal_convergence->stop = stop;
    };
    if (!jacobian.allFinite()) {
        refuse("nonfinite linking Jacobian", core::Stop::nonfinite);
        return result;
    }
    const auto factor = jacobian.fullPivLu();
    if (factor.rank() != dimension) {
        refuse("rank-deficient linking Jacobian", core::Stop::singular);
        result.refusal_convergence->rank = std::make_shared<core::NumericalRank>(core::numerical_rank(factor, "countercurrent links"));
        return result;
    }
    const double norm = jacobian.cwiseAbs().rowwise().sum().maxCoeff();
    const double condition = norm * factor.inverse().cwiseAbs().rowwise().sum().maxCoeff();
    const Eigen::MatrixXd response = factor.solve(right);
    for (Eigen::Index q = 0; q < right.cols(); ++q) {
        const auto defect = core::compensated_defect(jacobian, response.col(q), right.col(q));
        const double error = core::backward_error(defect.cwiseAbs().maxCoeff(), norm,
            response.col(q).cwiseAbs().maxCoeff(), right.col(q).cwiseAbs().maxCoeff());
        if (!response.col(q).allFinite() || !(error <= policy::EQUILIBRIUM_ACTION_BACKWARD_ERROR.value)
            || !(2.0 * condition * error <= policy::EQUILIBRIUM_ACTION_FORWARD_ERROR.value)) {
            refuse("linking action exceeds linear solve tolerance", core::Stop::stalled);
            result.refusal_convergence->backward_error = error;
            result.refusal_convergence->amplification = condition;
            return result;
        }
        const double projected = response(at(count - 1, 0, row.species[0]), q) / linked.volume_m3;
        if (!std::isfinite(projected)) {
            refuse("nonfinite terminal concentration action", core::Stop::nonfinite);
            return result;
        }
        result.value.push_back(projected);
    }
    return result;
}

std::vector<PredictionGradient> differentiate_group(
    const HelmholtzModel& model, const std::vector<const Observation*>& observations, const Prediction& prediction, const CoordinateSet& coordinates,
    const std::vector<ObservationInputDirection>& inputs, const std::function<void(const double*, double*)>& optimizer_action, ReferenceCache* references
) {
    if (references) references->bind(model);
    const auto& row = *observations.front();
    const auto kind = row.kind;
    if (row.countercurrent) return {differentiate_countercurrent(model, row, prediction, coordinates, inputs)};
    if (addition(kind)) {
        if (prediction.status != ObservationStatus::Available)
            return {{{}, prediction.status, prediction.message, {}, prediction.first_numerical_failure, prediction.refusal_convergence}};
        const bool capped = kind == ObservationKind::SaturationCappedAdditionEnthalpy;
        if (!prediction.final_solved_request || !prediction.enthalpy_difference || (capped && (!prediction.added_amount || !prediction.endpoint_loading))
            || (prediction.saturation_loading && (!prediction.saturation || !prediction.saturation->accepted
                || *prediction.saturation->accepted >= prediction.saturation->candidates.size())))
            return {{{}, ObservationStatus::ActionUnavailable, "addition endpoint unavailable"}};
    }
    if (prediction.solved && std::any_of(observations.begin(), observations.end(), [&](const auto* row) {
        return !admits_solved_prediction(model, *row, prediction);
    })) return std::vector<PredictionGradient>(observations.size(), {{}, ObservationStatus::ActionUnavailable, "prediction model or state mismatch"});
    if (pressure_closed(kind) || electrolyte_observation(kind)) {
        std::vector<PredictionGradient> result;
        const auto reaction_columns = std::count_if(coordinates.coordinates.begin(), coordinates.coordinates.end(),
            [](const auto& c) { return c.reaction.has_value(); });
        for (const auto* row : observations) {
            if (pressure_closed(row->kind)) {
                result.push_back(pressure_gradient(model, *row, prediction, inputs, reaction_columns));
                continue;
            }
            auto& gradient = result.emplace_back(differentiate(model, *row, prediction));
            if (gradient.status != ObservationStatus::Available) continue;
            if (row->finite_solute_molalities && !inputs.empty()) {
                gradient = {{}, ObservationStatus::ActionUnavailable, "full solute input actions are not declared"};
                continue;
            }
            const auto outcome = inputs.empty() ? nullptr : electrolyte_outcome(model, *row, prediction, true);
            const auto* operands = outcome ? std::get_if<ElectrolyteOperands>(outcome.get()) : nullptr;
            if (!inputs.empty() && !operands) {
                gradient = {{}, ObservationStatus::ActionUnavailable, "electrolyte input action operands unavailable"};
                continue;
            }
            gradient.value.resize(model.active_parameters().size() + reaction_columns, 0.0);
            for (const auto& input : inputs) {
                const auto& d = input.state;
                auto action = electrolyte_input_action(model, row->temperature, row->pressure, row->composition,
                    row->ion_indices, row->stoichiometry, row->molality, *operands->reference, *operands->activity,
                    {d.temperature_k, d.pressure_pa, input.molality});
                core::retain_first(gradient.first_numerical_failure, action.first_numerical_failure);
                gradient.refusal_convergence = std::move(action.refusal_convergence);
                if (action.status != PropertyActionStatus::Available) gradient.message = action.message;
                const double value = row->kind == ObservationKind::MeanIonicActivityCoefficient ? action.mean_ionic : action.osmotic;
                if (!std::isfinite(value)) {
                    gradient.status = ObservationStatus::ActionUnavailable;
                    gradient.value.clear();
                    break;
                }
                gradient.value.push_back(value);
            }
        }
        return result;
    }
    const auto& parameters = model.parameters();
    const auto components = parameters.component_count();
    const auto& problem = prediction.compiled ? prediction.compiled->problem : row.problem;
    const auto active_width = model.active_parameters().size();
    auto reactions = reaction_coordinates(coordinates);
    auto directions = parameter_directions(problem, reactions, active_width, components);
    const auto parameter_width = directions.size(), width = parameter_width + inputs.size();
    for (const auto& input : inputs) directions.push_back(input.state);
    if (kind == ObservationKind::Stability) {
        PredictionGradient out;
        if (!prediction.stability || !prediction.solved || !prediction.solved->has_state()
            || prediction.solved->model_identity != model.identity()
            || !equilibrium::same_stability_options(prediction.stability->options, row.stability_options)) {
            out.message = "central stability state unavailable"; return {out};
        }
        const auto& measure = *prediction.stability;
        if (!measure.available) { out.message = measure.cause + measure.event; return {out}; }
        // The fitted zero has an exact action even if the raw minimum cannot be ranked or differentiated.
        if (measure.report.no_descent_in_trial_set) {
            out.value.assign(width, 0.0);
            out.status = ObservationStatus::Available;
            if (!measure.event.empty()) return {out};
        }
        if (row.pressure_reference) {
            const auto& reference = *prediction.pressure_reference;
            auto reference_row = pressure_reference_row(row);
            const auto gradient = differentiate_group(model, {&reference_row}, reference, coordinates, inputs).front();
            if (gradient.status != ObservationStatus::Available) { out.message = "pressure reference: " + gradient.message; return {out}; }
            for (std::size_t k = 0; k < directions.size(); ++k) directions[k].pressure_pa = row.pressure_ratio * gradient.value.at(k);
        }
        std::vector<equilibrium::SolvedStateObservable> plane{{Kind::Temperature}, {Kind::Pressure}};
        for (std::size_t i = 0; i < components; ++i) plane.push_back({Kind::SpeciesStandardMinusPlane, 0, i});
        const auto actions = equilibrium::solved_state_first_actions(*prediction.compiled, *prediction.solved, plane, directions);
        const double T = *prediction.solved->temperature, P = *prediction.solved->pressure;
        const double rt = GAS_CONSTANT_J_PER_MOL_K * T;
        for (const auto& column : actions)
            for (const auto& action : column.results) if (!action.action || !std::isfinite(*action.action)) {
                out.message = "parent plane/intensive action unavailable"; return {out};
            }
        const auto trial_action = [&](std::size_t j) {
            const auto& trial = measure.report.trials[j];
            const double v = trial.quantities.at("volume_m3_per_mol");
            std::vector<double> gradient(width);
            if (width == 0) return gradient;
            const auto eos = model.evaluate(T, v, trial.composition, DerivativeOrder::Gradient);
            std::vector<double> tangent(2 + components + active_width, 0.0);
            for (std::size_t k = 0; k < directions.size(); ++k) {
                const auto& d = directions[k];
                tangent[0] = *actions[k].results[0].action;
                std::fill(tangent.begin() + 2 + components, tangent.end(), 0.0);
                std::copy(d.active_parameters.begin(), d.active_parameters.end(), tangent.begin() + 2 + components);
                double value = std::inner_product(tangent.begin(), tangent.end(), eos.gradient.begin(), 0.0)
                    + v / rt * (*actions[k].results[1].action - P / T * tangent[0]);
                for (std::size_t i = 0; i < components; ++i)
                    value += trial.composition[i] * *actions[k].results[i + 2].action;
                gradient[k] = value;
            }
            return gradient;
        };
        const auto finite = [](double value) { return std::isfinite(value); };
        const auto best = *measure.minimizing_trial;
        const auto minima = measure.coincident_supports ? measure.minima : std::vector{best};
        std::vector<std::vector<double>> prior;
        const auto error = [&](std::size_t j) {
            return measure.report.trials[j].quantities.at("numerical_plane_value_error_over_rt");
        };
        for (auto j : minima) {
            auto current = trial_action(j);
            if (!std::all_of(current.begin(), current.end(), finite)) {
                out.message = "trial tangent-plane action unavailable"; return {out};
            }
            for (std::size_t i = 0; i < prior.size(); ++i) {
                std::vector<double> gap(width), mapped(coordinates.coordinates.size() + inputs.size());
                std::transform(current.begin(), current.end(), prior[i].begin(), gap.begin(), std::minus<>{});
                if (optimizer_action) {
                    optimizer_action(gap.data(), mapped.data());
                    std::copy(gap.begin() + parameter_width, gap.end(), mapped.end() - inputs.size());
                    gap.swap(mapped);
                }
                const double resolution = error(j) + error(minima[i]);
                for (std::size_t k = 0; k < gap.size(); ++k) if (!(std::abs(gap[k]) <= resolution)) {
                    std::ostringstream message;
                    message << "stationary tangent-plane actions disagree in direction " << k
                        << ": reduced-value gap " << gap[k] << ", numerical resolution " << resolution;
                    out.message = message.str(); return {out};
                }
            }
            prior.push_back(std::move(current));
        }
        out.raw_minimum = std::move(prior[std::find(minima.begin(), minima.end(), best) - minima.begin()]);
        if (!measure.report.no_descent_in_trial_set) out.value = out.raw_minimum;
        out.status = ObservationStatus::Available; return {out};
    }
    if (addition(kind)) {
        auto item = row;
        const bool capped = item.kind == ObservationKind::SaturationCappedAdditionEnthalpy;
        std::vector<double> loading_gradient;
        if (capped) item.feed_amount = *prediction.added_amount;
        if (capped && prediction.saturation_loading) {
            const auto& search = *prediction.saturation;
            const auto& root = search.candidates[*search.accepted].state;
            const auto c = equilibrium::compile_problem(model, *root.declaration);
            const auto e = equilibrium::equilibrium_numerical_estimates(c, root);
            if (prediction.cap_branch == "switch" || !e.loading.resolved
                || std::abs(item.loading_cap - *prediction.saturation_loading) <= e.loading.absolute) {
                PredictionGradient unavailable; unavailable.message = "saturation:switch or unresolved branch";
                return {unavailable};
            }
            if (prediction.cap_branch == "saturation_cap") {
                const auto columns = directions.empty() ? std::vector<equilibrium::SolvedStateActionBatch>()
                    : equilibrium::solved_state_first_actions(c, root, {{equilibrium::SolvedStateObservableKind::Loading}}, directions);
                for (const auto& column : columns) {
                    const auto& action = column.results.front();
                    if (!action.action)
                        return {{{}, ObservationStatus::ActionUnavailable, std::string("saturation:")
                            + equilibrium::solved_state_status_name(action.status) + ":" + action.diagnostic_message.value_or("")}};
                    loading_gradient.push_back(*action.action);
                }
            }
        }
        select_heat_endpoint(item, Endpoint::Initial);
        if (references && !std::equal(reactions.begin(), reactions.end(),
                references->reaction_columns.begin(), references->reaction_columns.end(), [](const auto& a, const auto& b) {
                    return a.name == b.name && a.coefficient == b.coefficient
                        && core::bitwise_equal(a.pivot_temperature, b.pivot_temperature) && a.log_shifts == b.log_shifts;
                })) {
            references->reaction_columns = std::move(reactions);
            for (auto& endpoint : references->heat) endpoint.gradient.reset();
        }
        const auto endpoint_gradient = [&](const auto& identity, auto calculate) {
            if (references && identity) for (auto& endpoint : references->heat) {
                if (endpoint.identity != identity) continue;
                const bool admitted = endpoint.feed == (item.kind == ObservationKind::FeedEnthalpy)
                    && same_heat_endpoint(endpoint.row, item, endpoint.feed) && (endpoint.feed || (prediction.solved
                        && prediction.solved->has_state()
                        && prediction.solved->declaration == endpoint.center.solved->declaration
                        && core::bitwise_equal(prediction.solved->coordinates, endpoint.center.solved->coordinates)));
                if (admitted && endpoint.gradient) return *endpoint.gradient;
                auto value = calculate();
                if (admitted && value.status == ObservationStatus::Available) endpoint.gradient = value;
                return value;
            }
            return calculate();
        };
        auto initial = endpoint_gradient(prediction.initial_heat_endpoint,
            [&] { return differentiate_group(model, {&item}, prediction, coordinates).front(); });
        if (heat_refused(initial, Endpoint::Initial, initial.first_numerical_failure)) return {initial};
        Prediction center;
        center.caloric_center = prediction.final_caloric_center;
        center.solved = prediction.final_solved;
        center.compiled = prediction.final_compiled;
        center.solved_request = prediction.final_solved_request;
        select_heat_endpoint(item, Endpoint::Final, capped ? center.solved_request.get() : nullptr);
        auto final = differentiate_group(model, {&item}, center, coordinates).front();
        if (heat_refused(final, Endpoint::Final, initial.first_numerical_failure)) return {final};
        select_heat_endpoint(item, Endpoint::Feed);
        auto feed = endpoint_gradient(prediction.feed_heat_endpoint, [&] { return pressure_gradient(model, item, prediction); });
        if (heat_refused(feed, Endpoint::Feed, initial.first_numerical_failure)) return {feed};
        for (std::size_t k = 0; k < width; ++k)
            initial.value[k] = (final.value[k] - initial.value[k]) / item.feed_amount - (k < feed.value.size() ? feed.value[k] : 0.0);
        if (!loading_gradient.empty()) {
            const double slope = *prediction.enthalpy_difference / item.feed_amount / *prediction.endpoint_loading;
            for (std::size_t k = 0; k < width; ++k) initial.value[k] -= slope * loading_gradient[k];
        }
        return {initial};
    }
    const auto& solved = prediction.solved;
    // Expand log-linear selectors into the same native first-action batch as ordinary rows.
    struct Leaf {
        const Observation* row;
        std::unique_ptr<Prediction> center;
        SolvedProjection projection;
    };
    std::vector<std::vector<Leaf>> leaves;
    leaves.reserve(observations.size());
    std::vector<SolvedStateObservable> observables;
    const auto append = [&](std::vector<Leaf>& group, const Observation& row, bool log_term) {
        auto& leaf = group.emplace_back(Leaf{&row, {}, {}});
        if (!solved) return;
        if (log_term) {
            leaf.center = std::make_unique<Prediction>();
            project_solved(model, row, *leaf.center, *solved, *prediction.compiled);
        }
        leaf.projection = solved_projection(row, *solved, parameters);
        for (auto& operand : leaf.projection.operands) {
            const auto& item = operand.observable;
            const auto found = std::find_if(observables.begin(), observables.end(), [&](const auto& prior) {
                return std::tie(prior.kind, prior.phase, prior.component, prior.property, prior.site)
                    == std::tie(item.kind, item.phase, item.component, item.property, item.site);
            });
            operand.slot = static_cast<std::size_t>(found - observables.begin());
            if (found == observables.end()) observables.push_back(item);
        }
    };
    for (const auto* row : observations) {
        auto& group = leaves.emplace_back();
        if (row->kind != ObservationKind::LogLinear || !solved || row->log_terms.empty()) append(group, *row, false);
        else for (const auto& term : row->log_terms) append(group, term.second, true);
    }
    auto caloric = prediction.caloric_center;
    const auto batches = !solved || width == 0 ? std::vector<equilibrium::SolvedStateActionBatch>()
        : equilibrium::solved_state_first_actions(*prediction.compiled, *solved, observables, directions, caloric ? &caloric : nullptr);
    const auto differentiate_leaf = [&](const Leaf& leaf) -> PredictionGradient {
        const auto& observation = *leaf.row;
        const auto center = leaf.projection.centers();
        PredictionGradient gradient;
        const auto& projection = leaf.center ? *leaf.center : prediction;
        std::optional<Prediction> solute_reference;
        if (solved && observation.kind == ObservationKind::PhaseSoluteActivity && (active_width || !inputs.empty())) {
            auto& prepared = solute_reference.emplace();
            prepared.reference = projection.reference;
            if (!project_solvent_reference(model, *solved, *observation.solvent, prepared)) {
                return {{}, prepared.status, prepared.message, {},
                    prepared.first_numerical_failure, prepared.refusal_convergence};
            }
        }
        gradient.value.resize(width);
        gradient.status = ObservationStatus::Available;
        if (observation.kind == ObservationKind::LogEquilibriumConstant) {
            for (const auto& reaction : problem.reactions) {
                if (reaction.name != observation.reaction) continue;
                const auto j = &reaction - problem.reactions.data();
                const auto& law = reaction.correlation;
                for (std::size_t k = active_width; k < parameter_width; ++k) {
                    const auto& d = directions[k].reaction_coefficients[j];
                    gradient.value[k] = reaction_log_value(ReactionLogPolynomial{d[0], d[1], d[2], d[3],
                        law ? law->reference_temperature : 1.0, 0, 0, {}}, problem.temperature.value);
                }
                if (law)
                    for (std::size_t k = parameter_width; k < width; ++k)
                        gradient.value[k] = directions[k].temperature_k * reaction_log_value(*law, problem.temperature.value, 1);
            }
            return gradient;
        }
        std::vector<double> action(leaf.projection.operands.size());
        for (std::size_t k = 0; k < width; ++k) {
            if (!solved) {
                gradient.value.clear(); gradient.status = ObservationStatus::ActionUnavailable;
                gradient.message = "central solved state unavailable"; break;
            }
            for (std::size_t i = 0; i < action.size(); ++i) {
                const auto& item = batches[k].results[leaf.projection.operands[i].slot];
                if (item.property_diagnostics) core::retain_first(gradient.first_numerical_failure, item.property_diagnostics->first_numerical_failure);
                if (item.status != equilibrium::SolvedStateActionStatus::Available || !item.action.has_value()) {
                    gradient.value.clear();
                    gradient.status = ObservationStatus::ActionUnavailable;
                    if (item.property_diagnostics) gradient.refusal_convergence = item.property_diagnostics->first_numerical_failure;
                    if (observation.site && observations.size() == 1) gradient.central_value = prediction.value;
                    gradient.message = std::string(equilibrium::solved_state_status_name(item.status)) + ": " + item.diagnostic_message.value_or("");
                    break;
                }
                action[i] = *item.action;
            }
            if (gradient.status != ObservationStatus::Available) break;
            double value = 0.0;
            switch (observation.kind) {
            case ObservationKind::PhaseSoluteActivity: {
                double offset = 0.0;
                if (solute_reference) {
                    const auto& reference = *solute_reference->reference;
                    std::vector<double> insertion(components, 0.0);
                    insertion[observation.species[0]] = 1.0;
                    const auto subtract = [&](std::size_t t, std::size_t p, std::optional<std::size_t> parameter, double weight) {
                        if (weight == 0.0) return;
                        const auto partial = reference_partial_from_state(model, *solved->temperature, reference.solvent_fractions,
                            insertion, t, p, parameter, *reference.pure_solvent_state, true);
                        core::retain_first(gradient.first_numerical_failure, partial.diagnostics.first_numerical_failure);
                        if (partial.action) offset += weight * *partial.action;
                        else {
                            gradient.status = ObservationStatus::ActionUnavailable;
                            gradient.message = "infinite-dilution solute reference action unavailable";
                            gradient.refusal_convergence = partial.diagnostics.first_numerical_failure;
                        }
                    };
                    if (k < active_width) subtract(0, 0, k, 1.0);
                    subtract(1, 0, {}, directions[k].temperature_k);
                    subtract(0, 1, {}, directions[k].pressure_pa);
                }
                value = activity_log_scale(observation) * (action[0] - offset);
                break;
            }
            case ObservationKind::PhaseSolventActivity: {
                const auto solvent = observation.species[0];
                if (!projection.reference || !projection.reference->pure_solvent_state || !projection.value
                    || directions[k].temperature_k != 0.0 || directions[k].pressure_pa != 0.0) {
                    gradient.status = ObservationStatus::ActionUnavailable;
                    gradient.message = "fixed-T/P pure solvent action unavailable";
                    break;
                }
                double reference_action = 0.0;
                if (k < active_width) {
                    const auto& pure = *projection.reference->pure_solvent_state;
                    const auto column = pure.log_fugacity_parameter_derivative.at(solvent * active_width + k);
                    if (!column) {
                        gradient.status = ObservationStatus::ActionUnavailable;
                        gradient.message = "pure solvent parameter action unavailable";
                        break;
                    }
                    reference_action = *column;
                }
                value = *projection.value * (action[0] - reference_action);
                break;
            }
            default:
                value = leaf.projection.action(center, action);
            }
            if (gradient.status != ObservationStatus::Available) {
                gradient.value.clear();
                break;
            }
            gradient.value[k] = value;
        }
        return gradient;
    };
    std::vector<PredictionGradient> combined;
    for (std::size_t row = 0; row < leaves.size(); ++row) {
        const auto& group = leaves[row];
        if (!group.front().center) {
            combined.push_back(differentiate_leaf(group.front()));
            continue;
        }
        auto& output = combined.emplace_back();
        output.status = ObservationStatus::Available;
        output.value.resize(width);
        for (std::size_t i = 0; i < group.size(); ++i) {
            const auto& operand = *group[i].center;
            const auto gradient = differentiate_leaf(group[i]);
            core::retain_first(output.first_numerical_failure, operand.first_numerical_failure);
            core::retain_first(output.first_numerical_failure, gradient.first_numerical_failure);
            if (!operand.value || !(*operand.value > 0.0) || gradient.status != ObservationStatus::Available) {
                output.value.clear();
                output.status = !operand.value ? operand.status : !(*operand.value > 0.0)
                    ? ObservationStatus::NonpositiveLogArgument : gradient.status;
                output.message = !operand.value ? operand.message : !(*operand.value > 0.0)
                    ? "log-linear term is nonpositive" : gradient.message;
                break;
            }
            const double coefficient = observations[row]->log_terms[i].first;
            for (std::size_t k = 0; k < width; ++k)
                output.value[k] += coefficient * (gradient.value[k] / *operand.value);
        }
    }
    return combined;
}

}  // namespace epcsaft::regression
