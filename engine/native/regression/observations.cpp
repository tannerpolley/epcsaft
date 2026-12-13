#include "regression/observations.hpp"

#include "core/bitwise_equal.hpp"
#include "core/linear_error.hpp"
#include "core/numerical_policy.hpp"
#include "core/physical_constants.hpp"
#include "core/scalar.hpp"
#include "equilibrium/gibbs_minimizer.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "properties/thermochemistry.hpp"
#include <Eigen/LU>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <new>
#include <set>
#include <sstream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <type_traits>

namespace epcsaft::regression {

using namespace equilibrium;
using O = ObservationKind;
using Status = ObservationStatus;
using Kind = SolvedStateObservableKind;
using Operation = RefusedOperation;
using ActionStatus = SolvedStateActionStatus;
using Dual = Taylor<1>;

static Dual dual(double value, double action = 0.0) {
    Dual result(value);
    result.c[1] = action;
    return result;
}

enum class Owner { Excess, Insertion, Virial, Electrolyte, Pressure, Response, Equilibrium, Law, Addition, Stability, Countercurrent };
enum Selection { None = 0, Species = 1, CanHaveSolids = 2, Caloric = 4 };
enum class Formula { Primitive, Sum, PressureTimesSum, DensityTimesSum, Ratio, Fraction, Density, Activity, LogLinear, Vaporization };
struct Spec {
    ObservationKind kind;
    Owner owner;
    const char* unit;
    unsigned selection = None;
    Kind observable = Kind::Temperature;
    Formula formula = Formula::Primitive;
    PropertyObservable response{};
    std::optional<double> State::*field = nullptr;
};
constexpr Spec response(O kind, const char* unit, PropertyObservable observable, std::optional<double> State::*field) {
    return {kind, Owner::Response, unit, None, Kind::Temperature, Formula::Primitive, observable, field};
}
constexpr Spec inventory[] = {
    {O::MeanIonicActivityCoefficient, Owner::Electrolyte, "1"},
    {O::OsmoticCoefficient, Owner::Electrolyte, "1"},
    {O::MixtureOsmoticCoefficient, Owner::Electrolyte, "1"},
    {O::SolvationGibbsEnergy, Owner::Electrolyte, "J/mol"},
    {O::TransferGibbsEnergy, Owner::Electrolyte, "J/mol"},
    {O::BulkRelativePermittivity, Owner::Electrolyte, "1"},
    {O::Density, Owner::Pressure, "mol/m^3"},
    {O::IsobaricHeatCapacity, Owner::Pressure, "J/(mol K)"},
    {O::EquilibriumIsobaricHeatCapacity, Owner::Equilibrium, "J/(mol K)", Caloric, Kind::EquilibriumIsobaricHeatCapacity},
    {O::PhaseDensity, Owner::Equilibrium, "mol/m^3", CanHaveSolids, Kind::PhaseMolarDensity, Formula::Density},
    {O::EquilibriumPressure, Owner::Equilibrium, "Pa", None, Kind::Pressure},
    {O::EquilibriumTemperature, Owner::Equilibrium, "K", None, Kind::Temperature},
    {O::PhaseMoleFraction, Owner::Equilibrium, "1", Species | CanHaveSolids, Kind::PhaseMoleFraction, Formula::Sum},
    {O::PhaseFraction, Owner::Equilibrium, "1", None, Kind::PhaseAmount, Formula::Fraction},
    {O::PartialPressure, Owner::Equilibrium, "Pa", Species | CanHaveSolids, Kind::PhaseMoleFraction, Formula::PressureTimesSum},
    {O::PhaseAmountRatio, Owner::Equilibrium, "1", Species | CanHaveSolids, Kind::PhaseComponentAmount, Formula::Ratio},
    {O::PhaseSolventActivity, Owner::Equilibrium, "1", Species, Kind::PhaseLogActivity, Formula::Activity},
    {O::LogEquilibriumConstant, Owner::Law, "1"},
    {O::AdditionEnthalpy, Owner::Addition, "J/mol"},
    {O::SaturationCappedAdditionEnthalpy, Owner::Addition, "J/mol"},
    {O::SystemEnthalpy, Owner::Equilibrium, "J/mol", Caloric, Kind::SystemEnthalpy},
    {O::FeedEnthalpy, Owner::Pressure, "J/mol"},
    {O::Stability, Owner::Stability, "1"},
    {O::PhaseBulkRelativePermittivity, Owner::Equilibrium, "1", None, Kind::PhaseBulkRelativePermittivity},
    {O::AssociationSiteFraction, Owner::Equilibrium, "1", None, Kind::AssociationSiteFraction},
    {O::PhaseSoluteActivity, Owner::Equilibrium, "1", Species, Kind::PhaseLogActivity, Formula::Activity},
    {O::PhaseConcentration, Owner::Equilibrium, "mol/m^3", Species, Kind::PhaseMoleFraction, Formula::DensityTimesSum},
    {O::LogLinear, Owner::Equilibrium, "1", CanHaveSolids, Kind::Temperature, Formula::LogLinear},
    {O::CountercurrentConcentration, Owner::Countercurrent, "mol/m^3"},
    {O::IsochoricHeatCapacity, Owner::Pressure, "J/(mol K)"},
    {O::EnthalpyOfVaporization, Owner::Equilibrium, "J/mol", None, Kind::PhaseProperty, Formula::Vaporization},
    {O::SolidAmount, Owner::Equilibrium, "mol", CanHaveSolids, Kind::SolidAmount},
    {O::SolidSaturationIndex, Owner::Equilibrium, "decades", CanHaveSolids, Kind::SolidSaturationIndex},
    {O::CellPotential, Owner::Equilibrium, "V", None, Kind::Temperature, Formula::LogLinear},
    {O::SecondVirial, Owner::Virial, "m^3/mol"},
    {O::ThirdVirial, Owner::Virial, "m^6/mol^2"},
    response(O::SpeedOfSound, "m/s", PropertyObservable::SpeedOfSound, &State::speed_of_sound),
    response(O::IsothermalCompressibility, "1/Pa", PropertyObservable::IsothermalCompressibility, &State::isothermal_compressibility),
    response(O::ThermalExpansivity, "1/K", PropertyObservable::IsobaricExpansivity, &State::isobaric_expansivity),
    response(O::JouleThomson, "K/Pa", PropertyObservable::JouleThomsonCoefficient, &State::joule_thomson_coefficient),
    {O::ExcessEnthalpy, Owner::Excess, "J/mol"},
    {O::ExcessVolume, Owner::Excess, "m^3/mol"},
    {O::InfiniteDilutionActivityCoefficient, Owner::Insertion, "1"},
    {O::HenryConstant, Owner::Insertion, "Pa"},
};
static_assert([] {
    for (std::size_t i = 0; i < std::size(inventory); ++i)
        if (static_cast<std::size_t>(inventory[i].kind) != i) return false;
    return std::size(inventory) == static_cast<std::size_t>(O::HenryConstant) + 1;
}());
static const Spec& spec(O kind) {
    const auto i = static_cast<std::size_t>(kind);
    if (i >= std::size(inventory)) throw std::invalid_argument("unknown observation kind");
    return inventory[i];
}

static void require(bool condition, const char* what) {
    if (!condition) throw std::invalid_argument(std::string("observation ") + what);
}

static SolvedStateObservable observable(Kind kind, std::size_t phase, std::size_t component = 0) {
    return {kind, phase, component};
}

static SolvedStateObservable phase_residual_enthalpy(std::size_t phase) {
    return {Kind::PhaseProperty, phase, 0, PropertyObservable::ResidualEnthalpy};
}

template<class Fraction>
static Dual molar_mass(const Parameters& parameters, Fraction fraction, bool& missing) {
    Dual result;
    for (std::size_t i = 0; i < parameters.component_count(); ++i) {
        const auto x = fraction(i);
        const double mass = parameters.molar_mass_kg_per_mol[i];
        missing |= x.c[0] > 0.0 && !(mass > 0.0);
        result += x * mass;
    }
    return result;
}

static void finish(Prediction& prediction, const Observation& observation, double value) {
    if (!std::isfinite(value)) {
        prediction.status = Status::Nonfinite;
        prediction.message = "the predicted value is not finite";
        return;
    }
    prediction.value = value;  // an independently valid value survives an unavailable residual
    prediction.status = Status::Available;
    prediction.residual = residual(observation, value, prediction.status);
    if (prediction.status == Status::Nonfinite) prediction.message = "the residual is not finite";
}

static bool same_pressure_point(const Observation& a, const Observation& b) {
    return core::bitwise_equal(std::array{a.temperature, a.pressure}, std::array{b.temperature, b.pressure})
        && core::bitwise_equal(a.composition, b.composition) && a.branch == b.branch;
}
bool addition(O k) { return spec(k).owner == Owner::Addition; }
bool pressure_closed(O k) { return spec(k).owner == Owner::Pressure || spec(k).owner == Owner::Response; }
bool electrolyte_observation(O k) { return spec(k).owner == Owner::Electrolyte; }
bool insertion_observation(O k) { return spec(k).owner == Owner::Insertion; }
static bool reference_property(Owner owner) { return owner == Owner::Excess || owner == Owner::Insertion; }
bool direct_observation(O k) {
    return reference_property(spec(k).owner) || pressure_closed(k) || electrolyte_observation(k) || spec(k).owner == Owner::Virial;
}
bool batchable(O k) {
    const auto owner = spec(k).owner;
    return reference_property(owner) || owner == Owner::Response || owner == Owner::Equilibrium || owner == Owner::Electrolyte || owner == Owner::Virial;
}

const char* observation_status_name(ObservationStatus status) noexcept {
    constexpr const char* names[] = {"not_evaluated", "available", "reference_unavailable", "density_unavailable",
        "central_solve_unavailable", "topology_event", "missing_molar_mass", "thermochemistry_unavailable",
        "nonpositive_log_argument", "action_unavailable", "nonfinite", "inadmissible_trial", "held_species"};
    const auto index = static_cast<std::size_t>(status);
    return index < std::size(names) ? names[index] : "unknown";
}

// A log-linear prediction is already in natural-log units. Difference rows use
// their declared physical scale; a check uses native units or decades instead.
struct ResidualChart {
    bool log_prediction, log_target;
    double target, scale;

    double slope(double y) const { return (log_prediction ? 1.0 / y : 1.0) / scale; }
    double error(double y) const {
        if (!log_target) return (y - target) / scale;
        if (!log_prediction) return (y - std::log(target)) / scale;
        const double gap = y - target;
        return (std::abs(gap) < policy::LOG_RATIO_NEAR_UNITY.value * target
            ? std::log1p(gap / target) : std::log(y) - std::log(target)) / scale;
    }
};
static ResidualChart residual_chart(const Observation& row) {
    const bool log = row.form == ResidualForm::LogRatio;
    return {log && row.kind != O::LogLinear, log, row.observed, log ? 1.0 : row.scale};
}

std::optional<double> residual(const Observation& row, double value, ObservationStatus& status) {
    const auto chart = residual_chart(row);
    if (chart.log_prediction && (!(value > 0) || !(chart.target > 0))) {
        status = Status::NonpositiveLogArgument;
        return {};
    }
    const auto result = chart.error(value);
    if (std::isfinite(result)) return result;
    status = Status::Nonfinite;
    return {};
}

double residual_slope(const Observation& row, double value) { return residual_chart(row).slope(value); }

std::pair<double, double> check_error(CheckMetric metric, const Observation& row, double value) {
    const bool decades = metric == CheckMetric::AbsoluteLog10Ratio;
    const bool logged = row.kind == O::LogLinear;
    const ResidualChart chart{decades && !logged, decades && (!logged || row.form == ResidualForm::LogRatio),
                              row.observed, decades ? std::log(10.0) : 1.0};
    if (!std::isfinite(value) || (chart.log_prediction && (!(value > 0) || !(chart.target > 0)))) return {NAN, NAN};
    return {chart.error(value), chart.slope(value)};
}

Observation pressure_reference_row(const Observation& observation) {
    auto reference = observation;
    reference.kind = O::EquilibriumPressure;
    reference.problem = *observation.pressure_reference;
    reference.pressure_reference.reset();
    return reference;
}

static bool formula_activity(ObservationKind kind) {
    return kind == O::MeanIonicActivityCoefficient || kind == O::OsmoticCoefficient;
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
    const auto owner = spec(left.kind).owner;
    if (left.countercurrent || right.countercurrent || !batchable(left.kind) || owner != spec(right.kind).owner) return false;
    if (owner == Owner::Excess) return same_pressure_point(left, right) && left.pure_branches == right.pure_branches;
    if (owner == Owner::Insertion || owner == Owner::Response) return same_pressure_point(left, right);
    if (owner == Owner::Virial)
        return core::bitwise_equal(left.temperature, right.temperature) && core::bitwise_equal(left.composition, right.composition);
    if (owner == Owner::Electrolyte)
        return (left.kind == right.kind || (formula_activity(left.kind) && formula_activity(right.kind) && left.molality > 0.0))
            && same_electrolyte_inputs(left, right);
    if (left.kind == O::PhaseSolventActivity || right.kind == O::PhaseSolventActivity)
        if (left.kind != right.kind || left.phase != right.phase || left.species != right.species) return false;
    return equilibrium::same_problem_state(left.problem, right.problem);
}

static bool positive(double value) { return std::isfinite(value) && value > 0.0; }

bool validate_declaration(const Observation& row, const HelmholtzModel& model, const CalibrationLaws& calibration_laws) {
    const auto& parameters = model.parameters();
    const auto components = parameters.component_count();
    const auto k = row.kind;
    if (k == O::Stability) {
        require(row.form == ResidualForm::Difference && row.observed == 0.0, "zero Difference stability requirement");
        require(row.stability_options.mode == DiscoveryMode::Full
            && !row.stability_options.evaluate_supplied_trials && !row.stability_options.prepared_trials, "Full optimized stability trials");
        require(!row.problem.pressure.free && std::all_of(row.problem.phases.begin(), row.problem.phases.end(),
            [](const auto& p) { return p.kind == PhaseKind::Liquid; }), "declared liquid parent at fixed pressure");
        require(positive(row.pressure_ratio), "positive pressure ratio");
        if (row.pressure_reference) validate_declaration(pressure_reference_row(row), model);
    }
    require(!row.problem.spinodal && !row.final_problem.spinodal, "without spinodal conditions");
    require(!row.problem.discovery && !row.final_problem.discovery, "declared phases (including critical cells)");
    // Only the selected fluid and solid observables admit solids.
    require(row.final_problem.solids.empty() && (row.problem.solids.empty() || (spec(k).selection & CanHaveSolids)),
        "solids only for phase mole fraction, amount ratio, partial pressure, phase density, log-linear, solid amount or solid saturation index");
    require(row.solvent.has_value() == (k == O::PhaseSoluteActivity)
        && (!row.negative_log10 || row.solvent), "solute activity reference");
    const bool cell = k == O::CellPotential;
    require((spec(k).formula == Formula::LogLinear) == !row.log_terms.empty(), "log-linear terms");
    require((k == O::CountercurrentConcentration) == row.countercurrent.has_value(), "countercurrent stages");
    if (k == O::PhaseSoluteActivity)
        require(row.form == ResidualForm::Difference, "solute log activity uses Difference");
    if (cell) {
        const auto& problem = row.problem;
        require(positive(row.electron_count), "cell electron count must be finite and positive");
        require(row.form == ResidualForm::Difference && row.phase == 0
            && !problem.temperature.free && !problem.temperature.absent && positive(problem.temperature.value)
            && !problem.pressure.free && !problem.pressure.absent && positive(problem.pressure.value)
            && problem.phases.size() == 1 && problem.phases.front().kind == PhaseKind::Liquid,
            "cell potential requires Difference and one liquid at fixed T/P");
        const auto law = calibration_laws.find(row.reaction);
        require(law != calibration_laws.end(), "cell potential requires a named calibration law");
        (void)evaluate_reaction_properties(law->second, problem.temperature.value);
    }
    double charge = 0.0, magnitude = 0.0;
    for (const auto& [weight, term] : row.log_terms) {
        require(std::isfinite(weight) && weight != 0.0 && term.kind != O::LogLinear && spec(term.kind).owner == Owner::Equilibrium
            && term.log_terms.empty() && !term.countercurrent && same_problem_state(row.problem, term.problem),
            "log-linear terms must select positive quantities of one solved problem");
        (void)validate_declaration(term, model);
        if (cell) {
            require((term.kind == O::PhaseSoluteActivity || term.kind == O::PhaseSolventActivity)
                && term.phase == 0 && term.species.size() == 1 && term.species.front() < components
                && !term.negative_log10, "cell terms require solute ln activity or solvent activity");
            const double term_charge = weight * parameters.charge_number[term.species.front()];
            charge += term_charge;
            magnitude += std::abs(term_charge);
        }
    }
    require(!cell || (std::isfinite(magnitude) && std::abs(charge) <= 8 * std::numeric_limits<double>::epsilon() * magnitude),
        "cell terms must be charge-neutral");
    require(k != O::PhaseBulkRelativePermittivity || parameters.permittivity_form.declared(),
        "bulk relative permittivity requires a declared permittivity form");
    require(row.site.has_value() == (k == O::AssociationSiteFraction),
        "association site selector is required for association site fraction only");
    require(std::isfinite(row.observed), "observed value");
    require(k != O::AssociationSiteFraction || (row.observed >= 0.0 && row.observed <= 1.0),
        "association site fraction target in [0, 1]");
    require(row.form != ResidualForm::LogRatio || row.observed > 0.0, "positive LogRatio observation");
    require(row.form == ResidualForm::LogRatio
            || (positive(row.scale)), "scale");
    require(!row.mass_basis || k == O::Density
            || k == O::PhaseDensity, "mass basis is defined only for a density");
    if (row.countercurrent) {
        const auto& linked = *row.countercurrent;
        const auto finite = [&](const auto& row) { return row.size() == components
            && std::all_of(row.begin(), row.end(), [](double v) { return std::isfinite(v); }); };
        require(!linked.stages.empty() && linked.fixed_feeds.size() == linked.stages.size()
            && std::all_of(linked.fixed_feeds.begin(), linked.fixed_feeds.end(), finite), "countercurrent fixed feed for every stage");
        require(positive(linked.volume_m3) && positive(linked.link_tolerance) && linked.max_sweeps > 0, "countercurrent positive volume, link tolerance and sweep budget");
        const auto& charges = parameters.charge_number;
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
                && stage.feed.kind == FeedKind::Amounts && stage.phases.size() == 2
                && stage.phases[0].name != stage.phases[1].name
                && std::all_of(stage.phases.begin(), stage.phases.end(), [](const auto& phase) {
                    return phase.kind == PhaseKind::Liquid && phase.is_free() && phase.support_declared
                        && !phase.support.empty() && phase.declared_composition_guess;
                }), "countercurrent stage needs fixed T/P, a molar feed and two declared liquid phases with starts");
        }
        const auto& support = linked.stages.back().phases.front().support;
        require(row.species.size() == 1 && std::find(support.begin(), support.end(), row.species[0]) != support.end(),
            "countercurrent terminal component must be in the aqueous support");
        return false;
    }
    require(!row.finite_solute_molalities || k == O::MeanIonicActivityCoefficient,
            "full solute molalities require mean ionic activity");
    if (row.finite_solute_molalities)
        (void)formula_composition(row.composition, model.parameters(), row.ion_indices,
            row.stoichiometry, row.molality, row.finite_solute_molalities);
    if (reference_property(spec(k).owner)) {
        require(positive(row.temperature) && positive(row.pressure), "positive finite T/P");
        if (spec(k).owner == Owner::Excess) {
            model.validate_composition(row.composition);
            require(row.branch != DensityBranch::Unspecified, "excess requires a mixture branch");
            require(row.pure_branches.size() == components, "excess requires component-order pure branches");
            for (std::size_t i = 0; i < components; ++i)
                require(!row.composition[i] || row.pure_branches[i] != DensityBranch::Unspecified,
                    "excess requires a pure branch for each occupied component");
        } else {
            model.validate_electroneutrality(row.composition);
            require(row.branch == DensityBranch::Liquid, "insertion requires a liquid background");
            require(row.species.size() == 1 && row.species.front() < components && !row.composition[row.species.front()],
                "insertion requires one absent solute");
        }
        return false;
    }
    if (spec(k).owner == Owner::Virial) {
        model.validate_virial_inputs(row.temperature, row.composition);
        return false;
    }
    if (electrolyte_observation(k)) {
        require(positive(row.temperature) && positive(row.pressure), "positive finite T/P");
        require(row.branch == DensityBranch::Liquid && row.composition.size() == components, "liquid composition");
        require(std::isfinite(row.molality) && row.molality >= 0.0, "molality");
        if (k == O::BulkRelativePermittivity) {
            const auto admit = [&](const auto& x) {
                require(x.size() == components && std::all_of(x.begin(), x.end(), [](double v) { return std::isfinite(v) && v >= 0.0; })
                    && std::abs(std::accumulate(x.begin(), x.end(), 0.0) - 1.0) <= policy::COMPOSITION_SUM_TOLERANCE.value, "permittivity composition");
            };
            admit(row.composition);
            if (!row.reference_composition.empty()) admit(row.reference_composition);
        } else if (k == O::MixtureOsmoticCoefficient) {
            model.validate_electroneutrality(row.composition);
            std::size_t solvents = 0, solvent = 0;
            double solute = 0.0;
            for (std::size_t i = 0; i < components; ++i) if (row.composition[i] > 0.0) {
                if (parameters.charge_number[i] == 0) { ++solvents; solvent = i; } else solute += row.composition[i];
            }
            require(solvents == 1 && solute / (row.composition[solvent] * parameters.molar_mass_kg_per_mol[solvent])
                >= policy::OSMOTIC_MOLALITY_FLOOR.value, "osmotic domain: one neutral solvent, solute molality above the floor");
        } else {
            const auto formula = [&](const auto& x) { return formula_composition(x, parameters, row.ion_indices, row.stoichiometry, 1.0); };
            (void)formula(row.composition);
            if (k == O::OsmoticCoefficient)
                require(row.molality >= policy::OSMOTIC_MOLALITY_FLOOR.value
                    && std::count_if(row.composition.begin(), row.composition.end(), [](double x) { return x > 0.0; }) == 1, "osmotic domain");
            if (k == O::SolvationGibbsEnergy || k == O::TransferGibbsEnergy)
                require(row.species.size() == 1 && (row.species[0] == row.ion_indices[0]
                    || row.species[0] == row.ion_indices[1]), "selected ion");
            if (k == O::TransferGibbsEnergy)
                (void)formula(row.reference_composition);
        }
        return false;
    }
    if (k == O::LogEquilibriumConstant) {
        require(!row.problem.temperature.free && !row.problem.temperature.absent && positive(row.problem.temperature.value) && row.form == ResidualForm::Difference, "ln K needs fixed positive T and Difference");
        validate(CoordinateSet{{{{}, 0.0, 1.0, -HUGE_VAL, HUGE_VAL, ReactionCoordinate{row.reaction}}}}, model.parameters(), {row}, model.thermochemistry());
        return false;
    }
    if (k == O::SaturationCappedAdditionEnthalpy) {
        require(row.form == ResidualForm::Difference, "capped addition uses Difference");
        require(positive(row.basis_amount) && positive(row.loading_cap), "positive basis and cap");
        require(row.composition.size() == components
            && std::count(row.composition.begin(), row.composition.end(), 1.0) == 1
            && std::count(row.composition.begin(), row.composition.end(), 0.0) == components - 1, "pure added feed");
    }
    if (spec(k).owner == Owner::Response)
        require(row.branch != DensityBranch::Unspecified, "response requires a declared density branch");
    if (pressure_closed(k) || k == O::AdditionEnthalpy) {
        require(positive(row.temperature), "temperature");
        require(positive(row.pressure), "pressure");
        require(row.composition.size() == components, "composition");
        if (k != O::AdditionEnthalpy) return false;
    }
    return true;
}

static void validate_compiled(const Observation& row, const HelmholtzModel& model,
    const CompiledSystem* prepared, const CompiledSystem* final_prepared = nullptr) {
    const auto k = row.kind;
    const auto& parameters = model.parameters();
    if (k == O::SaturationCappedAdditionEnthalpy) {
        const auto seed = compile_problem(model, row.final_problem);
        const auto initial = compile_problem(model, row.problem);
        require(!row.problem.temperature.free && !row.problem.pressure.free
            && row.problem.temperature.value == row.temperature && row.problem.pressure.value == row.pressure
            && !row.final_problem.temperature.free && row.final_problem.temperature.value == row.temperature
            && row.final_problem.pressure.free && seed.pinned_count == 1, "isobaric initial and bubble endpoint");
        auto fixed = row; fixed.kind = O::AdditionEnthalpy;
        const auto species = std::find(row.composition.begin(), row.composition.end(), 1.0) - row.composition.begin();
        require(parameters.charge_number[species] == 0, "neutral added feed");
        fixed.feed_amount = seed.n_feed[species] - initial.n_feed[species];
        validate(fixed, model, &initial);
        return;
    }
    std::optional<CompiledSystem> owned;
    const auto& compiled = prepared ? *prepared : owned.emplace(compile_problem(model, row.problem));
    if (k == O::AdditionEnthalpy) {
        require(positive(row.feed_amount), "feed amount");
        std::optional<CompiledSystem> owned_final;
        const auto& final = final_prepared ? *final_prepared : owned_final.emplace(compile_problem(model, row.final_problem));
        require(compiled.problem.reactions.size() == final.problem.reactions.size(), "endpoint reaction count");
        for (std::size_t r = 0; r < compiled.problem.reactions.size(); ++r)
            require(same_reaction(compiled.problem.reactions[r], final.problem.reactions[r]), "endpoint reaction declaration");
        require(compiled.problem.source_reference == final.problem.source_reference, "endpoint source reference");
        for (std::size_t i = 0; i < parameters.component_count(); ++i)
            require(std::abs(final.n_feed[i] - compiled.n_feed[i] - row.feed_amount * row.composition[i])
                <= policy::ADDITION_MATERIAL_BALANCE.value * std::max({1.0, std::abs(final.n_feed[i]), std::abs(compiled.n_feed[i])}),
                ("material balance component " + std::to_string(i)).c_str());
        return;
    }
    if (k == O::EquilibriumIsobaricHeatCapacity) {
        require(compiled.admits_apparent_cp(), "apparent Cp requires driven T/P or free T with a fixed-P enthalpy target");
        return;
    }
    if (spec(k).formula == Formula::LogLinear) {
        for (const auto& [weight, term] : row.log_terms) {
            if (k == O::CellPotential) {
                const auto& support = compiled.problem.phases.front().support;
                require(std::find(support.begin(), support.end(), term.species.front()) != support.end(),
                    "cell activity is nonpositive: species outside the liquid support");
            }
            validate_compiled(term, model, &compiled);
        }
        return;
    }
    if (k == O::SolidAmount || k == O::SolidSaturationIndex) {
        require(row.phase < compiled.problem.solids.size(), "solid index");
        const auto& amount = compiled.problem.solids[row.phase].amount;
        if (k == O::SolidAmount) require(amount.kind == AmountKind::Free, "solid amount requires a Free solid");
        else {
            require(amount.kind == AmountKind::Pinned && amount.fraction == 0.0,
                "solid saturation index requires a Pinned(0) solid");
            require(!compiled.problem.temperature.free && !compiled.problem.temperature.absent,
                "solid saturation index requires fixed T");
        }
        return;
    }
    require(row.phase < compiled.problem.phases.size(), "phase index");
    if (k == O::AssociationSiteFraction)
        validate_phase_site(model.parameters(), compiled.problem.phases[row.phase], row.site);
    const auto& phase = compiled.problem.phases[row.phase];
    if (k == O::EnthalpyOfVaporization) {
        const auto& problem = compiled.problem;
        require(problem.phases.size() == 2 && compiled.pinned_count == 1
            && problem.temperature.free != problem.pressure.free && !compiled.has_caloric_condition() && !problem.volume_m3
            && !compiled.has_reaction && !compiled.has_ions && !problem.loading && !problem.prescribed_liquid_composition,
            "enthalpy of vaporization requires a pure saturation declaration with fixed T or P");
        require(row.denominator_phase < problem.phases.size() && phase.kind == PhaseKind::Vapor
            && problem.phases[row.denominator_phase].kind == PhaseKind::Liquid,
            "enthalpy of vaporization requires vapor phase and liquid denominator phase");
        require(phase.support.size() == 1 && phase.support == problem.phases[row.denominator_phase].support,
            "enthalpy of vaporization requires the same single supported component in both phases");
    }
    if (k == O::PhaseSolventActivity) {
        require(!compiled.problem.temperature.free && !compiled.problem.pressure.free, "solvent activity requires fixed T/P");
        require(phase.kind == PhaseKind::Liquid, "liquid solvent activity");
        require(row.species.size() == 1 && row.species[0] < parameters.component_count(), "one solvent species");
        const auto solvent = row.species[0];
        require(parameters.charge_number[solvent] == 0 && parameters.molar_mass_kg_per_mol[solvent] > 0.0, "neutral solvent with molar mass");
        require(std::isfinite(row.analytical_solute_molality) && row.analytical_solute_molality >= 0.0, "analytical solute molality");
    }
    if (k == O::PhaseSoluteActivity) {
        const auto solvent = *row.solvent;
        require(!compiled.problem.temperature.free && !compiled.problem.pressure.free, "solute activity requires fixed T/P");
        require(phase.kind == PhaseKind::Liquid && solvent < parameters.component_count()
            && std::find(phase.support.begin(), phase.support.end(), solvent) != phase.support.end()
            && parameters.charge_number[solvent] == 0 && parameters.molar_mass_kg_per_mol[solvent] > 0.0,
            "solute activity requires a supported neutral liquid solvent with molar mass");
        require(row.species.size() == 1 && row.species[0] != solvent, "one species distinct from its reference solvent");
    }
    if (!(spec(k).selection & Species)) return;
    const auto check_species = [&](std::size_t phase, const auto& species_set) {
        require(phase < compiled.problem.phases.size(), "denominator phase index");
        require(!species_set.empty(), "species set is empty");
        const auto& support = compiled.problem.phases[phase].support;
        std::set<std::size_t> seen;
        for (const auto species : species_set) {
            require(seen.insert(species).second, "species repeated");
            require(std::find(support.begin(), support.end(), species) != support.end(), "species outside the phase support");
        }
    };
    check_species(row.phase, row.species);
    if (k == O::PhaseAmountRatio) check_species(row.denominator_phase, row.denominator_species);
}

void validate(const Observation& row, const HelmholtzModel& model, const CompiledSystem* prepared, const CalibrationLaws& calibration_laws) {
    if (!validate_declaration(row, model, calibration_laws)) return;
    if (row.kind == O::Stability && row.pressure_reference)
        validate_compiled(pressure_reference_row(row), model, nullptr);
    validate_compiled(row, model, prepared);
}

static Prediction unavailable_solve(Prediction result, const std::exception& failure,
    ObservationStatus status = Status::CentralSolveUnavailable, const char* operation = "prediction solve") {
    result.status = status;
    if (const auto* record = dynamic_cast<const core::ConvergenceFailure*>(&failure))
        result.convergence = result.refusal_convergence = record->record;
    retain_density_failure(result.first_numerical_failure, failure, operation);
    result.message = failure.what();
    return result;
}

template<class Result>
static void refuse(Result& result, Status status, std::string message = {}) {
    result.status = status;
    result.message = std::move(message);
}

template<class Result>
static void retain(Result& result, const SolvedStateActionResult& action) {
    if (action.property_diagnostics)
        core::retain_first(result.first_numerical_failure, action.property_diagnostics->first_numerical_failure);
}

static std::string action_message(const SolvedStateActionResult& action) {
    return std::string(solved_state_status_name(action.status)) + ": " + action.diagnostic_message.value_or("");
}

static PredictionGradient unavailable_gradient(const Prediction& center) {
    PredictionGradient result;
    refuse(result, center.status, center.message);
    result.first_numerical_failure = center.first_numerical_failure;
    result.refusal_convergence = center.refusal_convergence;
    return result;
}

static PredictionGradient unavailable_gradient(Status status, std::string message) {
    PredictionGradient result;
    refuse(result, status, std::move(message));
    return result;
}

template<class Visit>
static void countercurrent_links(const Countercurrent& stages, std::size_t stage, Visit visit) {
    if (stage) visit(stage - 1, 0, stages.aqueous_transfer);
    if (stage + 1 < stages.stages.size()) visit(stage + 1, 1, stages.organic_transfer);
}

static double stage_amount(const EquilibriumResult& state, std::size_t phase, std::size_t species, std::size_t n) {
    return state.amounts[phase] * state.mole_fractions[phase * n + species];
}

static Prediction predict_countercurrent(const HelmholtzModel& model, const Observation& row, const Prediction* prior,
    std::chrono::steady_clock::time_point deadline) {
    const auto& linked = *row.countercurrent;
    const auto count = linked.stages.size(), n = model.parameters().component_count();
    auto center = std::make_shared<Prediction::CountercurrentCenter>(
        Prediction::CountercurrentCenter{linked, std::vector<std::optional<CompiledSystem>>(count),
            std::vector<std::optional<EquilibriumResult>>(count)});
    Prediction result;
    result.countercurrent = center;
    result.unit = spec(row.kind).unit;
    DriverLimits limits{};
    limits.iterations = std::numeric_limits<std::size_t>::max();
    limits.deadline = deadline;
    const auto solve = [&](std::size_t i, const std::vector<double>& feed) {
        try {
            limits.check();
            auto problem = linked.stages[i];
            problem.feed.values = feed;
            auto compiled = compile_problem(model, problem);
            auto state = try_solve_compiled(compiled, center->solved[i], nullptr, &limits);
            core::retain_first(result.first_numerical_failure, state.first_numerical_failure);
            if (state.failure) std::rethrow_exception(state.failure);
            const bool topology = state.topology_event != TopologyEvent::None;
            const bool available = !topology && state.success && state.has_state() && state.phase_count == 2
                && state.amounts[0] > 0.0 && state.amounts[1] > 0.0;
            if (available) center->compiled[i] = std::move(compiled);
            else {
                result.refusal_convergence = solve_refusal(state);
                refuse(result, topology ? Status::TopologyEvent : Status::CentralSolveUnavailable, state.solver_status + ": " + state.message);
            }
            center->solved[i] = std::move(state);
            if (available) return true;
        } catch (const std::exception& failure) {
            const bool runtime = dynamic_cast<const std::runtime_error*>(&failure);
            if (!runtime && !dynamic_cast<const std::invalid_argument*>(&failure) && !dynamic_cast<const std::domain_error*>(&failure)) throw;
            result = unavailable_solve(std::move(result), failure, runtime ? Status::CentralSolveUnavailable : Status::InadmissibleTrial);
        }
        result.message = "countercurrent stage " + std::to_string(i + 1) + ": " + result.message;
        result.refused_operation = Operation::central_solve;
        if (!result.refusal_convergence) result.refusal_convergence = core::refusal(result.message);
        limits.retain_denial(*result.refusal_convergence);
        core::retain_first(result.first_numerical_failure, result.refusal_convergence);
        return false;
    };
    const auto feed = [&](std::size_t stage) {
        auto values = linked.fixed_feeds[stage];
        countercurrent_links(linked, stage, [&](std::size_t from, std::size_t phase, const auto& transfer) {
            for (auto j : linked.stages[from].phases[phase].support) {
                const auto amount = stage_amount(*center->solved[from], phase, j, n);
                for (std::size_t k = 0; k < n; ++k) values[k] += transfer[j][k] * amount;
            }
        });
        return values;
    };
    if (prior && prior->status == Status::Available && prior->countercurrent && prior->countercurrent->solved.size() == count)
        center->solved = prior->countercurrent->solved;
    else if (count > 1)
        for (std::size_t i = 0; i < count; ++i) if (!solve(i, linked.stages[i].feed.values)) return result;
    auto limit = policy::COUNTERCURRENT_LINK_TOLERANCE;
    limit.value = linked.link_tolerance;
    core::Convergence closure;
    closure.criterion = std::make_shared<const policy::Tolerance>(limit);
    std::size_t worst = 0;
    for (std::size_t sweep = 0; sweep < linked.max_sweeps; ++sweep) {
        for (std::size_t i = 0; i < count; ++i) if (!solve(i, feed(i))) return result;
        closure.iterations = sweep + 1;
        closure.residual = 0.0;
        for (std::size_t i = 0; i < count; ++i) {
            const auto target = feed(i);
            for (std::size_t j = 0; j < n; ++j) {
                const auto delta = std::abs(target[j] - center->compiled[i]->n_feed[j]);
                const double error = std::isfinite(delta) ? delta : INFINITY;
                if (error > closure.residual) {
                    closure.residual = error;
                    worst = i;
                }
            }
        }
        closure.stop = core::classify(closure.residual, limit, {}, {}, closure.iterations == linked.max_sweeps);
        if (closure.stop == core::Stop::converged) {
            result.convergence = closure;
            result.requested_tolerance_met = true;
            finish(result, row, stage_amount(*center->solved.back(), 0, row.species.front(), n) / linked.volume_m3);
            return result;
        }
        if (closure.stop == core::Stop::nonfinite) break;
    }
    closure.cause = "countercurrent stage " + std::to_string(worst + 1)
        + (closure.stop == core::Stop::nonfinite ? ": nonfinite feed link discrepancy" : ": feed links exceed the declared tolerance");
    if (closure.stop == core::Stop::budget_exhausted) closure.limit = core::WorkLimit::iterations;
    result.convergence = result.refusal_convergence = closure;
    result.requested_tolerance_met = false;
    result.refused_operation = Operation::central_solve;
    core::retain_first(result.first_numerical_failure, closure);
    refuse(result, Status::CentralSolveUnavailable, closure.cause);
    return result;
}

Prediction predict_validated(const HelmholtzModel& model, const Observation& observation,
    std::shared_ptr<const equilibrium::PreparedSuppliedTrials> supplied, const Prediction* start,
    const equilibrium::EquilibriumWorkLimits* limits, std::vector<std::string> component_ids, const CalibrationLaws& calibration_laws) {
    using Clock = std::chrono::steady_clock;
    const auto kind = observation.kind;
    const bool restartable = kind == O::EquilibriumPressure
        || (kind == O::PartialPressure && observation.problem.pressure.free)
        || kind == O::EquilibriumIsobaricHeatCapacity || kind == O::SaturationCappedAdditionEnthalpy;
    if ((start || limits) && !restartable) throw std::invalid_argument("prediction kind does not accept a start or work limits");
    if (supplied && observation.kind != O::Stability)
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
        work.emplace();
        work->iterations = limits->iterations.value_or(std::numeric_limits<std::size_t>::max());
        work->deadline = deadline;
        if (limits->attempt_iterations) {
            if (*limits->attempt_iterations > static_cast<std::size_t>(std::numeric_limits<int>::max()))
                throw std::invalid_argument("attempt_iterations exceeds the Ipopt option range");
            work->attempt_iterations = *limits->attempt_iterations;
        }
    }
    Prediction result;
    try {
        if (!calibration_laws.empty()) validate_calibration_laws(calibration_laws, {observation});
        validate(observation, model, nullptr, calibration_laws);
        if (start && start->status != Status::Available) throw std::invalid_argument("start: unavailable prediction");
        if (start && !start->solved) throw std::invalid_argument("start: prediction carries no solved state (worker replies omit it)");
        if (start && start->component_ids != component_ids) throw std::invalid_argument("start: component order differs");
        result = predict(model, observation, {}, {}, nullptr, nullptr, nullptr, false,
            Clock::time_point::max(), {}, true, start, work ? &*work : nullptr, calibration_laws);
    } catch (const std::domain_error& failure) {
        result = unavailable_solve({}, failure);
        result.refused_operation = Operation::declaration;
    }
    if (restartable) {
        result.component_ids = std::move(component_ids);
        if (result.status != Status::Available) {
            if (!result.refused_operation) result.refused_operation = result.status == Status::ThermochemistryUnavailable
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

struct ElectrolyteOperands {
    std::optional<State> state, reference_state;
    std::optional<InfiniteDilutionReference> reference, second_reference;
    std::optional<ElectrolyteActivity> activity;
};

class Prediction::ElectrolyteCenter final {
public:
    std::shared_ptr<const char> model;
    Observation row;
    std::optional<ElectrolyteOperands> operands;
    Status failure = Status::NotEvaluated;
    std::string cause = {};
};
static std::optional<Dual> electrolyte_formula(const Observation& row, const ElectrolyteOperands& p,
    std::optional<std::size_t> column, ResidualEnergyAction& cause, std::string& message) {
    const auto term = [&](double center, auto derivative) { return dual(center, column ? derivative(*column) : 0.0); };
    if (row.kind == O::BulkRelativePermittivity) {
        const auto permittivity = [&](const State& state, const char* endpoint) {
            return term(state.bulk_relative_permittivity, [&](std::size_t k) {
                const auto& values = state.permittivity_parameter_derivative;
                if (k < values.size() && values[k]) return *values[k];
                if (message.empty()) {
                    const auto field = "permittivity_parameter_derivative[" + std::to_string(k) + "]";
                    message = std::string(endpoint) + ": " + field;
                    cause.status = k < values.size() ? PropertyActionStatus::Nonfinite : PropertyActionStatus::CentralPropertyUnavailable;
                    for (const auto& entry : state.unavailable_properties) if (entry.first == field) cause.status = entry.second;
                    core::retain_first(cause.diagnostics.first_numerical_failure, state.first_numerical_failure);
                }
                return std::numeric_limits<double>::quiet_NaN();
            });
        };
        auto sample = permittivity(*p.state, "sample");
        return p.reference_state ? sample / permittivity(*p.reference_state, "reference") : sample;
    }
    if (row.kind == O::MeanIonicActivityCoefficient) {
        if (row.molality == 0) return Dual(1.);
        return term(p.activity->mean_ionic_molality_scale, [&](std::size_t k) {
            cause = p.activity->mean_ionic_parameter_derivative.at(k);
            return cause.action.value_or(NAN);
        });
    }
    if (row.kind == O::OsmoticCoefficient || row.kind == O::MixtureOsmoticCoefficient) {
        const auto& osmotic = p.activity->osmotic_coefficient;
        if (!osmotic || !std::holds_alternative<double>(*osmotic)) {
            message = "osmotic precision floor or missing pure solvent";
            return {};
        }
        return term(std::get<double>(*osmotic), [&](std::size_t k) { return p.activity->osmotic_parameter_derivative.at(k); });
    }
    const auto ion = row.species.front() == row.ion_indices.front() ? 0 : 1;
    const auto fugacity = [&](const InfiniteDilutionReference& ref, bool first) {
        return term(ref.log_fugacity[ion], [&](std::size_t k) {
            const auto& action = ref.parameter_derivative.at(k)[ion];
            if (first || cause.action) cause = action;
            return action.action.value_or(NAN);
        });
    };
    auto value = fugacity(*p.reference, true);
    if (p.second_reference) value -= fugacity(*p.second_reference, false);
    return value * (GAS_CONSTANT_J_PER_MOL_K * row.temperature);
}

static bool matching_electrolyte(const HelmholtzModel& model, const Observation& row, const Prediction& result) {
    const auto& center = result.electrolyte_center;
    if (!center || center->model != model.identity() || !same_state(center->row, row)) return false;
    if (!center->operands) return true;
    if (formula_activity(row.kind)) {
        if (row.molality > 0.0) return center->operands->activity.has_value();
        return row.kind == O::MeanIonicActivityCoefficient && row.molality == 0.0
            && (!row.finite_solute_molalities || std::all_of(row.finite_solute_molalities->begin(),
                row.finite_solute_molalities->end(), [](double m) { return m == 0.0; }));
    }
    return (row.kind != O::SolvationGibbsEnergy && row.kind != O::TransferGibbsEnergy) ||
        (row.species.size() == 1 && (row.species.front() == row.ion_indices[0] || row.species.front() == row.ion_indices[1]));
}

static void project_electrolyte(const HelmholtzModel& model, const Observation& row, Prediction& result) {
    result.value.reset();
    result.residual.reset();
    if (!matching_electrolyte(model, row, result))
        return refuse(result, Status::CentralSolveUnavailable, "electrolyte prediction model or observation mismatch");
    const auto& center = *result.electrolyte_center;
    const auto& operands = center.operands;
    if (!operands) return refuse(result, center.failure, center.cause);
    result.unit = spec(row.kind).unit;
    result.message.clear();
    ResidualEnergyAction cause;
    if (const auto value = electrolyte_formula(row, *operands, {}, cause, result.message)) finish(result, row, value->c[0]);
    else result.status = Status::ActionUnavailable;
}

static PredictionGradient electrolyte_gradient(const HelmholtzModel& model, const Observation& row, const Prediction& center,
    const std::vector<ObservationInputDirection>& inputs, std::size_t reaction_columns) {
    if (!matching_electrolyte(model, row, center))
        return unavailable_gradient(Status::ActionUnavailable, "electrolyte prediction model or observation mismatch");
    const auto& prepared = *center.electrolyte_center;
    const auto& operands = prepared.operands;
    if (!operands) {
        auto result = unavailable_gradient(center);
        refuse(result, prepared.failure, prepared.cause);
        return result;
    }
    PredictionGradient result;
    ResidualEnergyAction cause;
    const auto value = electrolyte_formula(row, *operands, {}, cause, result.message);
    auto status = value ? Status::Available : Status::ActionUnavailable;
    if (value && !std::isfinite(value->c[0])) return unavailable_gradient(Status::Nonfinite, "the predicted value is not finite");
    if (!value || !residual(row, value->c[0], status)) {
        result.status = status;
        if (status == Status::Nonfinite) result.message = "the residual is not finite";
        return result;
    }
    result.status = Status::Available;
    for (std::size_t k = 0; k < model.active_parameters().size(); ++k) {
        ResidualEnergyAction action;
        const auto term = electrolyte_formula(row, *operands, k, action, result.message);
        const double derivative = term ? term->c[1] : NAN;
        if (std::isfinite(derivative)) {
            action.action = derivative;
            action.status = PropertyActionStatus::Available;
        } else {
            if (action.action) action.status = PropertyActionStatus::Nonfinite;
            action.action.reset();
            result.status = Status::ActionUnavailable;
            if (result.message.empty())
                result.message = "electrolyte column: native action cause " + std::to_string(int(action.status));
        }
        core::retain_first(result.first_numerical_failure, action.diagnostics.first_numerical_failure);
        result.parameter_actions.push_back(std::move(action));
        result.value.push_back(derivative);
    }
    if (result.status != Status::Available) return result;
    if (!inputs.empty()) {
        if (row.finite_solute_molalities)
            return unavailable_gradient(Status::ActionUnavailable, "full solute input actions are not declared");
        if (!formula_activity(row.kind) || !operands->reference || !operands->activity || !(row.molality > 0.0))
            return unavailable_gradient(Status::ActionUnavailable, "electrolyte input action operands unavailable");
    }
    result.value.resize(model.active_parameters().size() + reaction_columns, 0.0);
    for (const auto& input : inputs) {
        const auto& d = input.state;
        auto action = electrolyte_input_action(model, row.temperature, row.pressure, row.composition,
            row.ion_indices, row.stoichiometry, row.molality, *operands->reference, *operands->activity,
            {d.temperature_k, d.pressure_pa, input.molality});
        core::retain_first(result.first_numerical_failure, action.first_numerical_failure);
        result.refusal_convergence = std::move(action.refusal_convergence);
        if (action.status != PropertyActionStatus::Available) result.message = std::move(action.message);
        const double derivative = row.kind == O::MeanIonicActivityCoefficient ? action.mean_ionic : action.osmotic;
        if (!std::isfinite(derivative)) {
            result.status = Status::ActionUnavailable;
            result.value.clear();
            break;
        }
        result.value.push_back(derivative);
    }
    return result;
}
static bool matching_state(const HelmholtzModel& model, const Observation& row, const Prediction& result) {
    if (!result.solved || !result.solved->has_state() || !result.compiled || result.compiled->model != &model
        || result.solved_request != result.compiled->source_request()
        || !same_result_origin(*result.compiled, *result.solved)
        || !result.compiled->source_compiled_as(*result.solved->declaration)) return false;
    if (row.kind != O::Stability || !row.pressure_reference)
        return same_solved_problem(*result.solved_request, row.problem);
    const auto& reference = result.pressure_reference;
    if (!reference || !reference->value || !reference->solved_request
        || !core::bitwise_equal(result.reference_pressure_ratio, row.pressure_ratio)
        || !same_problem_state(*reference->solved_request, *row.pressure_reference)) return false;
    auto effective = row.problem;
    effective.pressure.value = row.pressure_ratio * *reference->value;
    return same_solved_problem(*result.solved_request, effective);
}

// The same expression lists the native operands, reads central values, and projects first-order columns.
template<class Read, class Reference, class Refuse>
static Dual eval(const Observation& row, const EquilibriumResult& state, const Parameters& parameters,
    const Read& read, const Reference& reference, const Refuse& fail) {
    const auto& schema = spec(row.kind);
    const auto phase = row.phase, components = parameters.component_count();
    const auto fraction = [&](std::size_t p, std::size_t i) { return state.mole_fractions[p * components + i]; };
    const auto fetch = [&](Kind kind, std::size_t p, double value) { return read(row, observable(kind, p), value); };
    const auto sum = [&](std::size_t p, const auto& species) {
        Dual amount;
        for (auto i : species) {
            const double x = fraction(p, i);
            amount += read(row, observable(schema.observable, p, i),
                schema.formula == Formula::Ratio ? state.amounts[p] * x : x);
        }
        return amount;
    };
    switch (schema.formula) {
    case Formula::LogLinear: {
        Dual value;
        for (const auto& [weight, term] : row.log_terms) {
            const bool cell = row.kind == O::CellPotential;
            if (cell && fraction(term.phase, term.species.front()) <= 0.0) {
                fail(Status::NonpositiveLogArgument, "cell activity is nonpositive");
                return dual(NAN);
            }
            const auto operand = eval(term, state, parameters, read, reference, fail);
            if (cell && term.kind == O::PhaseSoluteActivity) {
                value += operand * weight;
                continue;
            }
            if (!std::isfinite(operand.c[0])) fail(Status::Nonfinite, "the predicted value is not finite");
            else if (operand.c[0] <= 0.0) fail(Status::NonpositiveLogArgument, "log-linear term is nonpositive");
            value += scalar_log(operand) * weight;
        }
        return value;
    }
    case Formula::Density: {
        const auto density = fetch(Kind::PhaseMolarDensity, phase, state.molar_densities[phase]);
        if (!row.mass_basis) return density;
        bool missing = false;
        const auto mass = molar_mass(parameters, [&](std::size_t i) {
            return read(row, observable(Kind::PhaseMoleFraction, phase, i), fraction(phase, i));
        }, missing);
        if (missing) fail(Status::MissingMolarMass, "");
        return density * mass;
    }
    case Formula::Fraction: {
        Dual selected, total;
        for (std::size_t p = 0; p < state.phase_count; ++p) {
            const auto amount = fetch(Kind::PhaseAmount, p, state.amounts[p]);
            if (p == phase) selected = amount;
            total += amount;
        }
        return selected / total;
    }
    case Formula::Sum: return sum(phase, row.species);
    case Formula::PressureTimesSum:
    case Formula::DensityTimesSum:
    case Formula::Ratio: {
        // Visit the selected phase before the multiplier or denominator in every projection mode.
        const auto numerator = sum(phase, row.species);
        if (schema.formula == Formula::PressureTimesSum) return numerator * fetch(Kind::Pressure, 0, *state.pressure);
        if (schema.formula == Formula::DensityTimesSum) return numerator * fetch(Kind::PhaseMolarDensity, phase, state.molar_densities[phase]);
        return numerator / sum(row.denominator_phase, row.denominator_species);
    }
    case Formula::Activity: {
        const auto value = read(row, observable(schema.observable, phase, row.species.front()), std::nullopt);
        const auto offset = reference(row);
        if (row.solvent) return (value - offset - std::log(parameters.molar_mass_kg_per_mol[*row.solvent])) * (row.negative_log10 ? -1.0 / std::log(10.0) : 1.0);
        const auto activity = scalar_exp(value - offset - std::log(*state.pressure / (GAS_CONSTANT_J_PER_MOL_K * *state.temperature)));
        if (!positive(activity.c[0])) fail(Status::Nonfinite, "nonfinite or nonpositive solvent activity");
        return activity;
    }
    case Formula::Vaporization: {
        const auto vapor = read(row, phase_residual_enthalpy(phase), std::nullopt);
        return vapor - read(row, phase_residual_enthalpy(row.denominator_phase), std::nullopt);
    }
    case Formula::Primitive:
        if (schema.observable == Kind::SolidAmount) return fetch(Kind::SolidAmount, phase, state.solid_amounts.at(phase));
        if (schema.observable == Kind::SolidSaturationIndex)
            return fetch(Kind::SolidSaturationIndex, phase, state.solid_affinity_decades.at(phase));
        if (schema.observable == Kind::Pressure) return fetch(Kind::Pressure, 0, *state.pressure);
        if (schema.observable == Kind::Temperature) return fetch(Kind::Temperature, 0, *state.temperature);
        return read(row, {schema.observable, schema.selection & Caloric ? 0 : phase, 0, {}, row.site}, std::nullopt);
    }
    throw std::logic_error("unknown observation formula");
}

static bool holds_species(const Observation& row, const EquilibriumResult& state, const CompiledSystem& compiled, Prediction& result) {
    if (!(spec(row.kind).selection & Species)) return false;
    const auto held = [&](std::size_t phase, const auto& species) {
        if (!std::all_of(species.begin(), species.end(), [&](auto i) {
            return std::any_of(state.held_species.begin(), state.held_species.end(),
                [&](const auto& cell) { return cell.phase == phase && cell.species == i; });
        })) return false;
        refuse(result, Status::HeldSpecies, "phase " + compiled.problem.phases[phase].name + " holds species");
        for (auto i : species) result.message += " " + std::to_string(i);
        return true;
    };
    return held(row.phase, row.species) || (row.kind == O::PhaseAmountRatio && held(row.denominator_phase, row.denominator_species));
}

static bool solvent_center(const HelmholtzModel& model, const EquilibriumResult& state, std::size_t solvent, Prediction& center) {
    std::vector<double> pure(model.parameters().component_count(), 0.0);
    pure[solvent] = 1.0;
    if (!center.reference || center.reference->model != model.identity()
        || !core::bitwise_equal(std::array{center.reference->temperature, center.reference->pressure},
                               std::array{*state.temperature, *state.pressure})
        || !core::bitwise_equal(center.reference->solvent_fractions, pure))
        center.reference = solvent_reference(model, *state.temperature, *state.pressure, pure);
    const auto& reference = *center.reference;
    if (reference.pure_solvent_state)
        core::retain_first(center.first_numerical_failure, reference.pure_solvent_state->first_numerical_failure);
    if (reference.solvent_status == PropertyActionStatus::Available && reference.pure_solvent_state) return true;
    refuse(center, Status::ReferenceUnavailable, reference.solvent_cause);
    center.refusal_convergence = reference.solvent_convergence;
    core::retain_first(center.first_numerical_failure, reference.solvent_convergence);
    return false;
}

static ResidualEnergyAction solute_partial(const HelmholtzModel& model, const EquilibriumResult& state,
    const Observation& row, const InfiniteDilutionReference& reference, std::size_t t, std::size_t p,
    std::optional<std::size_t> parameter = {}) {
    std::vector<double> insertion(model.parameters().component_count(), 0.0);
    insertion[row.species.front()] = 1.0;
    return reference_partial_from_state(model, *state.temperature, reference.solvent_fractions, insertion,
        t, p, parameter, *reference.pure_solvent_state, true);
}

static double activity_shift(const HelmholtzModel& model, const Observation& row, const EquilibriumResult& state, Prediction& result) {
    const auto solvent = row.solvent.value_or(row.species.front());
    if (!solvent_center(model, state, solvent, result)) return NAN;
    if (!row.solvent) {
        if (result.reference->pure_solvent_log_fugacity) return *result.reference->pure_solvent_log_fugacity;
        refuse(result, Status::ReferenceUnavailable, "pure solvent log fugacity unavailable");
        return NAN;
    }
    const auto offset = solute_partial(model, state, row, *result.reference, 0, 0);
    core::retain_first(result.first_numerical_failure, offset.diagnostics.first_numerical_failure);
    if (offset.action) return *offset.action;
    refuse(result, Status::ReferenceUnavailable, "infinite-dilution solute reference unavailable");
    result.refusal_convergence = offset.diagnostics.first_numerical_failure;
    return NAN;
}

static double solved_center(const HelmholtzModel& model, const Observation& row, const SolvedStateObservable& property,
    const EquilibriumResult& state, const CompiledSystem& compiled, Prediction& result) {
    if (property.kind == Kind::AssociationSiteFraction) {
        try {
            const auto sites = phase_site_values(model, state, property.phase);
            core::retain_first(result.first_numerical_failure, sites.first_numerical_failure);
            return sites.site_fractions.at(*property.site);
        } catch (const core::ConvergenceFailure& failure) {
            result = unavailable_solve(std::move(result), failure);
            return NAN;
        }
    }
    if (property.kind == Kind::PhaseBulkRelativePermittivity) {
        std::vector<std::vector<double>> composition;
        const auto n = model.parameters().component_count();
        for (std::size_t i = 0; i < n; ++i) composition.push_back({state.mole_fractions[property.phase * n + i]});
        return model.bulk_relative_permittivity_series({*state.temperature}, {state.molar_densities[property.phase]}, composition)[0];
    }
    SolvedStateActionDirection zero;
    zero.feed_amounts_mol.resize(model.parameters().component_count());
    zero.active_parameters.resize(model.active_parameters().size());
    const bool caloric = spec(row.kind).selection & Caloric;
    const auto action = caloric && model.solver_options().nested_solve
        ? solved_state_first_actions(compiled, state, {property}, {zero}, &result.caloric_center).front().results.front()
        : solved_state_actions(compiled, state, {{property}, {zero}}).results.front();
    retain(result, action);
    if (action.value) {
        if (caloric) result.unit = action.unit;
        return *action.value;
    }
    const auto status = action.status;
    const bool thermal = caloric && (status == ActionStatus::MissingThermochemistry
        || status == ActionStatus::OutsideInterval || status == ActionStatus::ReferenceUnavailable);
    refuse(result, thermal ? Status::ThermochemistryUnavailable : Status::ActionUnavailable,
        caloric ? action_message(action) : action.diagnostic_message.value_or("solved solvent log activity unavailable"));
    if (caloric) result.refused_operation = thermal ? Operation::thermochemistry : Operation::solved_state_action;
    result.refusal_convergence = action.refusal;
    return NAN;
}

// EqID: regression_cell_potential
static Dual cell_potential(const Observation& row, const ReactionLogPolynomial& law, Dual temperature,
    Dual log_quotient, const ReactionCoordinate* coordinate = nullptr) {
    auto ln_k = reaction_log_value(law, temperature);
    if (coordinate && coordinate->name == row.reaction) {
        const auto d = reaction_direction(*coordinate);
        ln_k.c[1] += reaction_log_value(
            ReactionLogPolynomial{d[0], d[1], d[2], d[3], law.reference_temperature, 0, 0, {}}, temperature.c[0]);
    }
    return (ln_k - log_quotient) * temperature * (GAS_CONSTANT_J_PER_MOL_K / (row.electron_count * FARADAY_C_PER_MOL));
}

static void project_solved(const HelmholtzModel& model, const Observation& row, Prediction& result,
    const CalibrationLaws& calibration_laws) {
    const auto& state = *result.solved;
    const auto& compiled = *result.compiled;
    result.unit = row.mass_basis ? "kg/m^3" : spec(row.kind).unit;
    result.status = Status::Available;
    // A log-linear row may use independent solvent and caloric references for its terms.
    Prediction nested;
    auto& center = spec(row.kind).formula == Formula::LogLinear ? nested : result;
    center.status = Status::Available;
    const Observation* current = nullptr;
    std::optional<SolvedStateActionBatch> vaporization;
    const auto read = [&](const Observation& leaf, const SolvedStateObservable& property, std::optional<double> direct) {
        if (center.status != Status::Available) return dual(NAN);
        if (current != &leaf) {
            if (holds_species(leaf, state, compiled, center)) return dual(NAN);
            if (spec(leaf.kind).formula == Formula::Activity &&
                !solvent_center(model, state, leaf.solvent.value_or(leaf.species.front()), center)) return dual(NAN);
            current = &leaf;
        }
        if (leaf.kind == O::EnthalpyOfVaporization) {
            if (!vaporization) {
                SolvedStateActionDirection zero;
                zero.feed_amounts_mol.resize(model.parameters().component_count());
                zero.active_parameters.resize(model.active_parameters().size());
                vaporization = solved_state_actions(compiled, state, {{phase_residual_enthalpy(leaf.phase), phase_residual_enthalpy(leaf.denominator_phase)}, {zero}});
            }
            const auto& action = vaporization->results[property.phase != leaf.phase];
            retain(center, action);
            if (!action.value || action.status == ActionStatus::NonuniqueCoalescedPhases) {
                refuse(center, action.status == ActionStatus::NonuniqueCoalescedPhases ? Status::TopologyEvent : Status::ActionUnavailable,
                    action_message(action));
                center.refusal_convergence = action.refusal;
            }
            return dual(action.value.value_or(NAN));
        }
        return dual(direct ? *direct : solved_center(model, leaf, property, state, compiled, center));
    };
    const auto value = eval(row, state, model.parameters(), read, [&](const Observation& leaf) {
        return dual(center.status == Status::Available ? activity_shift(model, leaf, state, center) : NAN);
    }, [&](Status status, const char* message) {
        if (center.status == Status::Available) refuse(center, status, message);
    });
    if (&center == &nested) {
        core::retain_first(result.first_numerical_failure, nested.first_numerical_failure);
        if (nested.status != Status::Available) {
            refuse(result, nested.status, std::move(nested.message));
            result.refusal_convergence = std::move(nested.refusal_convergence);
        }
    }
    if (result.status != Status::Available) return;
    const double projected = row.kind == O::CellPotential
        ? cell_potential(row, calibration_laws.at(row.reaction), dual(*state.temperature), value).c[0] : value.c[0];
    if (row.kind == O::PhaseSolventActivity) {
        result.analytical_osmotic_coefficient.reset();
        result.analytical_osmotic_cause.clear();
        if (row.analytical_solute_molality > 0.0)
            result.analytical_osmotic_coefficient = -std::log(projected)
                / (model.parameters().molar_mass_kg_per_mol[row.species.front()] * row.analytical_solute_molality);
        else result.analytical_osmotic_cause = "OsmoticUndefinedPureSolvent";
    }
    finish(result, row, projected);
}


class Prediction::VirialCenter final {
public:
    std::shared_ptr<const char> model;
    double temperature;
    std::vector<double> composition;
    VirialCoefficients coefficients;

    bool matches(const HelmholtzModel& eos, const Observation& row) const {
        return model == eos.identity() && core::bitwise_equal(temperature, row.temperature)
            && core::bitwise_equal(composition, row.composition);
    }
};

static void refuse_thermal(Prediction& result, ThermochemistryStatus thermal) {
    refuse(result, Status::ThermochemistryUnavailable, thermal == ThermochemistryStatus::MissingRecord ? "missing_record"
        : thermal == ThermochemistryStatus::OutsideInterval ? "outside_interval" : "nonfinite");
}

void project_prediction(const HelmholtzModel& model, const Observation& row, Prediction& result, const CalibrationLaws& calibration_laws) {
    const auto owner = spec(row.kind).owner;
    if (reference_property(owner)) {
        result.unit = spec(row.kind).unit;
        result.value.reset();
        result.residual.reset();
        result.message.clear();
        result.insertion.reset();
        const auto& center = result.reference_center;
        if (!center || center->model != model.identity() || !same_state(center->declaration, row))
            return refuse(result, Status::CentralSolveUnavailable, "reference prediction model or state mismatch");
        if (owner == Owner::Insertion) {
            const auto& probes = center->insertions;
            const auto found = std::find_if(probes.begin(), probes.end(), [&](const auto& item) {
                return row.species.size() == 1 && item.component_index == row.species.front();
            });
            if (found == probes.end())
                return refuse(result, Status::CentralSolveUnavailable, "insertion probe missing from reference prediction");
            result.insertion = {center, &*found};
            const auto& probe = *found;
            const bool gamma = row.kind == O::InfiniteDilutionActivityCoefficient;
            if (auto value = gamma ? probe.log_gamma_infinity : probe.henry_constant_px) return finish(result, row, *value);
            if (gamma && !probe.pure_liquid.cause.empty())
                return refuse(result, Status::ReferenceUnavailable, "pure liquid: " + probe.pure_liquid.cause);
            return refuse(result, probe.status == NeutralReferenceStatus::Nonfinite ? Status::Nonfinite : Status::ReferenceUnavailable,
                probe.message.empty() ? "nonfinite insertion result" : probe.message);
        }
        const auto& mix = *center->mixing;
        if (auto value = mix.results[row.kind == O::ExcessVolume].value) return finish(result, row, *value);
        if (!mix.mixture.cause.empty()) return refuse(result, Status::DensityUnavailable, "mixture: " + mix.mixture.cause);
        for (std::size_t i = 0; i < mix.pure.size(); ++i)
            if (!mix.pure[i].cause.empty())
                return refuse(result, Status::ReferenceUnavailable, "pure component " + std::to_string(i) + ": " + mix.pure[i].cause);
        return refuse(result, Status::Nonfinite, "excess property unavailable");
    }
    if (owner == Owner::Response) {
        result.unit = spec(row.kind).unit;
        result.message.clear();
        result.value.reset();
        result.residual.reset();
        if (!result.state || result.state->requested_density_branch != row.branch
            || !result.state->closed_at(model.identity(), row.temperature, row.pressure, row.composition))
            return refuse(result, Status::CentralSolveUnavailable, "response prediction model or state mismatch");
        const auto& state = *result.state;
        if (!positive(state.pressure_density_derivative))
            return refuse(result, Status::DensityUnavailable, "nonpositive mechanical slope");
        if (const auto value = state.*spec(row.kind).field) return finish(result, row, *value);
        if ((row.kind == O::SpeedOfSound || row.kind == O::JouleThomson)
            && state.thermochemistry_status != ThermochemistryStatus::Available)
            return refuse_thermal(result, state.thermochemistry_status);
        if (row.kind == O::SpeedOfSound && !state.molar_mass) return refuse(result, Status::MissingMolarMass);
        return refuse(result, Status::CentralSolveUnavailable, "response unavailable");
    }
    if (owner == Owner::Virial) {
        result.unit = spec(row.kind).unit;
        result.value.reset();
        result.residual.reset();
        if (!result.virial_center || !result.virial_center->matches(model, row))
            return refuse(result, Status::CentralSolveUnavailable, "virial prediction model or state mismatch");
        const auto& v = result.virial_center->coefficients;
        return finish(result, row, row.kind == O::SecondVirial ? v.second : v.third);
    }
    if (owner == Owner::Electrolyte) return project_electrolyte(model, row, result);
    if (owner != Owner::Equilibrium && owner != Owner::Stability) return;
    result.value.reset();
    result.residual.reset();
    if (!matching_state(model, row, result)) {
        result.stability.reset();
        result.reference.reset();
        result.caloric_center.reset();
        result.analytical_osmotic_coefficient.reset();
        return refuse(result, Status::CentralSolveUnavailable, "central solved state unavailable");
    }
    if (owner == Owner::Equilibrium) return project_solved(model, row, result, calibration_laws);
    result.stability = std::make_shared<StabilityMeasure>(stability_measure(*result.compiled, *result.solved, row.stability_options));
    for (auto& trial : result.stability->report.trials) {
        trial.optimizer.prepared_endpoint.reset();
        trial.optimizer.optimizer_state.reset();
    }
    result.unit = spec(row.kind).unit;
    if (result.stability->available) finish(result, row, *result.stability->value);
    else refuse(result, Status::CentralSolveUnavailable, result.stability->cause);
}
static Dual pressure_value(const HelmholtzModel& model, const Observation& row, Dual raw,
    const std::vector<double>& composition_action, bool& missing) {
    if (!row.mass_basis) return raw;
    return raw * molar_mass(model.parameters(), [&](std::size_t i) {
        return dual(row.composition[i], composition_action.empty() ? 0.0 : composition_action[i]);
    }, missing);
}

static PropertyObservable pressure_heat_capacity(O kind) {
    return kind == O::IsochoricHeatCapacity ? PropertyObservable::TotalIsochoricHeatCapacity : PropertyObservable::TotalIsobaricHeatCapacity;
}

static void publish_pressure(const HelmholtzModel& model, const Observation& row, State state, Prediction& result) {
    result.convergence = state.density_convergence;
    core::retain_first(result.first_numerical_failure, state.first_numerical_failure);
    result.branch = state.density_branch;
    result.stable_root_count = state.stable_root_count;
    if (spec(row.kind).owner == Owner::Response) {
        result.state = std::move(state);
        return project_prediction(model, row, result);
    }
    auto thermal = state.thermochemistry_status;
    std::optional<double> value;
    if (row.kind == O::FeedEnthalpy) {
        thermal = ThermochemistryStatus::MissingRecord;
        if (const auto& source = model.thermochemistry()) {
            ThermochemistryRecord record;
            record.standard_pressure = source->standard_pressure;
            std::vector<double> support;
            for (std::size_t i = 0; i < row.composition.size(); ++i) if (row.composition[i] > 0.0) {
                support.push_back(row.composition[i]);
                record.component_intervals.push_back(source->component_intervals[i]);
            }
            const auto ideal = evaluate_ideal_properties(record, row.temperature, state.molar_density, support);
            thermal = ideal.status;
            if (ideal.value) value = ideal.value->enthalpy + state.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value();
        }
    } else if (row.kind == O::Density) value = state.molar_density;
    else value = state.caloric(pressure_heat_capacity(row.kind));
    if (!value) return refuse_thermal(result, thermal);
    bool missing = false;
    const double projected = pressure_value(model, row, dual(*value), {}, missing).c[0];
    if (missing) return refuse(result, Status::MissingMolarMass);
    finish(result, row, projected);
    result.state = std::move(state);
}

static std::vector<PredictionGradient> pressure_gradients(const HelmholtzModel& model, const std::vector<const Observation*>& rows, const Prediction& center,
    const std::vector<ObservationInputDirection>& inputs, std::size_t reaction_columns) {
    const auto& row = *rows.front();
    const auto& state = center.state;
    const bool response = spec(row.kind).owner == Owner::Response;
    if (center.status != Status::Available && !(response && state))
        return std::vector(rows.size(), unavailable_gradient(center));
    std::optional<double> density;
    if (state && state->requested_density_branch == row.branch
        && state->closed_at(model.identity(), row.temperature, row.pressure, row.composition))
        density = state->molar_density;
    if (response && (!density ||
        std::any_of(rows.begin(), rows.end(), [&](const auto* item) { return !same_state(row, *item); })))
        return std::vector(rows.size(), unavailable_gradient(Status::ActionUnavailable, "response prediction model or state mismatch"));
    const auto anchor = row.branch != DensityBranch::Unspecified && density
        && properties::regular_density(*density, state->pressure_density_derivative, state->density_convergence) ? density : std::nullopt;
    const bool density_row = row.kind == O::Density;
    std::vector<PredictionGradient> results(rows.size());
    for (auto& result : results) result.status = Status::Available;
    if (response) {
        // A closed state is shared, but each response has its own prerequisites.
        auto projected = center;
        for (std::size_t i = 0; i < rows.size(); ++i) {
            project_prediction(model, *rows[i], projected);
            if (projected.status != Status::Available) results[i] = unavailable_gradient(projected);
        }
        if (std::none_of(results.begin(), results.end(), [](const auto& result) { return result.status == Status::Available; }))
            return results;
    }
    for (bool measured : {false, true}) {
        std::vector<PressureActionDirection> directions;
        if (measured) {
            for (auto& result : results) if (result.status == Status::Available)
                result.value.resize(model.active_parameters().size() + reaction_columns, 0.0);
            for (const auto& input : inputs)
                directions.push_back({input.state.temperature_k, input.state.pressure_pa, input.state.feed_amounts_mol, {}});
        } else for (const auto& parameter : model.active_parameters())
            directions.push_back({0.0, 0.0, std::vector<double>(model.parameters().component_count()),
                {{parameter.family, parameter.indices, 1.0}}});
        if (directions.empty()) continue;
        std::vector<PropertyObservable> properties;
        std::vector<std::size_t> indices;
        if (!density_row) for (const auto* item : rows) {
            const auto kind = item->kind;
            const auto observable = spec(kind).owner == Owner::Response ? spec(kind).response
                : !measured && kind == O::FeedEnthalpy ? PropertyObservable::ResidualEnthalpy : pressure_heat_capacity(kind);
            const auto found = std::find(properties.begin(), properties.end(), observable);
            indices.push_back(found - properties.begin());
            if (found == properties.end()) properties.push_back(observable);
        }
        const auto evaluate = [&](const auto& columns, auto start) {
            return model.pressure_first_actions(row.temperature, row.pressure, row.composition, row.branch, properties, columns, start);
        };
        const bool probe = !measured && anchor && directions.size() > 1 && !response;
        auto columns = probe ? evaluate(std::vector{directions.front()}, anchor) : evaluate(directions, measured ? density : anchor);
        const auto& first = columns.front();
        for (auto& result : results) core::retain_first(result.first_numerical_failure, first.diagnostics.first_numerical_failure);
        if (!measured && anchor && !first.density_structure_refused) {
            const bool retry = first.density_status != PropertyActionStatus::Available || !first.molar_density ||
                !properties::regular_density(*first.molar_density, first.diagnostics.pressure_density_derivative, first.density_convergence);
            if (probe || retry) columns = evaluate(directions, retry ? std::nullopt : anchor);
        }
        for (std::size_t i = 0; i < rows.size(); ++i) {
            auto& result = results[i];
            if (result.status != Status::Available) continue;
            for (std::size_t k = 0; k < columns.size(); ++k) {
                const auto& column = columns[k];
                core::retain_first(result.first_numerical_failure, column.diagnostics.first_numerical_failure);
                const bool density_failed = column.density_status != PropertyActionStatus::Available;
                const auto status = density_failed || density_row ? column.density_status : column.results[indices[i]].status;
                if (column.density_structure_refused || status != PropertyActionStatus::Available) {
                    if (measured || density_failed || column.density_structure_refused) result.refusal_convergence = column.density_convergence;
                    result.message = solved_state_status_name(solved_state_status(status));
                    if (measured) result.message = "pressure input action: " + result.message;
                    if (density_failed && !column.density_message.empty()) result.message += ": " + column.density_message;
                    result.value.clear();
                    result.status = Status::ActionUnavailable;
                    break;
                }
                bool missing = false;
                const auto raw = dual(density_row ? *column.molar_density : 0.0,
                    density_row ? column.density_action.front() : *column.results[indices[i]].action);
                const auto action = pressure_value(model, row, raw, measured ? directions[k].composition : std::vector<double>{}, missing).c[1];
                if (!std::isfinite(action)) {
                    result.value.clear();
                    result.status = Status::ActionUnavailable;
                    break;
                }
                result.value.push_back(action);
            }
        }
    }
    return results;
}
static constexpr auto unlimited = std::numeric_limits<std::size_t>::max();

static std::optional<DriverLimits> recovery_work(const DriverLimits* parent) {
    if (!parent) return {};
    constexpr auto local = static_cast<std::size_t>(policy::EQUILIBRIUM_RECOVERY_WORK.value);
    const bool bounded = parent->iterations != unlimited;
    const auto remaining = parent->iterations - std::min(parent->consumed, parent->iterations);
    auto work = DriverLimits::recovery_allowance(parent->deadline, bounded ? remaining : local);
    work.attempt_iterations = parent->attempt_iterations;
    if (bounded) for (auto* cap : {&work.evaluation_cap, &work.hessian_cap}) {
        const auto ratio = *cap / local;
        *cap = std::min(remaining, unlimited / ratio) * ratio;
    }
    return work;
}

static void charge_recovery(const DriverLimits* parent, const std::optional<DriverLimits>& work) {
    if (!work) return;
    parent->consumed += work->consumed;
    parent->evaluations += work->evaluations;
    parent->hessian_calls += work->hessian_calls;
    parent->attempts += work->attempts;
    parent->deny(work->refused);
}

enum class Endpoint { Initial, Final, Feed };

static void select_heat_endpoint(Observation& row, Endpoint endpoint, const EquilibriumProblem* final = nullptr) {
    row.kind = endpoint == Endpoint::Feed ? O::FeedEnthalpy : O::SystemEnthalpy;
    if (endpoint == Endpoint::Final) row.problem = final ? *final : row.final_problem;
    row.form = ResidualForm::Difference;
    row.observed = 0.0;
    row.scale = 1.0;
}

static bool same_heat_endpoint(const Observation& a, const Observation& b, bool feed) {
    return feed ? same_pressure_point(a, b) && a.mass_basis == b.mass_basis : same_state(a, b);
}

template<class Result>
static bool heat_refused(Result& endpoint, Endpoint kind, std::optional<core::Convergence>& first) {
    core::retain_first(endpoint.first_numerical_failure, first, true);
    core::retain_first(first, endpoint.first_numerical_failure);
    if (endpoint.status == Status::Available) return false;
    constexpr const char* names[]{"initial", "final", "feed"};
    std::string prefix = std::string(names[static_cast<std::size_t>(kind)]) + ":";
    if constexpr (std::is_same_v<Result, Prediction>) {
        if (!endpoint.refused_operation && endpoint.status == Status::ThermochemistryUnavailable)
            endpoint.refused_operation = Operation::thermochemistry;
        prefix += std::string(observation_status_name(endpoint.status)) + ": ";
    }
    endpoint.message.insert(0, prefix);
    return true;
}

static Dual addition_heat(Dual difference, Dual added, Dual feed) { return difference / added - feed; }

struct ObservationPredictor {
    using Point = std::optional<EquilibriumResult>;
    using Compiled = std::optional<CompiledSystem>;
    using Rows = std::vector<const Observation*>;
    const HelmholtzModel& model;
    ReferenceCache* references;
    std::chrono::steady_clock::time_point deadline;
    const DriverLimits* limits;
    const CalibrationLaws& calibration_laws;
    void bind() const { if (references) references->bind(model); }

    Prediction equilibrium(const Observation&, const Point&, Compiled, const Rows&, bool, const Prediction*) const;
    Prediction addition(const Observation&, const Point&, Compiled, const Rows&, const Prediction*) const;
    Prediction pressure(const Observation&, const Prediction*, const HelmholtzModel*, bool) const;
};

void set_previous_initial(ReferenceCache& cache, const Prediction* previous) {
    cache.fitted_initial = previous && previous->enthalpy_difference && previous->solved && previous->solved->has_state();
}

void clear_pressures(ReferenceCache& cache) { cache.pressures.clear(); }

static void check_start(const Prediction* previous, const CompiledSystem& compiled) {
    if (previous) if (auto reason = start_difference(previous->solved, compiled); !reason.empty())
        throw std::invalid_argument("start: " + reason);
}

Prediction ObservationPredictor::equilibrium(const Observation& row, const Point& start, Compiled prepared, const Rows& admission,
    bool recover, const Prediction* earlier) const {
    Prediction result;
    result.solver_options = row.problem.solver_options.resolved(model.solver_options());
    result.compiled = std::move(prepared);
    auto request = row.problem;
    auto operation = Operation::declaration;
    std::optional<core::Convergence> recovery_refusal;
    EquilibriumResult state;
    try {
        if (row.kind == O::Stability && row.pressure_reference) {
            const auto reference = pressure_reference_row(row);
            if (references) for (const auto& entry : references->pressures)
                if (same_state(reference, entry.first)) {
                    result.pressure_reference = std::make_shared<Prediction>(entry.second);
                    if (!admission.empty()) validate_compiled(reference, model, &*entry.second.compiled);
                    break;
                }
            if (!result.pressure_reference) {
                const ObservationPredictor single{model, nullptr, deadline, nullptr, calibration_laws};
                auto evaluated = single.equilibrium(reference, {}, {}, admission.empty() ? Rows{} : Rows{&reference}, recover, nullptr);
                if (references && evaluated.value) references->pressures.emplace_back(reference, evaluated);
                result.pressure_reference = std::make_shared<Prediction>(std::move(evaluated));
            }
            const auto& reference_state = *result.pressure_reference;
            if (!reference_state.value) {
                refuse(result, Status::CentralSolveUnavailable, "pressure reference: " + reference_state.message);
                result.refusal_convergence = reference_state.refusal_convergence;
                result.first_numerical_failure = reference_state.first_numerical_failure;
                core::retain_failure(result.first_numerical_failure, result.message, "prediction solve");
                return result;
            }
            result.reference_pressure_ratio = row.pressure_ratio;
            request.pressure.value = row.pressure_ratio * *reference_state.value;
            result.compiled.reset();
        }
        const auto& compiled = result.compiled ? *result.compiled : result.compiled.emplace(compile_problem(model, request));
        for (const auto* item : admission) validate_compiled(*item, model, &compiled);
        check_start(earlier, compiled);
        operation = Operation::central_solve;
        state = try_solve_compiled(compiled, earlier ? earlier->solved : start, nullptr, limits);
        if (state.failure) std::rethrow_exception(state.failure);
        if (!state.success && !earlier && recover && row.kind == O::EquilibriumPressure && compiled.has_reaction) {
            auto work = recovery_work(limits);
            state = recover_from_source(compiled, std::move(state), work ? &*work : nullptr, &recovery_refusal);
            charge_recovery(limits, work);
        }
    } catch (const std::exception& failure) {
        if (!dynamic_cast<const std::runtime_error*>(&failure) && !dynamic_cast<const std::domain_error*>(&failure)) throw;
        result = unavailable_solve(std::move(result), failure);
        result.refused_operation = operation;
        if (state.limit_record) result.refusal_convergence = std::move(state.limit_record);
        if (limits) {
            if (!result.refusal_convergence) result.refusal_convergence = core::refusal(result.message);
            limits->retain_denial(*result.refusal_convergence);
        }
        return result;
    }
    result.convergence = state.convergence;
    result.first_numerical_failure = state.first_numerical_failure;
    if (!state.success) core::retain_first(result.first_numerical_failure, state.convergence);
    result.requested_tolerance_met = state.requested_tolerance_met;
    result.message = state.solver_status + ": " + state.message;
    const bool topology = state.topology_event != TopologyEvent::None;
    if (topology || !state.success || !state.has_state()) {
        result.refused_operation = recovery_refusal ? Operation::source_recovery : operation;
        result.refusal_convergence = recovery_refusal.value_or(solve_refusal(state));
        if (limits) limits->retain_denial(*result.refusal_convergence);
        result.status = topology ? Status::TopologyEvent : Status::CentralSolveUnavailable;
        if (!topology && recover && row.kind == O::EquilibriumPressure) result.solved = std::move(state);
        return result;
    }
    for (std::size_t s = 0; s < row.problem.solids.size(); ++s) {
        const auto& solid = row.problem.solids[s];
        if (solid.amount.kind != AmountKind::Free || state.solid_amounts.at(s) > 0.0) continue;
        refuse(result, Status::TopologyEvent, "solid " + solid.name + " is absent at the solved state");
        result.refused_operation = operation;
        result.refusal_convergence = state.convergence;
        return result;
    }
    result.solved = std::move(state);
    result.solved_request = result.compiled->source_request();
    project_prediction(model, row, result, calibration_laws);
    return result;
}

Prediction ObservationPredictor::addition(const Observation& declaration, const Point& start, Compiled prepared,
    const Rows& admission, const Prediction* earlier) const {
    auto row = declaration;
    const bool capped = row.kind == O::SaturationCappedAdditionEnthalpy;
    Prediction cap;
    if (capped) {
        validate(row, model, prepared ? &*prepared : nullptr);
        if (!prepared) prepared = compile_problem(model, row.problem);
        check_start(earlier, *prepared);
        if (earlier && !earlier->saturation) throw std::invalid_argument("start: loading search unavailable");
        AffineLoading affine{prepared->n_feed, row.composition, row.loading_bounds[0], row.loading_bounds[1], 0, row.pressure};
        for (auto& value : affine.direction) value *= row.basis_amount;
        auto work = recovery_work(limits);
        if (work) work->attempt_cap = policy::EQUILIBRIUM_RECOVERY_WORK.value;
        cap.saturation = std::make_shared<SaturationSearch>(search_loading(model, row.final_problem, affine, row.loading_grid,
            work ? &*work : nullptr, deadline, row.loading_cap, earlier ? earlier->saturation.get() : nullptr));
        charge_recovery(limits, work);
        const auto& search = *cap.saturation;
        cap.first_numerical_failure = search.first_numerical_failure;
        if (!search.complete || !search.causes.empty()) {
            cap.status = Status::CentralSolveUnavailable;
            cap.refusal_convergence = search.refusal_convergence;
            cap.refused_operation = search.refused_operation;
            for (const auto& cause : search.causes) cap.message += "saturation:" + cause + ";";
            return cap;
        }
        if (search.accepted) {
            const auto& state = search.candidates[*search.accepted].state;
            cap.saturation_loading = state.coordinates[compile_problem(model, *state.declaration).loading_column()];
        }
        const double saturation = cap.saturation_loading.value_or(INFINITY);
        cap.cap_branch = saturation < row.loading_cap ? "saturation_cap" : saturation == row.loading_cap ? "switch" : "source_cap";
        cap.endpoint_loading = std::min(row.loading_cap, saturation);
        cap.added_amount = row.basis_amount * *cap.endpoint_loading;
        row.feed_amount = *cap.added_amount;
        row.final_problem = row.problem;
        row.final_problem.feed.kind = FeedKind::Amounts;
        row.final_problem.feed.values = prepared->n_feed;
        for (std::size_t i = 0; i < row.composition.size(); ++i) row.final_problem.feed.values[i] += row.feed_amount * row.composition[i];
    }
    const auto publish = [&](Prediction result) {
        if (capped) {
            result.saturation = std::move(cap.saturation);
            result.saturation_loading = cap.saturation_loading;
            result.endpoint_loading = cap.endpoint_loading;
            result.added_amount = cap.added_amount;
            result.cap_branch = std::move(cap.cap_branch);
            core::retain_first(result.first_numerical_failure, cap.first_numerical_failure, true);
        }
        return result;
    };
    Compiled final_system;
    if (!capped && !admission.empty()) {
        if (!prepared) prepared = compile_problem(model, row.problem);
        final_system = compile_problem(model, row.final_problem);
        for (const auto* item : admission) validate_compiled(*item, model, &*prepared, &*final_system);
    }
    const ObservationPredictor single{model, nullptr, deadline, limits, calibration_laws};
    const Point empty;
    const auto& initial_start = capped && earlier ? earlier->solved : start;
    const auto endpoint = [&](Endpoint end) {
        auto item = row;
        select_heat_endpoint(item, end);
        const bool feed = end == Endpoint::Feed;
        const auto& seed = feed ? empty : initial_start;
        const bool share = references && !capped && (!seed || (references->fitted_initial && seed->declaration));
        if (share) for (const auto& entry : references->heat) {
            if (entry.feed == feed && same_heat_endpoint(entry.row, item, feed) &&
                (seed ? entry.start == seed->declaration && core::bitwise_equal(entry.start_coordinates, seed->coordinates) : !entry.start))
                return entry.center;
        }
        auto value = feed ? single.pressure(item, nullptr, nullptr, false) : single.equilibrium(item, seed, std::move(prepared), {}, false, nullptr);
        if (share && value.status == Status::Available)
            references->heat.push_back({feed, std::move(item), seed ? seed->declaration : nullptr,
                seed ? seed->coordinates : std::vector<double>{}, value, {}});
        return value;
    };
    auto initial = endpoint(Endpoint::Initial);
    if (heat_refused(initial, Endpoint::Initial, initial.first_numerical_failure)) return publish(std::move(initial));
    Prediction final;
    auto item = row;
    select_heat_endpoint(item, Endpoint::Final);
    if (capped && cap.cap_branch != "source_cap") {
        final.solved = cap.saturation->candidates[*cap.saturation->accepted].state;
        final.compiled = compile_problem(model, *final.solved->declaration);
        final.solved_request = final.compiled->source_request();
        project_solved(model, item, final, calibration_laws);
    } else {
        if (!final_system) final_system = compile_problem(model, item.problem);
        const auto& a = initial.compiled->problem.phases;
        const auto& b = final_system->problem.phases;
        const bool compatible = std::equal(a.begin(), a.end(), b.begin(), b.end(),
            [](const auto& x, const auto& y) { return x.kind == y.kind && x.support == y.support; });
        const auto& seed = earlier && start_difference(earlier->final_solved, *final_system).empty()
            ? earlier->final_solved : compatible ? initial.solved : empty;
        final = single.equilibrium(item, seed, std::move(final_system), {}, false, nullptr);
    }
    if (heat_refused(final, Endpoint::Final, initial.first_numerical_failure)) return publish(std::move(final));
    auto feed = endpoint(Endpoint::Feed);
    if (heat_refused(feed, Endpoint::Feed, initial.first_numerical_failure)) return publish(std::move(feed));
    initial.enthalpy_difference = *final.value - *initial.value;
    finish(initial, row, addition_heat(*initial.enthalpy_difference, row.feed_amount, *feed.value).c[0]);
    initial.unit = spec(row.kind).unit;
    initial.final_caloric_center = std::move(final.caloric_center);
    initial.final_solved = std::move(final.solved);
    initial.final_compiled = std::move(final.compiled);
    initial.final_solved_request = std::move(final.solved_request);
    initial.addition_declaration = std::make_shared<const Observation>(declaration);
    return publish(std::move(initial));
}
Prediction ObservationPredictor::pressure(const Observation& row, const Prediction* previous,
    const HelmholtzModel* previous_model, bool same_parameters) const {
    const auto prior = [&](const State* old, const auto& x, DensityBranch branch) -> std::optional<double> {
        if (!old || !previous_model || !(model.solver_options() == old->solver_options)
            || !old->closed_at(previous_model->identity(), row.temperature, row.pressure, x)
            || branch == DensityBranch::Unspecified || old->requested_density_branch != branch || old->density_branch_mismatch()
            || !properties::regular_density(old->molar_density, old->pressure_density_derivative, old->density_convergence)) return std::nullopt;
        if (!same_parameters || old->model != model.identity()) {
            const auto witness = old->density_loop.outer(branch);
            const double w = policy::DENSITY_ANCHOR_LOG_WINDOW.value;
            const double lower = row.pressure / (GAS_CONSTANT_J_PER_MOL_K * row.temperature)
                * policy::DENSITY_LOWER_FRACTION.value;
            const double upper = model.molar_density_upper_bound(row.temperature, x) * policy::DENSITY_UPPER_FRACTION.value;
            if (!witness || !std::isfinite(*witness) || !(*witness > lower && *witness < upper)
                || !(branch == DensityBranch::Liquid ? old->molar_density * std::exp(-w) > *witness
                                                     : old->molar_density * std::exp(w) < *witness)) return std::nullopt;
            try {
                const double slope = model.state(row.temperature, *witness, x).pressure_density_derivative;
                if (!std::isfinite(slope) || !(slope < 0.0)) return std::nullopt;
            } catch (const std::runtime_error&) {
                return std::nullopt;
            }
        }
        return old->molar_density;
    };
    const auto accepted = [&](State& state, const State* old, std::optional<double> anchor) {
        if (!anchor || state.stable_root_count) return;  // An external anchor was retried cold.
        state.density_loop = old->density_loop;
    };
    const auto close = [&](const auto& x, const State* old) {
        const auto anchor = prior(old, x, row.branch);
        auto state = properties::close_density(model, row.temperature, row.pressure, x, row.branch, anchor, false, spec(row.kind).owner == Owner::Response);
        accepted(state, old, anchor);
        return state;
    };
    Prediction result;
    result.solver_options = row.problem.solver_options.resolved(model.solver_options());
    const auto old = [&](auto member) { return previous && (previous->*member) ? &*(previous->*member) : nullptr; };
    if (pressure_closed(row.kind)) {
        result.unit = row.mass_basis ? "kg/m^3" : spec(row.kind).unit;
        try {
            auto sample = close(row.composition, old(&Prediction::state));
            publish_pressure(model, row, std::move(sample), result);
        } catch (const std::runtime_error& error) {
            result.refused_operation = Operation::density_closure;
            return unavailable_solve(std::move(result), error, Status::DensityUnavailable, "prediction density");
        }
        return result;
    }
    try {
        if (row.kind == O::BulkRelativePermittivity) {
            result.state = close(row.composition, old(&Prediction::state));
            if (!row.reference_composition.empty()) result.reference_state = close(row.reference_composition,
                old(&Prediction::reference_state));
        } else if (row.kind == O::MixtureOsmoticCoefficient) {
            std::vector<double> water(row.composition.size(), 0.0);
            for (std::size_t i = 0; i < water.size(); ++i)
                if (row.composition[i] > 0.0 && model.parameters().charge_number[i] == 0) water[i] = 1.0;
            const State* pure = previous && previous->reference && previous->reference->pure_solvent_state ? &*previous->reference->pure_solvent_state : nullptr;
            const auto anchor = prior(pure, water, DensityBranch::Liquid);
            result.reference = solvent_reference(model, row.temperature, row.pressure, water, anchor);
            if (result.reference->pure_solvent_state) accepted(*result.reference->pure_solvent_state, pure, anchor);
            auto activity = solvent_activity(model, row.temperature, row.pressure, row.composition, *result.reference,
                close(row.composition, old(&Prediction::activity) ? &previous->activity->state : nullptr));
            if (!activity.solvent_activity) {
                result.status = Status::ReferenceUnavailable; result.message = activity.cause;
                core::retain_failure(result.first_numerical_failure, activity.cause, "prediction");
                result.electrolyte_center = std::make_shared<const Prediction::ElectrolyteCenter>(
                    Prediction::ElectrolyteCenter{model.identity(), row, {}, result.status, result.message});
                return result;
            }
            result.activity.emplace();
            result.activity->state = std::move(activity.state);
            result.activity->osmotic_coefficient = activity.osmotic_coefficient;
            for (const auto& column : activity.osmotic_parameter_derivative) result.activity->osmotic_parameter_derivative.push_back(column.value_or(NAN));
        } else {
            ReferenceCache local;
            auto& cache = (references ? *references : local).infinite_dilution;
            const auto reference = [&](const auto& x, const InfiniteDilutionReference* old) {
                auto key = row;
                key.finite_solute_molalities.reset();
                key.composition = x; key.molality = 0.0; key.reference_composition.clear();
                for (const auto& entry : cache)
                    if (same_electrolyte_inputs(key, entry.first)) return entry.second;
                const State* solvent = old && old->solvent_state ? &*old->solvent_state : nullptr;
                const auto anchor = prior(solvent, x, DensityBranch::Liquid);
                auto value = infinite_dilution_reference(model, key.temperature, key.pressure, x,
                    key.ion_indices, key.stoichiometry, anchor);
                accepted(*value.solvent_state, solvent, anchor);
                cache.emplace_back(key, value);
                return value;
            };
            result.reference = reference(row.composition, old(&Prediction::reference));
            if (row.kind == O::TransferGibbsEnergy) result.second_reference = reference(row.reference_composition,
                old(&Prediction::second_reference));
            if (formula_activity(row.kind) && row.molality > 0.0) {
                const auto x = formula_composition(row.composition, model.parameters(), row.ion_indices, row.stoichiometry, row.molality, row.finite_solute_molalities);
                const State* past = old(&Prediction::activity) ? &previous->activity->state : nullptr;
                const auto anchor = prior(past, x, DensityBranch::Liquid);
                result.activity = electrolyte_activity(model, row.temperature, row.pressure,
                    row.composition, row.ion_indices, row.stoichiometry, row.molality, *result.reference, anchor, row.finite_solute_molalities);
                accepted(result.activity->state, past, anchor);
            }
        }
        result.electrolyte_center = std::make_shared<const Prediction::ElectrolyteCenter>(Prediction::ElectrolyteCenter{model.identity(), row,
            ElectrolyteOperands{result.state, result.reference_state, result.reference, result.second_reference, result.activity}});
        project_prediction(model, row, result);
    } catch (const std::bad_alloc&) {
        throw;
    } catch (const std::exception& error) {
        result = unavailable_solve(std::move(result), error, row.kind == O::BulkRelativePermittivity
            ? Status::DensityUnavailable : Status::ReferenceUnavailable, "prediction");
        result.electrolyte_center = std::make_shared<const Prediction::ElectrolyteCenter>(
            Prediction::ElectrolyteCenter{model.identity(), row, {}, result.status, result.message});
    }
    return result;
}

Prediction predict(const HelmholtzModel& model, const Observation& row, const std::optional<EquilibriumResult>& start,
    std::optional<CompiledSystem> prepared, ReferenceCache* references, const Prediction* previous,
    const HelmholtzModel* previous_model, bool same_parameters, std::chrono::steady_clock::time_point deadline,
    const std::vector<const Observation*>& admission, bool recover, const Prediction* earlier, const DriverLimits* limits,
    const CalibrationLaws& calibration_laws) {
    const ObservationPredictor predictor{model, references, deadline, limits, calibration_laws};
    predictor.bind();
    switch (spec(row.kind).owner) {
    case Owner::Excess:
    case Owner::Insertion: {
        Prediction result;
        result.solver_options = model.solver_options();
        auto center = std::make_shared<Prediction::ReferenceCenter>();
        center->model = model.identity();
        center->declaration = row;
        if (spec(row.kind).owner == Owner::Excess)
            center->mixing = model.mixing_properties(row.temperature, row.pressure, row.composition, row.branch,
                row.pure_branches, {MixingQuantity::ExcessEnthalpy, MixingQuantity::ExcessVolume});
        else {
            auto probes = row.species;
            std::vector<std::size_t> activities;
            for (const auto* item : admission) {
                const auto i = item->species.at(0);
                if (std::find(probes.begin(), probes.end(), i) == probes.end()) probes.push_back(i);
                if (item->kind == O::InfiniteDilutionActivityCoefficient) activities.push_back(i);
            }
            center->insertions = henry_constants(model, row.temperature, row.pressure, row.composition, probes,
                admission.empty() ? nullptr : &activities);
        }
        result.reference_center = std::move(center);
        project_prediction(model, row, result);
        return result;
    }
    case Owner::Virial: {
        Prediction result;
        result.unit = spec(row.kind).unit;
        try {
            result.virial_center = std::make_shared<const Prediction::VirialCenter>(Prediction::VirialCenter{
                model.identity(), row.temperature, row.composition, model.virial_coefficients(row.temperature, row.composition, false, true)});
        } catch (const std::runtime_error& error) {
            return unavailable_solve(std::move(result), error, Status::CentralSolveUnavailable, "virial coefficients");
        }
        project_prediction(model, row, result);
        return result;
    }
    case Owner::Countercurrent: return predict_countercurrent(model, row, previous, deadline);
    case Owner::Response:
    case Owner::Pressure:
    case Owner::Electrolyte: return predictor.pressure(row, previous, previous_model, same_parameters);
    case Owner::Law: {
        Prediction result;
        result.solver_options = row.problem.solver_options.resolved(model.solver_options());
        result.unit = spec(row.kind).unit;
        for (const auto& reaction : row.problem.reactions) if (reaction.name == row.reaction)
            finish(result, row, reaction.correlation ? evaluate_reaction_properties(*reaction.correlation, row.problem.temperature.value).ln_k
                : std::log(*reaction.equilibrium_constant));
        return result;
    }
    default: break;
    }
    if (prepared) {
        auto request = row.problem;
        request.solver_options = request.solver_options.resolved(model.solver_options());
        if (prepared->eos_identity != model.identity() || !same_problem_state(prepared->problem, request)
            || !prepared->source_compiled_as(prepared->declaration()))
            prepared.reset();
    }
    if (addition(row.kind)) return predictor.addition(row, start, std::move(prepared), admission, earlier);
    return predictor.equilibrium(row, start, std::move(prepared), admission, recover, earlier);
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
    if (!inputs.empty() || prediction.status != Status::Available || !prediction.countercurrent) {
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
    result.status = Status::Available;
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
                    result.status = Status::ActionUnavailable;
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
        result.status = Status::ActionUnavailable;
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

static PredictionGradient stability_gradient(const HelmholtzModel& model, const Observation& row, const Prediction& prediction,
    const CoordinateSet& coordinates, const std::vector<ObservationInputDirection>& inputs,
    const std::function<void(const double*, double*)>& optimizer_action, std::vector<SolvedStateActionDirection> directions,
    std::size_t parameter_width) {
    const auto width = directions.size(), active_width = model.active_parameters().size();
    const auto components = model.parameters().component_count();
    PredictionGradient out;
    if (!prediction.stability || !prediction.solved || !prediction.solved->has_state()
        || prediction.solved->model_identity != model.identity()
        || !equilibrium::same_stability_options(prediction.stability->options, row.stability_options)) {
        out.message = "central stability state unavailable"; return out;
    }
    const auto& measure = *prediction.stability;
    if (!measure.available) { out.message = measure.cause + measure.event; return out; }
    // The fitted zero has an exact action even if the raw minimum cannot be ranked or differentiated.
    if (measure.report.no_descent_in_trial_set) {
        out.value.assign(width, 0.0);
        out.status = Status::Available;
        if (!measure.event.empty()) return out;
    }
    if (row.pressure_reference) {
        const auto& reference = *prediction.pressure_reference;
        auto reference_row = pressure_reference_row(row);
        const auto gradient = differentiate_group(model, {&reference_row}, reference, coordinates, inputs).front();
        if (gradient.status != Status::Available) { out.message = "pressure reference: " + gradient.message; return out; }
        for (std::size_t k = 0; k < directions.size(); ++k) directions[k].pressure_pa = row.pressure_ratio * gradient.value.at(k);
    }
    std::vector<equilibrium::SolvedStateObservable> plane{{Kind::Temperature}, {Kind::Pressure}};
    for (std::size_t i = 0; i < components; ++i) plane.push_back({Kind::SpeciesStandardMinusPlane, 0, i});
    const auto actions = equilibrium::solved_state_first_actions(*prediction.compiled, *prediction.solved, plane, directions);
    const double T = *prediction.solved->temperature, P = *prediction.solved->pressure;
    const double rt = GAS_CONSTANT_J_PER_MOL_K * T;
    for (const auto& column : actions)
        for (const auto& action : column.results) if (!action.action || !std::isfinite(*action.action)) {
            out.message = "parent plane/intensive action unavailable"; return out;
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
            out.message = "trial tangent-plane action unavailable"; return out;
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
                out.message = message.str(); return out;
            }
        }
        prior.push_back(std::move(current));
    }
    out.raw_minimum = std::move(prior[std::find(minima.begin(), minima.end(), best) - minima.begin()]);
    if (!measure.report.no_descent_in_trial_set) out.value = out.raw_minimum;
    out.status = Status::Available; return out;
}

static bool matching_addition(const Observation& row, const Observation& retained) {
    if (row.kind != retained.kind || !same_pressure_point(row, retained)
        || !same_problem_state(row.problem, retained.problem)
        || !same_problem_state(row.final_problem, retained.final_problem))
        return false;
    if (row.kind == O::AdditionEnthalpy) return core::bitwise_equal(row.feed_amount, retained.feed_amount);
    return core::bitwise_equal(std::array{row.basis_amount, row.loading_cap}, std::array{retained.basis_amount, retained.loading_cap})
        && core::bitwise_equal(row.loading_bounds, retained.loading_bounds) && core::bitwise_equal(row.loading_grid, retained.loading_grid);
}

template<class HeatCache>
static PredictionGradient addition_gradient(const HelmholtzModel& model, const Observation& row, const Prediction& prediction,
    const CoordinateSet& coordinates, const std::vector<SolvedStateActionDirection>& directions,
    std::vector<ReactionCoordinate> reactions, HeatCache* cache, std::vector<ReactionCoordinate>* cache_columns) {
    const auto width = directions.size();
    if (prediction.status != Status::Available) return unavailable_gradient(prediction);
    if (!prediction.addition_declaration || !matching_addition(row, *prediction.addition_declaration))
        return unavailable_gradient(Status::ActionUnavailable, "addition prediction declaration mismatch");
    if (!prediction.final_solved_request || !prediction.enthalpy_difference ||
        (row.kind == O::SaturationCappedAdditionEnthalpy && (!prediction.added_amount || !prediction.endpoint_loading)) ||
        (prediction.saturation_loading && (!prediction.saturation || !prediction.saturation->accepted ||
            *prediction.saturation->accepted >= prediction.saturation->candidates.size())))
        return unavailable_gradient(Status::ActionUnavailable, "addition endpoint unavailable");
    auto item = row;
    const bool capped = item.kind == O::SaturationCappedAdditionEnthalpy;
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
            return unavailable;
        }
        if (prediction.cap_branch == "saturation_cap") {
            const auto columns = directions.empty() ? std::vector<equilibrium::SolvedStateActionBatch>()
                : equilibrium::solved_state_first_actions(c, root, {{equilibrium::SolvedStateObservableKind::Loading}}, directions);
            for (const auto& column : columns) {
                const auto& action = column.results.front();
                if (!action.action)
                    return unavailable_gradient(Status::ActionUnavailable,
                        std::string("saturation:") + solved_state_status_name(action.status) + ":" + action.diagnostic_message.value_or(""));
                loading_gradient.push_back(*action.action);
            }
        }
    }
    select_heat_endpoint(item, Endpoint::Initial);
    if (cache && !std::equal(reactions.begin(), reactions.end(),
            cache_columns->begin(), cache_columns->end(), [](const auto& a, const auto& b) {
                return a.name == b.name && a.coefficient == b.coefficient
                    && core::bitwise_equal(a.pivot_temperature, b.pivot_temperature) && a.log_shifts == b.log_shifts;
            })) {
        *cache_columns = std::move(reactions);
        for (auto& endpoint : *cache) endpoint.gradient.reset();
    }
    const auto endpoint_gradient = [&](auto calculate) {
        const bool feed = item.kind == O::FeedEnthalpy;
        if (cache && !capped) for (auto& endpoint : *cache) {
            if (endpoint.feed != feed || !same_heat_endpoint(endpoint.row, item, feed)) continue;
            if (!feed && (!prediction.solved || prediction.solved->declaration != endpoint.center.solved->declaration ||
                          !core::bitwise_equal(prediction.solved->coordinates, endpoint.center.solved->coordinates))) continue;
            if (endpoint.gradient) return *endpoint.gradient;
            auto value = calculate();
            if (value.status == Status::Available) endpoint.gradient = value;
            return value;
        }
        return calculate();
    };
    auto initial = endpoint_gradient([&] { return differentiate_group(model, {&item}, prediction, coordinates).front(); });
    if (heat_refused(initial, Endpoint::Initial, initial.first_numerical_failure)) return initial;
    Prediction center;
    center.caloric_center = prediction.final_caloric_center;
    center.solved = prediction.final_solved;
    center.compiled = prediction.final_compiled;
    center.solved_request = prediction.final_solved_request;
    center.status = Status::Available;
    select_heat_endpoint(item, Endpoint::Final, capped ? center.solved_request.get() : nullptr);
    auto final = differentiate_group(model, {&item}, center, coordinates).front();
    if (heat_refused(final, Endpoint::Final, initial.first_numerical_failure)) return final;
    select_heat_endpoint(item, Endpoint::Feed);
    auto feed = endpoint_gradient([&] { return pressure_gradients(model, {&item}, prediction, {}, 0).front(); });
    if (heat_refused(feed, Endpoint::Feed, initial.first_numerical_failure)) return feed;
    initial.central_value = prediction.value;
    initial.value.resize(width, 0.0);
    for (std::size_t k = 0; k < width; ++k) {
        const auto endpoint = [&](const PredictionGradient& gradient) { return k < gradient.value.size() ? gradient.value[k] : 0.0; };
        const auto added_action = loading_gradient.empty() ? 0.0 : row.basis_amount * loading_gradient[k];
        initial.value[k] = addition_heat(dual(*prediction.enthalpy_difference, endpoint(final) - initial.value[k]),
            dual(item.feed_amount, added_action), dual(0.0, endpoint(feed))).c[1];
    }
    return initial;
}
static PredictionGradient law_gradient(const Observation& row, const std::vector<SolvedStateActionDirection>& directions,
    std::size_t active, std::size_t parameters) {
    PredictionGradient result;
    result.status = Status::Available;
    result.value.resize(directions.size());
    for (std::size_t j = 0; j < row.problem.reactions.size(); ++j) {
        const auto& reaction = row.problem.reactions[j];
        if (reaction.name != row.reaction) continue;
        const auto& law = reaction.correlation;
        const double temperature = row.problem.temperature.value;
        for (std::size_t k = active; k < parameters; ++k) {
            const auto& d = directions[k].reaction_coefficients[j];
            result.value[k] = reaction_log_value(
                ReactionLogPolynomial{d[0], d[1], d[2], d[3], law ? law->reference_temperature : 1.0, 0, 0, {}}, temperature);
        }
        if (law) for (std::size_t k = parameters; k < directions.size(); ++k)
            result.value[k] = directions[k].temperature_k * reaction_log_value(*law, temperature, 1);
    }
    return result;
}

static double activity_shift_action(const HelmholtzModel& model, const Observation& row, const EquilibriumResult& state,
    const InfiniteDilutionReference& reference, const SolvedStateActionDirection& direction, std::size_t k, PredictionGradient& result) {
    const auto active = model.active_parameters().size();
    if (!row.solvent) {
        if (direction.temperature_k || direction.pressure_pa || !reference.pure_solvent_state) {
            refuse(result, Status::ActionUnavailable, "fixed-T/P pure solvent action unavailable");
            return NAN;
        }
        if (k >= active) return 0.0;
        const auto column = reference.pure_solvent_state->log_fugacity_parameter_derivative.at(row.species.front() * active + k);
        if (column) return *column;
        refuse(result, Status::ActionUnavailable, "pure solvent parameter action unavailable");
        return NAN;
    }
    double offset = 0.0;
    const auto append = [&](std::size_t t, std::size_t p, std::optional<std::size_t> parameter, double weight) {
        if (weight == 0.0 || result.status != Status::Available) return;
        const auto partial = solute_partial(model, state, row, reference, t, p, parameter);
        core::retain_first(result.first_numerical_failure, partial.diagnostics.first_numerical_failure);
        if (partial.action) offset += weight * *partial.action;
        else {
            refuse(result, Status::ActionUnavailable, "infinite-dilution solute reference action unavailable");
            result.refusal_convergence = partial.diagnostics.first_numerical_failure;
        }
    };
    if (k < active) append(0, 0, k, 1.0);
    append(1, 0, {}, direction.temperature_k);
    append(0, 1, {}, direction.pressure_pa);
    return offset;
}

static std::vector<PredictionGradient> solved_gradients(const HelmholtzModel& model, const std::vector<const Observation*>& rows,
    const Prediction& center, const std::vector<SolvedStateActionDirection>& directions,
    const std::vector<ReactionCoordinate>& reactions, const CalibrationLaws& calibration_laws) {
    if (!center.solved || !center.compiled)
        return std::vector(rows.size(), directions.empty() ? unavailable_gradient(Status::Available, "")
            : unavailable_gradient(Status::ActionUnavailable, "central solved state unavailable"));
    const auto& state = *center.solved;
    const auto& parameters = model.parameters();
    std::vector<SolvedStateObservable> observables;
    std::vector<std::vector<std::size_t>> slots(rows.size());
    const auto ignore = [](Status, const char*) {};
    for (std::size_t i = 0; i < rows.size(); ++i)
        eval(*rows[i], state, parameters, [&](const Observation&, const SolvedStateObservable& item, std::optional<double> direct) {
            const auto found = std::find_if(observables.begin(), observables.end(), [&](const auto& prior) {
                return prior.kind == item.kind && prior.phase == item.phase && prior.component == item.component
                    && prior.property == item.property && prior.site == item.site;
            });
            slots[i].push_back(found - observables.begin());
            if (found == observables.end()) observables.push_back(item);
            return dual(direct.value_or(1.0));
        }, [](const Observation&) { return dual(0.0); }, ignore);
    auto caloric = center.caloric_center;
    const auto columns = directions.empty() ? std::vector<SolvedStateActionBatch>() :
        solved_state_first_actions(*center.compiled, state, observables, directions, caloric ? &caloric : nullptr);
    std::vector<PredictionGradient> results(rows.size());
    for (std::size_t i = 0; i < rows.size(); ++i) {
        auto& result = results[i];
        result.status = Status::Available;
        result.first_numerical_failure = center.first_numerical_failure;
        const auto& row = *rows[i];
        std::map<const Observation*, std::pair<Prediction, double>> references;
        for (std::size_t k = 0; k < directions.size(); ++k) {
            auto slot = slots[i].begin();
            const auto read = [&](const Observation&, const SolvedStateObservable&, std::optional<double> direct) {
                const auto& action = columns[k].results[*slot++];
                retain(result, action);
                if (action.status != ActionStatus::Available || !action.action) {
                    if (result.status == Status::Available) {
                        refuse(result, Status::ActionUnavailable, action_message(action));
                        result.refusal_convergence = action.property_diagnostics
                            ? action.property_diagnostics->first_numerical_failure : action.refusal;
                    }
                }
                return dual(direct ? *direct : action.value.value_or(NAN), action.action.value_or(NAN));
            };
            const auto reference = [&](const Observation& leaf) {
                if (result.status != Status::Available) return dual(NAN);
                auto [it, inserted] = references.try_emplace(&leaf);
                auto& [sample, offset] = it->second;
                if (inserted) {
                    sample.status = Status::Available;
                    if (&row == &leaf) sample.reference = center.reference;
                    offset = activity_shift(model, leaf, state, sample);
                    core::retain_first(result.first_numerical_failure, sample.first_numerical_failure);
                }
                if (sample.status != Status::Available) {
                    refuse(result, sample.status, sample.message);
                    result.refusal_convergence = sample.refusal_convergence;
                    return dual(NAN);
                }
                return dual(offset, activity_shift_action(model, leaf, state, *sample.reference, directions[k], k, result));
            };
            const auto value = eval(row, state, parameters, read, reference, [&](Status status, const char* message) {
                if (result.status == Status::Available) refuse(result, status, message);
            });
            const auto active = model.active_parameters().size();
            const auto* coordinate = k >= active && k - active < reactions.size() ? &reactions[k - active] : nullptr;
            const double derivative = row.kind == O::CellPotential
                ? cell_potential(row, calibration_laws.at(row.reaction),
                    dual(*state.temperature, directions[k].temperature_k), value, coordinate).c[1] : value.c[1];
            if (result.status != Status::Available || !std::isfinite(derivative)) {
                if (result.status == Status::Available) refuse(result, Status::ActionUnavailable, "nonfinite observation action");
                result.value.clear();
                if (rows.size() == 1) result.central_value = center.value;
                break;
            }
            result.value.push_back(derivative);
        }
    }
    return results;
}

static std::vector<PredictionGradient> reference_gradients(const HelmholtzModel& model,
    const std::vector<const Observation*>& rows, const Prediction& center, std::size_t reactions) {
    using A = PropertyActionStatus;
    std::vector<PredictionGradient> results(rows.size());
    auto projected = center;
    const auto active = model.active_parameters().size();
    bool enthalpy = false, excess = false;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        auto& result = results[i];
        const auto& row = *rows[i];
        project_prediction(model, row, projected);
        if (projected.status != Status::Available) {
            result = unavailable_gradient(projected);
            continue;
        }
        result.central_value = projected.value;
        result.status = Status::Available;
        result.value.resize(active + reactions, 0.0);
        result.parameter_actions.resize(active);
        if (spec(row.kind).owner == Owner::Excess) {
            excess = true;
            enthalpy |= row.kind == O::ExcessEnthalpy;
            for (auto& action : result.parameter_actions) action.status = A::Available;
        } else {
            const bool gamma = row.kind == O::InfiniteDilutionActivityCoefficient;
            const auto& columns = projected.insertion->parameter_columns;
            for (std::size_t k = 0; k < active; ++k) {
                const auto& c = columns[k];
                const auto& value = gamma ? c.log_gamma_infinity : c.henry_constant_px;
                auto& action = result.parameter_actions[k];
                action.status = gamma && c.insertion_status == A::Available ? c.pure_status : c.insertion_status;
                if (!value && action.status == A::Available) action.status = A::Nonfinite;
                result.value[k] = value.value_or(NAN);
            }
        }
    }
    if (excess && active) {
        const auto& point = center.reference_center->declaration;
        const auto& mix = *center.reference_center->mixing;
        std::vector<PressureActionDirection> directions;
        for (const auto& parameter : model.active_parameters())
            directions.push_back({0., 0., std::vector<double>(point.composition.size()),
                {{parameter.family, parameter.indices, 1.}}});
        std::vector<PropertyObservable> properties;
        if (enthalpy) properties.push_back(PropertyObservable::ResidualEnthalpy);
        const auto accumulate = [&](const MixingReference& ref, double weight) {
            const auto& state = *ref.state;
            const auto columns = model.pressure_first_actions(point.temperature, point.pressure,
                state.composition, ref.requested, properties, directions, state.molar_density);
            for (std::size_t i = 0; i < rows.size(); ++i) {
                auto& result = results[i];
                if (result.status != Status::Available) continue;
                for (std::size_t k = 0; k < active; ++k) {
                    const auto& column = columns[k];
                    auto& action = result.parameter_actions[k];
                    core::retain_first(result.first_numerical_failure, column.diagnostics.first_numerical_failure);
                    if (action.status != A::Available) continue;
                    action.status = column.density_status;
                    if (column.density_structure_refused || action.status != A::Available) {
                        if (action.status == A::Available) action.status = A::DensityUnavailable;
                        result.refusal_convergence = column.density_convergence;
                        result.message += column.density_message;
                    } else if (rows[i]->kind == O::ExcessEnthalpy) {
                        const auto& h = column.results.front();
                        action.status = h.status;
                        if (h.action) result.value[k] += weight * *h.action;
                        else if (action.status == A::Available) action.status = A::Nonfinite;
                    } else {
                        result.value[k] -= weight * column.density_action.front() * state.molar_volume() * state.molar_volume();
                    }
                    if (action.status != A::Available) action.diagnostics = column.diagnostics;
                }
            }
        };
        accumulate(mix.mixture, 1.);
        for (std::size_t i = 0; i < mix.pure.size(); ++i)
            if (point.composition[i]) accumulate(mix.pure[i], -point.composition[i]);
    }
    for (auto& result : results) {
        for (std::size_t k = 0; k < result.parameter_actions.size(); ++k) {
            auto& action = result.parameter_actions[k];
            if (action.status == A::Available && std::isfinite(result.value[k])) {
                action.action = result.value[k];
                continue;
            }
            if (action.status == A::Available) action.status = A::Nonfinite;
            result.status = Status::ActionUnavailable;
            result.value[k] = NAN;
            if (!result.message.empty()) result.message += ", ";
            result.message += "reference column " + std::to_string(k) + ": ";
            result.message += action.status == A::UnlikeEnergyRoot ? "unlike_energy_root" :
                solved_state_status_name(solved_state_status(action.status));
        }
    }
    return results;
}

static PredictionGradient virial_gradient(const HelmholtzModel& model, const Observation& row,
    const Prediction& center, std::size_t reaction_columns) {
    if (!center.virial_center || !center.virial_center->matches(model, row))
        return unavailable_gradient(Status::ActionUnavailable, "virial prediction model or state mismatch");
    const auto& v = center.virial_center->coefficients;
    const bool second = row.kind == O::SecondVirial;
    PredictionGradient result;
    result.central_value = second ? v.second : v.third;
    result.status = Status::Available;
    if (!residual(row, *result.central_value, result.status)) return result;
    for (const auto& column : v.parameter_columns) {
        const auto& action = second ? column.second : column.third;
        if (column.status != VirialParameterStatus::Available) {
            constexpr const char* causes[] = {"Available", "DipolarChainCap", "UnlikeEnergyRoot", "UndefinedLoading", "Nonfinite"};
            if (result.status == Status::Available) result.virial_columns = v.parameter_columns;
            result.status = Status::ActionUnavailable;
            if (!result.message.empty()) result.message += ", ";
            result.message += "virial column " + std::to_string(result.value.size()) + ": "
                + causes[static_cast<std::size_t>(column.status)];
        }
        result.value.push_back(action.value_or(NAN));
    }
    result.value.resize(result.value.size() + reaction_columns, 0.0);
    return result;
}

std::vector<PredictionGradient> differentiate_group(const HelmholtzModel& model, const std::vector<const Observation*>& rows,
    const Prediction& center, const CoordinateSet& coordinates, const std::vector<ObservationInputDirection>& inputs,
    const std::function<void(const double*, double*)>& optimizer_action, ReferenceCache* references, const CalibrationLaws& calibration_laws) {
    if (references) references->bind(model);
    if (rows.empty()) return {};
    const auto& row = *rows.front();
    const auto owner = spec(row.kind).owner;
    if (owner == Owner::Countercurrent) return {differentiate_countercurrent(model, row, center, coordinates, inputs)};
    if (owner == Owner::Addition && center.status != Status::Available) return {unavailable_gradient(center)};
    if (owner == Owner::Addition && !inputs.empty())
        return {unavailable_gradient(Status::ActionUnavailable, "addition input actions are not declared")};
    if (center.solved && std::any_of(rows.begin(), rows.end(), [&](const auto* item) { return !matching_state(model, *item, center); }))
        return std::vector(rows.size(), unavailable_gradient(Status::ActionUnavailable, "prediction model or state mismatch"));
    const auto active = model.active_parameters().size();
    auto reactions = reaction_coordinates(coordinates);
    if (reference_property(owner)) {
        if (!inputs.empty()) return std::vector(rows.size(), unavailable_gradient(Status::ActionUnavailable, "reference input actions are not declared"));
        if (std::any_of(rows.begin(), rows.end(), [&](const auto* item) { return !same_state(row, *item); }))
            return std::vector(rows.size(), unavailable_gradient(Status::ActionUnavailable, "reference group state mismatch"));
        return reference_gradients(model, rows, center, reactions.size());
    }
    if (owner == Owner::Virial) {
        if (!inputs.empty()) return std::vector(rows.size(), unavailable_gradient(Status::ActionUnavailable, "virial input actions are not declared"));
        std::vector<PredictionGradient> results;
        for (const auto* item : rows) results.push_back(virial_gradient(model, *item, center, reactions.size()));
        return results;
    }
    if (owner == Owner::Response) return pressure_gradients(model, rows, center, inputs, reactions.size());
    if (owner == Owner::Pressure || owner == Owner::Electrolyte) {
        std::vector<PredictionGradient> results;
        for (const auto* item : rows)
            results.push_back(pressure_closed(item->kind) ? pressure_gradients(model, {item}, center, inputs, reactions.size()).front()
                : electrolyte_gradient(model, *item, center, inputs, reactions.size()));
        return results;
    }
    const auto& problem = center.compiled ? center.compiled->problem : row.problem;
    auto directions = parameter_directions(problem, reactions, active, model.parameters().component_count());
    const auto parameter_width = directions.size();
    for (const auto& input : inputs) directions.push_back(input.state);
    switch (owner) {
    case Owner::Law: return {law_gradient(row, directions, active, parameter_width)};
    case Owner::Stability: return {stability_gradient(model, row, center, coordinates, inputs, optimizer_action, std::move(directions), parameter_width)};
    case Owner::Addition: return {addition_gradient(model, row, center, coordinates, directions, std::move(reactions),
        references ? &references->heat : nullptr, references ? &references->reaction_columns : nullptr)};
    default: return solved_gradients(model, rows, center, directions, reactions, calibration_laws);
    }
}

PredictionGradient differentiate(const HelmholtzModel& model, const Observation& row, const Prediction& center, const CalibrationLaws& calibration_laws) {
    if (center.status != Status::Available && !electrolyte_observation(row.kind)
        && !(center.reference_center && reference_property(spec(row.kind).owner))) return unavailable_gradient(center);
    return differentiate_group(model, {&row}, center, {}, {}, {}, nullptr, calibration_laws).front();
}

} // namespace epcsaft::regression
