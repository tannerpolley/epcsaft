#include "regression/coordinates.hpp"
#include "regression/observations.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "core/trace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>

namespace epcsaft::regression {
namespace {

void require(bool condition, const char* what) {
    if (!condition) throw std::invalid_argument(std::string("coordinate ") + what);
}

double& coefficient(ReactionLogPolynomial& law, ReactionCoefficient k) {
    constexpr std::array members = {&ReactionLogPolynomial::a, &ReactionLogPolynomial::b,
                                   &ReactionLogPolynomial::c, &ReactionLogPolynomial::d};
    return law.*members.at(static_cast<std::size_t>(k));
}

using detail::family_values;

double physical_value(const Coordinate& coordinate, double optimizer) {
    return std::clamp(coordinate.affine().decode(optimizer), coordinate.lower, coordinate.upper);
}

template <typename Visit>
void visit_rows(const CoordinateSet& set, Visit visit) {
    for (std::size_t column = 0; column < set.coordinates.size(); ++column)
        for (const auto& target : set.coordinates[column].targets) visit(column, &target, target.coefficient);
    for (std::size_t column = 0; column < set.coordinates.size(); ++column)
        if (set.coordinates[column].reaction) visit(column, nullptr, 1.0);
}

template <typename Record, typename Target>
auto checked_family(Record& parameters, const Target& target) {
    detail::validate_active_support(parameters, target.family, target.indices);
    const auto values = family_values(parameters, target.family);
    for (const auto index : target.indices) require(index < values.second, "slot index");
    return values.first;
}

bool within_bounds(const std::vector<double>& optimizer,
                   const std::pair<std::vector<double>, std::vector<double>>& bounds) {
    const auto& [lower, upper] = bounds;
    for (std::size_t column = 0; column < optimizer.size(); ++column)
        if (!std::isfinite(optimizer[column]) || optimizer[column] < lower[column] || optimizer[column] > upper[column]) return false;
    return true;
}

template <typename ObservationRow, typename Visit>
void visit_problems(ObservationRow& row, bool log_terms, Visit visit) {
    if (row.countercurrent)
        for (auto& stage : row.countercurrent->stages) visit(stage);
    else visit(row.problem);
    if (log_terms)
        for (auto& term : row.log_terms) visit(term.second.problem);
    if (addition(row.kind)) visit(row.final_problem);
    if (row.pressure_reference) visit(*row.pressure_reference);
}

}  // namespace

std::array<double, 4> reaction_direction(const ReactionCoordinate& coordinate) {
    std::array<double, 4> direction{};
    if (coordinate.coefficient == ReactionCoefficient::EnthalpyShift) {
        require(std::isfinite(coordinate.pivot_temperature) && coordinate.pivot_temperature > 0.0, "enthalpy shift pivot temperature");
        // EqID: reaction_constant_coordinate_derivative
        direction = {1.0 / (GAS_CONSTANT_J_PER_MOL_K * coordinate.pivot_temperature), -1.0 / GAS_CONSTANT_J_PER_MOL_K, 0.0, 0.0};
    } else {
        const auto slot = coordinate.coefficient == ReactionCoefficient::LogShift ? ReactionCoefficient::A : coordinate.coefficient;
        direction.at(static_cast<std::size_t>(slot)) = 1.0;
    }
    return direction;
}

// EqID: reaction_constant_log10_reciprocal
std::array<double, 3> reaction_log10_reciprocal(const ReactionLogPolynomial& law) {
    core::Scope scope("reaction_log10_reciprocal");
    require(law.c == 0.0 && law.e == 0.0 && law.f == 0.0 && std::isfinite(law.a) && std::isfinite(law.b) && std::isfinite(law.d), "law is not a finite negative log10 reciprocal polynomial");
    return {-law.b / std::log(10.0), -law.a / std::log(10.0), -law.d / std::log(10.0)};
}

std::vector<ActiveParameter> CoordinateSet::active_parameters() const {
    std::vector<ActiveParameter> result;
    for (const auto& coordinate : coordinates)
        if (!coordinate.reaction) for (const auto& target : coordinate.targets) result.push_back({target.family, target.indices});
    return result;
}

std::vector<std::size_t> CoordinateSet::tie() const {
    std::vector<std::size_t> result;
    visit_rows(*this, [&](std::size_t column, const CoordinateTarget*, double) { result.push_back(column); });
    return result;
}

// Training has already admitted all tied declarations. One witness for each fitted
// law suffices to check an additional prediction row against that same declaration.
std::vector<Observation> prediction_reaction_basis(const CoordinateSet& set, const std::vector<Observation>& admitted) {
    std::set<std::string> needed;
    for (const auto& c : set.coordinates) if (c.reaction) {
        if (c.reaction->log_shifts.empty()) needed.insert(c.reaction->name);
        else for (const auto& entry : c.reaction->log_shifts) needed.insert(entry.first);
    }
    std::vector<Observation> basis;
    for (const auto& row : admitted) {
        if (needed.empty()) break;
        if (pressure_closed(row.kind) || electrolyte_observation(row.kind)) continue;
        const auto remaining = needed.size();
        visit_problems(row, false, [&](const auto& problem) {
            for (const auto& reaction : problem.reactions) needed.erase(reaction.name);
            for (const auto& solid : problem.solids) needed.erase(solid.name);
        });
        if (needed.size() < remaining) basis.push_back(row);
    }
    return basis;
}

void validate_calibration_laws(const CalibrationLaws& laws, const std::vector<Observation>& observations) {
    if (laws.empty()) return;
    for (const auto& [name, law] : laws) {
        require(!name.empty(), "calibration law name is empty");
        require(law.e == 0.0 && law.f == 0.0, "calibration law requires coefficients A through D only");
        (void)evaluate_reaction_properties(law, law.temperature_min);
    }
    for (const auto& row : observations)
        visit_problems(row, true, [&](const auto& problem) {
            for (const auto& reaction : problem.reactions)
                if (laws.count(reaction.name) != 0)
                    throw std::invalid_argument("calibration law " + reaction.name + " collides with an equilibrium reaction");
            for (const auto& solid : problem.solids)
                if (laws.count(solid.name) != 0)
                    throw std::invalid_argument("calibration law " + solid.name + " collides with a solid equilibrium reaction");
        });
}

double admit_reaction_law(const ReactionCoordinate& target, std::size_t components,
    const std::vector<Observation>& observations, const std::optional<ThermochemistryRecord>& thermochemistry, const CalibrationLaws& calibration_laws) {
    const auto check = [&](bool ok, const char* cause) {
        if (!ok) throw std::invalid_argument("reaction coordinate " + target.name + ": " + cause);
    };
    if (target.coefficient == ReactionCoefficient::LogShift) {
        require(target.name.empty() && target.log_shifts.size() >= 2, "log shift needs at least two named reactions");
        for (const auto& [name, weight] : target.log_shifts) {
            require(!name.empty() && std::isfinite(weight) && weight != 0.0, "log shift reaction name and coefficient");
            require(calibration_laws.count(name) == 0, "shift on a calibration law");
            (void)admit_reaction_law({name}, components, observations, thermochemistry, calibration_laws);
        }
        return 0.0;
    }
    require(target.log_shifts.empty(), "log shift targets require a log shift");
    const bool shift = target.shift();
    (void)reaction_direction(target);
    if (const auto found = calibration_laws.find(target.name); found != calibration_laws.end()) {
        check(!shift, "shift on a calibration law");
        auto law = found->second;
        return coefficient(law, target.coefficient);
    }
    std::optional<std::pair<equilibrium::ReactionSpec, double>> prior;  // the first law and its solid volume (-1 for a reaction)
    const equilibrium::EquilibriumProblem* prior_problem = nullptr;
    const auto admit_problem = [&](const equilibrium::EquilibriumProblem& problem) {
        std::size_t matches = 0;
        const auto admit = [&](const equilibrium::ReactionSpec& reaction, double volume) {
            if (reaction.name != target.name) return;
            check(++matches == 1, "repeated name in problem");
            check(!reaction.affinity_j_per_mol, "affinity target");
            check(reaction.correlation || reaction.equilibrium_constant, "missing ln K target");
            check(problem.standard_gibbs_j_per_mol.empty(), "supplied standard Gibbs values");
            check(equilibrium::reaction_rank(components, problem.reactions) == problem.reactions.size(), "dependent reaction set");
            check(reaction.correlation || target.coefficient == ReactionCoefficient::A, "scalar K admits only A");
            if (shift) check(reaction.correlation && target.pivot_temperature >= reaction.correlation->temperature_min
                && target.pivot_temperature <= reaction.correlation->temperature_max, "enthalpy shift pivot outside correlation interval");
            check(reaction.reference || !thermochemistry || reaction_thermochemistry_density(*thermochemistry,
                  reaction.stoichiometry, problem.temperature.value).status != ThermochemistryStatus::Available, "K fixed by thermochemistry");
            if (prior) {
                check(same_reaction(prior->first, reaction, false) && prior->second == volume, "tied declarations or starts disagree");
                if (reaction.reference) {
                    check(problem.source_reference && prior_problem->source_reference, "missing source declaration");
                    const auto& x = *problem.source_reference;
                    const auto& y = *prior_problem->source_reference;
                    check(x.solvent_index == y.solvent_index && (reaction.reference->source_basis != ReferenceSourceBasis::CommonMolalityInfiniteDilution
                          || x.standard_molality_mol_per_kg == y.standard_molality_mol_per_kg), "tied source bases disagree");
                    // ln K_c = ln K_b - sum_i nu_i (L_i^c - L_i^b): every reacting species needs one convention.
                    const auto convention = [](const NeutralReferenceDeclaration& d, std::size_t i) {
                        return d.species_reference.empty() ? (d.solvent_index == i ? SpeciesReference::PureLiquid
                            : SpeciesReference::InfiniteDilution) : d.species_reference.at(i);
                    };
                    constexpr std::array names = {"infinite dilution", "pure liquid", "pure gas"};
                    for (std::size_t i = 0; i < reaction.stoichiometry.size(); ++i)
                        if (reaction.stoichiometry[i] != 0.0 && convention(x, i) != convention(y, i))
                            check(false, ("tied species references disagree: component " + std::to_string(i) + " "
                                + names.at(std::size_t(convention(y, i))) + " vs " + names.at(std::size_t(convention(x, i)))).c_str());
                }
            } else {
                prior.emplace(reaction, volume);
                prior_problem = &problem;
            }
        };
        for (const auto& reaction : problem.reactions) admit(reaction, -1.0);
        for (const auto& solid : problem.solids) admit(equilibrium::solid_law(solid), solid.molar_volume_m3_per_mol);
    };
    for (const auto& observation : observations) {
        if (pressure_closed(observation.kind) || electrolyte_observation(observation.kind)) continue;
        visit_problems(observation, false, admit_problem);
    }
    check(prior.has_value(), "unmatched name");
    auto& reaction = prior->first;
    return shift ? 0.0 : reaction.correlation ? coefficient(*reaction.correlation, target.coefficient) : std::log(reaction.equilibrium_constant.value());
}

std::vector<double> CoordinateSet::start(const Parameters& parameters, const std::vector<Observation>& observations,
    const std::optional<ThermochemistryRecord>& thermochemistry, const CalibrationLaws& calibration_laws) const {
    core::Scope scope("coordinate_start");
    validate_calibration_laws(calibration_laws, observations);
    const auto bounds = optimizer_bounds();
    std::vector<double> result;
    std::set<std::pair<std::string, ReactionCoefficient>> seen;
    for (const auto& coordinate : coordinates) {
        double first = 0.0;
        if (coordinate.reaction) {
            const auto& target = *coordinate.reaction;
            const auto unique = [&](const std::string& name) {
                if (name.empty() || !seen.emplace(name, target.coefficient).second)
                    throw std::invalid_argument("reaction coordinate " + name + ": empty or duplicate target");
            };
            if (target.coefficient == ReactionCoefficient::LogShift) {
                for (const auto& entry : target.log_shifts) unique(entry.first);
            } else unique(target.name);
            first = admit_reaction_law(target, parameters.component_count(), observations, thermochemistry, calibration_laws);
            if (target.shift() && coordinate.lower == coordinate.upper) first = coordinate.lower;
        } else {
            const auto& initial = coordinate.targets.front();
            const double stored_first = checked_family(parameters, initial)[initial.indices.front()];
            first = stored_first / initial.coefficient;
            if (coordinate.lower == coordinate.upper && stored_first == initial.coefficient * coordinate.lower)
                first = coordinate.lower;
            require(std::isfinite(first), "nonfinite base start");
            const bool identity = std::all_of(coordinate.targets.begin(), coordinate.targets.end(),
                [](const auto& target) { return target.coefficient == 1.0; });
            for (const auto& target : coordinate.targets) {
                const double mapped = target.coefficient * first;
                require(std::isfinite(mapped), "nonfinite mapped start");
                const auto* values = checked_family(parameters, target);
                for (const auto index : target.indices) {
                    const double stored = values[index];
                    const double allowance = identity ? 0.0
                        : 8 * std::numeric_limits<double>::epsilon() * std::max(std::abs(stored), std::abs(mapped));
                    require(std::isfinite(stored) && std::abs(stored - mapped) <= allowance, "tied values disagree");
                }
            }
        }
        result.push_back(coordinate.affine().encode(first));
    }
    require(regression::within_bounds(result, bounds), "start outside bounds");
    return result;
}

std::vector<double> CoordinateSet::physical(const std::vector<double>& optimizer) const {
    (void)optimizer_bounds();
    require(optimizer.size() == coordinates.size(), "optimizer width");
    std::vector<double> result;
    visit_rows(*this, [&](std::size_t column, const CoordinateTarget*, double weight) {
        result.push_back(weight * physical_value(coordinates[column], optimizer[column]));
    });
    return result;
}

// Checked in optimizer space against optimizer_bounds, the values the optimizer is handed: rounded
// (theta - origin) / scale is monotone in theta, so a physical value inside its bounds is inside these.
bool CoordinateSet::within_bounds(const std::vector<double>& optimizer) const {
    if (optimizer.size() != coordinates.size()) return false;
    return regression::within_bounds(optimizer, optimizer_bounds());
}

std::pair<std::vector<double>, std::vector<double>> CoordinateSet::optimizer_bounds() const {
    std::vector<double> lower, upper;
    for (const auto& c : coordinates) {
        require(c.reaction ? c.targets.empty() : !c.targets.empty(), "targets");
        for (const auto& target : c.targets) {
            require(std::isfinite(target.coefficient) && target.coefficient != 0.0, "target coefficient");
            require(!target.indices.empty(), "slot is empty");
            if (detail::moment_family(target.family))
                require(target.coefficient * (target.coefficient > 0 ? c.lower : c.upper) > 0,
                    "mapped polar moment lower bound must be positive");
        }
        require(std::isfinite(c.scale) && c.scale > 0.0, "scale");
        require(std::isfinite(c.origin), "origin");
        require(!std::isnan(c.lower) && !std::isnan(c.upper)
                && c.lower <= c.upper, "bounds");
        lower.push_back(c.affine().encode(c.lower));
        upper.push_back(c.affine().encode(c.upper));
    }
    return {lower, upper};
}

static EvaluatedCoordinates prepare_targets(Parameters parameters, const CoordinateSet& set,
    const std::vector<double>& point, std::size_t held_rows, bool with_map) {
    EvaluatedCoordinates out;
    out.parameters = std::move(parameters);
    std::vector<std::size_t> reactions;
    const auto append = [&](std::size_t column, double value, double coefficient) {
        out.physical.push_back(value);
        out.map.resize(out.physical.size() * point.size());
        out.map[(out.physical.size() - 1) * point.size() + column] = coefficient * set.coordinates[column].scale;
    };
    for (std::size_t column = 0; column < set.coordinates.size(); ++column) {
        const auto& coordinate = set.coordinates[column];
        const double value = physical_value(coordinate, point[column]);
        if (with_map && coordinate.reaction) reactions.push_back(column);
        for (const auto& target : coordinate.targets) {
            const double mapped = target.coefficient * value;
            auto* destination = checked_family(out.parameters, target);
            for (const auto index : target.indices) destination[index] = mapped;
            out.active.push_back({target.family, target.indices});
            if (with_map) append(column, mapped, target.coefficient);
        }
    }
    out.physical.resize(out.physical.size() + held_rows);
    out.map.resize(out.physical.size() * point.size());
    for (auto column : reactions) append(column, physical_value(set.coordinates[column], point[column]), 1.0);
    (void)HelmholtzModel(out.parameters, out.active);
    return out;
}

Parameters CoordinateSet::apply(Parameters parameters, const std::vector<double>& optimizer) const {
    (void)optimizer_bounds();
    require(optimizer.size() == coordinates.size(), "optimizer width");
    return prepare_targets(std::move(parameters), *this, optimizer, 0, false).parameters;
}

std::map<std::string, ReactionLogPolynomial> CoordinateSet::apply(std::vector<Observation>& observations,
    const std::vector<double>& optimizer, bool shifts, CalibrationLaws* calibration_laws) const {
    (void)optimizer_bounds();
    require(optimizer.size() == coordinates.size(), "optimizer width");
    struct Rewrite {
        const ReactionCoordinate* target;
        double value;
    };
    std::map<std::string, std::vector<Rewrite>> destinations;
    // Assign absolute coefficients before adding shifts, independent of declaration order.
    for (const bool shift : {false, true}) {
        if (shift && !shifts) break;
        for (std::size_t column = 0; column < coordinates.size(); ++column) {
            const auto& coordinate = coordinates[column];
            if (!coordinate.reaction || coordinate.reaction->shift() != shift) continue;
            const auto& target = *coordinate.reaction;
            const double value = physical_value(coordinate, optimizer[column]);
            if (target.coefficient == ReactionCoefficient::LogShift) {
                for (const auto& [name, multiplier] : target.log_shifts)
                    if (multiplier != 0.0) destinations[name].push_back({&target, value * multiplier});
            } else destinations[target.name].push_back({&target, value});
        }
    }
    std::map<std::string, ReactionLogPolynomial> laws;
    if (calibration_laws) {
        for (auto& [name, law] : *calibration_laws) {
            const auto found = destinations.find(name);
            if (found == destinations.end()) continue;
            for (const auto& [target, value] : found->second) {
                require(!target->shift(), "shift on a calibration law");
                coefficient(law, target->coefficient) = value;
            }
            destinations.erase(found);
        }
        laws = *calibration_laws;
    }
    if (destinations.empty()) return laws;
    const auto rewrite = [&](auto& reaction) {
        const auto found = destinations.find(reaction.name);
        if (found == destinations.end()) return;
        for (const auto& [target, value] : found->second) {
            if (target->shift()) {
                const auto direction = reaction_direction(*target);
                if (reaction.correlation) {
                    if (value != 0.0) {
                        reaction.correlation->a += value * direction[0];
                        reaction.correlation->b += value * direction[1];
                    }
                    laws.insert_or_assign(reaction.name, *reaction.correlation);
                } else if (value != 0.0) {
                    reaction.equilibrium_constant = std::exp(std::log(*reaction.equilibrium_constant) + value);
                }
            } else if (reaction.correlation) coefficient(*reaction.correlation, target->coefficient) = value;
            else reaction.equilibrium_constant = std::exp(value);
        }
    };
    for (auto& observation : observations) visit_problems(observation, true, [&](auto& problem) {
        for (auto& reaction : problem.reactions) rewrite(reaction);
        for (auto& solid : problem.solids) rewrite(solid);
    });
    return laws;
}

void validate(const CoordinateSet& set, const Parameters& parameters, const std::vector<Observation>& observations,
              const std::optional<ThermochemistryRecord>& thermochemistry, const CalibrationLaws& calibration_laws) {
    require(!set.coordinates.empty(), "set is empty");
    (void)set.start(parameters, observations, thermochemistry, calibration_laws);
    (void)HelmholtzModel(parameters, set.active_parameters(), thermochemistry);
}

EvaluatedCoordinates evaluate_coordinates(const Parameters& parameters, const CoordinateSet& set,
    const std::vector<double>& optimizer, const std::vector<HydrationHold>& holds,
    const std::optional<ThermochemistryRecord>& thermochemistry, const policy::SolverOptions& solver_options) {
    core::Scope scope("evaluate_coordinates");
    require(set.within_bounds(optimizer), "evaluated point outside bounds");
    const auto columns = optimizer.size();
    auto out = prepare_targets(parameters, set, optimizer, holds.size(), true);
    const auto independent = out.active.size();
    std::set<std::size_t> held;
    for (const auto& hold : holds) {
        require(hold.reference.kind == ObservationKind::SolvationGibbsEnergy
            && hold.reference.form == ResidualForm::Difference && hold.reference.species.size() == 1, "hydration hold reference");
        const auto ion = hold.reference.species[0];
        require(held.insert(ion).second, "duplicate hydration hold");
        for (const auto& active : out.active)
            require(active.family != ParameterFamily::BornDiameter
                || std::find(active.indices.begin(), active.indices.end(), ion) == active.indices.end(), "held diameter is independently active");
        require(std::isfinite(hold.lower) && std::isfinite(hold.upper) && hold.lower > 0.0 && hold.upper > hold.lower
            && std::isfinite(hold.energy_tolerance) && hold.energy_tolerance > 0.0
            && std::isfinite(hold.diameter_tolerance) && hold.diameter_tolerance > 0.0 && hold.maximum_iterations > 0, "hold controls");
        out.active.push_back({ParameterFamily::BornDiameter, {ion}});
    }
    for (std::size_t h = 0; h < holds.size(); ++h) {
        const auto& hold = holds[h];
        const auto ion = hold.reference.species[0];
        for (std::size_t j = 0; j < holds.size(); ++j) if (j != h)
            require(holds[j].reference.ion_indices[0] != ion && holds[j].reference.ion_indices[1] != ion, "coupled hydration holds");
        core::Convergence record; record.residual = NAN;
        const auto admit = [&](bool ok, core::Stop stop, const char* cause) {
            if (ok) return;
            record.stop = stop; record.cause = "hydration ion " + std::to_string(ion) + ": " + cause + (record.cause.empty() ? "" : "; " + record.cause);
            scope.finish(record); throw core::DeclarationError(record.cause, record);
        };
        const std::size_t row = independent + h;
        const auto evaluate = [&](double diameter) {
            ++record.evaluations;
            out.parameters.born_diameter_angstrom.at(ion) = diameter;
            HelmholtzModel model(out.parameters, out.active, thermochemistry, solver_options);
            validate(hold.reference, model);
            const auto prediction = predict(model, hold.reference);
            const auto gradient = differentiate(model, hold.reference, prediction);
            if (!prediction.value || gradient.status != ObservationStatus::Available) {
                record = prediction.first_numerical_failure.value_or(gradient.first_numerical_failure.value_or(record));
                admit(false, record.stop, "hydration reference/action unavailable");
            }
            return std::pair{*prediction.value - hold.reference.observed, gradient.value};
        };
        double lower = hold.lower, upper = hold.upper;
        double low = evaluate(lower).first, high = evaluate(upper).first;
        admit(low == 0.0 || high == 0.0 || std::signbit(low) != std::signbit(high), core::Stop::left_domain, "hydration root outside bracket");
        double diameter = std::clamp(parameters.born_diameter_angstrom.at(ion), lower, upper);
        HoldResult result;
        bool converged = false;
        for (int iteration = 0; iteration < hold.maximum_iterations; ++iteration) {
            const auto [error, gradient] = evaluate(diameter);
            const double hd = gradient.at(row);
            const double cutoff = std::numeric_limits<double>::epsilon()
                * std::max(1.0, std::abs(hold.reference.observed)) / std::max(1.0, std::abs(diameter));
            result.rank = {"hydration energy derivative with respect to Born diameter", 1, std::size_t(std::isfinite(hd) && std::abs(hd) > cutoff), cutoff};
            record.residual = std::abs(error); record.iterations = iteration + 1; record.rank = std::make_shared<core::NumericalRank>(result.rank);
            admit(std::isfinite(hd) && std::abs(hd) > cutoff, core::Stop::singular, "singular hydration derivative");
            result.energy_error = error; result.correction = std::abs(error / hd);
            result.uncertainty = std::min(result.correction, upper - lower); result.derivative = hd;
            result.parameter_derivative = gradient; result.iterations = iteration + 1;
            converged = std::abs(error) <= hold.energy_tolerance && result.uncertainty <= hold.diameter_tolerance;
            if (converged) {
                // EqID: dependent_born_diameter_derivative
                for (std::size_t c = 0; c < columns; ++c)
                    for (std::size_t r = 0; r < independent; ++r)
                        out.map[row * columns + c] -= gradient[r] * out.map[r * columns + c] / hd;
                break;
            }
            if (std::signbit(error) == std::signbit(low)) { lower = diameter; low = error; }
            else upper = diameter;
            const double next = diameter - error / hd;
            diameter = next > lower && next < upper ? next : 0.5 * (lower + upper);
        }
        admit(converged, core::Stop::budget_exhausted, "hydration hold exhausted");
        out.physical[row] = out.parameters.born_diameter_angstrom.at(ion);
        out.holds.push_back(std::move(result));
    }
    return out;
}

}  // namespace epcsaft::regression
