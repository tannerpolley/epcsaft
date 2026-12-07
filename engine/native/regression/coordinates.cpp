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
    return std::clamp(coordinate.origin + coordinate.scale * optimizer, coordinate.lower, coordinate.upper);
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

double admit_reaction_law(const ReactionCoordinate& target, std::size_t components,
    const std::vector<Observation>& observations, const std::optional<ThermochemistryRecord>& thermochemistry) {
    const auto check = [&](bool ok, const char* cause) {
        if (!ok) throw std::invalid_argument("reaction coordinate " + target.name + ": " + cause);
    };
    if (target.coefficient == ReactionCoefficient::LogShift) {
        require(target.name.empty() && target.log_shifts.size() >= 2, "log shift needs at least two named reactions");
        for (const auto& [name, weight] : target.log_shifts) {
            require(!name.empty() && std::isfinite(weight) && weight != 0.0, "log shift reaction name and coefficient");
            (void)admit_reaction_law({name}, components, observations, thermochemistry);
        }
        return 0.0;
    }
    require(target.log_shifts.empty(), "log shift targets require a log shift");
    const bool shift = target.shift();
    (void)reaction_direction(target);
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
    const std::optional<ThermochemistryRecord>& thermochemistry) const {
    core::Scope scope("coordinate_start");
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
            first = admit_reaction_law(target, parameters.component_count(), observations, thermochemistry);
        } else {
            for (const auto& target : coordinate.targets) detail::validate_active_screening_coordinate(parameters, target.family);
            const auto& initial = coordinate.targets.front();
            first = checked_family(parameters, initial)[initial.indices.front()] / initial.coefficient;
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
        result.push_back((first - coordinate.origin) / coordinate.scale);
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
        }
        require(std::isfinite(c.scale) && c.scale > 0.0, "scale");
        require(std::isfinite(c.origin), "origin");
        require(!std::isnan(c.lower) && !std::isnan(c.upper)
                && c.lower <= c.upper, "bounds");
        lower.push_back((c.lower - c.origin) / c.scale);
        upper.push_back((c.upper - c.origin) / c.scale);
    }
    return {lower, upper};
}

static void apply_target(Parameters& parameters, const CoordinateTarget& target, double value) {
    auto* values = checked_family(parameters, target);
    for (const auto index : target.indices) values[index] = value;
}

Parameters CoordinateSet::apply(Parameters parameters, const std::vector<double>& optimizer) const {
    (void)optimizer_bounds();
    require(optimizer.size() == coordinates.size(), "optimizer width");
    std::vector<ActiveParameter> active;
    visit_rows(*this, [&](std::size_t column, const CoordinateTarget* target, double weight) {
        if (!target) return;
        apply_target(parameters, *target, weight * physical_value(coordinates[column], optimizer[column]));
        active.push_back({target->family, target->indices});
    });
    (void)HelmholtzModel(parameters, active);
    return parameters;
}

std::map<std::string, ReactionLogPolynomial> CoordinateSet::apply(std::vector<Observation>& observations,
    const std::vector<double>& optimizer, bool shifts) const {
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
              const std::optional<ThermochemistryRecord>& thermochemistry) {
    require(!set.coordinates.empty(), "set is empty");
    (void)set.start(parameters, observations, thermochemistry);
    (void)HelmholtzModel(parameters, set.active_parameters(), thermochemistry);
}

EvaluatedCoordinates evaluate_coordinates(const Parameters& parameters, const CoordinateSet& set,
    const std::vector<double>& optimizer, const std::vector<HydrationHold>& holds,
    const std::optional<ThermochemistryRecord>& thermochemistry, const policy::SolverOptions& solver_options) {
    core::Scope scope("evaluate_coordinates");
    EvaluatedCoordinates out;
    require(optimizer.size() == set.coordinates.size() && within_bounds(optimizer, set.optimizer_bounds()),
        "evaluated point outside bounds");
    const std::size_t columns = optimizer.size();
    out.parameters = parameters;
    const auto rows = std::accumulate(set.coordinates.begin(), set.coordinates.end(), holds.size(),
        [](std::size_t count, const Coordinate& c) { return count + c.targets.size() + c.reaction.has_value(); });
    out.map.resize(rows * columns);
    std::vector<double> reactions;
    visit_rows(set, [&](std::size_t column, const CoordinateTarget* target, double weight) {
        const auto& coordinate = set.coordinates[column];
        const double value = weight * physical_value(coordinate, optimizer[column]);
        const auto row = out.physical.size() + (target ? 0 : holds.size() + reactions.size());
        out.map[row * columns + column] = weight * coordinate.scale;
        if (target) {
            apply_target(out.parameters, *target, value);
            out.active.push_back({target->family, target->indices});
            out.physical.push_back(value);
        } else reactions.push_back(value);
    });
    (void)HelmholtzModel(out.parameters, out.active);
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
        auto low = evaluate(lower), high = evaluate(upper);
        scope.probe("hydration_bracket", {lower, upper, low.first, high.first, hold.energy_tolerance, hold.diameter_tolerance});
        admit(low.first == 0.0 || high.first == 0.0 || std::signbit(low.first) != std::signbit(high.first), core::Stop::left_domain, "hydration root outside bracket");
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
            scope.probe("hydration_iteration", {diameter, error, hd, lower, upper, hold.energy_tolerance, hold.diameter_tolerance}, iteration);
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
            if (std::signbit(error) == std::signbit(low.first)) { lower = diameter; low.first = error; }
            else upper = diameter;
            const double next = diameter - error / hd;
            diameter = next > lower && next < upper ? next : 0.5 * (lower + upper);
        }
        admit(converged, core::Stop::budget_exhausted, "hydration hold exhausted");
        out.physical.push_back(out.parameters.born_diameter_angstrom.at(ion));
        out.holds.push_back(std::move(result));
    }
    out.physical.insert(out.physical.end(), reactions.begin(), reactions.end());
    return out;
}

}  // namespace epcsaft::regression
