#include "regression/coordinates.hpp"
#include "regression/observations.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "core/trace.hpp"

#include <Eigen/QR>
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

template <typename Record, typename Target>
auto checked_family(Record& parameters, const Target& target) {
    detail::validate_active_support(parameters, target.family, target.indices);
    const auto values = family_values(parameters, target.family);
    for (const auto index : target.indices) require(index < values.second, "slot index");
    return values.first;
}

std::vector<std::size_t> dense_columns(const CoordinateSet& set) {
    std::vector<std::size_t> columns;
    for (std::size_t j = 0; j < set.coordinates.size(); ++j)
        if (!set.coordinates[j].reaction && set.coordinates[j].targets.empty()) columns.push_back(j);
    return columns;
}

// Normalize each equation in its own physical units before pivoting. A zero
// row fixes the target to its offset and contributes no rank.
void dense_chart(const CoordinateSet& set, const Parameters* parameters = nullptr,
                 std::vector<double>* start = nullptr) {
    const auto& block = *set.dense;
    const auto columns = dense_columns(set);
    const auto n = columns.size(), m = block.targets.size();
    require(n && m >= n && block.offset.size() == m && block.matrix.size() == m * n, "dense dimensions");
    std::set<std::pair<ParameterFamily, std::size_t>> slots;
    for (const auto& c : set.coordinates)
        for (const auto& t : c.targets)
            for (auto index : t.indices) slots.emplace(t.family, index);
    Eigen::MatrixXd matrix(m, n);
    Eigen::VectorXd rhs(m), stored(m), row_norms(m);
    for (std::size_t i = 0; i < m; ++i) {
        const auto& target = block.targets[i];
        require(target.coefficient == 1.0 && !target.indices.empty(), "dense target");
        for (auto index : target.indices)
            require(slots.emplace(target.family, index).second, "duplicate dense target");
        double minimum = block.offset[i];
        require(std::isfinite(minimum), "dense offset");
        for (std::size_t j = 0; j < n; ++j) {
            const auto& c = set.coordinates[columns[j]];
            const double value = block.matrix[i * n + j];
            require(std::isfinite(value) && std::isfinite(value * c.scale), "dense coefficient");
            matrix(i, j) = value;
            if (value != 0.0) minimum += value * (value > 0.0 ? c.lower : c.upper);
        }
        if (detail::moment_family(target.family)) require(minimum > 0.0, "mapped polar moment lower bound must be positive");
        const double norm = matrix.row(i).cwiseAbs().maxCoeff();
        row_norms[i] = norm;
        if (norm > 0) matrix.row(i) /= norm;
        if (parameters) {
            const auto* values = checked_family(*parameters, target);
            stored[i] = values[target.indices.front()];
            for (auto index : target.indices) require(values[index] == stored[i], "dense mirrored values disagree");
            rhs[i] = stored[i] - block.offset[i];
            if (norm > 0) rhs[i] /= norm;
            require(std::isfinite(rhs[i]), "nonfinite dense start");
        }
    }
    const Eigen::ColPivHouseholderQR<Eigen::MatrixXd> qr(matrix);
    require(qr.rank() == static_cast<Eigen::Index>(n), "dense map lacks full column rank");
    if (!parameters) return;
    Eigen::VectorXd base = qr.solve(rhs);
    require(base.allFinite(), "nonfinite dense start");
    for (std::size_t j = 0; j < n; ++j) {
        const auto& c = set.coordinates[columns[j]];
        // Recover starts on a bound (including a profile equality) exactly.
        // The componentwise residual below still rejects out-of-box starts.
        base[j] = std::clamp(base[j], c.lower, c.upper);
        (*start)[columns[j]] = c.affine().encode(base[j]);
        base[j] = physical_value(c, (*start)[columns[j]]);
    }
    // Connected components of rows via shared nonzero columns in M so QR roundoff
    // on coupled zero-target rows (e.g., cubic a3=0 from a quadratic start) is
    // bounded by that component's equilibrated rhs without leaking unrelated blocks.
    std::vector<int> row_comp(m, -1);
    std::vector<double> comp_rhs_norm;
    for (std::size_t seed = 0; seed < m; ++seed) {
        if (row_comp[seed] >= 0) continue;
        const int cid = static_cast<int>(comp_rhs_norm.size());
        std::vector<std::size_t> queue{seed};
        std::vector<bool> seen_col(n, false);
        row_comp[seed] = cid;
        double rhs_sq = 0.0;
        for (std::size_t head = 0; head < queue.size(); ++head) {
            const std::size_t r = queue[head];
            rhs_sq += rhs[r] * rhs[r];
            for (std::size_t j = 0; j < n; ++j) {
                if (seen_col[j] || block.matrix[r * n + j] == 0.0) continue;
                seen_col[j] = true;
                for (std::size_t r2 = 0; r2 < m; ++r2) {
                    if (row_comp[r2] < 0 && block.matrix[r2 * n + j] != 0.0) {
                        row_comp[r2] = cid;
                        queue.push_back(r2);
                    }
                }
            }
        }
        comp_rhs_norm.push_back(std::sqrt(rhs_sq));
    }
    for (std::size_t i = 0; i < m; ++i) {
        double value = block.offset[i], magnitude = std::abs(value) + std::abs(stored[i]);
        for (std::size_t j = 0; j < n; ++j) {
            const double term = block.matrix[i * n + j] * base[j];
            value += term;
            magnitude += std::abs(term);
        }
        const double allowance = 64 * m * std::numeric_limits<double>::epsilon()
            * (magnitude + row_norms[i] * comp_rhs_norm[static_cast<std::size_t>(row_comp[i])]);
        require(std::isfinite(value) && std::isfinite(allowance) && std::abs(value - stored[i]) <= allowance,
            "dense start not representable within bounds");
    }
}

template <typename Visit>
void visit_dense(const CoordinateSet& set, const std::vector<double>& point, Visit visit) {
    const auto& block = *set.dense;
    const auto columns = dense_columns(set);
    for (std::size_t i = 0; i < block.targets.size(); ++i) {
        double value = block.offset[i];
        const auto* row = block.matrix.data() + i * columns.size();
        for (std::size_t j = 0; j < columns.size(); ++j)
            value += row[j] * physical_value(set.coordinates[columns[j]], point[columns[j]]);
        require(std::isfinite(value), "nonfinite dense value");
        visit(block.targets[i], value, columns, row);
    }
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

DenseAffineBlock chebyshev_reciprocal_map(const Parameters& parameters, std::vector<CoordinateTarget> targets,
    double center, double half_width, double reference, const std::vector<std::size_t>& terms) {
    core::Scope scope("chebyshev_reciprocal_map");
    require(targets.size() == 5 && !terms.empty() && terms.size() <= 5, "temperature law dimensions");
    for (double t : {center, half_width, reference}) require(std::isfinite(t) && t > 0, "temperature law scale");
    constexpr std::array<int, 5> expected_powers = {0, 1, 2, 3, -1};
    int law = -1;
    for (std::size_t i = 0; i < targets.size(); ++i) {
        require(targets[i].family == ParameterFamily::TemperatureLawCoefficient && targets[i].indices.size() == 1,
            "temperature law target must be a single temperature_law_coefficient");
        const std::size_t idx = targets[i].indices[0];
        require(idx < parameters.temperature_law_term_law.size() && idx < parameters.temperature_law_term_power.size(),
            "temperature law target out of range");
        const int target_law = parameters.temperature_law_term_law[idx];
        require(target_law >= 0 && static_cast<std::size_t>(target_law) < parameters.temperature_law_reference_k.size(),
            "temperature law reference missing");
        if (i == 0) law = target_law;
        else require(target_law == law, "temperature law targets belong to different laws");
        require(parameters.temperature_law_term_power[idx] == expected_powers[i],
            "temperature law coefficient roles must be a0, a1, a2, a3, reciprocal slope");
    }
    const double law_reference = parameters.temperature_law_reference_k[static_cast<std::size_t>(law)];
    require(std::abs(law_reference - reference) <= policy::COMPOSITION_SUM_TOLERANCE.value * std::max(1.0, std::abs(reference)),
        "temperature law reference temperature mismatch");
    DenseAffineBlock block{std::move(targets), std::vector<double>(5), std::vector<double>(5 * terms.size())};
    const long double t = center, delta = half_width, d = reference - t;
    std::set<std::size_t> seen;
    for (std::size_t k = 0; k < terms.size(); ++k) {
        require(terms[k] < 5 && seen.insert(terms[k]).second, "temperature law term");
        std::array<long double, 5> u{};
        u[terms[k]] = 1;
        // Eq. (3.24): divide x^4 T0/T into a cubic and a reciprocal,
        // then translate the cubic to the pair law's reference temperature.
        const long double r = u[4] / std::pow(delta, 4);
        const long double slope = r * std::pow(t, 5);
        const long double h0 = u[0] - u[2] - r * std::pow(t, 4);
        const long double h1 = (u[1] - 3*u[3]) / delta + r * std::pow(t, 3);
        const long double h2 = 2*u[2] / (delta * delta) - r * t * t;
        const long double h3 = 4*u[3] / std::pow(delta, 3) + r * t;
        const std::array<long double, 5> a = {h0 + d*(h1 + d*(h2 + d*h3)) + slope/reference,
            h1 + d*(2*h2 + 3*d*h3), h2 + 3*d*h3, h3, slope};
        for (std::size_t i = 0; i < a.size(); ++i) {
            block.matrix[i * terms.size() + k] = static_cast<double>(a[i]);
            require(std::isfinite(block.matrix[i * terms.size() + k]), "temperature law coefficient");
        }
    }
    return block;
}

std::size_t CoordinateSet::physical_count() const {
    std::size_t count = dense ? dense->targets.size() : 0;
    for (const auto& c : coordinates) count += c.targets.size() + c.reaction.has_value();
    return count;
}

std::vector<ActiveParameter> CoordinateSet::active_parameters() const {
    std::vector<ActiveParameter> result;
    for (const auto& coordinate : coordinates)
        if (!coordinate.reaction) for (const auto& target : coordinate.targets) result.push_back({target.family, target.indices});
    if (dense) for (const auto& target : dense->targets) result.push_back({target.family, target.indices});
    return result;
}

std::vector<std::size_t> CoordinateSet::tie() const {
    require(!dense, "dense rows have no single column tie");
    std::vector<std::size_t> result;
    for (std::size_t j = 0; j < coordinates.size(); ++j) result.insert(result.end(), coordinates[j].targets.size(), j);
    for (std::size_t j = 0; j < coordinates.size(); ++j) if (coordinates[j].reaction) result.push_back(j);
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
        if (direct_observation(row.kind)) continue;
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
        if (direct_observation(observation.kind)) continue;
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
        } else if (!coordinate.targets.empty()) {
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
    if (dense) dense_chart(*this, &parameters, &result);
    require(regression::within_bounds(result, bounds), "start outside bounds");
    return result;
}

std::vector<double> CoordinateSet::physical(const std::vector<double>& optimizer) const {
    core::Scope scope("coordinate_physical");
    (void)optimizer_bounds();
    require(optimizer.size() == coordinates.size(), "optimizer width");
    std::vector<double> result;
    for (std::size_t j = 0; j < coordinates.size(); ++j)
        for (const auto& t : coordinates[j].targets) result.push_back(t.coefficient * physical_value(coordinates[j], optimizer[j]));
    if (dense) visit_dense(*this, optimizer, [&](const auto&, double value, const auto&, const auto*) { result.push_back(value); });
    for (std::size_t j = 0; j < coordinates.size(); ++j)
        if (coordinates[j].reaction) result.push_back(physical_value(coordinates[j], optimizer[j]));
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
        require(c.reaction ? c.targets.empty() : dense || !c.targets.empty(), "targets");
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
    if (dense) dense_chart(*this);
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
    if (set.dense) visit_dense(set, point, [&](const auto& target, double value, const auto& columns, const double* row) {
        auto* destination = checked_family(out.parameters, target);
        for (auto index : target.indices) destination[index] = value;
        out.active.push_back({target.family, target.indices});
        if (!with_map) return;
        const auto offset = out.map.size();
        out.physical.push_back(value);
        out.map.resize(offset + point.size());
        for (std::size_t j = 0; j < columns.size(); ++j)
            out.map[offset + columns[j]] = row[j] * set.coordinates[columns[j]].scale;
    });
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
