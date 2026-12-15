#include "equilibrium/stoichiometry.hpp"
#include "core/bitwise_equal.hpp"
#include "core/linear_error.hpp"
#include "core/physical_constants.hpp"
#include "core/trace.hpp"
#include "properties/helmholtz_kernels.hpp"

#include <cppad/cppad.hpp>

#include <Eigen/QR>
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>

namespace epcsaft::equilibrium {
namespace {
using AD = CppAD::AD<double>;
constexpr double gas_constant = GAS_CONSTANT_J_PER_MOL_K;

struct ReferenceCenter {
    const HelmholtzModel& model;
    const std::optional<NeutralReferenceDeclaration>& declaration;
    double T, P;

    std::vector<NeutralReferenceReactionDiagnostic> columns(
        const std::vector<ReactionSpec>& laws, const std::vector<std::size_t>& rows,
        const ReferenceJets& jets, std::optional<double> anchor = {}, bool thermal_parameters = false) const {
        if (rows.empty()) return {};
        if (!declaration) throw ReferenceUnavailable("source reference declaration is missing");
        std::vector<std::vector<double>> nu;
        std::vector<ReactionReference> references;
        for (const auto row : rows) {
            nu.push_back(laws[row].stoichiometry);
            references.push_back(*laws[row].reference);
        }
        auto result = reaction_references(model, T, P, *declaration, nu, references, jets.pressure_order,
            anchor, jets.temperature_order, jets.parameters, jets.reference_order, nullptr, jets.pairs, thermal_parameters,
            jets.errors);
        for (std::size_t i = 0; i < rows.size(); ++i) result[i].reaction_index = rows[i];
        return result;
    }

    double log_scale(const ReactionSpec& law) const {
        return law.reference && law.reference->source_basis == ReferenceSourceBasis::CommonMolalityInfiniteDilution
            ? reaction_reference_log_scale(model, *declaration, law.stoichiometry) : 0.0;
    }
    double log_k(const ReactionSpec& law) const {
        return law.correlation ? evaluate_reaction_properties(*law.correlation, T).ln_k : std::log(*law.equilibrium_constant);
    }
};

std::optional<double> solvent_anchor(const std::vector<NeutralReferenceReactionDiagnostic>& columns) {
    if (columns.empty() || !(columns.front().solvent_density > 0.0)) return {};
    return columns.front().solvent_density;
}

void check_reference_consistency(const ThermochemistryRecord& record, double T, const std::vector<ReactionSpec>& reactions) {
    const auto targets = reaction_target_series(T, reactions, 2, &record);
    for (std::size_t r = 0; r < reactions.size(); ++r) {
        if (reactions[r].uses_species_thermochemistry()) continue;
        const auto species = reaction_thermochemistry_density(record, reactions[r].stoichiometry, T);
        if (species.status != ThermochemistryStatus::Available) continue;
        const double g = targets[0][r], gt = T * targets[1][r], gtt = T * T * targets[2][r];
        if (std::hypot(g - species.gibbs, gt - (species.gibbs - species.enthalpy), gtt + T * species.heat_capacity)
            > std::sqrt(std::numeric_limits<double>::epsilon()) * std::max(1.0, std::hypot(g, gt, gtt)))
            throw std::invalid_argument("reference inconsistency in reaction " + reaction_name(reactions[r], r));
    }
}

StandardTerm standard_term(const CompiledSystem& c, double T, double P, std::size_t order, bool pressure, bool thermal,
    const std::vector<std::size_t>& parameters = {}, const std::vector<std::size_t>& pairs = {},
    const std::vector<std::size_t>& parameter_union = {}, std::vector<std::vector<double>>* inverse = nullptr) {
    const auto& problem = c.problem;
    const auto& model = *c.model;
    const auto& thermo = model.thermochemistry();
    const auto m = c.component_count();
    const auto thermal_order = thermal ? order : 0;
    ReferenceJets jets{thermal_order, pressure ? order : 0, parameter_union.empty() ? parameters : parameter_union,
        (thermal || pressure) && (order > 2 || (order > 1 && !parameters.empty())) ? order : 0u, pairs, inverse != nullptr};
    StandardTerm result;
    result.derivative.assign(order + 1, std::vector<double>(m));
    result.pressure_derivative.resize(m);
    result.pressure_second_derivative.resize(m);

    if (thermo && !problem.reactions.empty()) {
        std::vector<ReactionSpec> ordinary;
        for (const auto& law : problem.reactions) if (!law.reference) ordinary.push_back(law);
        if (!ordinary.empty()) check_reference_consistency(*thermo, T, ordinary);
    }
    if (c.reference_diagnostics.empty()) {
        auto gibbs = standard_state_series(T, m, problem.reactions, problem.standard_gibbs_j_per_mol, order,
            thermo ? &*thermo : nullptr, inverse);
        // Leibniz recurrence for g = RT s.
        for (std::size_t k = 0; k <= order; ++k)
            for (std::size_t i = 0; i < m; ++i)
                result.derivative[k][i] = gibbs[k][i] / (gas_constant * T)
                    - (k ? double(k) * result.derivative[k - 1][i] / T : 0.0);
    } else {
        result.reference_diagnostics = c.reference_diagnostics;
        auto laws = problem.reactions;
        auto gibbs = c.standard_gibbs;
        if (inverse || problem.pressure.free || pressure || thermal || !parameters.empty()) {
            laws = central_reference_reactions(model, problem, T, P, result.reference_diagnostics, jets, &c.reference_diagnostics);
            gibbs = standard_state_series(T, m, laws, {}, 0, nullptr, inverse).front();
        }
        for (std::size_t i = 0; i < m; ++i) result.derivative[0][i] = gibbs[i] / (gas_constant * T);
        std::optional<SpeciesSlopeMap> map;
        const auto column = [&](std::size_t a, std::size_t b = 0, std::optional<std::size_t> p = {},
                                std::optional<std::size_t> q = {}) {
            std::vector<double> targets(laws.size());
            if (!b && !p) {
                const auto g = reaction_target_series(T, laws, a);
                for (std::size_t r = 0; r < targets.size(); ++r) {
                    double slope = g[0][r] / (gas_constant * T);
                    for (std::size_t k = 1; k <= a; ++k) slope = g[k][r] / (gas_constant * T) - double(k) * slope / T;
                    targets[r] = slope;
                }
            }
            for (const auto& ref : result.reference_diagnostics) {
                const auto r = ref.reaction_index;
                const auto derivative = ref.column(a, b, p, q);
                if (derivative.state != ReferenceColumnState::Available)
                    throw ReferenceUnavailable("reaction " + reaction_name(problem.reactions[r], r)
                        + " C_" + std::to_string(a) + std::to_string(b) + ": " + *derivative.cause);
                const auto& law = problem.reactions[r].correlation;
                targets[r] = -derivative.value - (!b && !p && law ? reaction_log_value(*law, T, a) : 0.0);
            }
            if (!map) map.emplace(T, m, laws);
            return (*map)(targets);
        };
        for (std::size_t a = 1; a <= thermal_order; ++a) result.derivative[a] = column(a);
        if (jets.pressure_order) result.pressure_derivative = column(0, 1);
        if (jets.pressure_order > 1) result.pressure_second_derivative = column(0, 2);
        const auto add = [&](std::size_t a, std::size_t b, std::optional<std::size_t> p = {}, std::optional<std::size_t> q = {}) {
            result.mixed.push_back({a, b, p, q, column(a, b, p, q)});
        };
        for (std::size_t a = 0; a <= thermal_order; ++a)
            for (std::size_t b = 0; b <= jets.pressure_order && a + b <= order; ++b) {
                if (b && (a || b > 2)) add(a, b);
                if (a + b < order) for (const auto p : parameters) add(a, b, p);
                if (a + b + 2 <= order)
                    for (const auto p : pairs) for (const auto q : pairs) if (p <= q) add(a, b, p, q);
            }
    }
    if (!inverse && !c.solids.empty() && (!parameters.empty() || thermal_order > 1)) {
        jets.temperature_order = thermal_order > 1 ? 2 : 0;
        result.solid = solid_log_k(model, T, P, problem.source_reference, problem.solids, jets);
        for (std::size_t s = 0; s < result.solid.size(); ++s) {
            const auto need = [&](std::size_t a, std::optional<std::size_t> p = {}, std::optional<std::size_t> q = {}) {
                const auto value = result.solid[s].reference.column(a, 0, p, q);
                if (value.state != ReferenceColumnState::Available)
                    throw ReferenceUnavailable("solid " + problem.solids[s].name + " " + *value.cause);
            };
            if (jets.temperature_order) need(2);
            for (const auto p : parameters) {
                need(0, p);
                if (jets.temperature_order) need(1, p);
            }
            for (const auto p : pairs) for (const auto q : pairs) if (p <= q) need(0, p, q);
        }
    }
    return result;
}
} // namespace

std::vector<ReactionSpec> central_reference_reactions(const HelmholtzModel& model, const EquilibriumProblem& problem,
    double T, double P, std::vector<NeutralReferenceReactionDiagnostic>& diagnostics, const ReferenceJets& jets,
    const std::vector<NeutralReferenceReactionDiagnostic>* fixed, bool consumed) {
    auto laws = problem.reactions;
    if (!problem.has_reaction_reference()) return laws;
    if (!problem.source_reference) throw ReferenceUnavailable("source reference declaration is missing");
    if (!problem.standard_gibbs_j_per_mol.empty()) throw ReferenceUnavailable("supplied standard Gibbs conflicts with source reference");
    const ReferenceCenter center{model, problem.source_reference, T, P};
    const auto anchor = fixed ? solvent_anchor(*fixed) : std::nullopt;
    std::vector<NeutralReferenceReactionDiagnostic> resolved;
    if (fixed && !jets.errors && !jets.temperature_order && jets.parameters.empty() && jets.pressure_order <= 2)
        for (const auto& ref : *fixed)
            if (consumed || laws[ref.reaction_index].reference->reference_pressure_pa) resolved.push_back(ref);
    diagnostics.clear();
    std::vector<std::size_t> pending;
    for (std::size_t r = 0; r < laws.size(); ++r) {
        const auto& law = laws[r];
        if (!law.reference || std::any_of(resolved.begin(), resolved.end(), [r](const auto& ref) { return ref.reaction_index == r; })) continue;
        const auto label = "reaction " + reaction_name(law, r);
        if (consumed) throw ReferenceUnavailable(label + " consumed reference unavailable");
        if (law.affinity_j_per_mol || (!law.correlation && !law.equilibrium_constant))
            throw ReferenceUnavailable(label + " needs a scalar K or correlation source");
        pending.push_back(r);
    }
    auto fresh = center.columns(laws, pending, jets, anchor, jets.temperature_order > 1);
    resolved.insert(resolved.end(), std::make_move_iterator(fresh.begin()), std::make_move_iterator(fresh.end()));
    std::sort(resolved.begin(), resolved.end(), [](const auto& a, const auto& b) { return a.reaction_index < b.reaction_index; });
    for (auto& reference : resolved) {
        const auto r = reference.reaction_index;
        auto& law = laws[r];
        const auto label = "reaction " + reaction_name(law, r);
        diagnostics.push_back(std::move(reference));
        const auto& ref = diagnostics.back();
        if (ref.status != NeutralReferenceStatus::Available || !ref.partial())
            throw ReferenceUnavailable(label + (ref.message.empty() ? "" : " " + ref.message),
                ref.density_convergence && ref.density_convergence->stop == core::Stop::converged_to_floor);
        double log_k;
        try {
            log_k = center.log_k(law) + center.log_scale(law);
        } catch (const std::bad_alloc&) {
            throw;
        } catch (const std::exception& error) {
            throw ReferenceUnavailable(label + " " + error.what());
        }
        const double target = -gas_constant * T * (log_k + *ref.partial());
        if (!std::isfinite(target)) throw ReferenceUnavailable(label + " has a nonfinite density-basis target");
        law.equilibrium_constant.reset();
        law.correlation.reset();
        law.reference.reset();
        law.affinity_j_per_mol = target;
    }
    return laws;
}
void admit_solid_declarations(const HelmholtzModel& model, const std::optional<NeutralReferenceDeclaration>& declaration,
                              const std::vector<SolidSpec>& solids) {
    const auto& z = model.parameters().charge_number;
    for (const auto& solid : solids) {
        const auto refuse = [&](const std::string& cause) { return std::invalid_argument("solid " + solid.name + ": " + cause); };
        if (!solid.calorics.empty()) validate_ideal_intervals(solid.calorics);
        const auto& v = solid.stoichiometry;
        if (v.size() != z.size() || std::all_of(v.begin(), v.end(), [](double x) { return x == 0.0; })
            || std::abs(std::inner_product(v.begin(), v.end(), z.begin(), 0.0)) > std::sqrt(std::numeric_limits<double>::epsilon()))
            throw refuse("stoichiometry must be nonzero, charge neutral and of component width");
        if (solid.equilibrium_constant.has_value() == solid.correlation.has_value()
            || (solid.equilibrium_constant && !(std::isfinite(*solid.equilibrium_constant) && *solid.equilibrium_constant > 0.0)))
            throw refuse("needs exactly one of a positive equilibrium constant or a correlation");
        if (!solid.reference || !solid.reference->reference_pressure_pa || !declaration)
            throw refuse("needs a neutral reference and reference_pressure_pa, the source standard pressure");
        if (!(std::isfinite(solid.molar_volume_m3_per_mol) && solid.molar_volume_m3_per_mol > 0.0))
            throw refuse("molar volume must be positive and finite");
        for (const auto bound : {solid.pressure_min_pa, solid.pressure_max_pa})
            if (bound && !(std::isfinite(*bound) && *bound > 0.0))
                throw refuse("pressure bounds must be positive and finite");
        if (solid.pressure_min_pa && solid.pressure_max_pa && *solid.pressure_min_pa > *solid.pressure_max_pa)
            throw refuse("pressure_min_pa must not exceed pressure_max_pa");
    }
}

std::vector<SolidLogK> solid_log_k(const HelmholtzModel& model, double T, double P,
    const std::optional<NeutralReferenceDeclaration>& declaration, const std::vector<SolidSpec>& solids,
    const ReferenceJets& jets) {
    admit_solid_declarations(model, declaration, solids);
    const ReferenceCenter center{model, declaration, T, P};
    std::vector<ReactionSpec> laws;
    std::vector<std::size_t> rows(solids.size());
    std::iota(rows.begin(), rows.end(), 0);
    for (const auto& solid : solids) {
        if (solid.outside_pressure_interval(P))
            throw std::invalid_argument("solid " + solid.name + ": pressure outside reaction correlation");
        laws.push_back(solid_law(solid));
    }
    auto coordinates = jets;
    coordinates.pressure_order = coordinates.reference_order = 0;
    auto refs = center.columns(laws, rows, coordinates, {}, jets.temperature_order > 1);
    std::vector<SolidLogK> result;
    for (const auto s : rows) {
        auto& ref = refs[s];
        if (ref.status != NeutralReferenceStatus::Available || !ref.partial())
            throw ReferenceUnavailable("solid " + solids[s].name + " " + ref.message);
        SolidLogK value;
        value.ln_k = center.log_k(laws[s]);
        value.scale = center.log_scale(laws[s]);
        if (const auto& law = laws[s].correlation) {
            value.slope = reaction_log_value(*law, T, 1);
            value.curvature = reaction_log_value(*law, T, 2);
        }
        value.reference = std::move(ref);
        result.push_back(std::move(value));
    }
    return result;
}

bool CompiledSystem::anchored_calorics() const {
    if (!has_caloric_condition() || ideal || !model->thermochemistry()) return false;
    if (problem.has_reaction_reference()) return true;
    for (const auto& phase : problem.phases)
        for (const auto i : phase.support)
            if (model->thermochemistry()->component_intervals[i].empty()) return true;
    return false;
}

// Complete the density-basis species standards up to the ionic gauge.
ReferenceCalorics reference_calorics(const CompiledSystem& c, double T, double P, const ReferenceJets& jets,
    CaloricBasis basis, CaloricQuantity quantity, const std::vector<std::size_t>& phase_support) {
    if (c.ideal) throw std::invalid_argument("ideal reference calorics unavailable");
    const auto& model = *c.model;
    const auto& problem = c.problem;
    const auto& record = model.thermochemistry();
    const auto order = std::max(jets.temperature_order, std::size_t(1)), m = c.component_count();
    ReferenceCalorics result;
    std::vector<const IdealInterval*> solid_intervals;
    for (const auto& solid : problem.solids) solid_intervals.push_back(ideal_interval(solid.calorics, T));
    // Record each usable crystal independently of the aqueous standards. Only
    // selected anchors contribute to the dissolved-species equations.
    const auto thermal_columns = [&](std::vector<AD>& temperature, std::vector<AD>& outputs,
                                     const std::vector<std::size_t>& anchors) {
        const auto offset = outputs.size();
        const auto& t = temperature[0];
        outputs.resize(offset + 2 * problem.solids.size(), AD(0.0));
        for (std::size_t s = 0; s < problem.solids.size(); ++s) if (solid_intervals[s]) {
            const auto& solid = problem.solids[s];
            const auto& law = solid_intervals[s]->correlation;
            const auto value = evaluate_ideal_correlation(law, t, law.source_pressure);
            outputs[offset + 2*s] = value.h + solid.molar_volume_m3_per_mol * (*solid.reference->reference_pressure_pa - law.source_pressure);
            outputs[offset + 2*s + 1] = value.s;
        }
        for (std::size_t i = 0; i < anchors.size(); ++i) {
            const auto j = offset + 2 * anchors[i];
            outputs[m + problem.reactions.size() + i] += outputs[j] - t * outputs[j + 1];
        }
        CppAD::ADFun<double> tape(temperature, outputs);
        std::vector<std::vector<double>> thermal;
        result.solid_calorics.resize(problem.solids.size());
        for (std::size_t a = 0, factorial = 1; a <= order; ++a) {
            if (a) factorial *= a;
            auto& values = thermal.emplace_back(tape.Forward(a, std::vector<double>{a == 0 ? T : double(a == 1)}));
            for (auto& value : values) value *= double(factorial);
            if (a > 2) continue;
            for (std::size_t s = 0; s < problem.solids.size(); ++s) {
                result.solid_calorics[s].enthalpy[a] = values[offset + 2*s];
                result.solid_calorics[s].entropy[a] = values[offset + 2*s + 1];
            }
        }
        return thermal;
    };
    const auto refuse = [&](SolvedStateActionStatus status, std::string message) {
        if (!problem.solids.empty()) {
            std::vector<AD> temperature{T}, outputs;
            CppAD::Independent(temperature);
            thermal_columns(temperature, outputs, {});
        }
        result.status = status;
        result.message = std::move(message);
        return result;
    };
    if (model.parameters().ideal_gas && order > 3)
        return refuse(SolvedStateActionStatus::EnergyOrderUnavailable, "ideal-gas fourth-order calorics are deferred");
    if (!record) {
        std::string message = "reference calorics need record anchors";
        if (basis != CaloricBasis::Declared) for (const auto i : phase_support)
            message += "; " + caloric_basis_context(i, basis, quantity) + "missing thermal record";
        return refuse(SolvedStateActionStatus::MissingThermochemistry, std::move(message));
    }
    auto laws = problem.reactions;
    std::vector<std::string> labels;
    for (std::size_t r = 0; r < laws.size(); ++r) {
        labels.push_back("reaction " + reaction_name(laws[r], r));
        if (laws[r].uses_species_thermochemistry())
            return refuse(SolvedStateActionStatus::ReferenceUnavailable, "species-derived calorics deferred for " + labels.back());
    }
    std::vector<const IdealInterval*> intervals(m);
    std::vector<CaloricOffsets> offsets;
    const bool explicit_basis = basis != CaloricBasis::Declared;
    const bool enthalpy_only = quantity == CaloricQuantity::Enthalpy;
    if (explicit_basis) offsets.resize(m);
    const FormationReference* anchor = nullptr;
    std::vector<std::size_t> derived, solid_rows, referenced;
    auto required = phase_support.empty() ? std::vector<bool>(m, true) : reaction_participants(m, laws);
    for (const auto i : phase_support) required[i] = true;
    if (!phase_support.empty() && !explicit_basis) for (const auto& solid : problem.solids) {
        if (solid.calorics.empty()) continue;
        for (std::size_t i = 0; i < m; ++i) if (solid.stoichiometry[i] != 0.0) required[i] = true;
    }
    bool supplied_ion = false;
    const auto& z = model.parameters().charge_number;
    const auto select = [&](const auto& records) {
        const auto* interval = ideal_interval(records, T);
        if (interval) result.thermal_boundary |= T == interval->lower || T == interval->upper;
        return interval;
    };
    const auto compatible_anchor = [&](const FormationReference& current) {
        if (anchor && (current.reference_state != anchor->reference_state
            || current.reference_temperature != anchor->reference_temperature)) return false;
        anchor = &current;
        return true;
    };
    for (std::size_t i = 0; i < m; ++i) {
        if (!required[i]) continue;
        const auto& records = record->component_intervals[i];
        if (records.empty()) derived.push_back(i);
        else {
            if (!(intervals[i] = select(records))) return refuse(SolvedStateActionStatus::OutsideInterval,
                caloric_basis_context(i, basis, quantity) + "temperature outside thermal interval");
            supplied_ion |= z[i] != 0;
            if (!explicit_basis) continue;
            try { offsets[i] = caloric_offsets(*record, i, basis, quantity); }
            catch (const std::invalid_argument& e) { return refuse(SolvedStateActionStatus::ReferenceUnavailable, e.what()); }
            if (!compatible_anchor(*record->formation_references[i]))
                return refuse(SolvedStateActionStatus::ReferenceUnavailable,
                    caloric_basis_context(i, basis, quantity) + "incompatible reacting anchor reference state or temperature");
        }
    }
    if (explicit_basis && !record->formation_references.empty()) for (const auto i : derived) {
        const auto& current = record->formation_references[i];
        if (current && ((quantity != CaloricQuantity::Entropy && current->enthalpy_basis != CaloricBasis::Declared)
            || (quantity != CaloricQuantity::Enthalpy && current->entropy_basis != CaloricBasis::Declared))
            && !compatible_anchor(*current))
            return refuse(SolvedStateActionStatus::ReferenceUnavailable,
                caloric_basis_context(i, basis, quantity) + "incompatible reacting anchor reference state or temperature");
    }
    const auto add_solid = [&](std::size_t s) {
        const auto& solid = problem.solids[s];
        solid_rows.push_back(s);
        const auto* interval = solid_intervals[s];
        result.thermal_boundary |= T == interval->lower || T == interval->upper;
        laws.push_back(solid_law(solid));
        labels.push_back("solid " + solid.name);
    };
    std::vector<std::size_t> candidates;
    for (std::size_t s = 0; s < problem.solids.size(); ++s) {
        const auto& solid = problem.solids[s];
        if (solid.calorics.empty()) continue;
        if (explicit_basis) return refuse(SolvedStateActionStatus::ReferenceUnavailable,
            "solid " + solid.name + " has no reacting anchor on " + caloric_basis_name(basis) + " basis");
        // The outlet checks its own interval. An unusable record supplies no fluid anchor.
        if (!solid_intervals[s]) continue;
        if (s < c.solids.size() && c.solids[s].column && !c.solids[s].present)
            candidates.push_back(s);
        else add_solid(s);  // Pinned reference rows retain their consistency checks.
    }
    // A strictly absent candidate enters the fluid reference only if it closes a missing freedom.
    if (!candidates.empty() && !derived.empty()) {
        // Prefer a basis valid on both sides of T before admitting endpoint rows.
        std::stable_partition(candidates.begin(), candidates.end(), [&](auto s) {
            return T > solid_intervals[s]->lower && T < solid_intervals[s]->upper;
        });
        Eigen::MatrixXd anchors(laws.size() + candidates.size(), derived.size());
        const auto append = [&](std::size_t r, const auto& law) {
            for (std::size_t j = 0; j < derived.size(); ++j) anchors(r, j) = law.stoichiometry[derived[j]];
        };
        for (std::size_t r = 0; r < laws.size(); ++r) append(r, laws[r]);
        Eigen::Index rank = laws.empty() ? 0 : anchors.topRows(laws.size()).completeOrthogonalDecomposition().rank();
        for (const auto s : candidates) {
            append(laws.size(), problem.solids[s]);
            const auto next = anchors.topRows(laws.size() + 1).completeOrthogonalDecomposition().rank();
            if (next > rank) {
                add_solid(s);
                rank = next;
            }
        }
    }
    const auto rows = laws.size();
    Eigen::MatrixXd nu(rows, m), missing(rows, derived.size());
    Eigen::VectorXd charge(derived.size());
    for (std::size_t r = 0; r < rows; ++r) {
        nu.row(r) = Eigen::Map<const Eigen::RowVectorXd>(laws[r].stoichiometry.data(), m);
        if (laws[r].reference) referenced.push_back(r);
    }
    const double epsilon = std::sqrt(std::numeric_limits<double>::epsilon());
    if (explicit_basis && !record->formation_references.empty()) {
        for (const auto term : {CaloricQuantity::Enthalpy, CaloricQuantity::Entropy}) {
            if (quantity != CaloricQuantity::Gibbs && quantity != term) continue;
            const auto offset = [&](std::size_t i) -> std::optional<double> {
                const auto& metadata = record->formation_references[i];
                if (!metadata) return {};
                return term == CaloricQuantity::Enthalpy ? metadata->enthalpy_offset : metadata->entropy_offset;
            };
            if (std::none_of(derived.begin(), derived.end(), [&](auto i) { return offset(i).has_value(); })) continue;
            // Subtracting the F and NF reaction constraints leaves nu * offset = 0.
            // Complete unreported offsets for this check without fixing an ionic gauge.
            Eigen::VectorXd shifts = Eigen::VectorXd::Zero(m);
            std::vector<Eigen::Index> unknown;
            for (std::size_t i = 0; i < m; ++i) if (required[i]) {
                if (const auto shift = offset(i)) shifts[i] = *shift;
                else unknown.push_back(i);
            }
            if (!unknown.empty()) {
                const Eigen::VectorXd right = -nu * shifts;
                shifts(unknown) = nu(Eigen::all, unknown).completeOrthogonalDecomposition().solve(right).eval();
            }
            const Eigen::VectorXd residual = nu * shifts;
            const Eigen::VectorXd scale = nu.cwiseAbs() * shifts.cwiseAbs();
            for (std::size_t r = 0; r < rows; ++r) {
                if (std::abs(residual[r]) <= epsilon * std::max(1.0, scale[r])) continue;
                std::string message;
                for (const auto i : derived) if (nu(r, i) != 0.0 && offset(i))
                    message += "; " + caloric_basis_context(i, basis, term) + "contradictory anchor offset";
                if (!message.empty()) return refuse(SolvedStateActionStatus::ReferenceUnavailable,
                    labels[r] + " formation offset residual " + core::optional_number(residual[r]) + message);
            }
        }
    }
    for (std::size_t j = 0; j < derived.size(); ++j) {
        missing.col(j) = nu.col(derived[j]);
        charge[j] = z[derived[j]];
    }
    // A duplicate stoichiometric row still checks its record but cannot shift the caloric gauge.
    std::vector<Eigen::Index> distinct;
    for (Eigen::Index r = 0; r < missing.rows(); ++r)
        if (std::none_of(distinct.begin(), distinct.end(), [&](auto i) { return missing.row(i) == missing.row(r); }))
            distinct.push_back(r);
    Eigen::CompleteOrthogonalDecomposition<Eigen::MatrixXd> factor;
    if (!derived.empty()) factor.compute(missing(distinct, Eigen::all));
    const auto nullity = derived.empty() ? Eigen::Index(0) : Eigen::Index(derived.size()) - factor.rank();
    if (nullity > 1 || (nullity == 1 && (supplied_ion || !charge.norm() || (missing * charge).norm() > epsilon * charge.norm()))) {
        auto message = std::string("undetermined neutral calorics: record-less freedom exceeds full charge gauge");
        if (explicit_basis) for (const auto i : derived)
            message += "; " + caloric_basis_context(i, basis, quantity) + "missing independent anchor";
        return refuse(SolvedStateActionStatus::ReferenceUnavailable, std::move(message));
    }
    Eigen::MatrixXd inverse = Eigen::MatrixXd::Zero(derived.size(), rows);
    if (!derived.empty()) inverse(Eigen::all, distinct) = factor.solve(Eigen::MatrixXd::Identity(distinct.size(), distinct.size())).eval();
    const Eigen::MatrixXd defect = Eigen::MatrixXd::Identity(rows, rows) - missing * inverse;
    const Eigen::VectorXd row_weight = missing.cwiseAbs().rowwise().sum();
    result.reaction_map.assign(rows, std::vector<double>(m));
    for (std::size_t r = 0; r < rows; ++r) {
        for (std::size_t j = 0; j < derived.size(); ++j) result.reaction_map[r][derived[j]] = inverse(j, r);
        const auto row = defect.row(r);
        result.reaction_defect.emplace_back(row.begin(), row.end());
    }

    const ReferenceCenter center{model, problem.source_reference, T, P};
    auto request = jets;
    request.reference_order = order;
    request.temperature_order = std::min(order, std::size_t(2));
    const auto refs = center.columns(laws, referenced, request, solvent_anchor(c.reference_diagnostics), true);
    std::vector<AD> temperature{T}, outputs(m + rows, AD(0.0));
    CppAD::Independent(temperature);
    const auto& t = temperature[0];
    const AD rt = gas_constant * t;
    for (std::size_t i = 0; i < m; ++i) if (intervals[i]) {
        const auto value = evaluate_ideal_correlation(intervals[i]->correlation, t, record->standard_pressure);
        outputs[i] = value.h - t * value.s + rt * CppAD::log(rt / record->standard_pressure);
        if (explicit_basis) outputs[i] += offsets[i].enthalpy - t * offsets[i].entropy;
    }
    for (std::size_t r = 0; r < rows; ++r) {
        const auto& law = laws[r];
        if (law.affinity_j_per_mol) outputs[m + r] = *law.affinity_j_per_mol;
        else {
            const double central = center.log_k(law);
            const AD log_k = law.correlation ? reaction_log_value(*law.correlation, t) : AD(central);
            outputs[m + r] = -rt * (log_k + center.log_scale(law));
        }
    }
    const auto thermal = thermal_columns(temperature, outputs, solid_rows);
    const auto project = [&](std::size_t a, std::size_t b, std::optional<std::size_t> p = {}, std::optional<std::size_t> q = {}) {
        auto& column = result.gibbs.emplace_back(ReferenceCalorics::Derivative{a, b, p, q, {}}).column;
        column.values.resize(m);
        Eigen::VectorXd right = Eigen::VectorXd::Zero(rows);
        if (!b && !p) {
            std::copy_n(thermal[a].begin(), m, column.values.begin());
            right = Eigen::Map<const Eigen::VectorXd>(thermal[a].data() + m, rows);
            if (enthalpy_only) {
                // Project g - T g_T directly so an entropy anchor cannot constrain an enthalpy read.
                for (std::size_t i = 0; i < m; ++i) column.values[i] -= T * thermal[1][i];
                right -= T * Eigen::Map<const Eigen::VectorXd>(thermal[1].data() + m, rows);
            }
        }
        for (const auto& ref : refs) {
            const auto r = ref.reaction_index;
            const auto upper = ref.column(enthalpy_only ? 1 : a, b, p, q);
            const auto lower = a ? ref.column(a - 1, b, p, q) : ReferenceColumn{ReferenceColumnState::Available};
            if (upper.state != ReferenceColumnState::Available || lower.state != ReferenceColumnState::Available) {
                column.status = SolvedStateActionStatus::ReferenceUnavailable;
                column.message = ReferenceUnavailable::label(labels[r] + ": "
                    + *(upper.state != ReferenceColumnState::Available ? upper : lower).cause);
                return;
            }
            right[r] += enthalpy_only ? gas_constant * T * T * upper.value
                                     : -gas_constant * (T * upper.value + double(a) * lower.value);
        }
        Eigen::VectorXd scale = right.cwiseAbs();
        for (std::size_t r = 0; r < rows; ++r) for (std::size_t i = 0; i < m; ++i) if (intervals[i]) {
            const double term = nu(r, i) * column.values[i];
            right[r] -= term;
            scale[r] += std::abs(term);
        }
        const Eigen::VectorXd values = derived.empty() ? Eigen::VectorXd() : Eigen::VectorXd(factor.solve(right(distinct)));
        const Eigen::VectorXd residual = missing * values - right;
        const double bound = row_weight.lpNorm<Eigen::Infinity>() * values.lpNorm<Eigen::Infinity>();
        for (std::size_t r = 0; r < rows; ++r) {
            const double tolerance = epsilon * std::max(1.0, scale[r] + (row_weight[r] > 0.0 ? bound : 0.0));
            if (!(std::abs(residual[r]) <= tolerance)) {
                column.defect.assign(residual.data(), residual.data() + rows);
                column.scale.assign(scale.data(), scale.data() + rows);
                column.status = SolvedStateActionStatus::ReferenceUnavailable;
                column.message = "supplied records inconsistent with " + labels[r] + "; residual "
                    + core::optional_number(std::abs(residual[r])) + "; criterion " + core::optional_number(tolerance);
                if (explicit_basis) for (std::size_t i = 0; i < m; ++i)
                    if (intervals[i] && nu(r, i) != 0.0) column.message += "; " + caloric_basis_context(i, basis, quantity) + "contradictory anchor";
            }
        }
        for (std::size_t j = 0; j < derived.size(); ++j) column.values[derived[j]] = values[j];
    };
    if (explicit_basis || enthalpy_only) {
        if (quantity != CaloricQuantity::Entropy) project(0, 0);
        if (quantity != CaloricQuantity::Enthalpy) project(1, 0);
        return result;
    }
    for (std::size_t a = 0; a <= order; ++a)
        for (std::size_t b = 0; a + b <= order && (!b || jets.pressure_order); ++b) project(a, b);
    if (!jets.parameters.empty()) for (std::size_t a = 0; a < order; ++a)
        for (std::size_t b = 0; a + b < order && (!b || jets.pressure_order); ++b)
            for (const auto p : jets.parameters) project(a, b, p);
    for (std::size_t a = 0; a + 2 <= order; ++a)
        for (std::size_t b = 0; a + b + 2 <= order && (!b || jets.pressure_order); ++b)
            for (auto p : jets.pairs) for (auto q : jets.pairs) if (p <= q) project(a, b, p, q);
    return result;
}

Taylor<3> ReferenceCalorics::source(const RowSeries& path, std::size_t a, std::size_t b,
    const std::vector<Taylor<3>>& x, const Taylor<3>& dt, const Taylor<3>& dp, const std::vector<Taylor<3>>& theta) const {
    const auto order = path.rows.size() - 1;
    const auto& shift = path.reaction_shift[a];
    const auto count = b ? 0 : shift.size();
    const auto rows = reaction_defect.size();
    std::vector<Taylor<3>> defect, scale;
    Taylor<3> value;
    if (count) {
        defect.resize(rows);
        scale.resize(rows);
        for (std::size_t r = 0; r < count; ++r) {
            for (std::size_t i = 0; i < x.size(); ++i) value += reaction_map[r][i] * x[i] * shift[r];
            for (std::size_t j = 0; j < rows; ++j) {
                defect[j] -= reaction_defect[j][r] * shift[r];
                for (std::size_t k = 1; k <= order; ++k) scale[j].c[k] += std::abs(shift[r].c[k]);
            }
        }
    }
    // Check the projected RHS after contraction. A dependent row may constrain a combination
    // of law and EOS motions even though the individual coordinate columns violate it.
    std::string cause;
    for (const auto& e : gibbs) {
        if (e.column.status == SolvedStateActionStatus::Available || e.temperature_order < a || e.pressure_order < b) continue;
        const auto weight = e.term(Taylor<3>(1.0), a, b, dt, dp, theta);
        for (std::size_t k = 0; k <= order; ++k) if (weight.c[k] != 0.0) {
            if (e.column.defect.empty() || !k) throw ReferenceUnavailable(e.column.message);
            cause = e.column.message;
            defect.resize(rows);
            scale.resize(rows);
            for (std::size_t r = 0; r < rows; ++r) {
                defect[r].c[k] += weight.c[k] * e.column.defect[r];
                scale[r].c[k] += std::abs(weight.c[k]) * e.column.scale[r];
            }
        }
    }
    for (std::size_t r = 0; r < defect.size(); ++r)
        for (std::size_t k = 1; k <= order; ++k)
            if (!(std::abs(defect[r].c[k]) <= std::sqrt(std::numeric_limits<double>::epsilon()) * std::max(1.0, scale[r].c[k])))
                throw ReferenceUnavailable(cause.empty() ? "source direction inconsistent with fixed record anchors: reaction " + std::to_string(r) : cause);
    return value;
}

namespace {
template<class S> S logarithm(const S& value) {
    if constexpr (std::is_same_v<S, AD>) return CppAD::log(value);
    else return wide_math::log(value);
}
template<class S> S exponential(const S& value) {
    if constexpr (std::is_same_v<S, AD>) return CppAD::exp(value);
    else return wide_math::exp(value);
}

template<class S>
std::vector<S> fractions(const CompiledSystem& c, const std::vector<S>& y, std::size_t p) {
    std::vector<S> x(c.component_count(), S(0.0));
    const auto& support = c.problem.phases[p].support;
    for (std::size_t j = 0; j < support.size(); ++j) x[support[j]] = exponential(y[c.shape[p].x[j]]);
    return x;
}

template<class S>
S phase_amount(const CompiledSystem& c, const std::vector<S>& y, std::size_t p, const S& feed) {
    const auto& amount = c.shape[p].amount;
    return amount ? y[*amount] : S(c.problem.phases[p].amount.fraction * feed);
}

CppAD::ADFun<double> ideal_rows(const CompiledSystem& c, const PhasePoint& p) {
    std::vector<AD> y(p.point.begin(), p.point.end()), output;
    CppAD::Independent(y);
    const auto& support = c.problem.phases[0].support;
    const double shift = *std::max_element(p.point.begin(), p.point.end());
    AD total = 0.0;
    for (const auto& v : y) total += exponential(AD(v - shift));
    const AD log_total = shift + logarithm(total);
    std::vector<AD> activity;
    for (std::size_t j = 0; j < y.size(); ++j)
        activity.push_back(c.ideal->activity_basis == "molarity"
            ? c.ideal->molarity_log_activity(AD(y[j] + std::log(c.feed_total)), support[j]) : AD(y[j] - log_total));
    for (std::size_t r = 0; r < c.problem.reactions.size(); ++r) {
        AD value = -c.ideal_log_k[r];
        for (std::size_t j = 0; j < y.size(); ++j) value += c.problem.reactions[r].stoichiometry[support[j]] * activity[j];
        output.push_back(value);
    }
    for (std::size_t k = 0; k < c.rank; ++k) {
        AD value = -c.balance[k] / c.feed_total;
        for (std::size_t j = 0; j < y.size(); ++j) value += c.B[k][support[j]] * exponential(y[j]);
        output.push_back(value);
    }
    return CppAD::ADFun<double>(y, output);
}

// Dimensionless species and solid potentials, on the same density basis.
template<class S, class Coefficient>
S solution_plane(const CompiledSystem& c, const std::vector<S>& y, const std::vector<Coefficient>& coefficients) {
    S result(0.0);
    for (std::size_t k = 0; k < c.rank && c.primal_size + k < y.size(); ++k) result += y[c.primal_size + k] * coefficients[k];
    return result;
}
template<class S>
S species_plane(const CompiledSystem& c, const std::vector<S>& y, std::size_t i) {
    S result(0.0);
    for (std::size_t k = 0; k < c.rank && c.primal_size + k < y.size(); ++k) result += y[c.primal_size + k] * c.B[k][i];
    return result;
}
template<class S>
S chemical(const CompiledSystem& c, const std::vector<S>& y, std::size_t p, std::size_t i, const S& activity) {
    S electric(0.0);
    if (const auto charge = c.charge_row[p]; charge && c.primal_size + c.rank + *charge < y.size())
        electric = c.model->parameters().charge_number[i] * y[c.primal_size + c.rank + *charge];
    return activity - species_plane(c, y, i) - electric;
}
template<class S, class Standard>
S add_species_standards(const SolidSpec& spec, S result, Standard standard) {
    for (std::size_t i = 0; i < spec.stoichiometry.size(); ++i)
        if (spec.stoichiometry[i]) result += spec.stoichiometry[i] * standard(i);
    return result;
}
template<class S, class Standard>
S solid_standard(const SolidSpec& spec, const S& log_k, const S& T, const S& P, Standard standard) {
    const S result = log_k + spec.molar_volume_m3_per_mol * (P - *spec.reference->reference_pressure_pa) / (gas_constant * T);
    return add_species_standards(spec, result, standard);
}

double composition_weight(const CompiledSystem& c, const Row& row, std::size_t i) {
    if (row.kind == RowKind::Moiety) return c.B[row.index][i];
    if (row.kind == RowKind::Electro) return c.model->parameters().charge_number[i];
    return 1.0;
}

// Rows with residual energy columns consume either their central value or their analytic part.
template<class S, class Chemical, class Pressure, class Solid, class Condition>
S equation(const CompiledSystem& c, const Row& row, const std::vector<S>& y, const std::vector<std::vector<S>>& x,
    const std::vector<S>& N, const std::vector<S>& v, const S& feed_total, const S& balance, const S& volume_target,
    Chemical mu, Pressure pressure, Solid solid, Condition condition) {
    const auto p = row.phase, i = row.index;
    const auto& problem = c.problem;
    if (row.held_column) return y[*row.held_column] - std::log(policy::EQUILIBRIUM_HELD_FRACTION.value);
    switch (row.kind) {
        case RowKind::Chemical: return mu(p, i);
        case RowKind::Pressure: return pressure(p);
        case RowKind::PrescribedComposition: return y[c.shape[p].x[i]] - std::log((*problem.prescribed_liquid_composition)[problem.phases[p].support[i]]);
        case RowKind::SolidAffinity: return c.solids[i].present ? S(-solid(i)) : y[*c.solids[i].column];
        case RowKind::Volume: {
            S value(-1.0);
            for (std::size_t j = 0; j < N.size(); ++j) value += N[j] * v[j] / volume_target;
            return value;
        }
        case RowKind::Moiety: {
            S value(0.0);
            for (std::size_t j = 0; j < N.size(); ++j)
                for (std::size_t k = 0; k < x[j].size(); ++k) value += N[j] * c.B[i][k] * x[j][k];
            for (const auto& s : c.solids) if (s.column) value += s.balance[i] * y[*s.column];
            return (value - balance) / feed_total;
        }
        case RowKind::Electro:
        case RowKind::Normalization: {
            S value(0.0);
            for (const auto k : problem.phases[p].support) value += composition_weight(c, row, k) * x[p][k];
            for (const auto& [species, phase] : c.conserved_traces)
                if (phase == p) value += composition_weight(c, row, species) * x[p][species];
            return row.kind == RowKind::Normalization ? S(value - 1.0) : value;
        }
        default: return condition();
    }
}

std::shared_ptr<const ReferenceCalorics> caloric_reference(const CompiledSystem& c, double T, double P,
    bool pressure = false, std::size_t depth = 0, const std::vector<std::size_t>& parameters = {},
    const std::vector<std::size_t>& pairs = {}) {
    ReferenceJets jets;
    jets.temperature_order = std::max<std::size_t>(depth, c.reference_diagnostics.empty() ? 4 : 3);
    jets.pressure_order = pressure ? jets.temperature_order : 0;
    jets.parameters = parameters;
    jets.pairs = pairs;
    auto result = std::make_shared<ReferenceCalorics>(reference_calorics(c, T, P, jets));
    if (result->status != SolvedStateActionStatus::Available) throw ReferenceUnavailable(result->message);
    for (const auto& entry : result->gibbs)
        if (entry.temperature_order <= 2 && !entry.pressure_order && !entry.parameter && entry.column.status != SolvedStateActionStatus::Available)
            throw ReferenceUnavailable(entry.column.message);
    return result;
}

IdealIntervals caloric_intervals(const CompiledSystem& c, std::size_t p, double T) {
    IdealIntervals selected;
    for (auto i : c.problem.phases[p].support) {
        const auto& intervals = c.model->thermochemistry()->component_intervals[i];
        if (intervals.empty()) throw std::invalid_argument("missing caloric record: " + std::to_string(i));
        const auto* interval = ideal_interval(intervals, T);
        if (!interval) throw core::FluidDomainError("caloric record outside interval: species " + std::to_string(i) + " at " + std::to_string(T) + " K");
        if (c.problem.internal_energy_j && c.problem.temperature.free && (T == interval->lower || T == interval->upper))
            throw core::FluidDomainError("caloric derivative at interval endpoint: species " + std::to_string(i));
        selected.push_back(interval);
    }
    return selected;
}

std::vector<double> controls(const CompiledSystem& c, const PhasePoint& at) {
    auto out = at.point;
    out.insert(out.end(), {at.temperature, at.pressure});
    if (c.problem.prescribed_liquid_composition) out.resize(out.size() + c.component_count());
    else out.insert(out.end(), c.n_feed.begin(), c.n_feed.end());
    const auto theta = c.model->active_parameter_values();
    out.insert(out.end(), theta.begin(), theta.end());
    if (c.has_caloric_condition()) out.insert(out.end(), {c.problem.enthalpy_j.value_or(0), c.problem.entropy_j_per_k.value_or(0)});
    if (c.problem.volume_m3) out.push_back(*c.problem.volume_m3);
    if (c.problem.internal_energy_j) out.push_back(*c.problem.internal_energy_j);
    return out;
}

std::size_t phase_stride(const CompiledSystem& c) {
    return 4 + c.component_count() + c.model->active_parameters().size() + 3 * c.caloric_count() + (c.mode_count ? 2 * c.component_count() : 0);
}

AD standard_series(const StandardTerm& standard, std::size_t i, const AD& t, const AD& p, const std::vector<AD>& theta) {
    AD value = 0.0, power = 1.0;
    for (std::size_t k = 0; k < standard.derivative.size(); ++k) {
        value += power * standard.derivative[k][i];
        power *= t / double(k + 1);
    }
    value += p * (standard.pressure_derivative[i] + 0.5 * p * standard.pressure_second_derivative[i]);
    for (const auto& e : standard.mixed)
        value += e.term(AD(e.column[i]), 0, 0, t, p, theta);
    return value;
}

AD solid_series(const CompiledSolid& solid, const StandardTerm& standard, std::size_t s, const AD& t, const std::vector<AD>& theta) {
    AD value = solid.log_k + solid.log_k_slope.value_or(0.0) * t;
    if (standard.solid.empty()) return value;
    const auto& law = standard.solid[s];
    const auto column = [&](std::size_t a, std::optional<std::size_t> p = {}, std::optional<std::size_t> q = {}) {
        const auto result = law.reference.column(a, 0, p, q);
        return result.state == ReferenceColumnState::Available ? result.value : 0.0;
    };
    value += 0.5 * (law.curvature.value_or(0.0) + column(2)) * t * t;
    for (std::size_t a = 0; a < theta.size(); ++a) {
        value += (column(0, a) + column(1, a) * t) * theta[a];
        for (std::size_t b = 0; b <= a; ++b) value += (b < a ? 1.0 : 0.5) * column(0, b, a) * theta[b] * theta[a];
    }
    return value;
}

// Recorded rows and their optional error jets must see the same terms.
template<class S, class Condition>
S geometry_row(const CompiledSystem& c, const Row& row, const std::vector<S>& y,
    const std::vector<std::vector<S>>& x, const std::vector<S>& amount, const std::vector<S>& volume,
    const std::vector<S>& feed, const S& total, const std::vector<S>& g, const std::vector<S>& affinity,
    const S& pressure, const S& rt, const S& volume_target, Condition condition) {
    S inventory(0.0);
    if (row.kind == RowKind::Moiety)
        inventory = std::inner_product(c.B[row.index].begin(), c.B[row.index].end(), feed.begin(), S(0.0));
    return equation(c, row, y, x, amount, volume, total, inventory, volume_target,
        [&](auto p, auto i) { return chemical(c, y, p, i, S(scalar_log(x[p][i]) - scalar_log(volume[p]) + g[i])); },
        [&](auto p) -> S { return (c.model->parameters().ideal_gas ? sum(x[p]) : S(1.0)) - pressure * volume[p] / rt; },
        [&](auto i) { return affinity[i]; }, condition);
}

// Outputs: phase geometry and residual-energy weights, analytic rows, solids, then optional projections.
CppAD::ADFun<double> record_geometry(const CompiledSystem& c, const PhasePoint& at, const StandardTerm& standard,
    bool entropy = false, bool plane = false, bool state_only = false, bool lift_traces = false) {
    const auto& problem = c.problem;
    const auto& model = *c.model;
    const auto m = c.component_count(), n = at.point.size(), width = 2 + m + model.active_parameters().size();
    const auto center = controls(c, at);
    std::vector<double> entropy_mu(m);
    if (entropy) {
        const auto ref = reference_calorics(c, at.temperature, at.pressure, {});
        if (ref.status != SolvedStateActionStatus::Available) throw ReferenceUnavailable(ref.message);
        for (std::size_t p = 0; p < c.shape.size(); ++p)
            for (const auto i : problem.phases[p].support)
                entropy_mu[i] = std::log(at.composition[p][i] / at.volume[p]) + at.derivative[p].gradient[2 + i]
                    + ref.gibbs.front().column.values[i] / (gas_constant * at.temperature);
    }
    std::vector<AD> independent(center.begin(), center.begin() + (state_only ? n : center.size()));
    CppAD::Independent(independent);
    auto y = independent;
    if (state_only) y.insert(y.end(), center.begin() + n, center.end());
    const AD T = y[problem.temperature.free ? c.primal_size - c.free_intensive_count : n];
    const AD P = y[problem.pressure.free ? c.primal_size - 1 : n + 1];
    const AD rt = gas_constant * T, dt = T - at.temperature, dp = P - at.pressure;
    std::vector<AD> theta(y.begin() + n + 2 + m, y.begin() + n + width), dtheta = theta;
    for (std::size_t a = 0; a < theta.size(); ++a) dtheta[a] -= center[n + 2 + m + a];
    const auto parameters = detail::make_tape_parameters(model.parameters(), model.active_parameters(), at.parameter_actions ? theta : std::vector<AD>{});
    const auto diameter = segment_diameter(T, parameters, segment_sigma(T, parameters));
    auto feed = c.feed_at(y);
    AD total = problem.prescribed_liquid_composition ? c.feed_total : 0.0;
    for (std::size_t i = 0; i < feed.size(); ++i) {
        feed[i] += y[n + 2 + i] - c.n_feed[i];
        total += feed[i];
    }
    std::vector<AD> output, N, v, g, affinity, solid_output, conditions(c.rows.size());
    std::vector<std::vector<AD>> x;
    for (std::size_t i = 0; i < m; ++i) g.push_back(standard_series(standard, i, dt, dp, dtheta));
    AD material = 0.0;
    const bool internal = bool(problem.internal_energy_j);
    for (std::size_t p = 0; p < c.shape.size(); ++p) {
        x.push_back(fractions(c, y, p));
        const AD amount = phase_amount(c, y, p, total);
        if (lift_traces)
            for (const auto& [species, phase] : c.conserved_traces)
                if (phase == p) x.back()[species] = feed[species] / amount;
        const auto& xp = x.back();
        const AD eta = exponential(y[c.shape[p].volume]);
        const AD vp = (parameters.ideal_gas ? AD(1.0) : packing_fraction_from_geometry(AD(1.0), xp, parameters, diameter)) / eta;
        v.push_back(vp);
        N.push_back(amount);
        output.insert(output.end(), {T, vp});
        output.insert(output.end(), xp.begin(), xp.end());
        output.insert(output.end(), theta.begin(), theta.end());
        output.insert(output.end(), {amount, parameters.ideal_gas ? AD(0.0) : eta});
        if (c.has_caloric_condition()) {
            const auto& support = problem.phases[p].support;
            IdealMixtureValue<AD> ideal;
            if (at.calorics) ideal = anchored_ideal(*at.calorics, support, xp, vp, T, dt, dp, dtheta);
            else {
                std::vector<AD> supported;
                for (auto i : support) supported.push_back(xp[i]);
                ideal = evaluate_ideal_mixture(caloric_intervals(c, p, at.temperature), model.thermochemistry()->standard_pressure,
                    T, AD(1.0) / vp, supported, std::vector<bool>(support.size(), true));
            }
            if (entropy) {
                const double rt0 = gas_constant * at.temperature;
                // UV entropy Lagrangian freezes the endpoint multipliers 1/T and P/T.
                const AD scale = total * rt;
                conditions.back() += amount * ideal.internal_energy / scale;
                conditions.back() += amount * (-ideal.internal_energy / scale
                    - ideal.entropy / gas_constant + (ideal.internal_energy + at.pressure * vp) / rt0);
                for (const auto i : support) material -= amount * entropy_mu[i] * xp[i];
                output.insert(output.end(), {amount, amount * T * (1.0 - T / at.temperature), AD(0.0)});
            } else for (std::size_t r = 0; r < c.rows.size(); ++r) {
                const auto kind = c.rows[r].kind;
                if (!caloric_row(kind)) continue;
                const bool h = kind == RowKind::Enthalpy, s = kind == RowKind::Entropy;
                const AD scale = total * (s ? AD(gas_constant) : rt);
                const AD weight = amount * gas_constant / scale;
                conditions[r] += amount * (s ? ideal.entropy : h ? ideal.enthalpy : ideal.internal_energy) / scale;
                output.insert(output.end(), {s ? AD(-weight) : AD(0.0),
                    s ? AD(-weight * T) : AD(-weight * T * T), h ? AD(-weight * T * vp) : AD(0.0)});
            }
        }
        if (c.mode_count) {
            const auto mode = c.mode_row();
            conditions[mode + m] = -1.0;
            for (std::size_t i = 0; i < m; ++i) {
                const AD u = y[c.mode_offset() + i], d = CppAD::sqrt(y[n + 2 + i] / total), w = d * u;
                output.insert(output.end(), {d, w});
                conditions[mode + i] = d * w / xp[i];
                conditions[mode + m] += u * u;
                if (problem.critical) conditions[mode + m + 1] -= w * w * w / (xp[i] * xp[i]);
            }
        }
    }
    for (std::size_t s = 0; s < c.solids.size(); ++s) {
        const auto& solid = c.solids[s];
        const AD gs = solid_standard(problem.solids[s], solid_series(solid, standard, s, dt, dtheta), T, P, [&](auto i) { return g[i]; });
        affinity.push_back(solution_plane(c, y, solid.balance) - gs);
        solid_output.insert(solid_output.end(), {solid.column ? y[*solid.column] : AD(0.0), affinity.back()});
    }
    const auto pinned = problem.phases[0].is_pinned() ? 0u : 1u;
    const auto log_ratio = [&](std::size_t i) { return y[c.shape[pinned].x[i]] - y[c.shape[1 - pinned].x[i]]; };
    if (problem.loading) conditions.back() = (P - problem.loading->pressure) / problem.loading->pressure;
    if (problem.envelope) {
        const auto& e = *problem.envelope;
        const auto& support = problem.phases[0].support;
        conditions.back() = (e.kind == EnvelopeCoordinate::LogTemperature ? logarithm(T)
            : e.kind == EnvelopeCoordinate::LogPressure ? logarithm(P)
            : log_ratio(std::find(support.begin(), support.end(), e.component) - support.begin())) - e.target;
    }
    const AD volume_target = problem.volume_m3 ? y[y.size() - 1 - internal] : AD(1.0);
    for (std::size_t r = 0; r < c.rows.size(); ++r) {
        const auto& row = c.rows[r];
        if (!entropy && caloric_row(row.kind)) {
            const bool s = row.kind == RowKind::Entropy;
            const auto target = row.kind == RowKind::InternalEnergy ? y.size() - 1 : n + width + s;
            conditions[r] -= y[target] / (total * (s ? AD(gas_constant) : rt));
        }
        output.push_back(geometry_row(c, row, y, x, N, v, feed, problem.loading ? total : AD(c.feed_total),
            g, affinity, P, rt, volume_target,
            [&] { return row.kind == RowKind::AzeotropeCondition ? log_ratio(row.index) : conditions[r]; }));
    }
    output.insert(output.end(), solid_output.begin(), solid_output.end());
    if (plane) for (std::size_t i = 0; i < m; ++i) output.push_back(g[i] - species_plane(c, y, i));
    if (entropy) output.push_back(material);
    return CppAD::ADFun<double>(independent, output);
}

template<class Base> double feed_scale(const CompiledSystem& c, const PhasePointValues<Base>& at) {
    if constexpr (std::is_same_v<Base, double>) return c.feed_total_at(at);
    else return c.feed_total;
}

void admit_calorics(const CompiledSystem& c, double T) {
    if (!c.has_caloric_condition()) return;
    const auto& p = c.problem;
    for (const auto& target : {p.enthalpy_j, p.entropy_j_per_k, p.internal_energy_j})
        if (target && !std::isfinite(*target)) throw std::invalid_argument("nonfinite caloric target");
    if (!c.model->thermochemistry()) throw std::invalid_argument("missing thermochemistry for caloric condition");
    if (!c.anchored_calorics())
        for (std::size_t phase = 0; phase < c.shape.size(); ++phase) (void)caloric_intervals(c, phase, T);
}

template<class Base>
Base activity(const PhasePointValues<Base>& at, std::size_t phase, std::size_t i, const Base& x) {
    return logarithm(std::max(Base(x / at.volume[phase]), std::numeric_limits<Base>::min()))
        + at.derivative[phase].gradient[2 + i] + at.standard.derivative[0][i];
}
} // namespace
std::vector<std::size_t> CompiledSystem::phase_offsets() const {
    if (ideal) return {0};
    std::vector<std::size_t> result;
    for (const auto& item : shape) result.push_back(item.x.front());
    return result;
}

// The layout owners of generic_point name each column: phase compositions, free amounts and volume slots (log packing,
// or log molar density for an ideal-gas model), free solids, critical mode, loading, free T/P, then multipliers.
std::vector<std::string> CompiledSystem::coordinate_labels() const {
    core::Scope scope("coordinate_labels");
    const auto id = [](std::size_t component) { return "component " + std::to_string(component); };  // model order
    std::vector<std::string> labels(unknown_count());
    if (ideal) {
        for (std::size_t j = 0; j < primal_size; ++j) labels[j] = "ln(n[" + id(problem.phases[0].support[j]) + "]/N_feed)";
        return labels;
    }
    for (std::size_t p = 0; p < shape.size(); ++p) {
        const auto& name = problem.phases[p].name;
        for (std::size_t i = 0; i < shape[p].x.size(); ++i)
            labels[shape[p].x[i]] = "ln x[" + name + "," + id(problem.phases[p].support[i]) + "]";
        if (shape[p].amount) labels[*shape[p].amount] = "n[" + name + "] / mol";
        labels[shape[p].volume] = model->parameters().ideal_gas ? "ln rho[" + name + "] / (mol/m3)" : "ln eta[" + name + "]";
    }
    for (std::size_t s = 0; s < solids.size(); ++s)
        if (solids[s].column) labels[*solids[s].column] = "n_solid[" + problem.solids[s].name + "] / mol";
    for (std::size_t k = 0; k < mode_count; ++k) labels[mode_offset() + k] = "u[" + id(k) + "]";
    if (problem.loading) labels[loading_column()] = "loading";
    std::size_t offset = primal_size - free_intensive_count;
    if (problem.temperature.free) labels[offset++] = "T / K";
    if (problem.pressure.free) labels[offset++] = "P / Pa";
    for (std::size_t k = 0; k < rank; ++k) labels[primal_size + k] = "lambda[moiety " + std::to_string(k) + "]";
    for (std::size_t r = 0; r < charge_row_count; ++r) labels[primal_size + rank + r] = "phi[charge row " + std::to_string(r) + "]";
    return labels;
}

std::vector<core::DifferenceCheck> CompiledSystem::jacobian_difference(const std::vector<double>& point, double relative_step,
    double tau, double kappa) const {
    core::Scope scope("jacobian_difference");
    core::admit_difference_parameters(relative_step, tau, kappa);
    if (point.size() != unknown_count()) throw std::invalid_argument("jacobian difference needs every solved-chart coordinate");
    const auto exact = jacobian(point);
    const auto labels = coordinate_labels();
    const std::size_t n = point.size();
    std::vector<core::DifferenceCheck> out;
    for (std::size_t j = 0; j < n; ++j) {
        auto plus = point, minus = point;
        plus[j] += relative_step * std::max(1.0, std::abs(point[j]));
        minus[j] -= relative_step * std::max(1.0, std::abs(point[j]));
        const auto up = evaluate(plus), down = evaluate(minus);
        for (std::size_t i = 0; i < rows.size(); ++i)
            out.push_back(core::difference_check(std::string(row_kind_name(rows[i].kind)) + "[" + std::to_string(rows[i].phase) + ","
                + std::to_string(rows[i].index) + "] / " + labels[j], exact[i * n + j], up.values[i], down.values[i], up.floor, down.floor,
                0.5 * (plus[j] - minus[j]), tau, kappa));
    }
    return out;
}

PhasePoint CompiledSystem::prepare(const std::vector<double>& point, bool state_only,
    std::optional<core::Convergence>* first, std::optional<std::size_t> chemical_phase, const std::vector<bool>& site_phases, bool parameter_actions) const {
    return prepare_values(point, state_only, first, chemical_phase, site_phases, parameter_actions);
}

template <typename Base>
PhasePointValues<Base> CompiledSystem::prepare_values(const std::vector<Base>& point, bool state_only,
    std::optional<core::Convergence>* first_numerical_failure, std::optional<std::size_t> chemical_phase,
    const std::vector<bool>& site_phases, bool parameter_actions, bool gradient_only, bool rank_only) const {
    core::Scope scope("equilibrium_prepare");
    if (point.size() < primal_size) {
        throw std::invalid_argument("equilibrium point is too short");
    }
    PhasePointValues<Base> result;
    if constexpr (std::is_same_v<Base, double>) if (ideal) {
        if (point.size() != primal_size) throw std::invalid_argument("ideal amount coordinate count");
        result.point = point;
        result.temperature = problem.temperature.value; result.pressure = problem.pressure.value;
        std::vector<Base> amounts(n_feed.size(), 0.0);
        for (std::size_t j = 0; j < point.size(); ++j) {
            const Base amount = feed_total * wide_math::exp(point[j]);
            if (!wide_math::isfinite(amount) || amount <= 0.0) throw core::FluidDomainError("invalid ideal amount");
            amounts[problem.phases[0].support[j]] = amount;
        }
        const Base total = sum(amounts);
        if (!wide_math::isfinite(total) || total <= 0.0) throw core::FluidDomainError("invalid ideal total amount");
        for (Base& amount : amounts) amount /= total;
        result.composition.push_back(std::move(amounts)); result.amount.push_back(total);
        return result;
    }
    result.point = point;
    result.shape = shape;
    std::size_t offset = primal_size - free_intensive_count;
    result.temperature = problem.temperature.free ? point[offset++] : problem.temperature.value;
    result.pressure = problem.pressure.free ? point[offset++] : problem.pressure.value;
    if constexpr (std::is_same_v<Base, double>) admit_calorics(*this, result.temperature);
    if constexpr (std::is_same_v<Base, double>)
        if (!state_only && !chemical_phase && !parameter_actions && model->active_parameters().empty()) result.state_model = model->identity();
    result.composition.resize(result.shape.size()); result.packing.resize(result.shape.size());
    result.eta.resize(result.shape.size()); result.volume.resize(result.shape.size());
    result.amount.resize(result.shape.size()); result.derivative.resize(result.shape.size());
    for (std::size_t phase = 0; phase < result.shape.size(); ++phase) {
        if (chemical_phase && phase != *chemical_phase) continue;
        core::AssociationObservations phase_observations(phase);
        const auto& layout = result.shape[phase];
        auto values = fractions(*this, point, phase);
        const auto& support = problem.phases[phase].support;
        for (const auto i : support)
            if (!wide_math::isfinite(values[i]) || values[i] <= 0.0)
                throw core::FluidDomainError("invalid composition in phase " + problem.phases[phase].name);
        const Base total = sum(values);
        result.packing[phase] = detail::packing_terms(model->parameters(), result.temperature, values);
        result.eta[phase] = wide_math::exp(point[layout.volume]);
        if (!model->parameters().ideal_gas && log_packing_unbounded() && !admitted_packing_fraction(double(result.eta[phase])))
            throw core::FluidDomainError("phase " + problem.phases[phase].name + " packing fraction outside the fluid domain");
        result.volume[phase] = result.packing[phase].coefficient / result.eta[phase];
        result.amount[phase] = layout.amount.has_value()
            ? point[*layout.amount] : phase_amount(problem.phases[phase]);
        // H, S and U consume residual Helmholtz temperature derivatives even at fixed T.
        const bool thermal = problem.temperature.free || has_caloric_condition();
        const auto order = !state_only ? (parameter_actions ? DerivativeOrder::Hessian : DerivativeOrder::FixedParameterHessian)
            : thermal ? (gradient_only ? DerivativeOrder::PhaseGradient : DerivativeOrder::PhaseHessian)
                      : (gradient_only ? DerivativeOrder::IsothermalPhaseGradient : DerivativeOrder::IsothermalPhaseHessian);
        if constexpr (std::is_same_v<Base, double>) {
        if (state_only && one_component_two_density_eligible(*this)) {
            result.pure.push_back(model->pure_isothermal(result.temperature, result.volume[phase], total));
            result.derivative[phase] = result.pure.back().derivative;
        } else result.derivative[phase] = model->evaluate(result.temperature, result.volume[phase], values, order,
            phase_calculation == PhaseCalculation::Declared, !site_phases.empty() && site_phases[phase], rank_only, &support);
        } else result.derivative[phase] = model->isothermal(result.temperature, result.volume[phase], values,
            nullptr, nullptr, nullptr, nullptr, &support);
        if (first_numerical_failure) core::retain_first(*first_numerical_failure, result.derivative[phase].first_numerical_failure);
        result.composition[phase] = std::move(values);
    }
    result.parameter_actions = parameter_actions;
    result.standard = fixed_standard ? *fixed_standard : standard_term(
        *this, double(result.temperature), double(result.pressure), 2, problem.pressure.free, problem.temperature.free);
    if constexpr (std::is_same_v<Base, double>) if (anchored_calorics())
        result.calorics = caloric_reference(*this, result.temperature, result.pressure, problem.pressure.free);
    return result;
}

template PhasePointValues<double> CompiledSystem::prepare_values(const std::vector<double>&, bool, std::optional<core::Convergence>*, std::optional<std::size_t>, const std::vector<bool>&, bool, bool, bool) const;
template PhasePointValues<WiderScalar> CompiledSystem::prepare_values(const std::vector<WiderScalar>&, bool, std::optional<core::Convergence>*, std::optional<std::size_t>, const std::vector<bool>&, bool, bool, bool) const;

PointEvaluation CompiledSystem::evaluate(const std::vector<double>& point) const {
    return evaluate_at(prepare(point));
}

PointEvaluation CompiledSystem::evaluate_at(const PhasePoint& at, std::optional<std::size_t> chemical_phase) const {
    return evaluate_at<double>(at, chemical_phase);
}

template <typename Base>
Base CompiledSystem::chemical_row(const PhasePointValues<Base>& prepared, std::size_t phase, std::size_t species, const Base& fraction) const {
    return chemical(*this, prepared.point, phase, species, activity(prepared, phase, species, fraction));
}
template double CompiledSystem::chemical_row(const PhasePointValues<double>&, std::size_t, std::size_t, const double&) const;

template <typename Base>
PointEvaluationValues<Base> CompiledSystem::evaluate_at(const PhasePointValues<Base>& prepared, std::optional<std::size_t> chemical_phase) const {
    core::CalculationWork::equilibrium_entry();
    if constexpr (std::is_same_v<Base, double>)
        if (ideal) return {ideal_rows(*this, prepared).Forward(0, prepared.point), 0.0, 0.0};
    const auto& point = prepared.point;
    const auto& x = prepared.composition;
    const auto& amount = prepared.amount;
    const auto& volume = prepared.volume;
    const auto& standard = prepared.standard.derivative[0];
    const Base rt = gas_constant * prepared.temperature;
    const Base feed = feed_scale(*this, prepared);
    auto inventory = balance;
    if constexpr (std::is_same_v<Base, double>) if (problem.loading) inventory = matvec(B, feed_at(point));
    PointEvaluationValues<Base> result;
    if (!chemical_phase)
        for (const auto& d : prepared.derivative) result.floor = std::max(result.floor, d.gradient_floor);
    std::vector<double> conditions;
    for (const auto& row : rows) {
        const auto value = chemical_phase && (row.kind != RowKind::Chemical || row.phase != *chemical_phase) ? Base(0.0)
            : equation(*this, row, point, x, amount, volume, feed,
                Base(row.kind == RowKind::Moiety ? inventory[row.index] : 0.0), Base(problem.volume_m3.value_or(1.0)),
                [&](auto p, auto i) { return chemical_row(prepared, p, i, x[p][i]); },
                [&](auto p) -> Base { return volume[p] * ((model->parameters().ideal_gas ? sum(x[p]) : Base(1.0)) / volume[p]
                    - prepared.derivative[p].gradient[1] - prepared.pressure / rt); },
                [&](auto i) -> Base {
                    if constexpr (std::is_same_v<Base, double>) return solid_affinity(prepared, i);
                    else return 0.0;
                }, [&]() -> Base {
                    if constexpr (std::is_same_v<Base, double>) {
                        if (conditions.empty()) conditions = row_series(prepared, {point}, std::vector<double>(control_width()), 0).rows[0];
                        return conditions[result.values.size()];
                    }
                    return 0.0;
                });
        result.values.push_back(value);
    }
    if (problem.prescribed_liquid_composition) result.objective = NAN;
    if (problem.prescribed_liquid_composition || chemical_phase) return result;
    for (std::size_t p = 0; p < shape.size(); ++p) {
        double g = 0.0;
        for (std::size_t i = 0; i < standard.size(); ++i) g = double(g + standard[i] * x[p][i]);
        result.objective += amount[p] * (prepared.derivative[p].value + ideal_mechanical_helmholtz(x[p], volume[p], Base(1))
            + (isochoric_cell() ? Base(0.0) : Base(prepared.pressure * volume[p] / rt)) + g);
    }
    if constexpr (std::is_same_v<Base, double>) {
        for (std::size_t s = 0; s < solids.size(); ++s)
            if (solids[s].column) result.objective += point[*solids[s].column] * solid_gibbs(prepared, s);
        if (isochoric_cell() && problem.internal_energy_j) {
            auto entropy = *this;
            entropy.problem.internal_energy_j.reset();
            entropy.problem.entropy_j_per_k = 0.0;
            entropy.rows.back().kind = RowKind::Entropy;
            result.objective = -entropy.row_series(prepared, {point}, std::vector<double>(control_width()), 0).rows[0].back() * feed;
        }
    }
    return result;
}

template PointEvaluationValues<double> CompiledSystem::evaluate_at<double>(const PhasePoint&, std::optional<std::size_t>) const;
template PointEvaluationValues<WiderScalar> CompiledSystem::evaluate_at(const PhasePointValues<WiderScalar>&, std::optional<std::size_t>) const;

template<class Base>
RowUncertaintyValues<Base> CompiledSystem::row_uncertainty_at(const PhasePointValues<Base>& at,
    const std::vector<std::vector<Base>>& gradient_error) const {
    auto inventory = balance;
    if constexpr (std::is_same_v<Base, double>) if (problem.loading) inventory = matvec(B, feed_at(at.point));
    const auto total = feed_scale(*this, at);
    RowUncertaintyValues<Base> out;
    out.terms.resize(rows.size(), 1.0);
    out.inner.resize(rows.size());
    const auto error = [&](std::size_t p, std::size_t i) {
        const auto& d = at.derivative[p];
        return !gradient_error.empty() ? gradient_error[p][i] : d.gradient_error.empty() ? d.gradient_floor : d.gradient_error[i];
    };
    if (!ideal) for (std::size_t r = 0; r < rows.size(); ++r) {
        const auto& row = rows[r];
        const auto p = row.phase;
        if (!row.held_column && row.kind == RowKind::Chemical) {
            out.terms[r] = Base(1.0) + wide_math::abs(activity(at, p, row.index, at.composition[p][row.index]));
            out.inner[r] = error(p, 2 + row.index);
        } else if (row.kind == RowKind::Moiety) {
            Base magnitude = std::abs(inventory[row.index]);
            for (std::size_t phase = 0; phase < at.amount.size(); ++phase)
                for (std::size_t i = 0; i < at.composition[phase].size(); ++i)
                    magnitude += wide_math::abs(at.amount[phase] * B[row.index][i] * at.composition[phase][i]);
            for (const auto& solid : solids)
                if (solid.column) magnitude += wide_math::abs(solid.balance[row.index] * at.point[*solid.column]);
            out.terms[r] = magnitude / total;
        } else if (row.kind == RowKind::Pressure) out.inner[r] = wide_math::abs(at.volume[p]) * error(p, 1);
        else if (caloric_row(row.kind))
            for (std::size_t j = 0; j < at.amount.size(); ++j)
                out.inner[r] += at.amount[j] / total * (at.temperature * error(j, 0) + at.volume[j] * error(j, 1));
    }
    return out;
}
RowUncertainty CompiledSystem::row_uncertainty(const PhasePoint& at) const {
    if (!one_component_two_density_eligible(*this)) return row_uncertainty_at(at, {});
    // Replay each relevant coefficient instead of propagating the generic gradient bound
    // through the exponentially dilute saturation-pressure coordinate.
    std::vector<std::vector<double>> errors(at.shape.size(), std::vector<double>(3));
    for (std::size_t p = 0; p < at.shape.size(); ++p) {
        const std::vector<double> point{at.temperature, at.volume[p], at.composition[p][0]};
        for (std::size_t i : {1, 2}) {
            std::vector<double> direction(point.size());
            direction[i] = 1.0;
            errors[p][i] = model->residual_coefficient_errors({point, direction}, at.derivative[p].site_fractions)[1];
        }
    }
    return row_uncertainty_at(at, errors);
}
template RowUncertaintyValues<WiderScalar> CompiledSystem::row_uncertainty_at(const PhasePointValues<WiderScalar>&, const std::vector<std::vector<WiderScalar>>&) const;

double CompiledSystem::solid_gibbs(const PhasePoint& at, std::size_t s) const {
    return solid_standard(problem.solids[s], solids[s].log_k, at.temperature, at.pressure, [&](auto i) { return at.standard.derivative[0][i]; });
}
double CompiledSystem::solid_affinity(const PhasePoint& at, std::size_t s) const {
    return solution_plane(*this, at.point, solids[s].balance) - solid_gibbs(at, s);
}
CompiledSystem classify_result(CompiledSystem compiled, const EquilibriumResult& result) {
    const auto& point = result.coordinates;
    for (auto& solid : compiled.solids)
        solid.present = solid.column && *solid.column < point.size() && point[*solid.column] > 0.0;
    for (const auto& held : result.held_species) {
        const auto& support = compiled.problem.phases[held.phase].support;
        for (auto& row : compiled.rows)
            if (row.kind == RowKind::Chemical && row.phase == held.phase && row.index == held.species)
                row.held_column = compiled.shape[held.phase].x[std::find(support.begin(), support.end(), held.species) - support.begin()];
    }
    return compiled;
}

std::vector<double> CompiledSystem::classified_residuals(
    const PhasePoint& prepared, const std::vector<double>& values
) const {
    std::vector<double> result = trace_moiety_relative(prepared, values);
    const auto numerical = log_charge_rows.empty() ? result : numerical_rows(prepared, values);
    for (const auto& [row, phase] : log_charge_rows)
        result[row] = std::copysign(std::max(wide_math::abs(result[row]), wide_math::abs(numerical[row])), numerical[row]);
    if (feasibility_cell() || values.size() != rows.size()) return result;
    for (std::size_t row = 0; row < rows.size(); ++row) {
        const auto& item = rows[row];
        if (item.kind == RowKind::Chemical && !item.held_column) {
            result[row] *= prepared.amount[item.phase] * prepared.composition[item.phase][item.index] / feed_total;
        } else if (item.kind == RowKind::Pressure) {
            result[row] *= prepared.amount[item.phase] / feed_total;
        }
    }
    return result;
}

std::vector<double> CompiledSystem::trace_moiety_relative(const PhasePoint& at, std::vector<double> values, std::size_t width) const {
    return trace_moiety_relative<double>(at, std::move(values), width);
}
template <typename Base>
std::vector<Base> CompiledSystem::trace_moiety_relative(
    const PhasePointValues<Base>& at, std::vector<Base> values, std::size_t width, const PhasePointValues<Base>* sizes
) const {
    const auto& prepared = sizes ? *sizes : at;
    const auto n_feed = feed_at(prepared.point);
    const double feed_total = feed_scale(*this, prepared);
    const Base trace = policy::EQUILIBRIUM_TRACE_MOIETY_FRACTION.value;
    if (values.size() != rows.size() * width) return values;
    for (std::size_t row = 0; row < rows.size(); ++row) {
        if (rows[row].kind != RowKind::Moiety) continue;
        const auto& b = B[rows[row].index];
        Base inventory = 0.0, terms = 0.0;
        for (std::size_t i = 0; i < b.size(); ++i) inventory += wide_math::abs(b[i]) * n_feed[i];
        if (inventory / feed_total > trace) continue;
        for (std::size_t p = 0; p < prepared.amount.size(); ++p)
            for (std::size_t i = 0; i < b.size(); ++i) terms += wide_math::abs(b[i]) * prepared.amount[p] * prepared.composition[p][i];
        for (const auto& solid : solids)
            if (solid.column) terms += wide_math::abs(solid.balance[rows[row].index] * prepared.point[*solid.column]);
        const Base size = std::max(inventory, terms) / feed_total;
        if (!(size > 0.0) || size > trace) continue;
        for (std::size_t j = 0; j < width; ++j) values[row * width + j] /= size;
    }
    return values;
}

template std::vector<WiderScalar> CompiledSystem::trace_moiety_relative(const PhasePointValues<WiderScalar>&, std::vector<WiderScalar>, std::size_t,
    const PhasePointValues<WiderScalar>*) const;

// Numerical charge representation only; physical equations and Ipopt derivatives remain unchanged.
std::vector<double> CompiledSystem::numerical_rows(
    const PhasePoint& prepared, std::vector<double> values, std::size_t width, const PhasePoint* sizes
) const {
    values = trace_moiety_relative<double>(prepared, std::move(values), width, sizes);
    for (const auto& [row, phase] : log_charge_rows) {
        const auto& z = model->parameters().charge_number;
        const auto& shape = prepared.shape[phase];
        const auto& support = problem.phases[phase].support;
        double logarithm[2];
        for (int sign = 0; sign < 2; ++sign) {
            double largest = -INFINITY, sum = 0.0;
            for (std::size_t j = 0; j < support.size(); ++j)
                if (z[support[j]] && (z[support[j]] > 0) == (sign == 0))
                    largest = std::max(largest, prepared.point[shape.x[j]] + std::log(std::abs(z[support[j]])));
            for (std::size_t j = 0; j < support.size(); ++j)
                if (z[support[j]] && (z[support[j]] > 0) == (sign == 0))
                    sum += std::exp(prepared.point[shape.x[j]] + std::log(std::abs(z[support[j]])) - largest);
            logarithm[sign] = largest + std::log(sum);
        }
        if (width == 1) values[row] = logarithm[0] - logarithm[1];
        else {
            std::fill_n(values.begin() + row * width, width, 0.0);
            for (std::size_t j = 0; j < support.size(); ++j) {
                const int charge = z[support[j]];
                if (charge) values[row * width + shape.x[j]] = std::copysign(std::exp(
                    prepared.point[shape.x[j]] + std::log(std::abs(charge)) - logarithm[charge < 0]), charge);
            }
        }
    }
    return values;
}

double CompiledSystem::classified_residual_norm(const std::vector<double>& point) const {
    const auto prepared = prepare(point);
    return maximum_abs(classified_residuals(prepared, evaluate_at(prepared).values));
}

std::vector<double> CompiledSystem::jacobian(const std::vector<double>& point) const {
    return jacobian_at(prepare(point));
}

std::vector<double> CompiledSystem::jacobian_at(const PhasePoint& at, bool constraints_only) const { return jacobian_at<double>(at, constraints_only); }

template <typename Base>
std::vector<Base> CompiledSystem::jacobian_at(const PhasePointValues<Base>& prepared, bool constraints_only) const {
    core::CalculationWork::equilibrium_entry();
    if constexpr (std::is_same_v<Base, double>) {
    if (ideal) return ideal_rows(*this, prepared).Jacobian(prepared.point);
    }
    const auto& point = prepared.point;
    const std::size_t n = point.size();
    const auto& compositions = prepared.composition;
    const auto& amount = prepared.amount;
    const auto& volumes = prepared.volume;
    const auto& packings = prepared.packing;
    const auto& derivatives = prepared.derivative;
    const auto& shape = prepared.shape;
    const std::size_t temperature = primal_size - free_intensive_count;
    const std::size_t pressure = temperature + problem.temperature.free;
    const Base T = prepared.temperature;
    const Base P = prepared.pressure;
    const Base rt = GAS_CONSTANT_J_PER_MOL_K * T;
    const auto& standard_temperature_derivative = prepared.standard.derivative[1];
    const auto& z = model->parameters().charge_number;
    std::vector<Base> result(rows.size() * n, 0.0);
    auto at = [&](std::size_t row, std::size_t column) -> Base& {
        return result[row * n + column];
    };
    if constexpr (std::is_same_v<Base, double>) {
        const bool loading = problem.loading.has_value();
        if (loading || std::any_of(rows.begin(), rows.end(), [](const auto& row) {
                return condition_row(row.kind) && row.kind != RowKind::Volume;
            })) {
            RowSeriesWorkspace workspace(prepared);
            const std::vector<double> control(control_width());
            std::vector<std::vector<double>> state{point, std::vector<double>(n)};
            for (std::size_t c = 0; c < n; ++c) {
                state[1][c] = 1.0;
                const auto series = row_series(workspace, state, control, 1);
                if (loading && series.energy != PropertyActionStatus::Available) throw std::runtime_error("affine row action unavailable");
                for (std::size_t r = 0; r < rows.size(); ++r)
                    if (loading || (condition_row(rows[r].kind) && rows[r].kind != RowKind::Volume)) at(r, c) = series.rows[1][r];
                state[1][c] = 0.0;
            }
            if (loading) return result;
        }
    }
    for (std::size_t row_index = 0; row_index < rows.size(); ++row_index) {
        const auto& row = rows[row_index];
        if (constraints_only && stationarity_row(row.kind)) continue;
        if (row.held_column)
            at(row_index, *row.held_column) = 1;
        else if (row.kind == RowKind::Chemical || row.kind == RowKind::Pressure) {
            const auto phase = row.phase;
            const bool chemical = row.kind == RowKind::Chemical;
            const auto& d = derivatives[phase];
            const auto& v = volumes[phase];
            const auto& x = compositions[phase];
            const auto& packing = packings[phase];
            const auto offset = (chemical ? 2 + row.index : 1) * d.gradient.size();
            const Base dv = chemical ? Base(d.hessian[offset + 1] - 1.0 / v)
                : Base(-d.gradient[1] - v * d.hessian[offset + 1] - P / rt);
            for (std::size_t local = 0; local < shape[phase].x.size(); ++local) {
                const auto i = problem.phases[phase].support[local];
                const Base evaluated = chemical ? Base((d.hessian[offset + 2 + i] + (i == row.index ? 1.0 / x[i] : 0.0)) * x[i])
                    : Base(-v * d.hessian[offset + 2 + i] * x[i]);
                at(row_index, shape[phase].x[local]) = evaluated + dv * (packing.component[i] / prepared.eta[phase]);
                if (!chemical && model->parameters().ideal_gas) at(row_index, shape[phase].x[local]) += x[i];
            }
            at(row_index, shape[phase].volume) = -v * dv;
            if (problem.temperature.free) {
                const Base thermal = chemical ? Base(d.hessian[offset])
                    : Base(-d.hessian[offset] * v + P * v / (GAS_CONSTANT_J_PER_MOL_K * T * T));
                at(row_index, temperature) = thermal + dv * packing.temperature_derivative / prepared.eta[phase];
                if (chemical) at(row_index, temperature) += standard_temperature_derivative[row.index];
            }
            if (problem.pressure.free) at(row_index, pressure) = chemical ? Base(prepared.standard.pressure_derivative[row.index]) : Base(-v / rt);
            if (chemical) {
                for (std::size_t k = 0; k < rank && primal_size + k < n; ++k) at(row_index, primal_size + k) = -B[k][row.index];
                if (const auto charge = charge_row[phase]; charge && primal_size + rank + *charge < n)
                    at(row_index, primal_size + rank + *charge) = -z[row.index];
            }
        } else if (row.kind == RowKind::Moiety) {
            for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
                for (std::size_t local = 0; local < problem.phases[phase].support.size(); ++local) {
                    const std::size_t species = problem.phases[phase].support[local];
                    at(row_index, shape[phase].x[local]) = amount[phase] * B[row.index][species]
                        * compositions[phase][species] / feed_total;
                }
                if (shape[phase].amount.has_value()) {
                    for (const std::size_t species : problem.phases[phase].support)
                        at(row_index, *shape[phase].amount) += B[row.index][species]
                            * compositions[phase][species] / feed_total;
                }
            }
            for (const auto& solid : solids)
                if (solid.column) at(row_index, *solid.column) = solid.balance[row.index] / feed_total;
        } else if (row.kind == RowKind::SolidAffinity) {
            const auto& solid = solids[row.index];
            if (!solid.present) at(row_index, *solid.column) = 1.0;
            for (std::size_t j = 0; solid.present && primal_size + j < n; ++j) at(row_index, primal_size + j) = -solid.balance[j];
        } else if (row.kind == RowKind::PrescribedComposition) {
            at(row_index, shape[0].x[row.index]) = 1;
        } else if (row.kind == RowKind::Volume) {
            for (std::size_t p = 0; p < shape.size(); ++p) {
                const auto scale = amount[p] / *problem.volume_m3;
                at(row_index, *shape[p].amount) = volumes[p] / *problem.volume_m3;
                at(row_index, shape[p].volume) = -scale * volumes[p];
                for (std::size_t i = 0; i < shape[p].x.size(); ++i)
                    at(row_index, shape[p].x[i]) = scale * packings[p].component[problem.phases[p].support[i]] / prepared.eta[p];
                if (problem.temperature.free) at(row_index, temperature) += scale * packings[p].temperature_derivative / prepared.eta[p];
            }
        } else if (!condition_row(row.kind)) {
            for (std::size_t local = 0; local < shape[row.phase].x.size(); ++local) {
                const auto i = problem.phases[row.phase].support[local];
                at(row_index, shape[row.phase].x[local]) = composition_weight(*this, row, i) * compositions[row.phase][i];
            }
        }
    }
    return result;
}

template std::vector<WiderScalar> CompiledSystem::jacobian_at(const PhasePointValues<WiderScalar>&, bool) const;

std::vector<double> CompiledSystem::lever_jacobian(const std::vector<double>& point) const {
    core::Scope scope("equilibrium_lever_jacobian");
    if (problem.prescribed_liquid_composition) throw std::invalid_argument("feed actions unavailable for prescribed liquid composition");
    if (!reference_diagnostics.empty()) {
        throw ReferenceUnavailable("source reference T/P/parameter lever derivatives are not admitted");
    }
    auto prepared = prepare(point, false, nullptr, {}, {}, true);
    prepared.point.resize(std::max(prepared.point.size(), unknown_count()), 0.0);
    const std::size_t width = control_width();
    std::vector<double> result(rows.size() * width), control(width);
    std::vector<std::vector<double>> state = {prepared.point, std::vector<double>(prepared.point.size())};
    RowSeriesWorkspace workspace(prepared);
    for (std::size_t column = 0; column < width; ++column) {
        control[column] = 1.0;
        // The callable retains free T/P columns: drive their state coordinate rather than the ignored control.
        if (column == 0 && problem.temperature.free)
            state[1][primal_size - free_intensive_count] = 1.0;
        if (column == 1 && problem.pressure.free)
            state[1][primal_size - 1] = 1.0;
        RowSeries series;
        series.energy = feed_support_status(control);
        if (series.energy == PropertyActionStatus::Available)
            series = row_series(workspace, state, control, 1, false, false, {}, true);
        for (std::size_t row = 0; row < rows.size(); ++row)
            result[row * width + column] = series.energy == PropertyActionStatus::Available
                ? series.rows[1][row] : std::numeric_limits<double>::quiet_NaN();
        control[column] = 0.0;
        std::fill(state[1].begin(), state[1].end(), 0.0);
    }
    return result;
}

std::vector<double> CompiledSystem::objective_gradient(const std::vector<double>& point) const {
    return objective_gradient_at(prepare(point));
}

std::vector<double> CompiledSystem::objective_gradient_at(const PhasePoint& prepared) const {
    const auto& point = prepared.point;
    std::vector<double> result(point.size(), 0.0);
    if (feasibility_cell()) return result;
    const std::size_t components = model->parameters().component_count();
    const double T = prepared.temperature;
    const double P = prepared.pressure;
    const double rt = GAS_CONSTANT_J_PER_MOL_K * T;
    const auto& standard_value = prepared.standard.derivative[0];
    for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
        const auto& spec = problem.phases[phase];
        const auto& layout = prepared.shape[phase];
        const auto& x = prepared.composition[phase];
        const double amount = prepared.amount[phase];
        const auto& packing = prepared.packing[phase];
        const double eta = prepared.eta[phase];
        const double volume = prepared.volume[phase];
        const auto& derivative = prepared.derivative[phase];
        double standard = 0.0;
        double ideal = ideal_mechanical_helmholtz(x, volume, 1.0, false);
        for (std::size_t species = 0; species < components; ++species) {
            standard += standard_value[species] * x[species];
        }
        const double sum_x = std::accumulate(x.begin(), x.end(), 0.0);
        const double bracket = derivative.value + ideal + P * volume / rt + standard;
        const double physical_v = derivative.gradient[1] - sum_x / volume + P / rt;
        for (std::size_t local = 0; local < spec.support.size(); ++local) {
            const std::size_t species = spec.support[local];
            const double chemical =
                derivative.gradient[2 + species] + std::log(std::max(
                    x[species] / volume, std::numeric_limits<double>::min()))
                + standard_value[species];
            result[layout.x[local]] = amount * (
                chemical * x[species] + physical_v * packing.component[species] / eta);
        }
        result[layout.volume] = -amount * volume * physical_v;
        result[*layout.amount] = bracket;
    }
    for (std::size_t s = 0; s < solids.size(); ++s)
        if (solids[s].column) result[*solids[s].column] = solid_gibbs(prepared, s);
    return result;
}

std::vector<double> CompiledSystem::hessian(
    const std::vector<double>& point,
    const std::vector<double>& constraint_multipliers
) const {
    return hessian_at(prepare(point), constraint_multipliers);
}

std::vector<double> CompiledSystem::hessian_at(
    const PhasePoint& prepared, const std::vector<double>& constraint_multipliers, bool physical
) const {
    core::CalculationWork::equilibrium_entry();
    const auto& point = prepared.point;
    const std::size_t n = point.size();
    std::vector<double> result(n * n, 0.0);
    if (feasibility_cell() && !physical) return constraint_hessian_at(prepared, constraint_multipliers);
    const double P = prepared.pressure;
    const double rt = GAS_CONSTANT_J_PER_MOL_K * prepared.temperature;
    const auto& standard_value = prepared.standard.derivative[0];
    auto put = [&](std::size_t row, std::size_t column, double value) {
        result[row * n + column] = value;
        result[column * n + row] = value;
    };
    for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
        const auto& spec = problem.phases[phase];
        const auto& layout = prepared.shape[phase];
        const auto& x = prepared.composition[phase];
        const std::size_t volume = layout.volume;
        const double phase_amount_value = prepared.amount[phase];
        const auto& packing = prepared.packing[phase];
        const double eta = prepared.eta[phase];
        const double physical_volume = prepared.volume[phase];
        const auto& derivative = prepared.derivative[phase];
        const std::size_t width = derivative.gradient.size();
        const double sum_x = std::accumulate(x.begin(), x.end(), 0.0);
        // Per-mole chemical potentials and pressure gradient; the extensive ones are N_p times them.
        const double pressure_gradient = derivative.gradient[1] - sum_x / physical_volume + P / rt;
        const double physical_v_gradient = phase_amount_value * pressure_gradient;
        const double physical_vv = phase_amount_value * (
            derivative.hessian[width + 1] + sum_x / (physical_volume * physical_volume));
        std::vector<double> mu(spec.support.size()), h_xv(spec.support.size());
        for (std::size_t i = 0; i < spec.support.size(); ++i) {
            const std::size_t si = spec.support[i];
            mu[i] = derivative.gradient[2 + si]
                + std::log(std::max(x[si] / physical_volume, std::numeric_limits<double>::min()))
                + standard_value[si];
            h_xv[i] = phase_amount_value * (derivative.hessian[(2 + si) * width + 1] - 1.0 / physical_volume);
        }
        for (std::size_t i = 0; i < spec.support.size(); ++i) {
            const std::size_t si = spec.support[i];
            const double dv_i = packing.component[si] / eta;
            for (std::size_t j = 0; j < spec.support.size(); ++j) {
                const std::size_t sj = spec.support[j];
                const double dv_j = packing.component[sj] / eta;
                // Keep the ideal diagonal analytic and apply residual curvature before trace fractions multiply.
                const double h_xx = phase_amount_value * (x[si]
                    * (x[sj] * derivative.hessian[(2 + si) * width + (2 + sj)]))
                    + (si == sj ? phase_amount_value * x[si] : 0.0);
                put(layout.x[i], layout.x[j],
                    h_xx + x[si] * h_xv[i] * dv_j
                    + dv_i * h_xv[j] * x[sj] + dv_i * physical_vv * dv_j
                    + (si == sj ? phase_amount_value * mu[i] * x[si]
                                      + physical_v_gradient * dv_i : 0.0));
            }
            put(layout.x[i], volume,
                -physical_volume * (x[si] * h_xv[i] + dv_i * physical_vv)
                - physical_v_gradient * dv_i);
        }
        put(volume, volume, physical_volume * physical_volume * physical_vv
            + physical_v_gradient * physical_volume);
        if (layout.amount.has_value()) {
            for (std::size_t i = 0; i < spec.support.size(); ++i)
                put(*layout.amount, layout.x[i], mu[i] * x[spec.support[i]]
                    + pressure_gradient * packing.component[spec.support[i]] / eta);
            put(*layout.amount, volume, -physical_volume * pressure_gradient);
        }
    }
    if (!constraint_multipliers.empty()) {
        const auto weighted = constraint_hessian_at(prepared, constraint_multipliers, physical);
        for (std::size_t index = 0; index < result.size(); ++index) result[index] += weighted[index];
    }
    return result;
}

namespace {
std::vector<double> caloric_hessian(const CompiledSystem&, const PhasePoint&, const std::vector<double>&, bool = false,
    std::vector<double>* = nullptr);
std::vector<double> critical_hessian(const CompiledSystem&, const PhasePoint&, const std::vector<double>&);
// Map the state basis into physical coordinates, then contract D3F with the given gradient weight.
std::vector<std::vector<double>> phase_directions(const std::vector<double>& jacobian, std::size_t offset,
    std::size_t n, std::size_t width) {
    std::vector<std::vector<double>> directions(n, std::vector<double>(width));
    for (std::size_t j = 0; j < n; ++j)
        for (std::size_t i = 0; i < width; ++i) directions[j][i] = jacobian[(offset + i) * n + j];
    return directions;
}

template<class Entry>
PropertyActionStatus phase_curvature(const CompiledSystem& compiled, const PhasePoint& point, std::size_t phase,
    const std::vector<double>& contraction, const std::vector<std::vector<double>>& directions, Entry add) {
    const auto [status, triangle] = compiled.model->contracted_energy_hessian(point.temperature, point.volume[phase],
        point.composition[phase], contraction, directions);
    if (status == PropertyActionStatus::Available) {
        std::size_t k = 0;
        for (std::size_t i = 0; i < directions.size(); ++i)
            for (std::size_t j = 0; j <= i; ++j) add(i, j, triangle[k++]);
    }
    return status;
}

std::vector<double> pinned_hessian(
    const CompiledSystem& compiled, const PhasePoint& prepared,
    const std::vector<double>& multipliers
) {
    const auto& point = prepared.point;
    const std::size_t n = point.size();
    std::vector<double> result(n * n, 0.0);
    // The pinned objective is constant; only optimizer constraint weights matter.
    if (multipliers.empty()) return result;
    if (multipliers.size() != compiled.rows.size())
        throw std::invalid_argument("constraint multiplier count");
    if (std::all_of(multipliers.begin(), multipliers.end(), [](double value) { return value == 0.0; })) return result;
    const auto& problem = compiled.problem;
    const std::size_t components = compiled.component_count(), physical = 2 + components;
    const auto stride = phase_stride(compiled);
    const auto row_offset = stride * prepared.shape.size();
    auto geometry = record_geometry(compiled, prepared, prepared.standard, false, false, true);
    const auto jacobian = geometry.Jacobian(point);
    std::vector<double> weights(geometry.Range());
    std::vector<std::vector<double>> fluid(prepared.shape.size(), std::vector<double>(physical));
    for (std::size_t i = 0; i < compiled.rows.size(); ++i) {
        const auto& row = compiled.rows[i];
        // The caloric and mode rows each supply their complete curvature below.
        if ((compiled.mode_count && i >= compiled.mode_row()) || caloric_row(row.kind)) continue;
        weights[row_offset + i] = multipliers[i];
        if (row.held_column) continue;
        if (row.kind == RowKind::Chemical) fluid[row.phase][2 + row.index] = multipliers[i];
        if (row.kind == RowKind::Pressure) fluid[row.phase][1] = multipliers[i];
    }
    for (std::size_t p = 0; p < prepared.shape.size(); ++p) {
        const auto& d = prepared.derivative[p];
        const auto at = p * stride;
        const auto size = d.gradient.size();
        auto& contraction = fluid[p];
        const double pressure_weight = contraction[1];
        contraction[1] *= -prepared.volume[p];
        contraction.resize(size);
        // In the EOS terms mu_i = F_ni and pressure = -v F_v, both the phase map and the
        // factor v vary with the state. Its first derivative contributes both cross terms.
        weights[at + 1] -= pressure_weight * d.gradient[1];
        for (std::size_t i = 0; i < physical; ++i)
            for (std::size_t j = 0; j < size; ++j) weights[at + i] += d.hessian[i * size + j] * contraction[j];
        const auto directions = phase_directions(jacobian, at, n, size);
        std::vector<double> volume_action(n);
        for (std::size_t j = 0; j < n; ++j)
            volume_action[j] = std::inner_product(d.hessian.begin() + size, d.hessian.begin() + size + physical, directions[j].begin(), 0.0);
        const auto status = phase_curvature(compiled, prepared, p, contraction, directions,
            [&](std::size_t i, std::size_t j, double third) {
                const double value = third - pressure_weight * (directions[i][1] * volume_action[j] + directions[j][1] * volume_action[i]);
                result[i * n + j] += value;
                if (i != j) result[j * n + i] += value;
            });
        if (status != PropertyActionStatus::Available) throw std::runtime_error(std::string("third directional energy "
            "contraction unavailable: ") + solved_state_status_name(solved_state_status(status)));
    }
    const auto analytic = geometry.Hessian(point, weights);
    for (std::size_t i = 0; i < result.size(); ++i) result[i] += analytic[i];
    if (compiled.has_caloric_condition()) {
        const auto caloric = caloric_hessian(compiled, prepared, multipliers);
        for (std::size_t i = 0; i < result.size(); ++i) result[i] += caloric[i];
    }
    if (problem.critical || problem.spinodal) {
        const auto critical = critical_hessian(compiled, prepared, multipliers);
        for (std::size_t i = 0; i < result.size(); ++i) result[i] += critical[i];
    }
    return result;
}
std::vector<double> caloric_hessian(const CompiledSystem& compiled, const PhasePoint& prepared,
    const std::vector<double>& multipliers, bool entropy, std::vector<double>* magnitude) {
    const std::size_t n = prepared.point.size();
    std::vector<double> result(n * n, 0.0);
    const std::size_t width = compiled.control_width();
    const auto stride = phase_stride(compiled), row_offset = stride * prepared.shape.size();
    std::vector<std::pair<std::size_t, double>> active;
    for (std::size_t r = 0; r < compiled.rows.size(); ++r) {
        if (!caloric_row(compiled.rows[r].kind)) continue;
        const double weight = entropy ? 1.0 : multipliers[r];
        if (weight != 0.0) active.emplace_back(r, weight);
    }
    if (active.empty()) return result;
    // Keep the single-row contraction's operation order for existing PH/PS and UV cells.
    const bool single = compiled.caloric_count() == 1;
    const double multiplier = single ? active.front().second : 1.0;
    auto geometry = record_geometry(compiled, prepared, prepared.standard, entropy, false, true);
    using AD = CppAD::AD<double>;
    std::vector<AD> q(prepared.point.begin(), prepared.point.end());
    CppAD::Independent(q);
    const auto theta = compiled.model->active_parameter_values();
    auto active_geometry = geometry.base2ad();
    const auto mapped = active_geometry.Forward(0, q);
    AD value = single ? mapped[row_offset + active.front().first] : AD(0.0);
    if (entropy) value += mapped.back();
    if (!single) for (const auto& [r, weight] : active) value += weight * mapped[row_offset + r];
    const auto weights_at = [&](const auto& coefficients, std::size_t p) {
        using Scalar = typename std::decay_t<decltype(coefficients)>::value_type;
        std::array<Scalar, 3> weights{Scalar(0), Scalar(0), Scalar(0)};
        auto offset = p * stride + width + 2;
        if (single) return std::array<Scalar, 3>{coefficients[offset], coefficients[offset + 1], coefficients[offset + 2]};
        for (std::size_t r = 0; r < compiled.rows.size(); ++r) {
            if (!caloric_row(compiled.rows[r].kind)) continue;
            const double weight = entropy ? 1.0 : multipliers[r];
            if (weight != 0.0)
                for (std::size_t k = 0; k < weights.size(); ++k) weights[k] += weight * coefficients[offset + k];
            offset += 3;
        }
        return weights;
    };
    for (std::size_t p = 0; p < prepared.shape.size(); ++p) {
        const auto& d = prepared.derivative[p];
        std::vector<double> phase_center = {prepared.temperature, prepared.volume[p]};
        phase_center.insert(phase_center.end(), prepared.composition[p].begin(), prepared.composition[p].end());
        phase_center.insert(phase_center.end(), theta.begin(), theta.end());
        std::vector<AD> delta(width);
        for (std::size_t i = 0; i < width; ++i) delta[i] = mapped[p * stride + i] - phase_center[i];
        AD energy = d.value, gt = d.gradient[0], gv = d.gradient[1];
        for (std::size_t i = 0; i < width; ++i) {
            energy += d.gradient[i] * delta[i];
            gt += d.hessian[i] * delta[i];
            gv += d.hessian[width + i] * delta[i];
            for (std::size_t j = 0; j < width; ++j)
                energy += 0.5 * d.hessian[i * width + j] * delta[i] * delta[j];
        }
        const auto weights = weights_at(mapped, p);
        value += weights[0] * energy + weights[1] * gt + weights[2] * gv;
    }
    CppAD::ADFun<double> pullback(q, std::vector<AD>{value, entropy ? mapped.back() : AD(0.0)});
    result = pullback.Hessian(prepared.point, 0);
    if (entropy) {
        const auto material = pullback.Hessian(prepared.point, 1);
        if (magnitude) { magnitude->resize(result.size());
            for (std::size_t i=0;i<result.size();++i) (*magnitude)[i]=std::abs(result[i]-material[i])+std::abs(material[i]); }
        auto gradient = pullback.Jacobian(prepared.point);
        for (std::size_t p = 0; p < prepared.shape.size(); ++p) {
            const auto& layout = prepared.shape[p];
            double normal = 0.0, total = 0.0;
            for (std::size_t i = 0; i < layout.x.size(); ++i) {
                normal -= gradient[layout.x[i]];
                total += prepared.composition[p][compiled.problem.phases[p].support[i]];
            }
            for (std::size_t i = 0; i < layout.x.size(); ++i) {
                const auto j = layout.x[i];
                const double term = normal * prepared.composition[p][compiled.problem.phases[p].support[i]] / total;
                gradient[j] += term; result[j*n+j] += term;
                if (magnitude) (*magnitude)[j*n+j] += std::abs(term);
            }
        }
        double defect = 0.0;
        for (std::size_t j = 0; j + 1 < compiled.primal_size; ++j)
            defect = std::max(defect, std::abs(gradient[j]) * (j == compiled.primal_size-2 ? prepared.temperature : 1.0) / compiled.feed_total);
        if (defect > compiled.problem.solver_options.value(policy::row))
            throw std::domain_error("entropy Lagrangian stationarity defect: " + std::to_string(defect));
    }
    const auto values = geometry.Forward(0, prepared.point);
    const auto jac = geometry.Jacobian(prepared.point);
    for (std::size_t p = 0; p < prepared.shape.size(); ++p) {
        std::vector<double> b(width, 0.0);
        const auto weights = weights_at(values, p);
        b[0] = weights[1];
        b[1] = weights[2];
        const auto directions = phase_directions(jac, p * stride, n, width);
        const auto status = phase_curvature(compiled, prepared, p, b, directions,
            [&](std::size_t i, std::size_t j, double value) {
                result[i * n + j] += value;
                if (i != j) result[j * n + i] += value;
            });
        if (status != PropertyActionStatus::Available)
            throw std::domain_error(std::string("caloric constraint curvature: ") + solved_state_status_name(solved_state_status(status)));
    }
    if (single) for (auto& value : result) value *= multiplier;
    return result;
}

// Weighted critical-row curvature by exact polarization of second Taylor coefficients from the one row
// owner: H_ab = c2(e_a + e_b) - c2(e_a) - c2(e_b), c2(d) = sum_r m_r [t^2] r(y + t d) (E4 and E5).
// ponytail: primal(primal+1)/2 order-2 series, critical cells only; a pullback if C1-C3 cost matters.
std::vector<double> critical_hessian(const CompiledSystem& compiled, const PhasePoint& prepared,
                                     const std::vector<double>& multipliers) {
    const std::size_t n = prepared.point.size(), first = compiled.mode_row();
    std::vector<double> result(n * n, 0.0), diagonal(compiled.primal_size, 0.0);
    if (std::all_of(multipliers.begin() + static_cast<std::ptrdiff_t>(first), multipliers.end(),
                    [](double m) { return m == 0.0; })) return result;
    std::vector<std::vector<double>> state(3, std::vector<double>(n, 0.0));
    state[0] = prepared.point;
    const std::vector<double> control(compiled.control_width(), 0.0);
    RowSeriesWorkspace workspace(prepared);
    const auto c2 = [&] {
        const auto rows = compiled.row_series(workspace, state, control, 2).rows[2];
        return std::inner_product(rows.begin() + static_cast<std::ptrdiff_t>(first), rows.end(),
                                  multipliers.begin() + static_cast<std::ptrdiff_t>(first), 0.0);
    };
    for (std::size_t a = 0; a < compiled.primal_size; ++a) {
        state[1][a] = 1.0;
        diagonal[a] = c2();
        result[a * n + a] = 2.0 * diagonal[a];
        for (std::size_t b = 0; b < a; ++b) {
            state[1][b] = 1.0;
            result[a * n + b] = result[b * n + a] = c2() - diagonal[a] - diagonal[b];
            state[1][b] = 0.0;
        }
        state[1][a] = 0.0;
    }
    return result;
}

} // namespace

std::vector<double> CompiledSystem::entropy_hessian_at(const PhasePoint& prepared, std::vector<double>* magnitude) const {
    return caloric_hessian(*this, prepared, {}, true, magnitude);
}

namespace {
using Coefficients = std::vector<std::vector<double>>;
using Series = Taylor<3>;

Series coefficients(const Coefficients& matrix, std::size_t i) {
    Series result;
    for (std::size_t k = 0; k < matrix.size(); ++k) result.c[k] = matrix[k][i];
    return result;
}

void add_series(Coefficients& rows, std::size_t row, const Series& value) {
    for (std::size_t k = 0; k < rows.size(); ++k) rows[k][row] += value.c[k];
}

// Accumulate absolute products on the same equations as the recorded rows. A
// completed inner contraction pays its own gamma before entering the next one.
struct Operand : RowError {
    double value;
    Operand(double v = 0, double error = 0) : RowError{std::abs(v), error}, value(v) {}
    Operand operator-() const { auto r = *this; r.value = -value; return r; }
    Operand& operator+=(const Operand& b) {
        value += b.value;
        magnitude += b.magnitude;
        inner += b.inner;
        operations += b.operations + 1;
        return *this;
    }
    Operand& operator-=(const Operand& b) { return *this += -b; }
    friend Operand operator+(Operand a, const Operand& b) { return a += b; }
    friend Operand operator-(Operand a, const Operand& b) { return a -= b; }
    friend Operand operator*(const Operand& a, const Operand& b) {
        Operand r(a.value * b.value, std::abs(a.value) * b.inner + std::abs(b.value) * a.inner);
        r.magnitude = a.magnitude * b.magnitude;
        r.operations = a.operations + b.operations + 1;
        return r;
    }
    friend Operand operator/(const Operand& a, const Operand& b) {
        Operand r(a.value / b.value, (a.inner + std::abs(a.value / b.value) * b.radius()) / std::abs(b.value));
        r.magnitude = a.magnitude / std::abs(b.value);
        r.operations = a.operations + 1;
        return r;
    }
    friend Operand log(const Operand& a) {
        Operand r(std::log(a.value), a.radius() / std::abs(a.value));
        r.operations = 1;
        return r;
    }
    Operand& operator*=(const Operand& b) { return *this = *this * b; }
    Operand& operator/=(const Operand& b) { return *this = *this / b; }
};

using ErrorJet = Taylor<1, Operand>;

// The same minimum-norm gauge applies to source values, slopes and declared
// coefficient motions. Propagate the achieved defect as well as the input radii.
std::vector<Operand> species_errors(const CompiledSystem& c, const Coefficients& inverse,
    const std::vector<Operand>& rhs, const std::vector<double>& species) {
    if (inverse.size() != species.size()) throw ReferenceUnavailable("missing species solution map");
    std::vector<Operand> result(species.size());
    for (std::size_t r = 0; r < rhs.size(); ++r) {
        const auto& nu = c.problem.reactions[r].stoichiometry;
        const auto defect = core::compensated_defect(
            Eigen::Map<const Eigen::RowVectorXd>(nu.data(), nu.size()),
            Eigen::Map<const Eigen::VectorXd>(species.data(), species.size()),
            Eigen::VectorXd::Constant(1, rhs[r].value));
        const Operand source(rhs[r].value, rhs[r].radius() + std::abs(defect[0]));
        for (std::size_t i = 0; i < species.size(); ++i) result[i] += inverse[i][r] * source;
    }
    for (std::size_t i = 0; i < species.size(); ++i) result[i] = Operand(species[i], result[i].radius());
    return result;
}

Operand reference_operand(const NeutralReferenceReactionDiagnostic& ref, std::size_t a, std::size_t b,
    std::optional<std::size_t> parameter = {}) {
    const auto column = ref.column(a, b, parameter);
    if (!column.error) throw ReferenceUnavailable(column.error_cause ? *column.error_cause :
        column.cause && !column.cause->empty() ? *column.cause : "missing reference coefficient error");
    return {column.value, *column.error};
}

Operand source_law(const ReactionSpec& law, double T, std::size_t order) {
    if (law.correlation) return reaction_log_value(*law.correlation, Operand(T), order);
    if (order) return {};
    return log(Operand(*law.equilibrium_constant));
}

// Consumption is limited to coefficient zero or one. Polarized mixed jets in
// |H_x|u are center partials, not additional independently uncertain controls.
void geometry_errors(const CompiledSystem& c, const PhasePoint& at, const RowSeries& path,
    const Coefficients& state, const std::vector<double>& control, const std::vector<std::size_t>& parameters,
    CppAD::ADFun<double>& tape, Coefficients& inverse, std::vector<double>& volume_error, RowSeriesErrors& errors) {
    const auto k = state.size() - 1, m = c.component_count();
    const auto& problem = c.problem;
    const auto jet = [k](double value, double slope) {
        ErrorJet out(value);
        if (k) out.c[1] = slope;
        return out;
    };
    const auto T = jet(at.temperature, path.temperature[k]), P = jet(at.pressure, path.pressure[k]);
    const double dt = T.c[1].value, dp = P.c[1].value;
    std::vector<ErrorJet> y, xfeed, g(m), amount, volume, affinity(c.solids.size());
    std::vector<std::vector<ErrorJet>> x(c.shape.size());
    for (std::size_t i = 0; i < at.point.size(); ++i) y.push_back(jet(at.point[i], state[k][i]));
    for (std::size_t i = 0; i < m; ++i) xfeed.push_back(jet(c.n_feed[i], control[2+i]));
    for (std::size_t p = 0; p < c.shape.size(); ++p) {
        const auto& q = path.phase[p];
        amount.push_back(jet(at.amount[p], q.amount[k]));
        volume.push_back(jet(at.volume[p], q.point[k][1]));
        for (std::size_t i = 0; i < m; ++i) x[p].push_back(jet(at.composition[p][i], q.point[k][2+i]));
        if (!k) continue;
        // v' contains cancelling packing, composition, temperature and parameter products.
        std::vector<double> seed(tape.Range());
        seed[p * phase_stride(c) + 1] = 1;
        const auto partial = tape.Reverse(1, seed);
        Operand v;
        for (std::size_t i = 0; i < partial.size(); ++i) if (partial[i])
            v += Operand(partial[i]) * (i < y.size() ? state[1][i] : control[i-y.size()]);
        volume.back().c[1].inner = volume_error[p] = v.radius();
    }
    const auto& reactions = problem.reactions;
    const auto t = at.temperature;
    const ReferenceCenter center{*c.model, problem.source_reference, t, at.pressure};
    if (!reactions.empty() || !problem.standard_gibbs_j_per_mol.empty()) {
        const auto standard = standard_term(c, t, at.pressure, k, dp != 0, dt != 0, parameters, {}, {}, &inverse);
        const auto& refs = standard.reference_diagnostics;
        const auto& thermo = c.model->thermochemistry();
        Coefficients targets;
        if (std::any_of(reactions.begin(), reactions.end(), [](const auto& law) { return law.uses_species_thermochemistry(); }))
            targets = reaction_target_series(t, reactions, k, thermo ? &*thermo : nullptr);
        const auto add = [&](std::size_t a, std::size_t b, std::optional<std::size_t> param,
                             const std::vector<double>& values, double weight) {
            if (!weight) return;
            const auto rt = gas_constant * Operand(t);
            if (!problem.standard_gibbs_j_per_mol.empty()) {
                if (!b && !param) for (std::size_t i = 0; i < m; ++i) {
                    const auto value = problem.standard_gibbs_j_per_mol[i] / rt;
                    g[i].c[k] = weight * (a ? -value / t : value);
                }
                return;
            }
            std::vector<Operand> rhs(reactions.size());
            if (!b && !param) for (std::size_t r = 0; r < reactions.size(); ++r) {
                const auto& law = reactions[r];
                if (law.reference) continue;
                if (law.uses_species_thermochemistry())
                    rhs[r] = targets[a][r] / rt - (a ? targets[0][r] / rt / t : Operand{});
                else if (law.affinity_j_per_mol) {
                    const auto value = *law.affinity_j_per_mol / rt;
                    rhs[r] = a ? -value / t : value;
                } else {
                    const auto log_k = source_law(law, t, 0);
                    // Ordinary laws differentiate -RT ln K before normalization by RT.
                    rhs[r] = a ? -gas_constant * (log_k + t * source_law(law, t, 1)) / rt + log_k / t
                               : -rt * log_k / rt;
                }
            }
            for (const auto& ref : refs) {
                const auto r = ref.reaction_index;
                rhs[r] = -reference_operand(ref, a, b, param);
                if (!b && !param) {
                    rhs[r] -= source_law(reactions[r], t, a);
                    if (!a) rhs[r] = rt * (rhs[r] - center.log_scale(reactions[r])) / rt;
                }
            }
            const auto mapped = species_errors(c, inverse, rhs, values);
            for (std::size_t i = 0; i < m; ++i) g[i].c[k] += weight * mapped[i];
        };
        add(k, 0, {}, standard.derivative[k], k ? dt : 1);
        add(0, 1, {}, standard.pressure_derivative, dp);
        for (const auto& col : standard.mixed) if (col.parameter)
            add(0, 0, col.parameter, col.column, control[2+m+*col.parameter]);
    }
    errors.solid_affinity.assign(c.solids.size(), {});
    std::vector<double> balance_error(c.rank);
    for (std::size_t s = 0; s < c.solids.size(); ++s) {
        const auto& solid = c.solids[s];
        const auto& spec = problem.solids[s];
        // B nu is itself a contraction. Each coefficient enters both the
        // solution plane and, for a free solid, the associated material balance.
        std::vector<Operand> balance(c.rank);
        for (std::size_t j = 0; j < c.rank; ++j) {
            for (std::size_t i = 0; i < m; ++i) balance[j] += Operand(c.B[j][i]) * spec.stoichiometry[i];
            if (solid.column) balance_error[j] += std::abs(state[k][*solid.column]) * balance[j].radius() / c.feed_total;
        }
        if (!solid.present && errors.projected_solid != s) continue;
        ErrorJet log_k;
        if (!k || dt || !parameters.empty()) {
            ReferenceJets jets;
            jets.errors = true;
            jets.temperature_order = dt != 0;
            jets.parameters = parameters;
            const auto law = solid_log_k(*c.model, t, at.pressure, problem.source_reference, {spec}, jets).front();
            if (!k) log_k.c[0] = source_law(solid_law(spec), t, 0) + law.scale + reference_operand(law.reference, 0, 0);
            if (dt) log_k.c[1] = dt * (source_law(solid_law(spec), t, 1) + reference_operand(law.reference, 1, 0));
            for (auto a : parameters) log_k.c[1] += control[2+m+a] * reference_operand(law.reference, 0, 0, a);
        }
        affinity[s] = solution_plane(c, y, balance)
            - solid_standard(spec, log_k, T, P, [&](auto i) { return g[i]; });
        errors.solid_affinity[s] = affinity[s].c[k];
    }
    errors.rows.resize(c.rows.size());
    for (std::size_t r = 0; r < c.rows.size(); ++r) {
        const auto& row = c.rows[r];
        const auto value = geometry_row(c, row, y, x, amount, volume, xfeed, ErrorJet(c.feed_total),
            g, affinity, P, gas_constant * T, ErrorJet(1),
            []() -> ErrorJet { throw std::invalid_argument("unsupported boundary error row"); });
        errors.rows[r] = value.c[k];
        if (row.kind == RowKind::Moiety) errors.rows[r].inner += balance_error[row.index];
    }
}

void add_source_directions(const CompiledSystem& c, RowSeries& result, const std::vector<double>& control, bool plane,
    const Coefficients& inverse, RowSeriesErrors* errors) {
    const auto width = c.control_width(), order = result.rows.size() - 1;
    if (!order || control.size() == width) return;
    const auto& reactions = c.problem.reactions;
    const auto m = c.component_count();

    const auto reaction_end = width + 4 * reactions.size();
    const auto add_solid_shift = [&](std::size_t s, std::size_t k, double shift, const Operand& cost = {}) {
        if (errors && k && (c.solids[s].present || errors->projected_solid == s)) {
            auto& u = errors->solid_affinity[s];
            u.magnitude += cost.magnitude;
            u.inner += cost.inner;
            u.operations += cost.operations + 1;
        }
        result.solid_affinity[s][k] -= shift;
        for (std::size_t r = 0; c.solids[s].present && r < c.rows.size(); ++r)
            if (c.rows[r].kind == RowKind::SolidAffinity && c.rows[r].index == s) result.rows[k][r] += shift;
    };
    if (std::any_of(control.begin() + width, control.begin() + reaction_end, [](double v) { return v != 0.0; })) {
        for (auto& family : result.reaction_shift) family.resize(reactions.size());
        Series T, shift;
        std::copy(result.temperature.begin(), result.temperature.end(), T.c.begin());
        shift.c[1] = 1.0;
        std::vector<Operand> source(errors ? reactions.size() : 0);
        Coefficients targets(order + 1, std::vector<double>(reactions.size()));
        for (std::size_t r = 0; r < reactions.size(); ++r) {
            const auto base = control.begin() + width + 4 * r;
            const auto& correlation = reactions[r].correlation;
            if (!correlation && (base[1] || base[2] || base[3])) throw std::invalid_argument("b/c/d action needs a reaction law");
            const ReactionLogPolynomial law{base[0], base[1], base[2], base[3], correlation ? correlation->reference_temperature : 1.0, 0, 0, {}};
            if (errors) source[r] = -reaction_log_value(law, Operand(T.c[0]));
            Series previous;
            for (std::size_t j = 0; j < 3; ++j) {
                const auto delta = shift * reaction_log_value(law, T, j);
                result.reaction_shift[j][r] = -gas_constant * (T * delta + double(j) * previous);
                if (!j) for (std::size_t k = 0; k <= order; ++k) targets[k][r] = -delta.c[k];
                previous = delta;
            }
        }
        SpeciesSlopeMap slopes(result.temperature[0], m, reactions);
        for (std::size_t k = 0; k <= order; ++k) {
            const auto species = slopes(targets[k]);
            if (plane) for (std::size_t i = 0; i < m; ++i) result.standard_minus_plane[i][k] += species[i];
            for (std::size_t r = 0; r < c.rows.size(); ++r)
                if (c.rows[r].kind == RowKind::Chemical && !c.rows[r].held_column) result.rows[k][r] += species[c.rows[r].index];
            std::vector<Operand> mapped;
            if (errors && k) {
                mapped = species_errors(c, inverse, source, species);
                for (std::size_t r = 0; r < c.rows.size(); ++r) {
                    const auto& row = c.rows[r];
                    if (row.kind != RowKind::Chemical || row.held_column) continue;
                    auto& u = errors->rows[r];
                    u.inner += mapped[row.index].inner;
                    u.magnitude += mapped[row.index].magnitude;
                    ++u.operations;
                }
            }
            for (std::size_t s = 0; s < c.solids.size(); ++s) {
                const auto& spec = c.problem.solids[s];
                add_solid_shift(s, k, add_species_standards(spec, 0.0, [&](auto i) { return species[i]; }),
                    mapped.empty() ? Operand{} : add_species_standards(spec, Operand{}, [&](auto i) { return mapped[i]; }));
            }
        }
    }
    for (std::size_t s = 0; s < c.solids.size(); ++s)
        add_solid_shift(s, 1, control[reaction_end + s], control[reaction_end + s]);
    if (errors) for (std::size_t r = 0; r < c.rows.size(); ++r) {
        const auto& row = c.rows[r];
        if (row.kind == RowKind::SolidAffinity && c.solids[row.index].present)
            errors->rows[r] = errors->solid_affinity[row.index];
    }
}

// [t²]F(q' + h e_i) - [t²]F(q' - h e_i) = 2h (Hq')_i.
// Use the phase's own implicit sites and a dimensionless path before polarization.
std::string residual_error(const HelmholtzModel& model, const HelmholtzDerivatives& d,
    const Coefficients& q, std::size_t i, double volume_error, RowError& row) {
    const double v = q[0][1], h = i == 1 ? v : 1;
    const auto& sites = d.site_fractions;
    const auto width = q[0].size();
    const bool first = q.size() == 2;
    std::vector<double> direction(width);
    direction[i] = h;
    PropertyActionDiagnostics adjoints;
    double gradient_error = 0;
    if (!sites.empty() && (!first || (i == 1 && q[1][1])))
        gradient_error = model.residual_coefficient_errors({q[0], direction}, sites, &adjoints)[1] / h;
    Operand residual(d.gradient[i], gradient_error);
    if (first) {
        Operand action;
        double norm = 0;
        for (std::size_t j = 0; j < width; ++j) {
            const double scale = j < 2 ? q[0][j] : std::max(1., std::abs(q[0][j]));
            norm = std::max(norm, std::abs(q[1][j]) / scale);
            action += d.hessian[i * width + j] * Operand(q[1][j], j == 1 ? volume_error : 0.);
        }
        if (!sites.empty() && norm) {
            Coefficients path{q[0], q[1], std::vector<double>(width)};
            for (auto& a : path[1]) a /= norm;
            const double center = path[1][i];
            path[1][i] = center + h;
            const double plus = model.residual_coefficient_errors(path, sites, &adjoints)[2];
            path[1][i] = center - h;
            action.inner += norm * (plus + model.residual_coefficient_errors(path, sites, &adjoints)[2]) / (2 * h);
        }
        const Operand hv(action.value, action.radius());
        residual = i == 1 ? Operand(q[1][1], volume_error) * residual + v * hv : hv;
    } else if (i == 1) residual *= v;
    row.inner += residual.inner;
    row.magnitude += residual.magnitude;
    row.operations += residual.operations + 1;
    return adjoints.site_adjoint_error("EOS");
}

void add_residual_series(const CompiledSystem& c, const PhasePoint& at, RowSeries& result,
    const Coefficients& tape, std::size_t phase, RowSeriesErrors* errors, double volume_error) {
    const auto order = result.rows.size() - 1, width = c.control_width(), m = c.component_count();
    const auto extra = phase * phase_stride(c) + width + 2;
    auto& series = result.phase[phase];
    const auto& p = series.point;
    const auto& d = at.derivative[phase];
    const auto& x = at.composition[phase];
    const auto& model = *c.model;
    const bool caloric = c.has_caloric_condition();
    series.gradient.assign(order + 1, std::vector<double>(width));
    series.gradient[0] = d.gradient;
    std::vector<std::size_t> needed{1};
    if (caloric) needed.push_back(0);
    for (const auto i : c.problem.phases[phase].support) needed.push_back(2 + i);
    const Eigen::Map<const Eigen::Matrix<double, -1, -1, Eigen::RowMajor>> H(d.hessian.data(), width, width);
    const auto dot = [](const auto& a, const auto& b) { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); };
    const auto action_key = [&](Coefficients directions, std::optional<std::size_t> i) {
        if (i) directions.emplace_back(width, 0.0)[*i] = 1.0;
        std::string key(reinterpret_cast<const char*>(&phase), sizeof(phase));
        for (const auto& v : directions) {
            const auto size = v.size();
            key.append(reinterpret_cast<const char*>(&size), sizeof(size));
            key.append(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(double));
        }
        return std::pair{std::move(key), std::move(directions)};
    };
    const auto contract = [&](Coefficients directions, std::optional<std::size_t> i = {}) {
        auto [key, inputs] = action_key(std::move(directions), i);
        auto found = at.energy_actions.find(key);
        if (found == at.energy_actions.end())
            found = at.energy_actions.emplace(std::move(key), model.residual_energy_action(at.temperature, at.volume[phase], x, inputs)).first;
        const auto& energy = found->second;
        result.maximum_energy_order = std::max(result.maximum_energy_order, inputs.size());
        if (result.energy == PropertyActionStatus::Available) result.energy = energy.status;
        return energy.action.value_or(std::numeric_limits<double>::quiet_NaN());
    };
    for (std::size_t k = 1; k <= order; ++k)
        for (std::size_t i = 0; i < width; ++i)
            for (std::size_t j = 0; j < width; ++j) series.gradient[k][i] += H(i, j) * p[k][j];
    if (order >= 2) {
        if (!at.energy_actions.count(action_key({p[1], p[1]}, needed.front()).first)) {
            const auto batch = model.repeated_direction_energy_gradient(at.temperature, at.volume[phase], x, p[1], needed);
            for (std::size_t i = 0; i < needed.size(); ++i)
                at.energy_actions.emplace(action_key({p[1], p[1]}, needed[i]).first, ResidualEnergyAction{
                    batch.gradient.empty() ? std::nullopt : std::optional(batch.gradient[i]), batch.status, batch.diagnostics});
        }
        for (const auto i : needed) series.gradient[2][i] += 0.5 * contract({p[1], p[1]}, i);
    }
    if (order == 3) for (const auto i : needed)
        series.gradient[3][i] += contract({p[1], p[2]}, i) + contract({p[1], p[1], p[1]}, i) / 6.0;
    if (caloric) {
        Series energy(d.value);
        for (std::size_t k = 1; k <= order; ++k) energy.c[k] = dot(d.gradient, p[k]);
        for (std::size_t k = 2; k <= order; ++k)
            for (std::size_t i = 0; i < width; ++i) for (std::size_t j = 0; j < width; ++j)
                energy.c[k] += H(i, j) * p[1][i] * p[k - 1][j] * (k == 2 ? 0.5 : 1.0);
        if (order == 3) energy.c[3] += contract({p[1], p[1], p[1]}) / 6.0;
        auto weight = extra;
        for (std::size_t r = 0; r < c.rows.size(); ++r) {
            if (!caloric_row(c.rows[r].kind)) continue;
            add_series(result.rows, r, coefficients(tape, weight) * energy
                + coefficients(tape, weight + 1) * coefficients(series.gradient, 0)
                + coefficients(tape, weight + 2) * coefficients(series.gradient, 1));
            weight += 3;
        }
    }
    if (at.calorics && order && (!result.reaction_shift[0].empty() ||
        std::any_of(at.calorics->gibbs.begin(), at.calorics->gibbs.end(), [](const auto& e) {
            return e.column.status != SolvedStateActionStatus::Available;
        }))) {
        const auto T = coefficients(p, 0);
        Series dt = T, dp;
        dt.c[0] = 0.0;
        std::copy(result.pressure.begin() + 1, result.pressure.end(), dp.c.begin() + 1);
        std::vector<Series> fractions(m), theta(width - m - 2);
        for (std::size_t i = 0; i < m; ++i) fractions[i] = coefficients(p, 2 + i);
        for (std::size_t i = 0; i < theta.size(); ++i) theta[i].c[1] = p[1][2 + m + i];
        const auto g = at.calorics->source(result, 0, 0, fractions, dt, dp, theta);
        const auto gt = at.calorics->source(result, 1, 0, fractions, dt, dp, theta);
        auto weight = extra;
        for (std::size_t r = 0; r < c.rows.size(); ++r) if (caloric_row(c.rows[r].kind)) {
            // The residual Helmholtz multipliers already carry phase amount and the moving row scale.
            const bool entropy = c.rows[r].kind == RowKind::Entropy;
            const auto factor = -coefficients(tape, entropy ? weight : weight + 1) / gas_constant;
            add_series(result.rows, r, entropy ? -factor * gt : factor * (g - T * gt) / (T * T));
            weight += 3;
        }
    }
    if (c.mode_count) {
        Coefficients w(order + 1, std::vector<double>(width));
        for (std::size_t k = 0; k <= order; ++k)
            for (std::size_t i = 0; i < m; ++i) w[k][2 + i] = tape[k][extra + 2 * i + 1];
        const auto F = [&](const Coefficients& directions, std::optional<std::size_t> i = {}) {
            return std::any_of(directions.begin(), directions.end(), [](const auto& q) {
                return std::none_of(q.begin(), q.end(), [](double v) { return v != 0.0; });
            }) ? 0.0 : contract(directions, i);
        };
        const auto mode = c.mode_row();
        for (std::size_t i = 0; i < m; ++i) {
            Series g;
            for (std::size_t k = 0; k <= order; ++k)
                for (std::size_t j = 0; j < width; ++j) g.c[k] += H(2 + i, j) * w[k][j];
            if (order) g.c[1] += F({p[1], w[0]}, 2 + i);
            if (order == 2) g.c[2] += F({p[1], w[1]}, 2 + i) + F({p[2], w[0]}, 2 + i) + 0.5 * F({p[1], p[1], w[0]}, 2 + i);
            add_series(result.rows, mode + i, coefficients(tape, extra + 2 * i) * g);
        }
        if (c.problem.critical) {
            Series cubic(F({w[0], w[0], w[0]}));
            if (order) cubic.c[1] = 3.0 * F({w[0], w[0], w[1]}) + F({w[0], w[0], w[0], p[1]});
            if (order == 2) cubic.c[2] = 3.0 * (F({w[0], w[0], w[2]}) + F({w[0], w[1], w[1]}) + F({w[0], w[0], w[1], p[1]}))
                + F({w[0], w[0], w[0], p[2]}) + 0.5 * F({w[0], w[0], w[0], p[1], p[1]});
            add_series(result.rows, mode + m + 1, cubic);
        }
    }
    for (std::size_t r = 0; r < c.rows.size(); ++r) {
        const auto& row = c.rows[r];
        if (row.phase != phase || row.held_column) continue;
        if (errors && errors->reference_cause.empty() && (row.kind == RowKind::Chemical || row.kind == RowKind::Pressure)) {
            try {
                errors->reference_cause = residual_error(model, d, p, row.kind == RowKind::Pressure ? 1 : 2 + row.index,
                    volume_error, errors->rows[r]);
            } catch (const std::exception& failure) {
                errors->reference_cause = detail::reference_failure(failure);
            }
            if (!errors->reference_cause.empty()) {
                errors->reference_cause = std::string(row_kind_name(row.kind)) + " row " + std::to_string(r)
                    + " " + errors->reference_cause;
                errors->rows.clear();
                errors->solid_affinity.clear();
            }
        }
        if (row.kind == RowKind::Chemical) add_series(result.rows, r, coefficients(series.gradient, 2 + row.index));
        if (row.kind == RowKind::Pressure) add_series(result.rows, r, -coefficients(p, 1) * coefficients(series.gradient, 1));
    }
}
} // namespace

struct RecordedRows {
    // The workspace binds the center. A changed source-column request or caloric expansion needs its own tape.
    using Key = std::tuple<const CompiledSystem*, std::shared_ptr<const ReferenceCalorics>, bool, bool, std::optional<std::size_t>, bool, bool,
        std::vector<std::size_t>, std::vector<std::size_t>, std::vector<std::size_t>>;
    Key key;
    CppAD::ADFun<double> tape;
    std::vector<double> inputs, state, values;
};

PropertyActionStatus CompiledSystem::feed_support_status(const std::vector<double>& control) const {
    if (std::none_of(removed_species.begin(), removed_species.end(),
        [&](std::size_t species) { return control[2 + species] != 0.0; }))
        return PropertyActionStatus::Available;
    std::vector<double> feed(control.begin() + 2, control.begin() + 2 + n_feed.size());
    for (const auto& trace : conserved_traces) feed[trace.first] = 0.0;
    if (!inventory_restrictions.empty() && std::all_of(inventory_restrictions.begin(), inventory_restrictions.end(),
        [&](const auto& restriction) { return exact_zero_dot(restriction, feed); }))
        return PropertyActionStatus::Available;
    PropertyActionStatus status = PropertyActionStatus::Available;
    for (const auto species : removed_species) {
        if (feed[species] == 0.0) continue;
        if (model->parameters().charge_number[species] != 0) return PropertyActionStatus::IonicInsertion;
        status = PropertyActionStatus::SupportChange;
    }
    return status;
}

RowSeries CompiledSystem::row_series(
    const PhasePoint& prepared, const std::vector<std::vector<double>>& state,
    const std::vector<double>& control, std::size_t order, bool plane, bool parameter_pairs,
    const std::vector<std::size_t>& parameter_union, bool declared_targets
) const {
    RowSeriesWorkspace workspace(prepared);
    return row_series(workspace, state, control, order, plane, parameter_pairs, parameter_union, declared_targets);
}

RowSeries CompiledSystem::row_series(RowSeriesWorkspace& workspace, const std::vector<std::vector<double>>& state,
    const std::vector<double>& control, std::size_t order, bool plane, bool parameter_pairs,
    const std::vector<std::size_t>& parameter_union, bool declared_targets, RowSeriesErrors* errors) const {
    const auto& prepared = workspace.center;
    core::CalculationWork::equilibrium_entry();
    if (ideal) throw std::invalid_argument("ideal solved-state actions unavailable");
    const std::size_t n = prepared.point.size();
    const std::size_t components = model->parameters().component_count();
    const std::size_t width = control_width(), extended = extended_control_width();
    if (state.size() != order + 1 ||
        (control.size() != width && control.size() != extended - 2 - problem.volume_m3.has_value() - problem.internal_energy_j.has_value() && control.size() != extended) ||
        order > (mode_count ? 2u : 3u))  // a third critical coefficient needs E6
        throw std::invalid_argument("row series shape");
    for (const auto& item : state)
        if (item.size() != n) throw std::invalid_argument("row series state");
    const bool pressure_jets = problem.pressure.free || control[1] != 0.0;
    const bool temperature_jets = problem.temperature.free || control[0] != 0.0;
    const auto active_control = control.begin() + static_cast<std::ptrdiff_t>(2 + components);
    std::vector<std::size_t> parameters;
    for (std::size_t a = 0; a < width - 2 - components; ++a)
        if (active_control[a] != 0.0) parameters.push_back(a);
    // Polarised paths need parameter pairs only when two directions move parameters.
    const auto& pairs = parameter_pairs ? parameters : std::vector<std::size_t>{};
    for (std::size_t s = 0; control[0] != 0.0 && s < solids.size(); ++s)
        if (!solids[s].log_k_slope)
            throw ReferenceUnavailable("solid " + problem.solids[s].name + " has no admitted ln K temperature slope");
    // A batch shares requested columns. Only fixed-intensive reaction directions also share mapped slopes.
    const bool reuse = !reference_diagnostics.empty() && control[0] == 0.0 && control[1] == 0.0
        && (order <= 2 || (!temperature_jets && !pressure_jets));
    const bool shared = !parameters.empty() && order == 1 && !parameter_pairs
        && !parameter_union.empty() && parameter_union.back() < width - 2 - components
        && std::is_sorted(parameter_union.begin(), parameter_union.end())
        && std::includes(parameter_union.begin(), parameter_union.end(), parameters.begin(), parameters.end());
    auto& cached = prepared.parameter_standard;
    if (reuse && shared && (!cached || cached->positions != parameter_union)) {
        try {
            cached = ParameterStandard{parameter_union, standard_term(*this, prepared.temperature, prepared.pressure, order,
                pressure_jets, temperature_jets, parameter_union)};
        } catch (const std::invalid_argument&) {
            cached = ParameterStandard{parameter_union, ParameterStandardRefused{}};
        }
    }
    const auto* mapped = reuse && shared ? std::get_if<StandardTerm>(&cached->outcome) : nullptr;
    if (prepared.calorics) {
        // A free T differentiates g_T even when all driven intensive coordinates are fixed.
        const auto& gibbs = prepared.calorics->gibbs;
        const auto has = [&](std::size_t a, std::size_t b, std::optional<std::size_t> p = {}, std::optional<std::size_t> q = {}) {
            return std::any_of(gibbs.begin(), gibbs.end(), [&](const auto& e) {
                return e.temperature_order == a && e.pressure_order == b && e.parameter == p && e.second_parameter == q;
            });
        };
        const auto depth = order + 1;
        bool extend = !has(depth, 0) || (pressure_jets && !has(1, order));
        for (const auto p : parameters) extend |= !has(order, 0, p) || (pressure_jets && !has(0, order, p));
        if (order >= 2) for (const auto p : pairs) for (const auto q : pairs) if (p <= q)
            extend |= !has(order - 1, 0, p, q) || (pressure_jets && !has(0, order - 1, p, q));
        if (extend) prepared.calorics = caloric_reference(*this, prepared.temperature, prepared.pressure,
            pressure_jets || has(0, 1), depth, shared ? parameter_union : parameters, pairs);
    }
    const bool ordinary = reference_diagnostics.empty() && solids.empty();
    const bool centered = (ordinary && (prepared.standard.derivative.size() > order || !temperature_jets))
        || (reuse && parameters.empty());
    bool lift_traces = false;
    if (order) for (const auto& [species, phase] : conserved_traces) {
        if (control[2 + species] == 0.0) continue;
        const auto status = model->residual_insertion_status(prepared.composition[phase], species);
        if (status != PropertyActionStatus::Available) {
            RowSeries refused;
            refused.energy = status;
            return refused;
        }
        lift_traces = true;
    }
    RecordedRows::Key key{this, prepared.calorics, plane, lift_traces, centered ? std::nullopt : std::optional(order),
        !ordinary && !centered && pressure_jets, !ordinary && !centered && temperature_jets,
        ordinary || centered ? std::vector<std::size_t>{} : mapped ? parameter_union : parameters,
        ordinary || centered ? std::vector<std::size_t>{} : pairs,
        shared && !mapped ? parameter_union : std::vector<std::size_t>{}};
    auto& record = workspace.recorded;
    if (!record || record->key != key) {
        std::optional<StandardTerm> requested;
        if (!centered && !mapped) requested = standard_term(*this, prepared.temperature, prepared.pressure, order,
            pressure_jets, temperature_jets, parameters, pairs, shared ? parameter_union : parameters);
        const auto& standard = centered ? prepared.standard : mapped ? *mapped : *requested;
        auto next = std::make_shared<RecordedRows>();
        next->key = std::move(key);
        next->inputs = controls(*this, prepared);
        next->tape = record_geometry(*this, prepared, standard, false, plane, false, lift_traces);
        record = std::move(next);
    }
    auto& geometry = record->tape;
    const bool molar = declared_targets && has_molar_targets();
    const double dfeed = molar ? std::accumulate(control.begin() + 2, control.begin() + 2 + components, 0.0) : 0.0;
    const auto stride = phase_stride(*this);
    std::vector<std::vector<double>> output(order + 1);
    if (record->values.empty() || !core::bitwise_equal(record->state, state.front())) {
        record->state = state.front();
        std::copy(record->state.begin(), record->state.end(), record->inputs.begin());
        record->values = geometry.Forward(0, record->inputs);
    }
    output.front() = record->values;
    for (std::size_t k = 1; k <= order; ++k) {
        std::vector<double> input(geometry.Domain(), 0.0);
        std::copy(state[k].begin(), state[k].end(), input.begin());
        if (k == 1) {
            std::copy_n(control.begin(), width, input.begin() + static_cast<std::ptrdiff_t>(n));
            if (control.size() == extended) {
                if (problem.volume_m3) input[input.size()-1-problem.internal_energy_j.has_value()] = control[target_control(2)];
                if (problem.internal_energy_j) input.back() = control[target_control(3)];
                if (has_caloric_condition()) { input[n+width] = control[target_control(0)]; input[n+width+1] = control[target_control(1)]; }
            }
        }
        // Coefficients of (N_feed + t dN_feed)(target_molar + t dtarget_molar).
        if (molar && (k == 1 || k == 2)) {
            for (std::size_t i = 0; i < molar_targets.size(); ++i) {
                if (!molar_targets[i]) continue;
                const double dmolar = control.size() == extended ? control[target_control(i)] : 0.0;
                const auto index = i < 2 ? n + width + i : input.size() - 1 - (i == 2 && problem.internal_energy_j.has_value());
                input[index] = k == 1 ? feed_total * dmolar + *molar_targets[i] * dfeed : dfeed * dmolar;
            }
        }
        output[k] = geometry.Forward(k, input);
    }
    RowSeries result;
    result.rows.assign(order + 1, std::vector<double>(rows.size(), 0.0));
    result.temperature.assign(order + 1, 0.0);
    result.pressure.assign(order + 1, 0.0);
    if (problem.loading) for (const auto& coefficient : state) result.loading.push_back(coefficient[loading_column()]);
    result.phase.resize(problem.phases.size());
    if (plane) result.standard_minus_plane.assign(components, std::vector<double>(order + 1));
    const std::size_t row_offset = problem.phases.size() * stride;
    const std::size_t temperature_index = primal_size - free_intensive_count;
    result.solid_amount.assign(solids.size(), std::vector<double>(order + 1));
    result.solid_affinity = result.solid_amount;
    for (std::size_t k = 0; k <= order; ++k) {
        if (plane) for (std::size_t i = 0; i < components; ++i)
            result.standard_minus_plane[i][k] = output[k][row_offset + rows.size() + 2 * solids.size() + i];
        for (std::size_t row = 0; row < rows.size(); ++row) result.rows[k][row] = output[k][row_offset + row];
        for (std::size_t s = 0; s < solids.size(); ++s) {
            result.solid_amount[s][k] = output[k][row_offset + rows.size() + 2 * s];
            result.solid_affinity[s][k] = output[k][row_offset + rows.size() + 2 * s + 1];
        }
        result.temperature[k] = k == 0 ? prepared.temperature
            : problem.temperature.free ? state[k][temperature_index] : k == 1 ? control[0] : 0.0;
        result.pressure[k] = k == 0 ? prepared.pressure
            : problem.pressure.free ? state[k][primal_size - 1] : k == 1 ? control[1] : 0.0;
        for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
            auto& series = result.phase[phase];
            const auto begin = output[k].begin() + static_cast<std::ptrdiff_t>(phase * stride);
            series.point.emplace_back(begin, begin + static_cast<std::ptrdiff_t>(width));
            series.amount.push_back(begin[static_cast<std::ptrdiff_t>(width)]);
            series.packing.push_back(begin[static_cast<std::ptrdiff_t>(width + 1)]);
        }
    }
    Coefficients inverse;
    std::vector<double> volume_error;
    if (errors) {
        errors->reference_cause.clear();
        try {
            if (order > 1) throw ReferenceUnavailable("row coefficient error unavailable above first order");
            volume_error.resize(shape.size());
            geometry_errors(*this, prepared, result, state, control, parameters, geometry, inverse, volume_error, *errors);
        } catch (const ReferenceUnavailable& failure) {
            // Missing error-only columns do not invalidate the nominal series.
            errors->reference_cause = failure.what();
            errors->rows.clear();
            errors->solid_affinity.clear();
            errors = nullptr;
        }
    }
    add_source_directions(*this, result, control, plane, inverse, errors);
    for (std::size_t p = 0; p < shape.size(); ++p)
        add_residual_series(*this, prepared, result, output, p, errors, errors ? volume_error[p] : 0.);
    return result;
}

std::vector<double> CompiledSystem::enthalpy_adjoint(const PhasePoint& prepared, const ReferenceCalorics& calorics,
    const std::vector<std::size_t>& parameters, const std::vector<double>& thermal,
    const std::function<std::vector<double>(const std::vector<double>&)>& multipliers) const {
    const auto standard = standard_term(*this, prepared.temperature, prepared.pressure, 2, false, true, parameters);
    auto geometry = record_geometry(*this, prepared, standard);
    const auto base = geometry.Forward(0, controls(*this, prepared));
    if (!all_finite(base)) return {};
    const auto tangent = geometry.Forward(1, thermal);
    if (!all_finite(tangent)) return {};

    using AD = CppAD::AD<double>;
    const std::size_t components = n_feed.size(), width = control_width(), stride = width + 2;
    const std::size_t phase_outputs = stride * problem.phases.size();
    std::vector<AD> y(base.begin(), base.end()), mu(rows.size(), AD(0.0));
    CppAD::Independent(y, mu);
    std::vector<AD> outputs(1 + phase_outputs, AD(0.0));
    for (std::size_t row = 0; row < rows.size(); ++row)
        outputs[0] += mu[row] * y[phase_outputs + row];
    for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
        const std::size_t at = phase * stride;
        const auto& support = problem.phases[phase].support;
        const auto& eos = prepared.derivative[phase];
        const AD T = y[at], V = y[at + 1], N = y[at + width], NR = N * GAS_CONSTANT_J_PER_MOL_K;
        std::vector<AD> x(y.begin() + at + 2, y.begin() + at + 2 + components), dtheta(width - 2 - components);
        for (const auto a : parameters) dtheta[a] = y[at + 2 + components + a] - base[at + 2 + components + a];
        outputs[0] += N * anchored_ideal(calorics, support, x, V, T, T - base[at], AD(0.0), dtheta).enthalpy;
        auto u = outputs.begin() + 1 + at;
        u[0] = -NR * T * T;
        u[1] = -NR * T * V;
        for (std::size_t row = 0; row < rows.size(); ++row) {
            if (rows[row].phase != phase || rows[row].held_column) continue;
            if (rows[row].kind == RowKind::Chemical) u[2 + rows[row].index] += mu[row];
            if (rows[row].kind == RowKind::Pressure) u[1] -= mu[row] * V;
        }
        for (std::size_t i = 0; i < width; ++i) {
            AD gradient = eos.gradient[i];
            for (std::size_t j = 0; j < width; ++j)
                gradient += eos.hessian[i * width + j] * (y[at + j] - base[at + j]);
            outputs[0] += u[i] * gradient;
        }
    }
    CppAD::ADFun<double> enthalpy(y, outputs);
    std::vector<double> weight(outputs.size(), 0.0);
    weight[0] = 1.0;
    const auto lambda = multipliers(geometry.Reverse(1, enthalpy.Reverse(1, weight)));
    if (!all_finite(lambda)) return {};
    enthalpy.new_dynamic(lambda);
    const auto value = enthalpy.Forward(0, base);
    if (!all_finite(value) || !all_finite(enthalpy.Forward(1, tangent))) return {};
    auto reverse = enthalpy.Reverse(2, weight);

    for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
        const std::size_t at = phase * stride;
        const auto& x = prepared.composition[phase];
        const double total = std::accumulate(x.begin(), x.end(), 0.0);
        std::vector<std::size_t> coordinates{0, 1};
        for (const auto i : problem.phases[phase].support) coordinates.push_back(2 + i);
        for (const auto a : parameters) coordinates.push_back(2 + components + a);
        double thermal_norm = 0.0, u_norm = 0.0;
        for (const auto i : coordinates) {
            const double scale = i < 2 ? base[at + i] : i < 2 + components ? total : std::max(1.0, std::abs(base[at + i]));
            thermal_norm = std::max(thermal_norm, std::abs(tangent[at + i]) / scale);
            u_norm = std::max(u_norm, std::abs(value[1 + at + i]) / scale);
        }
        if (u_norm == 0.0 || thermal_norm == 0.0) continue;
        const double alpha = thermal_norm / u_norm;
        std::vector<double> plus(width, 0.0), minus(width, 0.0);
        for (const auto i : coordinates) {
            const double u = alpha * value[1 + at + i];
            plus[i] = tangent[at + i] + u;
            minus[i] = tangent[at + i] - u;
        }
        if (!all_finite(plus) || !all_finite(minus)) return {};
        const auto gradient = [&](const auto& along) {
            return model->repeated_direction_energy_gradient(prepared.temperature, prepared.volume[phase], x, along, coordinates);
        };
        const auto a = gradient(plus), b = gradient(minus);
        if (a.status != PropertyActionStatus::Available || b.status != PropertyActionStatus::Available) return {};
        for (std::size_t i = 0; i < coordinates.size(); ++i)
            reverse[2 * (at + coordinates[i]) + 1] += (a.gradient[i] - b.gradient[i]) / (4.0 * alpha);
    }
    for (std::size_t i = 0; i < reverse.size(); i += 2) std::swap(reverse[i], reverse[i + 1]);
    return geometry.Reverse(2, reverse);
}

std::vector<double> CompiledSystem::constraint_hessian_at(
    const PhasePoint& prepared, const std::vector<double>& constraint_multipliers, bool physical
) const {
    core::CalculationWork::equilibrium_entry();
    if (ideal) {
        if (!constraint_multipliers.empty() && constraint_multipliers.size() != rows.size())
            throw std::invalid_argument("constraint multiplier count");
        return ideal_rows(*this, prepared).Hessian(prepared.point,
            constraint_multipliers.empty() ? std::vector<double>(rows.size(), 0.0) : constraint_multipliers);
    }
    if (feasibility_cell() && !physical) return pinned_hessian(*this, prepared, constraint_multipliers);
    const auto& point = prepared.point;
    const std::size_t n = point.size();
    std::vector<double> result(n * n, 0.0);
    if (constraint_multipliers.empty()) return result;
    std::size_t multiplier = 0;
    for (const auto& row : rows) {
        if (stationarity_row(row.kind)) continue;
        if (multiplier >= constraint_multipliers.size()) {
            throw std::invalid_argument("constraint multiplier count");
        }
        const double weight = constraint_multipliers[multiplier++];
        if (row.kind == RowKind::Volume) continue;
        for (std::size_t phase = 0; phase < problem.phases.size(); ++phase) {
            if (row.kind != RowKind::Moiety && row.phase != phase) continue;
            const auto& spec = problem.phases[phase];
            const auto& layout = prepared.shape[phase];
            const std::size_t amount = *layout.amount;
            for (std::size_t local = 0; local < spec.support.size(); ++local) {
                const std::size_t species = spec.support[local];
                const std::size_t coordinate = layout.x[local];
                const double x = prepared.composition[phase][species];
                const double coefficient = composition_weight(*this, row, species) / (row.kind == RowKind::Moiety ? feed_total : 1.0);
                result[coordinate * n + coordinate] += weight * coefficient * x
                    * (row.kind == RowKind::Moiety ? point[amount] : 1.0);
                if (row.kind == RowKind::Moiety) {
                    result[coordinate * n + amount] += weight * coefficient * x;
                    result[amount * n + coordinate] += weight * coefficient * x;
                }
            }
        }
    }
    if (multiplier != constraint_multipliers.size())
        throw std::invalid_argument("constraint multiplier count");
    return result;
}

}  // namespace epcsaft::equilibrium
