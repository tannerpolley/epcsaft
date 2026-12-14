#include "equilibrium/stoichiometry.hpp"

#include "core/physical_constants.hpp"
#include "core/trace.hpp"
#include "core/linear_error.hpp"
#include "contributions/electrolyte.hpp"
#include "properties/helmholtz_kernels.hpp"

#include <algorithm>
#include <array>
#include <cstring>
#include <cmath>
#include <Eigen/LU>
#include <Eigen/QR>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>

namespace epcsaft::equilibrium {

struct CompiledSystem::CompiledOrigin final {
    EquilibriumProblem request;
    std::vector<double> n_feed, balance, feed_composition, standard_gibbs;
    double feed_total;
    std::vector<std::vector<double>> B;
};

struct CompiledSystem::Declaration final {
    std::shared_ptr<const char> model;
    std::vector<std::string> species;
    CompiledSystem compiled;
};

namespace {

// Structured bindings make an added declaration field require an identity decision.
#define INPUT_FIELDS(Type, ...) auto input_fields(const Type& item) { const auto& [__VA_ARGS__] = item; return std::tie(__VA_ARGS__); }
INPUT_FIELDS(ReactionReference, reference_pressure, source_basis)
INPUT_FIELDS(AmountSpec, kind, fraction)
INPUT_FIELDS(SolidSpec, name, stoichiometry, equilibrium_constant, correlation, reference, molar_volume, amount, calorics,
    pressure_min_pa, pressure_max_pa)
INPUT_FIELDS(NeutralReferenceDeclaration, solvent, molality_ratios, standard_molality, species_reference)
INPUT_FIELDS(CriticalDeclaration, density_guess, mode_guess)
INPUT_FIELDS(AffineLoading, initial, direction, lower, upper, seed, pressure)
INPUT_FIELDS(IdealInterval, lo, hi, include_lo, include_hi, correlation)
INPUT_FIELDS(IdealCorrelation, form, pressure)
INPUT_FIELDS(IdealPolynomial, coefficients, temperature, enthalpy, entropy)
INPUT_FIELDS(IdealDIPPR107, coefficients, temperature, enthalpy, entropy)
INPUT_FIELDS(IdealOscillatorSum, coefficients, temperature, enthalpy, entropy)
INPUT_FIELDS(IdealScaledPolynomial, coefficients, temperature, enthalpy, entropy)
INPUT_FIELDS(IdealShomate, coefficients, enthalpy)
INPUT_FIELDS(IdealNASA7, coefficients)
INPUT_FIELDS(IdealNASA9, coefficients)
#undef INPUT_FIELDS

// Coefficient values move along structural continuations. Fitting may compare a source
// law across disjoint temperature intervals. Cache identity always includes every input bit.
auto law_fields(const ReactionLogPolynomial& law, bool bounds, bool structural) {
    const auto& [a, b, c, d, reference, lower, upper, standard, e, f] = law;
    const auto coefficient = [structural](double v) { return structural ? 0.0 : v; };
    return std::make_tuple(std::cref(standard), coefficient(a), coefficient(b), coefficient(c), coefficient(d),
        coefficient(reference), coefficient(e), coefficient(f), bounds ? coefficient(lower) : 0.0, bounds ? coefficient(upper) : 0.0);
}
auto input_fields(const ReactionLogPolynomial& law) { return law_fields(law, true, false); }

template<class T, class F>
auto optional_fields(const std::optional<T>& value, F fields) {
    return value ? std::optional(fields(*value)) : std::nullopt;
}

auto reaction_fields(const ReactionSpec& r, bool bounds, bool structural) {
    const auto& [name, nu, constant, affinity, law, reference] = r;
    const auto target = [structural](double v) { return structural ? 0.0 : v; };
    return std::make_tuple(std::cref(name), std::cref(nu), optional_fields(constant, target), optional_fields(affinity, target),
        optional_fields(law, [&](const auto& l) { return law_fields(l, bounds, structural); }),
        optional_fields(reference, [](const auto& ref) { return input_fields(ref); }));
}
auto input_fields(const ReactionSpec& r) { return reaction_fields(r, true, false); }

auto input_fields(const PhaseSpec& p) {
    return std::make_tuple(p.kind, std::cref(p.name), std::cref(p.support), p.support_declared, p.declared_composition_guess,
        p.composition_guess.size(), bool(p.packing_guess), std::cref(p.amount));
}
auto input_fields(const SpinodalDeclaration& x) { return std::tuple_cat(input_fields(static_cast<const CriticalDeclaration&>(x)),
    std::tie(x.density_nodes)); }

struct InputEquality final {
    static bool same(double a, double b) { return std::memcmp(&a, &b, sizeof(a)) == 0; }
    static bool same(const std::string& a, const std::string& b) { return a == b; }
    static bool same(const std::shared_ptr<const policy::Tolerance>& a, const std::shared_ptr<const policy::Tolerance>& b) { return a == b; }
    template<class T> static std::enable_if_t<std::is_enum_v<T> || std::is_integral_v<T>, bool> same(T a, T b) { return a == b; }
    template<class T> static auto same(const T& a, const T& b) -> decltype(input_fields(a), bool()) {
        return same(input_fields(a), input_fields(b));
    }
    template<class... T> static bool same(const std::variant<T...>& a, const std::variant<T...>& b) {
        return a.index() == b.index() && std::visit([&](const auto& x) { return same(x, std::get<std::decay_t<decltype(x)>>(b)); }, a);
    }
    template<class T> static bool same(const std::optional<T>& a, const std::optional<T>& b) {
        return bool(a) == bool(b) && (!a || same(*a, *b));
    }
    template<class T> static auto same(const T& a, const T& b) -> decltype(a.begin(), bool()) {
        return std::equal(a.begin(), a.end(), b.begin(), b.end(), [](const auto& x, const auto& y) { return same(x, y); });
    }
    template<class... T> static bool same(const std::tuple<T...>& a, const std::tuple<T...>& b) {
        return same_tuple(a, b, std::index_sequence_for<T...>{});
    }
    template<class T, std::size_t... I> static bool same_tuple(const T& a, const T& b, std::index_sequence<I...>) {
        return (same(std::get<I>(a), std::get<I>(b)) && ...);
    }
};

bool same_declaration(const EquilibriumProblem& a, const EquilibriumProblem& b, bool solved = false) {
    const auto fields = [](const EquilibriumProblem& x) {
        return std::make_tuple(x.phase_calculation, x.topology_declared, x.azeotrope, x.temperature.free, x.temperature.absent,
            x.pressure.free, x.pressure.absent, x.feed.kind, x.feed.values.size(), std::cref(x.feed.solvent),
            x.feed.solvent_mass_kg, x.prescribed_liquid_composition ? x.prescribed_liquid_composition->size() + 1 : 0,
            std::cref(x.reactions), std::cref(x.standard_gibbs_j_per_mol), std::cref(x.source_reference), bool(x.enthalpy_j),
            bool(x.entropy_j_per_k), bool(x.volume_m3), bool(x.internal_energy_j), std::cref(x.spinodal),
            x.critical.has_value(),
            x.envelope ? std::optional(std::tuple(x.envelope->kind, x.envelope->component)) : std::nullopt,
            std::cref(x.loading), x.solver_options.nested_solve, std::cref(x.solver_options.values),
            std::cref(x.solids));
    };
    if (!InputEquality::same(fields(a), fields(b))) return false;
    for (const auto& target : equilibrium_targets)
        if ((a.*target.molar).has_value() != (b.*target.molar).has_value()) return false;
    if (!solved) return InputEquality::same(a.phases, b.phases) && InputEquality::same(a.critical, b.critical)
        && InputEquality::same(a.solver_options.owners, b.solver_options.owners);
    const auto phase_fields = [](const PhaseSpec& p) { return std::tie(p.kind, p.support, p.amount); };
    return std::equal(a.phases.begin(), a.phases.end(), b.phases.begin(), b.phases.end(),
        [&](const PhaseSpec& x, const PhaseSpec& y) { return InputEquality::same(phase_fields(x), phase_fields(y)); });
}

bool same_phase_seed(const PhaseSpec& a, const PhaseSpec& b) {
    return InputEquality::same(std::tie(a.composition_guess, a.packing_guess), std::tie(b.composition_guess, b.packing_guess));
}

bool same_state_values(const EquilibriumProblem& a, const EquilibriumProblem& b, bool solved = false) {
    const auto values = [solved](const EquilibriumProblem& x) {
        return std::make_tuple(solved && x.temperature.free ? 0.0 : x.temperature.value,
            solved && x.pressure.free ? 0.0 : x.pressure.value, std::cref(x.feed.values), std::cref(x.prescribed_liquid_composition),
            x.enthalpy_j, x.entropy_j_per_k, x.volume_m3, x.internal_energy_j, x.envelope ? x.envelope->target : 0.0);
    };
    for (const auto& target : equilibrium_targets)
        if (!InputEquality::same(a.*target.molar, b.*target.molar)) return false;
    return InputEquality::same(values(a), values(b))
        && (solved || std::equal(a.phases.begin(), a.phases.end(), b.phases.begin(), same_phase_seed));
}

}  // namespace

bool same_reaction(const ReactionSpec& x, const ReactionSpec& y, bool compare_temperature_bounds, bool structural) {
    return reaction_fields(x, compare_temperature_bounds, structural) == reaction_fields(y, compare_temperature_bounds, structural);
}

bool same_problem_state(const EquilibriumProblem& a, const EquilibriumProblem& b) {
    return !a.discovery && !b.discovery && same_declaration(a, b) && same_state_values(a, b);
}

bool same_solved_problem(const EquilibriumProblem& a, const EquilibriumProblem& b) {
    return same_declaration(a, b, true) && same_state_values(a, b, true);
}

bool same_stability_options(const StabilityOptions& a, const StabilityOptions& b) {
    const auto fields = [](const StabilityOptions& options) {
        return std::tie(options.mode, options.evaluate_supplied_trials, options.trials, options.declaration_budget,
            options.trial_budget, options.standard_uncertainty_over_rt, options.retry_condensed_refusals, options.plane_value_errors);
    };
    return a.prepared_trials == b.prepared_trials && InputEquality::same(fields(a), fields(b))
        && (!a.trials || std::equal(a.trials->begin(), a.trials->end(), b.trials->begin(), same_phase_seed));
}

std::vector<double> CompiledSystem::optimizer_identity() const {
    const auto& c = *this;
    if (c.ideal) throw std::invalid_argument("ideal optimizer state unavailable");
    const auto& p = c.model->parameters();
    std::vector<double> id;
    const auto append = [&](const auto& values) { id.push_back(values.size()); for (auto v : values) id.push_back(static_cast<double>(v)); };
    append(p.charge_number); append(p.molecular_ion); append(p.molar_mass_kg_per_mol); append(p.site_component);
    append(p.site_multiplicity); append(p.association_active); append(p.sigma_term_component);
    append(p.permittivity_term_component); append(p.permittivity_term_power);
    append(p.form_identity());
    append(std::vector<std::size_t>{p.component_count(), c.primal_size, c.rank, c.charge_row_count, c.mode_count,
                                   c.free_intensive_count, c.pinned_count});
    id.push_back(c.feasibility_cell()); id.push_back(c.log_packing_unbounded()); id.push_back(c.problem.critical.has_value()); id.push_back(c.problem.spinodal.has_value());
    id.push_back(c.problem.envelope ? static_cast<int>(c.problem.envelope->kind) : -1);
    id.push_back(c.problem.envelope ? c.problem.envelope->component : 0);
    for (const auto& phase : c.problem.phases) append(phase.support);
    for (const auto& row : c.rows) { id.push_back(static_cast<int>(row.kind)); id.push_back(row.phase); id.push_back(row.index); }
    return id;
}

void admit_trial_feed(CompiledSystem& compiled) {
    const auto& model = *compiled.model;
    const auto components = model.parameters().component_count();
    const auto& z = model.parameters().charge_number;
    // A neutral feed meets the state rule on its mole fractions; the ions of the excess sign are
    // then scaled so the solved feed carries no charge (formulation.md "Constraints and specification").
    std::vector<double> x_feed = compiled.n_feed;
    const double declared_total = sum(compiled.n_feed);  // resolve_feed admitted a positive finite total
    for (double& value : x_feed) value /= declared_total;
    try {
        model.validate_electroneutrality(x_feed);
    } catch (const std::invalid_argument& error) {
        throw std::invalid_argument(std::string("feed carries net z: ") + error.what());
    }
    double cation = 0.0, anion = 0.0;
    for (std::size_t i = 0; i < components; ++i) (z[i] > 0.0 ? cation : anion) += std::abs(z[i]) * compiled.n_feed[i];
    if (cation != anion && !exact_zero_dot(std::vector<double>(z.begin(), z.end()), compiled.n_feed))
        for (std::size_t i = 0; i < components; ++i)
            if (z[i] != 0.0 && (z[i] > 0.0) == (cation > anion))
                compiled.n_feed[i] *= std::min(cation, anion) / std::max(cation, anion);
    compiled.feed_total = sum(compiled.n_feed);
}

void normalize_trial_feed(CompiledSystem& compiled) {
    compiled.feed_composition = compiled.n_feed;
    for (double& value : compiled.feed_composition) value /= compiled.feed_total;
    compiled.balance = matvec(compiled.B, compiled.n_feed);
}

std::pair<std::vector<double>, double> feed_inventory(const HelmholtzModel& model, const FeedSpec& feed) {
    core::Scope scope("feed_composition");
    CompiledSystem compiled;
    compiled.model = &model;
    compiled.n_feed = resolve_feed(model, feed);
    admit_trial_feed(compiled);
    normalize_trial_feed(compiled);
    return {std::move(compiled.feed_composition), compiled.feed_total};
}

bool CompiledSystem::has_molar_targets() const {
    return std::any_of(molar_targets.begin(), molar_targets.end(), [](const auto& target) { return target.has_value(); });
}

EquilibriumProblem CompiledSystem::declaration() const {
    auto declared = problem;
    for (std::size_t i = 0; i < equilibrium_targets.size(); ++i)
        if (molar_targets[i]) {
            declared.*equilibrium_targets[i].molar = molar_targets[i];
            (declared.*equilibrium_targets[i].extensive).reset();
        }
    if (declared.prescribed_liquid_composition)
        for (auto& phase : declared.phases) phase.amount = AmountSpec::free();
    return declared;
}

void admit_inventory_bound(const InventoryBound& bound) {
    if (bound.status == "infeasible_inventory") throw std::invalid_argument("infeasible_inventory: " + bound.termination);
}

namespace {


void validate_intensive_seed(const FreeValue& value, const char* name) {
    if ((!value.free || !value.absent) && !value.is_positive())
        throw std::invalid_argument(std::string("invalid ") + name + (value.free ? " guess" : ""));
}








// Critical and envelope cells: one condition, neutral, nonreactive, T and P free.
void admit_conditions(const CompiledSystem& compiled) {
    const auto& p = compiled.problem;
    // An azeotrope cell: binary VLE bubble/dew on the full support of its feed (so a positive one), one of T and P free.
    if (p.azeotrope) {
        if (p.critical || p.spinodal || p.envelope || compiled.has_caloric_condition() || p.discovery || compiled.has_ions
            || compiled.has_reaction || p.source_reference || p.temperature.free == p.pressure.free || p.phases.size() != 2
            || compiled.pinned_count != 1 || !(p.phases[0].is_zero_pinned() || p.phases[1].is_zero_pinned())
            || p.phases[0].kind == p.phases[1].kind || compiled.n_feed.size() != 2 || p.phases[0].support.size() != 2
            || p.phases[1].support != p.phases[0].support)
            throw std::invalid_argument("azeotrope cell requires a binary feed, one free and one zero-pinned phase of "
                "opposite kinds on its full support, exactly one of T and P free and no other condition");
        return;
    }
    if (!p.critical && !p.spinodal && !p.envelope) return;
    if ((int(p.critical.has_value()) + int(p.spinodal.has_value()) + int(p.envelope.has_value()) != 1) || compiled.has_caloric_condition() || p.volume_m3 || p.temperature.free == p.spinodal.has_value() || !p.pressure.free
        || p.discovery || compiled.has_ions || compiled.has_reaction || p.source_reference)
        throw std::invalid_argument("critical and envelope cells require one neutral nonreactive condition with free T and P");
    const auto& support = p.phases[0].support;
    if (compiled.mode_count || p.critical || p.spinodal) {
        const auto& c = compiled.mode_seed();
        if (p.phases.size() != 1 || !p.phases[0].is_free() || support.size() != compiled.n_feed.size()
            || !(std::isfinite(c.density_guess_mol_per_m3) && c.density_guess_mol_per_m3 > 0.0)
            || (!c.mode_guess.empty() && c.mode_guess.size() != support.size())
            || std::any_of(compiled.feed_composition.begin(), compiled.feed_composition.end(), [](double z) { return !(z > 0.0); }))
            throw std::invalid_argument("critical cell requires one free phase on a positive full support and a density seed");
        if (p.spinodal) {
            if (support.size() < 2) throw std::invalid_argument("diffusive spinodal requires a mixture");
            const auto& nodes = p.spinodal->density_nodes;
            if (nodes.size() < 2 || !std::is_sorted(nodes.begin(), nodes.end())
                || std::adjacent_find(nodes.begin(), nodes.end()) != nodes.end()
                || !std::all_of(nodes.begin(), nodes.end(), [](double r) { return std::isfinite(r) && r > 0; }))
                throw std::invalid_argument("spinodal requires strictly increasing positive density nodes");
        }
        return;
    }
    const auto& e = *p.envelope;
    if (p.phases.size() != 2 || compiled.pinned_count != 1 || !std::isfinite(e.target) || p.phases[1].support != support
        || std::none_of(p.phases.begin(), p.phases.end(), [](const PhaseSpec& phase) { return phase.is_zero_pinned(); })
        || (e.kind == EnvelopeCoordinate::LogK && std::find(support.begin(), support.end(), e.component) == support.end()))
        throw std::invalid_argument("envelope requires a free feed phase and a zero-pinned incipient phase on one support");
}



// Reaction-aware feed-relative pin admission: individual [0, 1] domain always; the sum
// rules only when the declared reaction space conserves total moles.
void admit_pins(CompiledSystem& compiled) {
    double pin_sum = 0.0;
    std::size_t pinned = 0;
    for (const auto& phase : compiled.problem.phases) {
        if (phase.amount.kind != AmountKind::Pinned) continue;
        const double fraction = phase.amount.fraction;
        if (!std::isfinite(fraction) || fraction < 0.0 || fraction > 1.0) {
            throw std::invalid_argument("invalid pinned phase fraction in phase " + phase.name);
        }
        pin_sum += fraction;
        ++pinned;
    }
    compiled.pinned_count = pinned;
    if (!compiled.conserves_total_moles || pinned == 0) return;
    const double tolerance = policy::COMPOSITION_SUM_TOLERANCE.value;
    if (pin_sum - 1.0 > tolerance) {
        throw std::invalid_argument("pinned phase fractions exceed one: S_pin="
                                    + core::optional_number(pin_sum));
    }
    if (pinned == compiled.problem.phases.size() && std::abs(pin_sum - 1.0) > tolerance) {
        throw std::invalid_argument("all-pinned phase fractions must sum to one: S_pin="
                                    + core::optional_number(pin_sum));
    }
}

// A present solid's row uses ln K^rho_s(T, P0) from solid_log_k, so the pressure slope of g_s is V_s alone. Fixed T and
// P exclude PH/PS, critical, envelope, azeotrope and pinned cells.
void admit_solids(CompiledSystem& compiled, const std::vector<bool>& covered) {
    const auto& p = compiled.problem;
    if (p.solids.empty()) return;
    for (const auto& solid : p.solids) {
        const auto refuse = [&](const std::string& cause) { return std::invalid_argument("solid " + solid.name + ": " + cause); };
        for (std::size_t i = 0; i < std::min(solid.stoichiometry.size(), covered.size()); ++i)
            if (solid.stoichiometry[i] != 0.0 && !covered[i]) throw refuse("species " + std::to_string(i) + " has no phase support");
        if (solid.amount.kind == AmountKind::Pinned && solid.amount.fraction != 0.0) throw refuse("amount must be Free or Pinned(0)");
    }
    ReferenceJets jets;
    jets.temperature_order = 1;
    const auto laws = solid_log_k(*compiled.model, p.temperature.value, p.pressure.value, p.source_reference, p.solids, jets);
    for (std::size_t s = 0; s < p.solids.size(); ++s) {
        const auto& law = laws[s];
        CompiledSolid item{compiled.solids[s].column, matvec(compiled.B, p.solids[s].stoichiometry),
                           law.ln_k + law.scale + *law.reference.partial(), std::nullopt, false, std::nullopt};
        // A scalar K carries no temperature law: its T actions are refused.
        if (law.slope && law.reference.partial(1))
            item.log_k_slope = *law.slope + *law.reference.partial(1);
        item.reference = law.reference;
        compiled.solids[s] = std::move(item);
    }
}

}  // namespace


CompiledSystem finish_compilation(CompiledSystem compiled) {
    const auto point = compiled.generic_point();
    if (compiled.ideal) {
        const auto info = inspect_sensitivity(compiled, point);
        compiled.last_rank = core::NumericalRank{"canonical", compiled.primal_size, info.rank, info.threshold};
        compiled.jacobian_rank = info.rank;
        compiled.generic_nullity = compiled.primal_size - info.rank;
        compiled.feasible = info.nonsingular;
        return compiled;
    }
    const bool state_only = !compiled.problem.loading
        && std::none_of(compiled.rows.begin(), compiled.rows.end(), [](const auto& row) { return condition_row(row.kind); });
    const auto prepared = compiled.prepare_values(point, state_only, nullptr, std::nullopt, {}, false, false,
        state_only && !compiled.problem.temperature.free);
    if (!compiled.problem.temperature.free && !compiled.problem.pressure.free) compiled.fixed_standard = prepared.standard;
    const auto jacobian = compiled.jacobian_at(prepared);
    Eigen::MatrixXd matrix = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(
        jacobian.data(), static_cast<Eigen::Index>(compiled.rows.size()), static_cast<Eigen::Index>(point.size()));
    for (Eigen::Index column = 0; column < matrix.cols(); ++column) {
        const double norm = matrix.col(column).cwiseAbs().maxCoeff();
        if (norm > 0.0) matrix.col(column) /= norm;
    }
    compiled.last_rank = core::numerical_rank(matrix.fullPivLu(), "column_scaled");
    compiled.last_rank->observation.point_kind = "generic_point";
    compiled.jacobian_rank = compiled.last_rank->rank;
    compiled.generic_nullity = point.size() - compiled.jacobian_rank;  // the rank is at most the column count
    compiled.feasible = compiled.generic_nullity == 0;
    compiled.origin_ = std::make_shared<const CompiledSystem::CompiledOrigin>(CompiledSystem::CompiledOrigin{
        compiled.declaration(), compiled.n_feed, compiled.balance, compiled.feed_composition, compiled.standard_gibbs, compiled.feed_total, compiled.B});
    return compiled;
}

static void omit_redundant_charge_balance(CompiledSystem& compiled, const std::vector<int>& z) {
    for (const auto& phase : compiled.problem.phases)
        if (!phase.is_zero_pinned() && std::any_of(phase.support.begin(), phase.support.end(),
            [&](std::size_t i) { return z[i] != 0; })) return;
    const std::vector<double> charge(z.begin(), z.end());
    if (!exact_zero_dot(charge, compiled.n_feed)) return;
    const Eigen::Map<const Eigen::VectorXd> target(charge.data(), charge.size());
    Eigen::MatrixXd basis(z.size(), compiled.rank);
    for (std::size_t k = 0; k < compiled.rank; ++k)
        basis.col(k) = Eigen::Map<const Eigen::VectorXd>(compiled.B[k].data(), charge.size());
    const Eigen::VectorXd coefficients = basis.fullPivLu().solve(target);
    if (!(basis * coefficients).isApprox(target)) return;
    Eigen::Index omitted;
    coefficients.cwiseAbs().maxCoeff(&omitted);
    // Removing the inventory row also fixes its multiplier to zero.
    compiled.B.erase(compiled.B.begin() + omitted);
    compiled.balance.erase(compiled.balance.begin() + omitted);
    --compiled.rank;
    compiled.inventory_restrictions.push_back(charge);
}

// Lay out the admitted declaration once. Inventory certificates and model-specific
// admission precede this step; they determine the supports and balance basis it receives.
static void build_layout(CompiledSystem& c, const CompiledSystem* prepared = nullptr, bool trial = false) {
    c.solids.resize(c.problem.solids.size());
    if (prepared) {
        c.rows = prepared->rows;
        c.shape = prepared->shape;
        c.charge_row = prepared->charge_row;
        c.charge_row_count = prepared->charge_row_count;
        c.log_charge_rows = prepared->log_charge_rows;
        c.primal_size = prepared->primal_size;
        c.mode_count = prepared->mode_count;
        for (std::size_t s = 0; s < c.solids.size(); ++s) c.solids[s].column = prepared->solids[s].column;
        return;
    }
    const auto& p = c.problem;
    const auto add = [&](RowKind kind, std::size_t phase = 0, std::size_t index = 0) {
        c.rows.push_back({kind, phase, index});
    };
    if (c.ideal) {
        c.primal_size = p.phases.front().support.size();
        for (std::size_t r = 0; r < p.reactions.size(); ++r)
            add(c.ideal->activity_basis == "molarity" ? RowKind::ReactionMolarity : RowKind::ReactionMassAction, 0, r);
    } else {
        const auto& z = c.model->parameters().charge_number;
        c.charge_row.resize(p.phases.size());
        for (std::size_t phase = 0; phase < p.phases.size(); ++phase) {
            const auto& spec = p.phases[phase];
            auto& layout = c.shape.emplace_back();
            for (auto i : spec.support) {
                layout.x.push_back(c.primal_size++);
                add(RowKind::Chemical, phase, i);
            }
            if (spec.is_free()) layout.amount = c.primal_size++;
            layout.volume = c.primal_size++;
            add(RowKind::Pressure, phase);
        }
        bool omitted = false;
        for (std::size_t phase = 0; phase < p.phases.size(); ++phase) {
            const auto& spec = p.phases[phase];
            if (std::none_of(spec.support.begin(), spec.support.end(), [&](auto i) { return z[i] != 0; })) continue;
            if (!omitted && !spec.is_zero_pinned()) {
                if (!trial && spec.kind == PhaseKind::Vapor)
                    throw std::invalid_argument("charged vapor cannot be the omitted-charge phase");
                omitted = true;
            } else {
                if (spec.kind == PhaseKind::Vapor) c.log_charge_rows.emplace_back(c.rows.size(), phase);
                c.charge_row[phase] = c.charge_row_count++;
                add(RowKind::Electro, phase);
            }
        }
    }
    if (p.prescribed_liquid_composition) {
        add(RowKind::Normalization, 1);
        for (std::size_t i = 0; i < p.phases.front().support.size(); ++i) add(RowKind::PrescribedComposition, 0, i);
    } else {
        for (std::size_t k = p.azeotrope ? c.rank - 1 : 0; k < c.rank; ++k) {
            if (trial && p.phases.front().kind == PhaseKind::Vapor && c.has_ions && k == 1)
                c.log_charge_rows.emplace_back(c.rows.size(), 0);
            add(RowKind::Moiety, 0, k);
        }
        if (c.ideal) return;
        for (std::size_t phase = 0; phase < p.phases.size(); ++phase) add(RowKind::Normalization, phase);
        for (std::size_t s = 0; s < c.solids.size(); ++s) if (p.solids[s].amount.kind == AmountKind::Free) {
            c.solids[s].column = c.primal_size++;
            add(RowKind::SolidAffinity, 0, s);
        }
        if (p.volume_m3) add(RowKind::Volume);
        if (p.enthalpy_j) add(RowKind::Enthalpy);
        if (p.entropy_j_per_k) add(RowKind::Entropy);
        if (p.internal_energy_j) add(RowKind::InternalEnergy);
        if (p.critical || p.spinodal) {
            c.mode_count = c.component_count();
            for (std::size_t i = 0; i < c.mode_count; ++i) add(p.spinodal ? RowKind::SpinodalMode : RowKind::CriticalMode, 0, i);
            add(p.spinodal ? RowKind::SpinodalNormalization : RowKind::CriticalNormalization, 0, c.mode_count);
            if (p.critical) add(RowKind::CriticalCubic, 0, c.mode_count + 1);
        }
        if (p.envelope) add(RowKind::EnvelopeCondition);
        for (std::size_t i = 0; p.azeotrope && i + 1 < c.component_count(); ++i) add(RowKind::AzeotropeCondition, 0, i);
        if (p.loading) add(RowKind::SaturationPressure);
    }
    c.primal_size += c.mode_count + c.free_intensive_count + p.loading.has_value();
}

static CompiledSystem compile_prescribed_liquid(const HelmholtzModel& model, const EquilibriumProblem& request,
                                                const CompiledSystem* prepared = nullptr) {
    if (model.parameters().ideal_gas || !request.topology_declared || request.phases.size() != 2
        || request.temperature.free || !request.pressure.free || !request.feed.values.empty()
        || !request.feed.solvent.empty() || request.discovery || !request.reactions.empty() || !request.solids.empty()
        || request.source_reference || request.enthalpy_j || request.entropy_j_per_k || request.internal_energy_j
        || request.volume_m3 || has_molar_targets(request) || request.spinodal || request.critical || request.envelope || request.loading || request.azeotrope)
        throw std::invalid_argument("prescribed composition requires two nonreacting liquids at fixed T and free P without a feed");
    validate_intensive_seed(request.temperature, "temperature");
    validate_intensive_seed(request.pressure, "pressure");
    const auto& x = *request.prescribed_liquid_composition;
    model.validate_electroneutrality(x);
    const auto& z = model.parameters().charge_number;
    std::vector<std::size_t> support;
    for (std::size_t i = 0; i < x.size(); ++i) if (x[i] > 0) {
        support.push_back(i);
    }
    const auto sign_present = [&](bool positive) {
        return std::any_of(support.begin(), support.end(), [&](auto i) { return positive ? z[i] > 0 : z[i] < 0; });
    };
    if (!sign_present(true) || !sign_present(false))
        throw std::invalid_argument("prescribed liquid support must include ions of both signs");
    if (prepared && support != prepared->declared_supports.front()) return compile_problem(model, request);
    CompiledSystem compiled(model, request);
    compiled.phase_calculation = request.phase_calculation;
    compiled.problem.solver_options = request.solver_options.resolved(model.solver_options());
    compiled.declared_supports.resize(2, support);
    for (auto& phase : compiled.problem.phases) {
        if (phase.kind != PhaseKind::Liquid || !phase.is_free() || phase.packing_guess
            || ((phase.support_declared || !phase.support.empty()) && phase.support != support))
            throw std::invalid_argument("prescribed liquid requires two liquid phases with one common model-order support and no amount or packing pins");
        phase.support = support;
        phase.support_declared = true;
        phase.amount = {AmountKind::Pinned, 1.0};
    }
    auto& a = compiled.problem.phases[0];
    auto& b = compiled.problem.phases[1];
    a.composition_guess.clear();
    for (auto i : support) a.composition_guess.push_back(x[i]);
    if (b.composition_guess.size() == x.size() && support.size() != x.size()) {
        const auto full_guess = std::move(b.composition_guess);
        b.composition_guess.clear();
        for (std::size_t i = 0; i < x.size(); ++i) {
            if (x[i] > 0) b.composition_guess.push_back(full_guess[i]);
            else if (full_guess[i] != 0) throw std::invalid_argument("conjugate guess has nonzero fraction outside the common support");
        }
    }
    if (b.composition_guess.size() != support.size()
        || std::any_of(b.composition_guess.begin(), b.composition_guess.end(), [](double y) { return !(y > 0); }))
        throw std::invalid_argument("prescribed liquid requires a positive conjugate composition guess on its support");
    std::vector<double> guess(x.size());
    for (std::size_t j = 0; j < support.size(); ++j) guess[support[j]] = b.composition_guess[j];
    model.validate_electroneutrality(guess);
    // The feasibility driver uses a unit molar evaluation basis, with no inventory.
    compiled.feed_total = 1.0;
    compiled.has_ions = true;
    compiled.pinned_count = 2;
    compiled.free_intensive_count = 1;
    compiled.rank = support.size();
    if (prepared) compiled.B = prepared->B;
    else {
        compiled.B.assign(compiled.rank, std::vector<double>(x.size()));
        for (std::size_t i = 0; i < support.size(); ++i) compiled.B[i][support[i]] = 1;
    }
    build_layout(compiled, prepared);
    return finish_compilation(std::move(compiled));
}

bool admit_phase_supports(const std::vector<PhaseSpec>& phases, const std::vector<int>& z,
    const std::vector<bool>& required, std::vector<bool>& covered) {
    bool has_ions = false;
    for (const auto& phase : phases) {
        if (phase.support.empty()) throw std::invalid_argument("empty support in phase " + phase.name);
        for (const std::size_t index : phase.support) covered[index] = true;
        const bool positive = std::any_of(phase.support.begin(), phase.support.end(), [&](std::size_t i) { return z[i] > 0; });
        const bool negative = std::any_of(phase.support.begin(), phase.support.end(), [&](std::size_t i) { return z[i] < 0; });
        has_ions = has_ions || positive || negative;
        if (positive != negative) throw std::invalid_argument("support z sign in phase " + phase.name);
    }
    for (std::size_t i = 0; i < required.size(); ++i) {
        if (!covered[i] && required[i]) {
            throw std::invalid_argument("species " + std::to_string(i) + " has no support");
        }
    }
    return has_ions;
}

static CompiledSystem compile_with_basis(
    const HelmholtzModel& model, const EquilibriumProblem& request,
    const std::vector<std::vector<double>>* trial_basis, const CompiledSystem* prepared = nullptr,
    bool reaction_relaxed_split = false
) {
    if (request.volume_m3 || request.volume_m3_per_mol || request.internal_energy_j || request.internal_energy_j_per_mol)
        for (std::size_t i = 0; i < request.reactions.size(); ++i)
            if (request.reactions[i].reference && !request.reactions[i].reference->reference_pressure_pa)
                throw std::invalid_argument("system-pressure reaction reference with a volume or internal-energy specification: "
                    + reaction_name(request.reactions[i], i));
    if (model.parameters().ideal_gas && (request.phases.size() != 1 || request.phases[0].kind != PhaseKind::Vapor
        || (!request.reactions.empty() && (request.temperature.free || request.pressure.free || request.volume_m3
            || request.enthalpy_j || request.entropy_j_per_k || request.internal_energy_j || has_molar_targets(request)))
        || !request.solids.empty() || request.discovery || request.source_reference || request.critical || request.spinodal || request.envelope
        || request.azeotrope || request.has_reaction_reference() || request.phases[0].packing_guess))
        throw std::invalid_argument("ideal-gas equilibrium requires one declared vapor, with fixed T/P for reacting cases; phase searches deferred");
    if (std::any_of(request.reactions.begin(), request.reactions.end(), [](const auto& r) { return r.uses_species_thermochemistry(); })
        && (request.temperature.free || request.pressure.free || request.enthalpy_j || request.entropy_j_per_k || request.internal_energy_j || request.volume_m3 || has_molar_targets(request)
            || !request.solids.empty() || request.source_reference || request.has_reaction_reference()))
        throw std::invalid_argument("species-derived targets require ordinary fixed T/P; calorics and source-reference transfer deferred");
    if (!request.topology_declared) {
        throw std::invalid_argument("phase count unknown; declare phases");
    }
    if (request.phases.empty()) throw std::invalid_argument("no phases declared");
    validate_intensive_seed(request.temperature, "temperature");
    validate_intensive_seed(request.pressure, "pressure");
    const std::size_t components = model.parameters().component_count();
    CompiledSystem compiled(model, request);
    compiled.reaction_relaxed_split = reaction_relaxed_split;
    compiled.phase_calculation = request.phase_calculation;
    compiled.problem.solver_options = request.solver_options.resolved(model.solver_options());
    compiled.n_feed = resolve_feed(model, request.feed);
    compiled.has_reaction = !request.reactions.empty();
    const auto& z = model.parameters().charge_number;
    admit_trial_feed(compiled);
    for (std::size_t row = 0; row < request.reactions.size(); ++row) {
        const auto& nu = request.reactions[row].stoichiometry;
        if (nu.size() != components) throw std::invalid_argument("stoichiometry size");
        // The charge defect is judged against the stoichiometric scale ||nu||_1.
        const double total = std::inner_product(nu.begin(), nu.end(), z.begin(), 0.0);
        const double scale = std::accumulate(nu.begin(), nu.end(), 0.0, [](double sum, double v) { return sum + std::abs(v); });
        if (std::abs(total) > std::sqrt(std::numeric_limits<double>::epsilon()) * std::max(1.0, scale)) {
            throw std::invalid_argument("reaction " + reaction_name(request.reactions[row], row)
                                        + " violates z");
        }
    }
    // Supports are admitted before any reference calculation; an omitted support keeps its
    // full declared width for supplied guesses and starts.
    std::vector<std::size_t> all(components);
    std::iota(all.begin(), all.end(), 0);
    const bool reuse_support = prepared && prepared->removed_species.empty();
    for (auto& phase : compiled.problem.phases) {
        const bool omitted = phase.support.empty() && !phase.support_declared;
        phase.support = reuse_support ? prepared->problem.phases[compiled.declared_supports.size()].support
                                     : resolve_support(phase, all, z, &model.parameters());
        compiled.declared_supports.push_back(omitted ? all : phase.support);
        if (omitted && phase.composition_guess.size() == components) restrict_composition_guess(phase, all);
    }
    compiled.B = trial_basis ? *trial_basis : reuse_support && request.reactions.empty() ? prepared->B
        : balance_basis(components, request.reactions, &compiled);
    // An azeotrope cell's B' = T B makes the last row the total amount, the only balance row it keeps.
    if (request.azeotrope && request.reactions.empty()) compiled.B.back().assign(components, 1.0);
    compiled.rank = compiled.B.size();
    compiled.conserves_total_moles = conserves_total_moles(compiled.B);
    for (std::size_t i = 0; i < equilibrium_targets.size(); ++i) {
        const auto& target = equilibrium_targets[i];
        auto& molar = compiled.problem.*target.molar;
        auto& extensive = compiled.problem.*target.extensive;
        if (!molar) continue;
        if (extensive) throw std::invalid_argument("a target cannot be both extensive and molar");
        if (!compiled.conserves_total_moles)
            throw std::invalid_argument("molar targets require a declaration that conserves total moles");
        extensive = compiled.feed_total * *molar;
        if (!std::isfinite(*extensive)) throw std::invalid_argument("nonfinite molar target after feed scaling");
        compiled.molar_targets[i] = std::exchange(molar, std::nullopt);
    }
    if (compiled.problem.volume_m3 && request.pressure.absent && *compiled.problem.volume_m3 > 0.0)
        compiled.problem.pressure = FreeValue::variable(compiled.feed_total * GAS_CONSTANT_J_PER_MOL_K * compiled.seed_temperature() / *compiled.problem.volume_m3);
    const double temperature_guess = compiled.seed_temperature();
    const double pressure_guess = compiled.seed_pressure();
    if (request.temperature.free)
        if (const auto row = thermal_reference_missing(temperature_guess, request.reactions, request.standard_gibbs_j_per_mol, model.thermochemistry() ? &*model.thermochemistry() : nullptr))
            throw std::invalid_argument("temperature-dependent standard state required for reaction "
                                        + reaction_name(request.reactions[*row], *row));
    normalize_trial_feed(compiled);
    std::vector<bool> covered(components, false);
    const auto participant = reaction_participants(components, request.reactions);
    std::vector<std::size_t> indices;
    for (const auto& phase : compiled.problem.phases) indices.insert(indices.end(), phase.support.begin(), phase.support.end());
    if (!trial_basis) for (auto i : all) if (participant[i]) indices.push_back(i);
    std::sort(indices.begin(), indices.end());
    indices.erase(std::unique(indices.begin(), indices.end()), indices.end());
    // With B = I the rows fix y = n_feed/N_feed, so u_i/N_feed is the feed fraction without a program. A fed
    // species whose box 1e-2 u_i/N_feed would fall below 1e-8 keeps HiGHS, so no box changes (#646).
    bool feed_point = !trial_basis && request.reactions.empty() && !request.azeotrope;
    for (const std::size_t i : all)
        feed_point = feed_point && (compiled.n_feed[i] == 0.0 || (std::count(indices.begin(), indices.end(), i)
            && policy::EQUILIBRIUM_BOX_INVENTORY_FRACTION.value * compiled.feed_composition[i] >= policy::EQUILIBRIUM_COMPOSITION_BOX.value));
    // A trial with one positive balance row attains each species maximum by putting the
    // entire inventory in that species. This is the same LP as inventory_bounds with one equality.
    const bool single_balance = trial_basis && compiled.rank == 1 && compiled.balance.front() > 0.0
        && std::all_of(indices.begin(), indices.end(), [&](auto i) { return compiled.B.front()[i] > 0.0; });

    compiled.inventory_upper_bounds = feed_point ? compiled.feed_composition : std::vector<double>(components, 1.0);
    if (single_balance) for (const auto i : indices)
        compiled.inventory_upper_bounds[i] = (compiled.balance.front() / compiled.feed_total) / compiled.B.front()[i];
    std::vector<bool> absent(components, false);
    const auto certify = [&](std::vector<double> candidate, std::optional<std::size_t> species = std::nullopt) {
        candidate = reconstruct_conserved_functional(std::move(candidate), request.reactions);
        if (candidate.empty() || !std::all_of(candidate.begin(), candidate.end(), [](double v) { return v >= 0.0; })
            || !exact_zero_dot(candidate, compiled.n_feed)) return;
        if (species) absent[*species] = absent[*species] || candidate[*species] > 0.0;
        else for (auto i : all) if (candidate[i] > 0.0) absent[i] = true;
    };
    if (!feed_point && !single_balance) {
        auto inventory = compiled;
        auto& support = inventory.problem.phases.front().support;
        if (!trial_basis) for (auto i : all)
            if (participant[i] && std::find(support.begin(), support.end(), i) == support.end()) support.push_back(i);
        for (const auto& bound : inventory_bounds(inventory, indices, false, 0.0)) {
            admit_inventory_bound(bound);
            if (bound.status != "optimal") continue;
            compiled.inventory_upper_bounds[bound.species] = *bound.feed_normalized_amount;
            if (!trial_basis && *bound.maximum == 0.0 && !bound.conserved_functional.empty())
                certify(bound.conserved_functional, bound.species);
        }
    }
    if (!trial_basis) {
        for (const auto& row : compiled.B) certify(row);
        for (auto i : all) if (absent[i]) compiled.removed_species.push_back(i);
    }
    if (!trial_basis && !request.temperature.free && !request.pressure.free) {
        for (const auto i : compiled.removed_species) {
            if (compiled.n_feed[i] != 0.0 || participant[i]) continue;
            std::optional<std::size_t> destination;
            for (std::size_t p = 0; p < compiled.problem.phases.size(); ++p) {
                const auto& phase = compiled.problem.phases[p];
                if (phase.is_zero_pinned() || std::find(phase.support.begin(), phase.support.end(), i) == phase.support.end()) continue;
                if (destination) {
                    destination.reset();
                    break;
                }
                destination = p;
            }
            if (destination) compiled.conserved_traces.emplace_back(i, *destination);
        }
    }
    for (auto& phase : compiled.problem.phases) {
        phase.support_declared = true;
        const auto support_before = phase.support;
        phase.support.erase(std::remove_if(
            phase.support.begin(), phase.support.end(), [&](std::size_t index) {
                return absent[index] || (compiled.n_feed[index] == 0.0 && !participant[index]);
            }), phase.support.end());
        if (phase.is_zero_pinned()) {
            const auto removed = std::find_if(support_before.begin(), support_before.end(),
                [&](std::size_t index) { return absent[index]; });
            if (removed != support_before.end()) {
                std::string reason;
                if (phase.support.empty()) reason = "empty effective support";
                else if (std::any_of(phase.support.begin(), phase.support.end(),
                    [&](std::size_t index) { return z[index] != 0; }))
                    reason = "effective incipient support must contain only uncharged species";
                else if (request.phases.size() != 2 || request.phases[0].kind == request.phases[1].kind)
                    reason = "requires exactly two phases of opposite liquid/vapor kinds";
                else if (request.temperature.free || !request.temperature.is_positive() || !request.pressure.free)
                    reason = "requires fixed positive T and free P";
                else if (std::count_if(request.phases.begin(), request.phases.end(),
                    [](const PhaseSpec& item) { return item.is_free(); }) != 1)
                    reason = "requires one zero pin and one free amount";
                if (!reason.empty()) throw std::invalid_argument("zero_inventory_incipient_support: component "
                    + std::to_string(*removed) + " in phase " + phase.name + ": " + reason);
            }
        }
        restrict_composition_guess(phase, support_before);
        for (const std::size_t index : support_before) {
            if (std::find(phase.support.begin(), phase.support.end(), index) == phase.support.end()
                && std::find(compiled.removed_species.begin(), compiled.removed_species.end(), index)
                    == compiled.removed_species.end()) {
                compiled.removed_species.push_back(index);
            }
        }
    }
    auto required = participant;
    for (auto i : all) required[i] = !absent[i] && (compiled.n_feed[i] != 0.0 || participant[i]);
    compiled.has_ions = admit_phase_supports(compiled.problem.phases, z, required, covered);
    if (!trial_basis && !compiled.removed_species.empty()) restrict_inventory_balances(compiled, covered);
    if (!trial_basis && compiled.has_reaction && compiled.has_ions && compiled.rank && request.solids.empty())
        omit_redundant_charge_balance(compiled, z);
    const auto same_support = [](const auto& a, const auto& b) { return a.support == b.support; };
    if (prepared && (compiled.rank != prepared->rank || !std::equal(compiled.problem.phases.begin(), compiled.problem.phases.end(), prepared->problem.phases.begin(), same_support)))
        return compile_problem(model, request);
    admit_pins(compiled);
    if (!request.solids.empty() && (request.temperature.free || request.pressure.free))
        throw std::invalid_argument("solids require fixed T and P");
    const auto& phases = compiled.problem.phases;
    const auto& p = compiled.problem;
    compiled.free_intensive_count = p.temperature.free + p.pressure.free;
    const bool h = p.enthalpy_j.has_value(), s = p.entropy_j_per_k.has_value();
    const bool v = p.volume_m3.has_value(), u = p.internal_energy_j.has_value();
    const std::size_t target_count = h + s + v + u;
    const bool isochoric = compiled.isochoric_cell();
    compiled.flash_pair = (target_count == 1 && compiled.free_intensive_count == 1
            && ((v && !isochoric) || u || ((h || s) && p.pressure.free)))
        || (target_count == 2 && h && s && compiled.free_intensive_count == 2);
    if (model.parameters().ideal_gas && !compiled.flash_pair && (compiled.free_intensive_count || target_count))
        throw std::invalid_argument("ideal-gas equilibrium requires fixed T/P or an admitted neutral flash pair");
    if (target_count) {
        const bool ph_ps = target_count == 1 && (h || s) && p.temperature.free && !p.pressure.free;
        const bool tv_uv = isochoric && target_count == 1 + std::size_t(u) && p.temperature.free == u;
        if (u && p.temperature.free && p.pressure.free && !v)
            throw std::invalid_argument("UV requires volume with internal energy when both T and P are free");
        if ((!ph_ps && !tv_uv && !compiled.flash_pair) || compiled.pinned_count || p.discovery
            || p.loading || p.critical || p.spinodal || p.envelope || p.azeotrope)
            throw std::invalid_argument("unsupported flash specification: declare free phase amounts and an admitted T/P, "
                "volume, enthalpy, entropy or internal-energy pair");
        if (!ph_ps && (compiled.has_reaction || p.source_reference || !p.solids.empty()
            || std::any_of(z.begin(), z.end(), [](int charge) { return charge != 0; })))
            throw std::invalid_argument("volume and new caloric pairs require declared neutral nonreacting free phases");
        if (compiled.flash_pair && ((p.temperature.free && !request.temperature.is_positive())
            || (p.pressure.free && !request.pressure.is_positive())))
            throw std::invalid_argument("flash specification requires an explicit guess for each free temperature or pressure");
        if (v && (!std::isfinite(*p.volume_m3) || *p.volume_m3 <= 0.0))
            throw std::invalid_argument("volume specification requires positive finite total volume");
        if (isochoric && u && phases.size() > 2)
            throw std::invalid_argument("UV requires volume and one or two declared phases");
    }
    admit_conditions(compiled);
    // Scalar conditions e: a caloric row, two net critical equations or an envelope row.
    const auto condition_count = target_count
        + 2 * request.critical.has_value() + request.spinodal.has_value() + request.envelope.has_value();
    if (compiled.free_intensive_count != compiled.pinned_count + condition_count) {
        if (compiled.free_intensive_count < compiled.pinned_count)  // so at least one phase is pinned
            throw std::invalid_argument("pinned phase " + std::find_if(phases.begin(), phases.end(), [](const auto& phase) { return phase.is_pinned(); })->name
                                        + " requires a free T or P");
        throw std::invalid_argument(
            "free temperature or pressure requires a pinned phase amount"
        );
    }
    if (compiled.problem.phases.size() - compiled.pinned_count > compiled.rank + target_count) {
        const auto cause = "phase count exceeds balance rank for phase "
            + compiled.problem.phases.back().name + "; pin a phase or free T or P";
        if (reaction_relaxed_split) throw std::domain_error(cause);
        throw std::invalid_argument(cause);
    }
    build_layout(compiled, prepared, trial_basis != nullptr);
    const auto central_reactions = central_reference_reactions(
        model, request, temperature_guess, pressure_guess, compiled.reference_diagnostics, {});
    // central_reference_reactions refuses supplied standard Gibbs with a source reference.
    compiled.standard_gibbs = standard_state_series(temperature_guess, components, central_reactions, request.standard_gibbs_j_per_mol, 0, model.thermochemistry() ? &*model.thermochemistry() : nullptr, nullptr, &compiled).front();
    admit_solids(compiled, covered);
    auto& traces = compiled.conserved_traces;
    traces.erase(std::remove_if(traces.begin(), traces.end(), [&](const auto& trace) {
        return std::any_of(request.solids.begin(), request.solids.end(),
            [&](const auto& solid) { return solid.stoichiometry[trace.first] != 0.0; });
    }), traces.end());
    if (request.loading) {
        const auto& a = *request.loading;
        if (request.temperature.free || !request.pressure.free || !request.solids.empty() || request.critical
            || request.spinodal || request.envelope || request.azeotrope || compiled.has_caloric_condition()
            || request.feed.kind != FeedKind::Amounts || a.initial.size() != components || a.direction.size() != components)
            throw std::invalid_argument("affine saturation loading needs fixed temperature, free pressure, an amounts feed, "
                "no solid or special-point condition, and initial and direction with one entry per component");
        if (compiled.pinned_count != 1 || request.phases.size() != 2
            || std::count_if(request.phases.begin(), request.phases.end(), [](const auto& p) { return p.is_zero_pinned() && p.kind == PhaseKind::Vapor; }) != 1
            || std::count_if(request.phases.begin(), request.phases.end(), [](const auto& p) { return p.is_free() && p.kind == PhaseKind::Liquid; }) != 1)
            throw std::invalid_argument("affine saturation loading needs one zero-pinned vapor and one free liquid phase");
        if (!(std::isfinite(a.lower) && std::isfinite(a.upper) && a.lower > 0 && a.upper > a.lower
              && std::isfinite(a.pressure) && a.pressure > 0))
            throw std::invalid_argument("affine saturation loading needs finite bounds 0 < lower < upper and a positive pressure");
        if (!(std::isfinite(a.seed) && a.seed >= a.lower && a.seed <= a.upper))
            throw std::invalid_argument("affine saturation loading seed lies outside [lower, upper]");
        for (std::size_t i = 0; i < components; ++i)
            if (!std::isfinite(a.initial[i]) || a.initial[i] < 0 || !std::isfinite(a.direction[i])
                || a.direction[i] < 0 || compiled.n_feed[i] != a.initial[i] + a.seed * a.direction[i])
                throw std::invalid_argument("affine saturation feed seed mismatch");
        if (!exact_zero_dot(std::vector<double>(z.begin(), z.end()), a.direction) || sum(a.direction) <= 0)
            throw std::invalid_argument("affine saturation requires neutral positive addition");
    }
    return finish_compilation(std::move(compiled));
}

void restrict_composition_guess(PhaseSpec& phase, const std::vector<std::size_t>& support) {
    const auto guess = std::move(phase.composition_guess);
    phase.composition_guess.clear();
    if (guess.size() != support.size()) return;
    for (std::size_t i = 0; i < support.size(); ++i)
        if (std::find(phase.support.begin(), phase.support.end(), support[i]) != phase.support.end())
            phase.composition_guess.push_back(guess[i]);
}

IdealMoleFraction::IdealMoleFraction(std::vector<std::string> ids, std::vector<int> charges,
                                   policy::SolverOptions options, std::optional<std::string> basis,
                                   std::optional<double> volume, std::optional<std::string> solvent)
    : component_ids(std::move(ids)), charge_number(std::move(charges)), solver_options(std::move(options)),
      activity_basis(basis.value_or("mole_fraction")), solution_volume_m3(volume), unit_activity_solvent(std::move(solvent)),
      solvent_index([&]() -> std::optional<std::size_t> {
    if (component_ids.empty() || component_ids.size() != charge_number.size())
        throw std::invalid_argument("ideal species/charge size");
    auto sorted = component_ids;
    std::sort(sorted.begin(), sorted.end());
    if (sorted.front().empty() || std::adjacent_find(sorted.begin(), sorted.end()) != sorted.end())
        throw std::invalid_argument("ideal species identifiers must be nonempty and unique");
    if (activity_basis != "mole_fraction" && activity_basis != "molarity")
        throw std::invalid_argument("unknown ideal activity basis");
    if (activity_basis == "mole_fraction" && (volume || unit_activity_solvent))
        throw std::invalid_argument("mole-fraction basis refuses volume and unit-activity solvent");
    if (activity_basis == "molarity" && (!volume || !std::isfinite(*volume) || *volume <= 0.0))
        throw std::invalid_argument("molarity requires finite positive solution volume in m^3");
    if (unit_activity_solvent) {
        const auto found = std::find(component_ids.begin(), component_ids.end(), *unit_activity_solvent);
        if (found == component_ids.end() || charge_number[found - component_ids.begin()] != 0)
            throw std::invalid_argument("unit-activity solvent must be a known neutral species");
        return found - component_ids.begin();
    }
    return std::nullopt;
}()) {}

// A physical activity contraction must cancel arbitrary single-ion gauge shifts exactly.
bool conserves_charge(const std::vector<int>& z, const std::vector<double>& nu) {
    return exact_zero_dot(std::vector<double>(z.begin(), z.end()), nu);
}

CompiledSystem compile_problem(const IdealMoleFraction& model, const EquilibriumProblem& request) {
    if (request.prescribed_liquid_composition) throw std::invalid_argument("prescribed liquid requires a Helmholtz model");
    core::Scope scope("compile_problem");
    if (!request.topology_declared || request.discovery || request.phases.size() != 1
        || request.phases[0].kind != PhaseKind::Liquid || !request.phases[0].is_free()
        || request.temperature.free || request.pressure.free || request.enthalpy_j || request.entropy_j_per_k || request.internal_energy_j || request.volume_m3 || has_molar_targets(request)
        || request.critical || request.spinodal || request.envelope || request.azeotrope || !request.solids.empty()
        || request.phases[0].packing_guess)
        throw std::invalid_argument("ideal mole-fraction model requires one free liquid at fixed T/P without EOS conditions");
    validate_intensive_seed(request.temperature, "temperature");
    validate_intensive_seed(request.pressure, "pressure");
    if (request.source_reference || !request.standard_gibbs_j_per_mol.empty())
        throw std::invalid_argument("ideal mole-fraction model refuses species standard Gibbs and neutral references");
    CompiledSystem c(request);
    c.ideal = &model;
    c.problem.solver_options = request.solver_options.resolved(model.solver_options);
    c.n_feed = resolve_feed(model, request.feed);
    c.feed_total = sum(c.n_feed);
    const std::vector<double> z(model.charge_number.begin(), model.charge_number.end());
    if (!exact_zero_dot(z, c.n_feed)) throw std::invalid_argument("ideal feed carries net z");
    c.B = balance_basis(c.n_feed.size(), request.reactions, &c);
    c.rank = c.B.size();
    normalize_trial_feed(c);
    c.has_reaction = !request.reactions.empty();
    c.has_ions = std::any_of(z.begin(), z.end(), [](double value) { return value != 0.0; });
    c.conserves_total_moles = conserves_total_moles(c.B);
    for (const auto& reaction : request.reactions) {
        if (reaction.reference || reaction.affinity_j_per_mol)
            throw std::invalid_argument("ideal mole-fraction model refuses reaction references and affinities");
        if (!conserves_charge(model.charge_number, reaction.stoichiometry)) throw std::invalid_argument("reaction violates z: " + reaction.name);
    }
    const auto targets = reaction_target_series(request.temperature.value, request.reactions, 0, nullptr,
                                                model.standard_state_id());
    for (double target : targets[0]) c.ideal_log_k.push_back(-target / (GAS_CONSTANT_J_PER_MOL_K * request.temperature.value));
    std::vector<std::size_t> all(c.n_feed.size()); std::iota(all.begin(), all.end(), 0);
    auto& phase = c.problem.phases[0];
    phase.support = resolve_support(phase, all, model.charge_number);
    c.declared_supports = {phase.support};
    const auto participating = reaction_participants(c.n_feed.size(), request.reactions);
    for (std::size_t i : all)
        if ((participating[i] || c.n_feed[i] > 0.0) && !std::count(phase.support.begin(), phase.support.end(), i))
            throw std::invalid_argument("ideal species has no support: " + model.component_ids[i]);
    c.inventory_upper_bounds.assign(all.size(), 0.0);
    std::vector<bool> retained(all.size(), false);
    for (const auto& bound : inventory_bounds(c, phase.support, false, 0.0)) {
        if (bound.status != "optimal" || !bound.feed_normalized_amount)
            throw std::invalid_argument("ideal inventory " + bound.status + ": " + bound.termination);
        c.inventory_upper_bounds[bound.species] = *bound.feed_normalized_amount;
        retained[bound.species] = *bound.maximum > 0.0;
        if (!retained[bound.species] && participating[bound.species])
            throw std::invalid_argument("inventory_face: reacting species forced absent: " + model.component_ids[bound.species]);
    }
    if (!phase.composition_guess.empty() && phase.composition_guess.size() != phase.support.size())
        throw std::invalid_argument("ideal composition guess size");
    const auto declared = phase.support;
    phase.support.erase(std::remove_if(phase.support.begin(), phase.support.end(), [&](auto i) { return !retained[i]; }), phase.support.end());
    restrict_composition_guess(phase, declared);
    if (phase.support.empty()) throw std::invalid_argument("empty ideal inventory support");
    if (model.solvent_index && !std::count(phase.support.begin(), phase.support.end(), *model.solvent_index))
        throw std::invalid_argument("unit-activity solvent absent from positive liquid support");
    if (phase.support.size() != all.size()) restrict_inventory_balances(c, retained);
    for (auto i : all) if (!retained[i]) c.removed_species.push_back(i);
    build_layout(c);
    return finish_compilation(std::move(c));
}

CompiledSystem compile_problem(const HelmholtzModel& model, const EquilibriumProblem& request) {
    if (request.prescribed_liquid_composition) return compile_prescribed_liquid(model, request);
    core::Scope scope("compile_problem");
    return compile_with_basis(model, request, nullptr);
}

bool CompiledSystem::source_compiled_as(const EquilibriumProblem& solved) const {
    return origin_ && same_solved_problem(origin_->request, solved) && same_solved_problem(origin_->request, declaration())
        && InputEquality::same(std::tie(n_feed, balance, feed_composition, standard_gibbs, feed_total, B),
            std::tie(origin_->n_feed, origin_->balance, origin_->feed_composition, origin_->standard_gibbs, origin_->feed_total, origin_->B));
}

CompiledSystem compile_reaction_relaxed_split(const HelmholtzModel& model, const EquilibriumProblem& request) {
    core::Scope scope("compile_problem");
    return compile_with_basis(model, request, nullptr, nullptr, true);
}

CompiledSystem compile_problem(const HelmholtzModel& model, const EquilibriumProblem& request,
                               const std::vector<std::string>& species) {
    auto compiled = compile_problem(model, request);
    if (!request.discovery) compiled.original = std::make_shared<const CompiledSystem::Declaration>(
        CompiledSystem::Declaration{model.identity(), species, compiled});
    return compiled;
}

CompiledSystem refresh_problem(const HelmholtzModel& model, const EquilibriumProblem& request,
                               const std::vector<std::string>& species, const CompiledSystem& prepared) {
    const auto& original = prepared.original;
    if (request.discovery || !original || original->model != model.identity() || original->species != species
        || !same_declaration(*original->compiled.source_request(), request)) return compile_problem(model, request);
    if (same_state_values(*original->compiled.source_request(), request)) return original->compiled;
    core::Scope scope("refresh_problem");
    return request.prescribed_liquid_composition ? compile_prescribed_liquid(model, request, &original->compiled)
        : compile_with_basis(model, request, nullptr, &original->compiled);
}

CompiledSystem CompiledSystem::at_temperature(double temperature) const {
    core::Scope scope("at_temperature");
    if (!source_compiled_as(declaration()) || !one_component_two_density_eligible(*this) || problem.loading)
        throw std::invalid_argument(
            "at_temperature requires one-component liquid-vapor saturation at fixed T and free P");
    auto compiled = *this;
    compiled.problem.temperature = FreeValue::fixed(temperature);
    validate_intensive_seed(compiled.problem.temperature, "temperature");
    auto request = compiled.source_request_ ? *compiled.source_request_ : compiled.problem;
    request.temperature = compiled.problem.temperature;
    compiled.source_request_ = std::make_shared<const EquilibriumProblem>(std::move(request));
    compiled.original.reset();
    return finish_compilation(std::move(compiled));
}

// The reduced trial space is internal: the public no-reaction compiler retains species balances.
CompiledSystem compile_stability_trial(const HelmholtzModel& model, double T, double P,
    const PhaseSpec& phase, const std::vector<double>& w, const std::vector<double>& c,
    std::vector<std::vector<double>>& transformation) {
    if (model.parameters().ideal_gas) throw std::invalid_argument("ideal-gas stability trial compilation is deferred");
    core::Scope scope("compile_problem");
    const auto& support = phase.support;
    const auto& z = model.parameters().charge_number;
    const bool has_charge = std::any_of(support.begin(), support.end(), [&](auto i) { return z[i] != 0; });
    Eigen::MatrixXd physical(has_charge ? 2 : 1, support.size());
    physical.row(0).setOnes();
    if (has_charge) for (std::size_t i = 0; i < support.size(); ++i) physical(1, i) = z[support[i]];
    std::vector<std::vector<double>> B;
    std::vector<core::NumericalRank> ranks;
    transformation.clear();
    if (has_charge && phase.kind == PhaseKind::Vapor) {
        B.assign(2, std::vector<double>(w.size(), 0.0));
        for (std::size_t i = 0; i < support.size(); ++i) {
            B[0][support[i]] = 1.0; B[1][support[i]] = z[support[i]];
        }
        transformation = {{1.0, 0.0}, {0.0, 1.0}};
    } else {
        const auto factor = physical.fullPivLu();
        core::retain_rank(ranks, factor, "trial_normalization_charge");
        const Eigen::MatrixXd kernel = factor.kernel();
        std::vector<ReactionSpec> directions;
        if (support.size() > static_cast<std::size_t>(physical.rows())) {
            for (Eigen::Index j = 0; j < kernel.cols(); ++j) {
                ReactionSpec direction;
                direction.stoichiometry.assign(kernel.col(j).data(), kernel.col(j).data() + kernel.rows());
                // Only the basis owner's input validation consumes this zero target.
                // These directions never enter the trial's reaction declaration.
                direction.affinity_j_per_mol = 0.0;
                directions.push_back(std::move(direction));
            }
        }
        const auto reduced = balance_basis(support.size(), directions);
        B.assign(reduced.size(), std::vector<double>(w.size(), 0.0));
        const auto transform = physical.transpose().colPivHouseholderQr();
        core::retain_rank(ranks, transform, "trial_basis_transform");
        for (std::size_t k = 0; k < B.size(); ++k) {
            for (std::size_t i = 0; i < support.size(); ++i) B[k][support[i]] = reduced[k][i];
            const Eigen::VectorXd coefficients = transform.solve(
                Eigen::Map<const Eigen::VectorXd>(reduced[k].data(), reduced[k].size()));
            transformation.emplace_back(coefficients.data(), coefficients.data() + coefficients.size());
        }
    }
    EquilibriumProblem request;
    request.temperature = FreeValue::fixed(T); request.pressure = FreeValue::fixed(P);
    request.feed.values = w;
    request.phase_calculation = PhaseCalculation::Discovery;
    request.phases = {phase};
    request.phases[0].amount = AmountSpec::free();
    request.solver_options.values[policy::row] = policy::EQUILIBRIUM_ROW_RESIDUAL.value;
    for (double coefficient : c) request.standard_gibbs_j_per_mol.push_back(coefficient * GAS_CONSTANT_J_PER_MOL_K * T);
    auto compiled = compile_with_basis(model, request, &B);
    for (const auto& r : ranks) core::retain_rank(compiled.rank_records, r);
    return compiled;
}

namespace {

// ALG-DENSITY and generic rank. This changes only the synthetic Jacobian coordinates.
void ion_pair_rank_point(const CompiledSystem& system, std::size_t phase, double initial_eta,
                         std::vector<double>& point) {
    const auto& model = *system.model;
    const auto& p = model.parameters();
    const auto& declaration = system.problem.phases[phase];
    const auto& support = declaration.support;
    const auto& layout = system.shape[phase];
    const double t = system.seed_temperature();
    const bool zuber = p.permittivity_form.is(PermittivityForm::SolventVolumeWeightingIonSuppression);
    const auto epsilon = zuber ? component_relative_permittivities(t, p) : std::vector<double>{};
    std::vector<double> generic(p.component_count());
    for (std::size_t i = 0; i < support.size(); ++i) generic[support[i]] = std::exp(point[layout.x[i]]);

    double minimum_b = std::numeric_limits<double>::infinity();
    // Use exactly the log-coordinate amounts and volume consumed by prepare_values.
    const auto probe = [&](std::vector<double> x) {
        for (std::size_t i = 0; i < support.size(); ++i) {
            auto& value = x[support[i]];
            if (value == 0) continue;  // a limiting anchor can lack support
            point[layout.x[i]] = std::log(value);
            value = std::exp(point[layout.x[i]]);
        }
        const double total = sum(x);
        const double packing = detail::packing_terms(p, t, x).coefficient;
        for (auto& value : x) value /= total;
        if (ion_suppression_denominator(x, p) < policy::RANK_PROBE_PERMITTIVITY_DENOMINATOR.value) return false;
        if (zuber) {
            if (std::none_of(support.begin(), support.end(), [&](auto j) { return p.permittivity_solvent[j] && x[j] > 0; }))
                return false;
            const auto [n, d] = weighted_permittivity_terms(epsilon, x, p);
            if (!(n > 0 && d > 0)) return false;
        }
        const auto [lo, hi] = properties::density_search_domain(t, system.seed_pressure(), model.molar_density_upper_bound(t, x));
        const auto domain = properties::ion_pair_density_domain(t, x, p, lo, hi);
        minimum_b = std::min(minimum_b, domain.minimum_b);
        if (domain.intervals.empty()) return false;
        const double coefficient = packing / total;
        double eta = initial_eta;
        if (std::none_of(domain.intervals.begin(), domain.intervals.end(), [&](auto interval) {
                return eta > coefficient * interval[0] && eta < coefficient * interval[1];
            })) {
            const auto [lower, upper] = domain.intervals.front();
            eta = coefficient * (lower + (upper - lower) * eta / policy::CLOSE_PACKING_FRACTION.value);
        }
        point[layout.volume] = std::log(eta);
        const double rho = total / (packing / std::exp(point[layout.volume]));
        return rho >= lo && rho <= hi && !properties::ion_pair_density_domain(t, x, p, rho, rho).intervals.empty();
    };
    if (probe(generic)) return;
    const auto from_anchor = [&](std::vector<double> anchor) {
        const double weight = sum(anchor);
        if (!(weight > 0)) return false;
        for (auto& value : anchor) value /= weight;
        if (!probe(anchor)) return false;
        auto interior = anchor;
        for (double fraction = .5; fraction > 0; fraction *= .5) {
            for (auto j : support) {
                interior[j] = (1 - fraction) * anchor[j] + fraction * generic[j];
                if (!(interior[j] > 0)) return false;
            }
            if (probe(interior)) return true;
        }
        return false;
    };
    std::vector<double> anchor(generic.size());
    if (declaration.composition_guess.size() == support.size()) {
        for (std::size_t i = 0; i < support.size(); ++i) anchor[support[i]] = declaration.composition_guess[i];
        if (from_anchor(anchor)) return;
    }
    for (auto j : support) anchor[j] = system.feed_composition[j];
    if (from_anchor(anchor)) return;

    if (!zuber) {
        for (auto j : support) anchor[j] = p.charge_number[j] ? 0. : generic[j];
        if (from_anchor(anchor)) return;
    } else {
        std::vector<std::size_t> solvents, ions;
        for (auto j : support) {
            if (p.permittivity_solvent[j]) solvents.push_back(j);
            if (p.charge_number[j]) ions.push_back(j);
        }
        if (solvents.empty()) throw core::FluidDomainError("permittivity has no solvent denominator");
        const auto best = *std::max_element(solvents.begin(), solvents.end(),
            [&](auto i, auto j) { return epsilon[i] < epsilon[j]; });
        anchor.assign(generic.size(), 0.);
        anchor[best] = 1.;
        if (from_anchor(anchor)) return;

        // At fixed solvent volume shares, N-LD is affine in the ion fractions.
        // Check each ion vertex on N >= 0, including cuts of solvent edges by N = 0.
        const double limit = properties::maximum_ion_pair_coupling(bjerrum_length_angstrom(t, 1.), p)
            / policy::EBELING_MAX_B.value;
        for (auto ion : ions) {
            const auto factor = [&](std::size_t solvent) {
                std::vector<double> vertex(generic.size());
                vertex[solvent] = vertex[ion] = 1.;  // independent solvent shares and ion fractions
                return weighted_permittivity_terms(epsilon, vertex, p).second;
            };
            for (auto i : solvents) {
                if (!(epsilon[i] > 0)) continue;
                const double d = factor(i);
                for (auto j : solvents) {
                    double share = 0;
                    if (j != i) {
                        if (epsilon[j] > 0) continue;
                        const double cut = epsilon[i] / (epsilon[i] - epsilon[j]);
                        const double edge = factor(j);
                        if (!((1 - cut) * d + cut * edge < 0)) continue;
                        // Move off N=0, retaining D<0 before dilution.
                        share = (cut + (d > 0 ? d / (d - edge) : 0.)) / 2;
                    }
                    anchor.assign(generic.size(), 0.);
                    anchor[i] = (1 - share) / p.solvent_molar_volume_m3_per_mol[i];
                    anchor[j] += share / p.solvent_molar_volume_m3_per_mol[j];
                    anchor[ion] = 1.;
                    const auto [n, denominator] = weighted_permittivity_terms(epsilon, anchor, p);
                    const double ceiling = std::min(1., n / limit);
                    if (!(denominator < ceiling)) continue;
                    const double target = (std::max(0., denominator) + ceiling) / 2;
                    const double fraction = (1 - target) / (1 - denominator);
                    anchor[ion] = 0.;
                    const double solvent = sum(anchor);
                    for (auto k : solvents) anchor[k] *= (1 - fraction) / solvent;
                    anchor[ion] = fraction;
                    if (from_anchor(anchor)) return;
                }
            }
        }
    }
    throw core::FluidDomainError("no admitted ion-pair Ebeling b probe for generic rank in phase " + declaration.name
        + (std::isfinite(minimum_b) ? "; smallest sampled b=" + core::optional_number(minimum_b) : ""));
}

}  // namespace

std::vector<double> CompiledSystem::generic_point() const {
    core::Scope scope("equilibrium_generic_point");
    if (ideal) {
        std::vector<double> point;
        const auto& phase = problem.phases[0];
        const auto& guess = phase.composition_guess;
        if (!guess.empty() && (guess.size() != phase.support.size() || !all_numeric(guess)
            || *std::min_element(guess.begin(), guess.end()) <= 0.0 || std::abs(sum(guess) - 1.0) > policy::COMPOSITION_SUM_TOLERANCE.value))
            throw std::invalid_argument("invalid ideal composition guess");
        for (auto i : phase.support) point.push_back(std::log(inventory_upper_bounds[i] / phase.support.size()));
        if (!guess.empty()) for (std::size_t j = 0; j < point.size(); ++j) point[j] = std::log(guess[j]);
        return point;
    }
    std::vector<double> point(primal_size + rank + charge_row_count, 0.0);
    const auto& parameters = model->parameters();
    for (std::size_t phase = 0; phase < shape.size(); ++phase) {
        const auto& support = problem.phases[phase].support;
        double total = 0.0, solute = 0.0;
        std::vector<double> fractions(parameters.component_count(), 0.0);
        for (std::size_t i = 0; i < shape[phase].x.size(); ++i) {
            const double value = 1.0 + 0.37 * static_cast<double>(i) + 0.11 * static_cast<double>(phase)
                + (phase > 1 ? 0.05 * std::pow(static_cast<double>(i), phase) : 0.0);  // 3+ phases not coplanar
            point[shape[phase].x[i]] = fractions[support[i]] = value;
            total += value;
            if (parameters.charge_number[support[i]] != 0) solute += value;
        }
        for (auto& x : fractions) x /= total;
        const double D = ion_suppression_denominator(fractions, parameters);
        if (const double margin = policy::RANK_PROBE_PERMITTIVITY_DENOMINATOR.value; total > solute && D < margin) {
            const double scale = (1 - margin) * (total - solute) / ((1 - D) * total - (1 - margin) * solute);
            for (std::size_t i = 0; i < support.size(); ++i)
                if (parameters.charge_number[support[i]] != 0) point[shape[phase].x[i]] *= scale;
            total = total - solute + scale * solute;
        }
        for (const std::size_t coordinate : shape[phase].x)
            point[coordinate] = std::log(point[coordinate] / total);
        if (shape[phase].amount.has_value()) point[*shape[phase].amount] = 1.0;
        const double eta = 0.25 + 0.05 * static_cast<double>(phase);
        if (!parameters.contact_distance_angstrom.empty()) {
            ion_pair_rank_point(*this, phase, eta, point);
            continue;
        }
        point[shape[phase].volume] = parameters.ideal_gas
            ? std::log(seed_pressure() / (GAS_CONSTANT_J_PER_MOL_K * seed_temperature()))
            : std::log(eta);
    }
    for (std::size_t i = 0; i < mode_count; ++i)  // a generic mode direction, aligned with no axis
        point[mode_offset() + i] = (1.0 + 0.29 * static_cast<double>(i)) / static_cast<double>(mode_count + 1);
    if (problem.loading) point[loading_column()] = problem.loading->seed;
    std::size_t offset = primal_size - free_intensive_count;
    if (problem.temperature.free) point[offset++] = seed_temperature();
    if (problem.pressure.free) point[offset++] = seed_pressure();
    return point;
}
}  // namespace epcsaft::equilibrium
