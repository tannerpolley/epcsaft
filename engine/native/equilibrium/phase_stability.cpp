#include "equilibrium/gibbs_minimizer.hpp"
#include "equilibrium/phase_addition.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "equilibrium/stability_grid.hpp"
#include "contributions/helmholtz.hpp"

#include "core/bitwise_equal.hpp"
#include "core/trace.hpp"

#include "core/numerical_policy.hpp"
#include "core/physical_constants.hpp"
#include "core/x87_precision.hpp"

#include <Eigen/Cholesky>
#include <Eigen/QR>

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <string>
#include <tuple>

// ALG-STABILITY: the explicit tangent-plane test and fixed-T/P phase discovery.
namespace epcsaft::equilibrium {

std::map<std::string, std::size_t> StabilityReport::evidence_counts(const std::vector<std::size_t>& multiplicities) const {
    core::Scope scope("stability_evidence_counts");
    if (!multiplicities.empty() && multiplicities.size() != trials.size())
        throw std::invalid_argument("one multiplicity is required for each recorded trial");
    std::map<std::string, std::size_t> counts;
    for (std::size_t i = 0; i < trials.size(); ++i)
        counts[trials[i].evidence_name()] += multiplicities.empty() ? 1 : multiplicities[i];
    return counts;
}
static bool undecided_trial(const StabilityTrial& t) {
    return !t.resolved_descent && t.evidence != "evaluated" && t.disposition != StabilityTrial::Disposition::ReturnedToParent
        && (t.evidence != "no_resolved_descent" || !t.optimizer.success);
}
StabilityDescent StabilityReport::descent() const {
    if (std::any_of(trials.begin(), trials.end(), [](const auto& t) { return t.resolved_descent; }))
        return StabilityDescent::ResolvedDescent;
    return no_descent_in_trial_set ? StabilityDescent::NoWitness : StabilityDescent::Undecided;
}
const char* StabilityReport::descent_name() const {
    const auto sign = descent();
    return sign == StabilityDescent::ResolvedDescent ? "resolved_descent"
        : sign == StabilityDescent::NoWitness ? "no_witness" : "undecided";
}
std::vector<std::size_t> StabilityReport::undecided() const {
    std::vector<std::size_t> indices;
    for (std::size_t i = 0; i < trials.size(); ++i) if (undecided_trial(trials[i])) indices.push_back(i);
    return indices;
}
std::map<std::string, std::size_t> StabilityReport::unresolved_reasons() const {
    std::map<std::string, std::size_t> reasons;
    for (const auto& t : trials)
        if (undecided_trial(t)) ++reasons[t.message];
    return reasons;
}
std::vector<StabilityTrial> StabilityReport::witnesses() const {
    std::vector<StabilityTrial> witnesses;
    for (const auto& t : trials) if (t.resolved_descent) witnesses.push_back(t);
    return witnesses;
}
std::vector<StabilityTrial> StabilityReport::supplied_minima() const {
    std::map<int, std::size_t> minima;
    for (std::size_t i = 0; i < trials.size(); ++i) {
        const auto& t = trials[i];
        if (t.evidence != "evaluated") continue;
        const auto& q = t.quantities;
        const int side = q.count("density_side") ? static_cast<int>(q.at("density_side")) : 0;
        auto [at, fresh] = minima.try_emplace(side, i);
        if (!fresh && q.at("tpd_over_rt") < trials[at->second].quantities.at("tpd_over_rt")) at->second = i;
    }
    std::vector<StabilityTrial> out;
    for (const auto& entry : minima) out.push_back(trials[entry.second]);
    return out;
}

double present_phase_residual_distance(double chemical_contraction, double pressure_row) {
    return chemical_contraction - pressure_row;
}
bool descent_resolved(double tpd, double slope, double error_estimate) {
    return std::isfinite(tpd) && std::isfinite(slope) && std::isfinite(error_estimate)
        && error_estimate >= 0.0 && tpd < 0.0 && slope < -error_estimate;
}
bool capped_gibbs_descent(double integral, double integral_error, double endpoint, double endpoint_error) {
    return descent_resolved(integral, integral, integral_error) && descent_resolved(endpoint, endpoint, endpoint_error)
        && std::abs(integral - endpoint) <= integral_error + endpoint_error;
}
CappedGibbsDescent capped_gibbs_descent(double integral, double integral_error, double endpoint, double endpoint_error,
    const std::vector<double>& split_standard, const std::vector<double>& parent_standard) {
    if (!core::bitwise_equal(split_standard, parent_standard)) return CappedGibbsDescent::StandardsDiffer;
    return capped_gibbs_descent(integral, integral_error, endpoint, endpoint_error)
        ? CappedGibbsDescent::Resolved : CappedGibbsDescent::Unresolved;
}
namespace {
using Quantities = std::map<std::string, double>;

void report_work(Quantities& work, const core::CalculationWork& interval) {
    const auto counts = interval.counts();
    work["root_calls"] = counts.root_calls;
    work["root_evaluations"] = counts.root_evaluations;
    work["energy_evaluations"] = counts.energy_evaluations;
}

void count_driver(Quantities& work, const EquilibriumResult& result, const char* role) {
    ++work["driver_invocations"]; ++work[role];
    work["iterations"] += result.iterations;
    work["evaluations"] += result.evaluations;
    work["hessian_calls"] += result.hessian_calls;
}

template <bool TrialStart = false>
DensityRoot stability_root(const HelmholtzModel& model, double T, double P, const std::vector<double>& w, PhaseKind kind,
    double start = 0.0) {
    return solve_density<TrialStart>(model, T, P, w, branch_of(kind), TrialStart ? std::optional{start} : std::nullopt);
}

DensityRoot warm_stability_root(const HelmholtzModel& model, double T, double P, const std::vector<double>& w,
    PhaseKind kind, double density, bool within_window) {
    if (within_window) try {
        auto root = solve_density(model, T, P, w, branch_of(kind), density);
        if (properties::reported_density_branch(root.density_side()) == branch_of(kind)) return root;
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
    }
    return stability_root<true>(model, T, P, w, kind, density);
}

void packing_admission(double eta) {
    if (!admitted_packing_fraction(eta))
        throw std::domain_error("stability point outside packing domain");
}

struct TrialPoint {
    const std::vector<double>& seed;
    std::vector<double> composition;
    std::optional<double> stationary_dual;
    double packing = 0;
    bool warm_density = false;
};
template <bool TrialStart>
void tangent_plane_trial(const HelmholtzModel& model, double T, double P, const PhaseSpec& phase,
    TrialPoint& point, double seed_density, const std::vector<double>& shift, StabilityTrial& trial, Quantities& work,
    const DriverLimits* limits = nullptr) {
    core::Scope scope("tangent_plane_trial");
    // DriverLimits::spend reads no clock: the deadline is checked first.
    const auto charge = [limits](std::size_t& used, std::size_t cap) {
        if (limits->check(); !limits->spend(used, cap)) limits->check();
    };
    const auto& S = phase.support;
    const auto& seed = point.seed;
    const auto n = static_cast<Eigen::Index>(S.size());
    struct Iterate { Eigen::VectorXd W, g; std::vector<double> w; double density = 0.0, objective = 0.0; };
    auto& o = trial.optimizer;
    bool can_anchor = false;
    const auto evaluate_gradient = [&](Iterate& p) {
        const auto d = model.evaluate(T, 1.0 / p.density, p.w, DerivativeOrder::FixedParameterGradient);
        core::retain_first(o.first_numerical_failure, d.first_numerical_failure);
        for (Eigen::Index a = 0; a < n; ++a)  // g_i = ln W_i + ln phi_i + ln(P/RT) + standard_i - plane_i
            p.g(a) = std::log(p.W(a)) + d.gradient[2 + S[a]] + std::log(p.density) + shift[S[a]];
        if (!p.g.allFinite()) throw std::domain_error("non-finite or non-positive Michelsen amounts");  // via ln W
    };
    const auto at = [&](Eigen::VectorXd W, bool first = false) {
        Iterate p{std::move(W), Eigen::VectorXd(n), std::vector<double>(seed.size(), 0.0), seed_density};
        for (Eigen::Index a = 0; a < n; ++a) p.w[S[a]] = p.W(a) / p.W.sum();
        if (limits) charge(limits->evaluations, limits->evaluation_cap);
        ++o.evaluations;
        if (!first || p.w != seed) {
            const auto root = can_anchor ? warm_stability_root(model, T, P, p.w, phase.kind, seed_density, true)
                : stability_root<TrialStart>(model, T, P, p.w, phase.kind, seed_density);
            core::retain_first(o.first_numerical_failure, root.first_numerical_failure);
            p.density = root.molar_density;
        }
        packing_admission(model.packing_fraction_coefficient(T, p.w) * p.density);
        evaluate_gradient(p);
        p.objective = 1.0 + p.W.dot(p.g) - p.W.sum();  // g* (eqs. 13-17)
        return p;
    };
    const auto& criterion = policy::EQUILIBRIUM_ROW_RESIDUAL;
    try {
        auto p = at(Eigen::Map<const Eigen::VectorXd>(seed.data(), static_cast<Eigen::Index>(seed.size()))(S), true);
        while (p.g.template lpNorm<Eigen::Infinity>() > criterion.value && o.iterations < policy::EQUILIBRIUM_MAX_ITERATIONS.value) {
            if (point.warm_density && o.iterations > 0)
                can_anchor = std::abs(std::log(p.density / seed_density)) <= policy::DENSITY_ANCHOR_LOG_WINDOW.value;
            if constexpr (TrialStart) seed_density = p.density;
            std::optional<Iterate> q;
            if (limits) charge(limits->consumed, limits->iterations);
            if (o.iterations++ >= policy::TANGENT_PLANE_SUBSTITUTIONS.value) {
                if (limits) charge(limits->hessian_calls, limits->hessian_cap);
                ++work["trial_tangent_plane_hessian_evaluations"];
                const auto d = model.evaluate(T, 1.0 / p.density, p.w, DerivativeOrder::IsothermalPhaseHessian);
                core::retain_first(o.first_numerical_failure, d.first_numerical_failure);
                const Eigen::MatrixXd J = Eigen::Map<const Eigen::MatrixXd>(
                    tangent_plane_jacobian(d, 1.0 / p.density, S).data(), n, n);
                const Eigen::VectorXd root = p.W.array().sqrt();
                Eigen::MatrixXd H = J.cwiseProduct(root * root.transpose()) / p.W.sum();
                H.diagonal().array() += 1.0 + 0.5 * p.g.array();
                const Eigen::LLT<Eigen::MatrixXd> factor(H);
                if (factor.info() != Eigen::Success) core::retain_first(o.first_numerical_failure, [&] {
                    core::Convergence r; r.cause = "tangent-plane matrix not positive definite";
                    r.residual = p.g.template lpNorm<Eigen::Infinity>(); r.iterations = o.iterations;
                    return r;
                });
                if (factor.info() == Eigen::Success) {
                    const Eigen::VectorXd alpha = 2.0 * root - factor.solve(root.cwiseProduct(p.g));
                    if ((alpha.array() > 0.0).all()) q = at((0.5 * alpha).array().square());
                }
            }
            const bool accepted = q && q->objective <= p.objective;
            o.hessian_calls += accepted;
            p = accepted ? std::move(*q) : at(p.W.array() * (-p.g.array()).exp());
        }
        if (point.warm_density && p.g.template lpNorm<Eigen::Infinity>() <= criterion.value) {
            const auto root = stability_root(model, T, P, p.w, phase.kind);
            core::retain_first(o.first_numerical_failure, root.first_numerical_failure);
            const double displacement = std::abs(std::log(root.molar_density / p.density));
            trial.quantities["warm_end_root_log_distance"] = displacement;
            if (displacement > policy::PHASE_COINCIDENCE_DISTANCE.value)
                throw std::domain_error("warm trial endpoint differs from the unanchored label root");
            if (p.density != root.molar_density) {
                p.density = root.molar_density;
                evaluate_gradient(p);
            }
        }
        const double residual = p.g.template lpNorm<Eigen::Infinity>();
        const auto stop = core::classify(residual, criterion, std::nullopt, std::nullopt, true);  // converged or the cap
        auto& convergence = o.convergence;
        convergence.residual = residual;
        convergence.criterion = {std::shared_ptr<const policy::Tolerance>{}, &criterion};
        convergence.iterations = o.iterations;
        convergence.evaluations = o.evaluations;
        convergence.stop = stop;
        if (o.convergence.stop == core::Stop::converged) {
            o.success = true; o.message = trial.message = "Michelsen tangent-plane trial " + core::describe(o.convergence);
            o.packing_fractions = {model.packing_fraction_coefficient(T, p.w) * p.density};
            for (auto i : S) trial.raw_coordinates.push_back(std::log(p.w[i]));
            trial.raw_coordinates.insert(trial.raw_coordinates.end(), {1.0, std::log(o.packing_fractions[0])});
            point.composition = std::move(p.w);
            point.packing = o.packing_fractions[0];
            point.stationary_dual = -std::log(p.W.sum());
        }
    } catch (const std::exception& error) { rethrow_driver_defect(error); retain_density_failure(o.first_numerical_failure, error, "tangent-plane trial"); }
    ++work["trial_tangent_plane_invocations"];
    work["trial_tangent_plane_iterations"] += o.iterations; work["trial_tangent_plane_newton_steps"] += o.hessian_calls;
    work["trial_tangent_plane_evaluations"] += o.evaluations;
}

bool coincident_trial_point(const std::vector<double>& a, double va, const std::vector<double>& b, double vb) {
    const auto limit = policy::PHASE_COINCIDENCE_DISTANCE.value;
    return largest_difference(a, b) <= limit && std::abs(std::log(va / vb)) <= limit;
}
bool coincident_trial_point(const StabilityTrial& a, const StabilityTrial& b) {
    return coincident_trial_point(a.composition, a.quantities.at("volume_m3_per_mol"),
        b.composition, b.quantities.at("volume_m3_per_mol"));
}
bool same_stationary_trial(const StabilityTrial& a, const StabilityTrial& b, bool same_kind = true) {
    return a.phase.support == b.phase.support && (!same_kind || a.phase.kind == b.phase.kind) && coincident_trial_point(a, b);
}

bool same_split_trial(const StabilityTrial& a, const StabilityTrial& b) {
    return a.donor == b.donor && a.phase.support == b.phase.support
        && a.phase.support_declared == b.phase.support_declared
        && a.phase.declared_composition_guess == b.phase.declared_composition_guess
        && core::bitwise_equal(a.composition, b.composition)
        && core::bitwise_equal(a.quantities.at("volume_m3_per_mol"), b.quantities.at("volume_m3_per_mol"));
}

std::vector<double> recovery_point_key(const PhasePoint& point) {
    auto key = point.composition[0];
    key.push_back(point.volume[0]);
    return key;
}

// The density owner's stable root of w within the anchor window of v, else none (#423).
std::optional<DensityRoot> anchored_root(const HelmholtzModel& model, double T, double P, const std::vector<double>& w,
    double v, PhaseKind kind) {
    DensityRoot sibling;
    auto root = solve_density(model, T, P, w, branch_of(kind), std::nullopt, &sibling);
    if (std::abs(std::log(root.molar_density * v)) > policy::DENSITY_ANCHOR_LOG_WINDOW.value) root = sibling;
    if (!(std::abs(std::log(root.molar_density * v)) <= policy::DENSITY_ANCHOR_LOG_WINDOW.value
        && root.convergence.criterion && root.convergence.residual <= root.convergence.criterion->value)) return {};
    return root;
}

constexpr auto density_refusal = "stability density branch unresolved";
void report_density_side(Quantities& q, const DensityRoot& root, PhaseKind kind, double volume) {
    const auto side = properties::reported_density_branch(root.density_side());
    q["identity_root_residual"] = root.convergence.residual;
    q["identity_root_log_displacement"] = std::abs(std::log(root.molar_density * volume));
    q["root_density_side"] = static_cast<double>(side);
    q["density_side"] = static_cast<double>(side == DensityBranch::Unspecified ? branch_of(kind) : side);
}

std::optional<DensityRoot> retain_density_side(const HelmholtzModel& model, double T, double P, const std::vector<double>& w,
    double v, PhaseKind kind, Quantities& q) {
    const auto root = anchored_root(model, T, P, w, v, kind);
    if (root) report_density_side(q, *root, kind, v);
    return root;
}

// Reduced energy and Euler/association estimates use unit-mol amount columns and the SI volume column.
HelmholtzDerivatives phase_energy_derivatives(const HelmholtzModel& model, double T, double v,
    const std::vector<double>& w, bool curvature) {
    const auto& params = model.parameters();
    const bool gradient_only = !curvature && !core::CalculationWork::active_limit()
        && model.has_association() && params.site_pathway.empty() && params.site_correction.empty();
    return model.evaluate(T, v, w, gradient_only ? DerivativeOrder::IsothermalPhaseGradient : DerivativeOrder::IsothermalPhaseHessian);
}

Quantities phase_energy(const HelmholtzModel& model, double T, double P, double v,
    const std::vector<double>& w, const std::vector<double>& standard,
    HelmholtzDerivatives* retained = nullptr, const HelmholtzDerivatives* cached = nullptr) {
    packing_admission(model.packing_fraction_coefficient(T, w) / v);
    HelmholtzDerivatives computed;
    if (!cached) computed = phase_energy_derivatives(model, T, v, w, retained != nullptr);
    const auto& d = cached ? *cached : computed;
    const double rt = GAS_CONSTANT_J_PER_MOL_K * T;
    const double ideal = ideal_mechanical_helmholtz(w, v, 1.0);
    double euler = v * d.gradient[1], magnitude = std::abs(d.value);
    for (std::size_t i = 0; i < w.size(); ++i) if (w[i] > 0.0) {
        euler += w[i] * d.gradient[2 + i];
        magnitude += std::abs(w[i] * (std::log(w[i] / v) - 1.0 + standard[i]));
    }
    const double pv = P * v / rt;
    const double value = d.value + ideal + pv
        + std::inner_product(w.begin(), w.end(), standard.begin(), 0.0);
    // gamma covers final summation only, not the EOS. Euler defect and inner error are separate.
    const double m = 2.0 * w.size() + 4.0;
    const double gamma = m * std::numeric_limits<double>::epsilon()
        / (1.0 - m * std::numeric_limits<double>::epsilon());
    Quantities q{{"g_over_rt", value}, {"volume_m3_per_mol", v},
        {"pressure_row", v * (1.0 / v - d.gradient[1] - P / rt)},
        {"gradient_floor_max_si_columns", d.gradient_floor},
        {"association_energy_estimate_over_rt", (1.0 + std::abs(v)) * d.gradient_floor},
        {"euler_defect_over_rt", std::abs(d.value - euler)},
        {"summation_estimate_over_rt", gamma * (magnitude + std::abs(pv))}};
    if (retained) {
        computed.complete_hessian = {};
        *retained = std::move(computed);
    }
    return q;
}

double magnitude_dot(const std::vector<double>& x, const std::vector<double>& y) {
    return std::inner_product(x.begin(), x.end(), y.begin(), 0.0, std::plus<>{},
        [](double a, double b) { return std::abs(a * b); });
}

double plane_roundoff(const StabilityTrial& trial, const StabilityReport& report, std::size_t operations) {
    return operations * std::numeric_limits<double>::epsilon()
        * (std::abs(trial.quantities.at("g_over_rt")) + magnitude_dot(trial.composition, report.plane_over_rt));
}

double energy_estimate(const Quantities& q) {
    return q.at("association_energy_estimate_over_rt") + q.at("euler_defect_over_rt")
        + q.at("summation_estimate_over_rt");
}

std::vector<PhaseSpec> stability_supports(const CompiledSystem& c, const StabilityOptions& options, std::set<std::size_t>* outside = nullptr) {
    const auto& z = c.model->parameters().charge_number;
    std::vector<std::size_t> feasible, zero_charge;
    const auto participant = reaction_participants(c.n_feed.size(), c.problem.reactions);
    for (std::size_t i = 0; i < c.n_feed.size(); ++i)
        if (c.n_feed[i] > 0.0 || participant[i]) {
            if (std::find(c.removed_species.begin(), c.removed_species.end(), i) != c.removed_species.end()) continue;
            feasible.push_back(i); if (z[i] == 0.0) zero_charge.push_back(i);
        }
    std::vector<PhaseSpec> phases;
    if (!options.trials && !options.prepared_trials) {
        PhaseSpec liquid; liquid.name = "trial-liquid"; liquid.support = feasible;
        phases.push_back(liquid);
        if (!zero_charge.empty()) {
            liquid.support = zero_charge; phases.push_back(liquid);
            liquid.name = "trial-vapor"; liquid.kind = PhaseKind::Vapor; phases.push_back(liquid);
        }
    }
    const auto& declared = options.prepared_trials ? options.prepared_trials->trials : options.trials ? *options.trials : phases;
    if (declared.empty()) throw std::invalid_argument("empty stability trial family");
    std::vector<PhaseSpec> admitted;
    admitted.reserve(declared.size());
    for (auto phase : declared) {
        phase.support = resolve_support(phase, feasible, z, &c.model->parameters());
        bool positive = false, negative = false;
        for (auto i : phase.support) {
            if (!(c.n_feed[i] > 0.0 || participant[i])) {
                if (!outside) throw std::invalid_argument("stability support outside fed/reaction union");
                outside->insert(admitted.size());
            }
            positive |= z[i] > 0; negative |= z[i] < 0;
        }
        if (positive != negative)
            throw std::invalid_argument("inadmissible ionic stability support/label");
        phase.support_declared = true; phase.amount = AmountSpec::free();
        if (options.evaluate_supplied_trials || std::none_of(admitted.begin(), admitted.end(), [&](const auto& p) {
                return p.kind == phase.kind && p.support == phase.support; })) admitted.push_back(std::move(phase));
    }
    return admitted;
}

bool has_charge_support(const PhaseSpec& phase, const std::vector<int>& z) {
    return std::any_of(phase.support.begin(), phase.support.end(), [&](auto i) { return z[i] != 0; });
}

struct CondensedRefusal final : std::domain_error { using std::domain_error::domain_error; };
bool requires_condensed_domain(const HelmholtzModel& model, const PhaseSpec& phase) {
    const auto& p = model.parameters();
    return condensed_only_permittivity(p.permittivity_form) && has_charge_support(phase, p.charge_number);
}
// Without a unit vacuum limit, a charged trial counts only on its own liquid side.
void condensed_admission(const DensityRoot* root, bool quotient, Quantities* q = nullptr) {
    if (!root || root->density_side() != properties::DensitySide::Liquid)
        throw CondensedRefusal(quotient
            ? "charged trial outside the condensed domain of permittivity without a unit vacuum limit"
            : "charged trial outside the condensed domain of density-independent permittivity");
    if (q) (*q)["density_side"] = static_cast<double>(DensityBranch::Liquid);
    if (q && root->density_loop.negative_slope_density) (*q)["negative_slope_density_mol_m3"] = *root->density_loop.negative_slope_density;
}

std::vector<double> trial_coordinates(const CompiledSystem& c, const std::vector<double>& w, double eta) {
    std::vector<double> point(c.primal_size + c.rank + c.charge_row_count, 0.0);
    const auto& layout = c.shape.front();
    for (std::size_t i = 0; i < layout.x.size(); ++i)
        point[layout.x[i]] = std::log(w[c.problem.phases.front().support[i]]);
    point[*layout.amount] = 1.0;
    point[layout.volume] = std::log(eta);
    return point;
}
} // namespace

struct PreparedSuppliedPoints {
    struct Entry {
        std::vector<double> seed;
        std::optional<PhasePoint> raw;
        std::vector<double> composition;
        std::optional<State> vapor_state;
        std::optional<HelmholtzDerivatives> energy;
    };
    std::vector<Entry> entries;
};

std::vector<DensityBranch> EquilibriumResult::identified_phase_states(const CompiledSystem& compiled) const {
    core::Scope scope("identified_phase_states");
    if (!has_state()) return {};
    if (!same_result_origin(compiled, *this)) throw std::invalid_argument("central result does not match the compiled system");
    std::vector<DensityBranch> states(phase_count, DensityBranch::Unspecified);
    if (compiled.ideal) return states;
    const auto n = compiled.component_count();
    for (std::size_t p = 0; p < phase_count; ++p) {
        const auto x = mole_fractions.begin() + p * n;
        try {
            const auto root = anchored_root(*compiled.model, *temperature, *pressure, {x, x + n},
                1.0 / molar_densities[p], declaration->phases[p].kind);
            if (root) states[p] = properties::reported_density_branch(root->density_side());
        } catch (const DensityStructureError& error) {
            if (!error.unresolved_pressure_extremum) throw;
        }
    }
    return states;
}

namespace {
void check_standard_uncertainty(const StabilityOptions& options, std::size_t species) {
    const auto& u = options.standard_uncertainty_over_rt;
    if (!u.empty() && (u.size() != species || !std::all_of(u.begin(), u.end(), [](double x) { return std::isfinite(x) && x >= 0.0; })))
        throw std::invalid_argument("invalid standard-term uncertainty estimates");
}

std::vector<double> plane_row_errors(const CompiledSystem& c, const EquilibriumResult& result) {
    std::vector<SolvedStateObservable> plane;
    for (std::size_t i = 0; i < c.n_feed.size(); ++i) {
        SolvedStateObservable observable{SolvedStateObservableKind::SpeciesStandardMinusPlane};
        observable.component = i;
        observable.plane_uncertainty = true;
        plane.push_back(observable);
    }
    SolvedStateActionDirection zero;
    zero.feed_amounts_mol.assign(c.n_feed.size(), 0.0);
    zero.active_parameters.assign(c.model->active_parameters().size(), 0.0);
    const auto actions = solved_state_first_actions(c, result, plane, {zero}).front();
    std::vector<double> rows;
    for (const auto& action : actions.results) {
        if (!action.numerical_error) throw std::domain_error(action.diagnostic_message.value_or("parent plane uncertainty unavailable"));
        rows.push_back(*action.numerical_error);
    }
    return rows;
}

std::vector<double> retain_plane_value_errors(StabilityReport& report, const StabilityOptions& options, const std::vector<double>& rows) {
    std::vector<double> numerical_errors(report.trials.size(), NAN);
    for (std::size_t j = 0; j < report.trials.size(); ++j) {
        auto& t = report.trials[j];
        auto& q = t.quantities;
        const auto tpd = q.find("tpd_over_rt");
        if (tpd == q.end() || !std::isfinite(tpd->second)) continue;
        double numerical = energy_estimate(q);
        for (std::size_t i = 0; i < t.composition.size(); ++i)
            numerical += t.composition[i] * (rows[i] + std::numeric_limits<double>::epsilon() * std::abs(report.plane_over_rt[i]));
        for (const auto* name : {"donor_correction_over_rt", "feasibility_error_estimate_over_rt"})
            if (q.count(name)) numerical += std::abs(q.at(name));
        numerical_errors[j] = numerical;
        if (options.plane_value_errors) q["numerical_plane_value_error_over_rt"] = numerical;
        q["plane_value_error_estimate_over_rt"] = options.standard_uncertainty_over_rt.empty() ? numerical
            : std::inner_product(t.composition.begin(), t.composition.end(), options.standard_uncertainty_over_rt.begin(), numerical);
    }
    return numerical_errors;
}

// ALG-STABILITY: cache the original solved-state row uncertainty and supported
struct CompositionRows {
    double sum, charge;

    bool closed() const {
        return std::max(std::abs(sum - 1), std::abs(charge)) <= policy::COMPOSITION_SUM_TOLERANCE.value;
    }
};

CompositionRows composition_rows(const std::vector<double>& x, const std::vector<int>& z) {
    return {std::accumulate(x.begin(), x.end(), 0.0), std::inner_product(x.begin(), x.end(), z.begin(), 0.0)};
}

double material_tolerance(double amount) {
    return policy::ADDITION_MATERIAL_BALANCE.value * std::max(1.0, amount);
}

struct ParentPlane {
    PhasePoint at;
    std::vector<std::vector<double>> chemical;
    double repair_error = 0;
    double feasibility_error = 0;
};

void append_phase(std::vector<double>& coordinates, const HelmholtzModel& model, double temperature,
    const PhaseSpec& phase, const std::vector<double>& x, double amount, double volume) {
    for (auto i : phase.support) coordinates.push_back(std::log(x[i]));
    coordinates.push_back(amount);
    coordinates.push_back(std::log(model.packing_fraction_coefficient(temperature, x) / volume));
}

std::size_t phase_offset(const CompiledSystem& c, std::size_t p) {
    return std::accumulate(c.problem.phases.begin(), c.problem.phases.begin() + p, std::size_t{0},
        [](auto width, const auto& phase) { return width + phase.support.size() + 2; });
}

ParentPlane repair_inventory(const CompiledSystem& c, ParentPlane parent, StabilityReport& report,
    const StandardTerm* standard, const std::vector<double>& multipliers, const std::vector<double>& solid_amounts) {
    auto& at = parent.at;
    const auto species = c.n_feed.size();
    double correction_total = 0;
    const auto& z = c.model->parameters().charge_number;
    report.standard_over_rt = (standard ? *standard : at.standard).derivative[0];
    report.plane_over_rt.assign(species, 0.0);
    for (std::size_t k = 0; k < c.rank; ++k)
        for (std::size_t i = 0; i < species; ++i) report.plane_over_rt[i] += c.B[k][i] * multipliers[k];

    std::vector<std::pair<std::size_t, std::size_t>> cells;
    for (std::size_t p = 0; p < at.amount.size(); ++p)
        if (at.amount[p] > 0) for (auto i : c.problem.phases[p].support) cells.emplace_back(p, i);
    Eigen::MatrixXd balances = Eigen::MatrixXd::Zero(c.rank + at.amount.size(), cells.size());
    Eigen::VectorXd n(cells.size());
    Eigen::VectorXd target = Eigen::VectorXd::Zero(balances.rows());
    for (std::size_t k = 0; k < c.rank; ++k) target[k] = c.balance[k];
    for (std::size_t j = 0; j < cells.size(); ++j) {
        const auto [p, i] = cells[j];
        n[j] = at.amount[p] * at.composition[p][i];
        for (std::size_t k = 0; k < c.rank; ++k) balances(k, j) = c.B[k][i];
        balances(c.rank + p, j) = z[i];
    }
    // Fixed solids contribute to the same conserved inventory. They cannot donate fluid.
    for (std::size_t s = 0; s < c.solids.size(); ++s)
        for (std::size_t k = 0; k < c.rank; ++k) target[k] -= solid_amounts[s] * c.solids[s].balance[k];
    Eigen::VectorXd defect = target;
    for (Eigen::Index j = 0; j < n.size(); ++j) defect -= balances.col(j) * n[j];
    Eigen::MatrixXd system = balances * n.asDiagonal();
    for (Eigen::Index k = 0; k < system.rows() && system.cols(); ++k) {
        const double scale = system.row(k).cwiseAbs().maxCoeff();
        if (scale == 0) continue;
        system.row(k) /= scale;
        defect[k] /= scale;
    }
    auto repaired = at.composition;
    Eigen::VectorXd intended(n.size());
    if (n.size()) intended = n.cwiseProduct(system.completeOrthogonalDecomposition().solve(defect));
    for (std::size_t j = 0; j < cells.size(); ++j) {
        const auto [p, i] = cells[j];
        double amount = n[j] + intended[j];
        if (!(amount > 0)) amount = n[j] * std::exp(intended[j] / n[j]);
        if (!(std::isfinite(amount) && amount > 0))
            throw std::domain_error("stability correction destroys positive support");
        repaired[p][i] = amount;
        target -= balances.col(j) * amount;
    }
    const double tolerance = material_tolerance(c.feed_total);
    if (!target.allFinite() || target.lpNorm<Eigen::Infinity>() > tolerance)
        throw std::domain_error("stability amount correction applied balance defect");
    for (std::size_t p = 0; p < at.amount.size(); ++p) {
        const auto& phase = c.problem.phases[p];
        const auto before = at.amount[p];
        auto original = at.composition[p];
        if (before > 0) {
            at.amount[p] = std::accumulate(repaired[p].begin(), repaired[p].end(), 0.0);
            for (auto i : phase.support) at.composition[p][i] = repaired[p][i] / at.amount[p];
        }
        auto q = phase_energy(*c.model, at.temperature, at.pressure, at.volume[p], at.composition[p],
            report.standard_over_rt, &at.derivative[p]);
        auto& mu = parent.chemical.emplace_back(species, 0.0);
        double contraction = 0;
        for (auto i : phase.support) {
            const double x = at.composition[p][i];
            mu[i] = std::log(x / at.volume[p]) + at.derivative[p].gradient[2 + i] + report.standard_over_rt[i];
            contraction += x * (mu[i] - report.plane_over_rt[i]);
            const double dn = at.amount[p] * x - before * original[i];
            parent.repair_error += std::abs(dn * (mu[i] - report.plane_over_rt[i]));
        }
        const auto& x = at.composition[p];
        const auto rows = composition_rows(x, z);
        if (!rows.closed()) throw std::domain_error("stability candidate arithmetic feasibility failure");
        q["charge_residual"] = rows.charge;
        q["normalization_residual"] = std::accumulate(x.begin(), x.end(), -1.0);
        q["amount_mol"] = at.amount[p];
        q["tpd_over_rt"] = q.at("g_over_rt") - std::inner_product(x.begin(), x.end(), report.plane_over_rt.begin(), 0.0);
        q["present_identity_defect_over_rt"] = q["tpd_over_rt"] - present_phase_residual_distance(contraction, q.at("pressure_row"));
        report.present_phases.push_back(std::move(q));
        append_phase(report.candidate_coordinates, *c.model, at.temperature, phase, x, at.amount[p], at.volume[p]);
    }
    // Check the inventory represented by the stored log coordinates as well as the physical amounts.
    for (std::size_t j = 0; j < cells.size(); ++j) {
        const auto [p, i] = cells[j];
        const double x = at.composition[p][i];
        const double physical = at.amount[p] * x;
        const double logged = at.amount[p] * std::exp(std::log(x));
        const double applied = repaired[p][i] - n[j];
        const double rounding = std::abs(physical - repaired[p][i]) + std::abs(logged - physical);
        target -= balances.col(j) * (logged - repaired[p][i]);
        correction_total += std::abs(applied) + rounding;
        parent.feasibility_error += (std::abs(applied) + std::abs(intended[j] - applied) + rounding)
            * std::abs(parent.chemical[p][i]);
    }
    if (!target.allFinite() || target.lpNorm<Eigen::Infinity>() > tolerance)
        throw std::domain_error("stability candidate arithmetic feasibility failure");
    for (auto& quantities : report.present_phases) {
        quantities["correction_l1_mol"] = correction_total;
        quantities["feasibility_estimate_over_rt"] = parent.feasibility_error;
    }
    return parent;
}

ParentPlane parent_plane(const CompiledSystem& c, const EquilibriumResult& state, StabilityReport& report,
    const StandardTerm* standard = nullptr) {
    if (!state.has_state() || state.model_identity != c.model->identity() || !state.declaration)
        throw std::invalid_argument("stability test requires this model's accepted declared result");
    if (const auto diff = declared_state_difference(*state.declaration, c.problem); !diff.empty())
        throw std::invalid_argument("stability result/declaration mismatch: " + diff);
    ParentPlane parent{c.prepare(state.coordinates), {}};
    auto& at = parent.at;
    const auto raw = state.held_species.empty() ? c.evaluate_at(at) : classify_result(c, state).evaluate_at(at);
    if (raw.values != state.residuals) throw std::invalid_argument("stability result/input identity mismatch");
    return repair_inventory(c, std::move(parent), report, standard, state.multipliers, state.solid_amounts);
}

struct GibbsIntegral {
    long double value, floor, quadrature;
    bool qualified;
    int panels;
};

GibbsIntegral integrate_motion(const CompiledSystem& c, const PhasePoint& a, const StabilityReport& plane,
    long double v0, long double dv, const std::vector<long double>& n0, const std::vector<long double>& dn,
    const std::vector<double>& direction) {
    using Sample = std::pair<long double, long double>;
    const auto ns = c.n_feed.size();
    const long double rt = GAS_CONSTANT_J_PER_MOL_K * a.temperature;
    const long double n_total = std::accumulate(n0.begin(), n0.end(), 0.0L);
    const long double dn_total = std::accumulate(dn.begin(), dn.end(), 0.0L);
    const auto sample = [&](long double t) -> Sample {
        const auto N = n_total + t * dn_total;
        const auto V = v0 + t * dv;
        if (!(N > 0 && V > 0)) throw std::domain_error("nonpositive Gibbs path");
        std::vector<double> x(ns);
        for (std::size_t i = 0; i < ns; ++i) x[i] = (n0[i] + t * dn[i]) / N;
        const double v = V / N;
        ReferenceTaylorError error;
        const auto action = c.model->reference_taylor(a.temperature, v, x, direction, {}, 0, false, &error);
        if (!error.cause.empty()) throw std::domain_error(error.cause);
        if (action.contraction.empty() || action.status != PropertyActionStatus::Available
            || !(error.fixed.at(0) >= 0 && error.pressure_floor.at(0) >= 0))
            throw std::domain_error("directional Gibbs error unavailable");
        const long double mechanical = (a.pressure - error.pressure[0]) * dv / rt;
        long double value = action.contraction[0] + mechanical;
        long double scale = std::abs(action.contraction[0]) + std::abs(mechanical);
        const auto d = c.model->evaluate(a.temperature, v, x, DerivativeOrder::IsothermalPhaseHessian);
        long double chart = 0;
        const auto width = d.gradient.size();
        for (std::size_t j = 1; j < 2 + ns; ++j) {
            const long double shift = j == 1 ? v - V / N : x[j - 2] - (n0[j - 2] + t * dn[j - 2]) / N;
            long double gradient = dv * (d.hessian[width + j] + (j == 1 ? 1 / (v * v) : -1 / v));
            for (std::size_t i = 0; i < ns; ++i) if (x[i] > 0)
                gradient += dn[i] * (d.hessian[(2 + i) * width + j] + (j == 1 ? -1 / v : j == 2 + i ? 1 / x[i] : 0));
            chart += std::abs(shift * gradient);
        }
        for (std::size_t i = 0; i < ns; ++i) if (x[i] > 0) {
            const long double term = std::log(static_cast<long double>(x[i])) + plane.standard_over_rt[i] - plane.plane_over_rt[i];
            value += dn[i] * term;
            scale += std::abs(dn[i]) * (std::abs(term) + std::abs(plane.standard_over_rt[i]) + std::abs(plane.plane_over_rt[i]));
            chart += std::abs(dn[i] - direction[i]) * std::abs(d.gradient[2 + i] - std::log(v));
        }
        return {value, chart + error.fixed[0] + std::abs(dv / rt) * error.pressure_floor[0]
            + (8 * ns + 24) * std::numeric_limits<long double>::epsilon() * scale};
    };
    constexpr int cap = 128;
    std::array<std::optional<Sample>, cap + 1> samples;
    long double previous = NAN;
    long double last_floor = NAN;
    bool refined = false;
    for (int n = 4; n <= cap; n *= 2) {
        long double integral = 0;
        long double floor = 0;
        for (int i = 0; i <= n; ++i) {
            auto& node = samples[i * (cap / n)];
            if (!node) node = sample(static_cast<long double>(i) / n);
            const long double weight = static_cast<long double>(i == 0 || i == n ? 1 : i % 2 ? 4 : 2) / (3 * n);
            integral += weight * node->first;
            floor += weight * node->second;
        }
        const auto quadrature = std::abs(integral - previous) / 15;
        const bool next_refined = quadrature <= floor + last_floor;
        const bool qualified = n >= 32 && refined && next_refined;
        if (qualified || n == cap) return {integral, floor, quadrature, qualified, n};
        previous = integral;
        last_floor = floor;
        refined = next_refined;
    }
    throw std::logic_error("empty Gibbs integration schedule");
}

GibbsDifference integrate_split(const CompiledSystem& c, const ParentPlane& parent, const StabilityReport& plane,
    const CompiledSystem& split_c, const EquilibriumResult& split, std::size_t donor, const StabilityOptions& options,
    const std::vector<double>& row_errors) {
    GibbsDifference out;
    if (split.model_identity != c.model->identity() || split_c.model->identity() != c.model->identity())
        throw std::domain_error("Gibbs split endpoints use different models");
    StabilityReport end;
    const auto after = parent_plane(split_c, split, end);
    [[maybe_unused]] const core::ScopedX87Precision precision;
    const auto& a = parent.at;
    const auto& b = after.at;
    if (b.amount.size() != 2 || donor >= a.amount.size() || !(a.amount[donor] > 0 && b.amount[0] > 0 && b.amount[1] > 0)
        || a.temperature != b.temperature || a.pressure != b.pressure)
        throw std::domain_error("Gibbs split endpoints require a fixed-T/P donor and two fluid phases");
    out.coordinates = end.candidate_coordinates;
    const auto& trial = end.present_phases.back();
    const auto& remaining = end.present_phases.front();
    const auto ns = c.n_feed.size();
    const long double v0 = static_cast<long double>(a.amount[donor]) * a.volume[donor];
    const long double dv = static_cast<long double>(b.amount[0]) * b.volume[0] - v0;
    std::vector<long double> n0(ns), dn(ns), added(ns);
    std::vector<double> direction(ns);
    long double plane_work = 0;
    long double uncertainty = parent.repair_error + after.repair_error + b.amount.back() * energy_estimate(trial);
    long double standards = 0;
    long double parent_uncertainty = 0;
    long double standard_uncertainty = 0;
    for (std::size_t i = 0; i < ns; ++i) {
        n0[i] = static_cast<long double>(a.amount[donor]) * a.composition[donor][i];
        dn[i] = static_cast<long double>(b.amount[0]) * b.composition[0][i] - n0[i];
        added[i] = static_cast<long double>(b.amount[1]) * b.composition[1][i];
        if (n0[i] == 0 && dn[i] != 0) throw std::domain_error("Gibbs path changes positive support");
        direction[i] = dn[i];
        plane_work += (dn[i] + added[i]) * plane.plane_over_rt[i];
        const auto motion = std::abs(dn[i]) + added[i];
        parent_uncertainty += motion * row_errors[i];
        if (!options.standard_uncertainty_over_rt.empty()) standard_uncertainty += motion * options.standard_uncertainty_over_rt[i];
        standards += added[i] * std::abs(end.standard_over_rt[i] - plane.standard_over_rt[i]);
    }
    for (const auto& balance : c.B) {
        long double defect = 0;
        for (std::size_t i = 0; i < ns; ++i) defect += (dn[i] + added[i]) * balance[i];
        if (std::abs(defect) > material_tolerance(a.amount[donor]))
            throw std::domain_error("split does not conserve donor inventory");
    }
    long double trial_g = trial.at("g_over_rt");
    for (std::size_t i = 0; i < ns; ++i) trial_g -= static_cast<long double>(b.composition[1][i]) * plane.plane_over_rt[i];
    uncertainty += standards + std::abs(plane_work) + parent_uncertainty + standard_uncertainty;
    const auto& before = plane.present_phases[donor];
    const long double g0 = static_cast<long double>(a.amount[donor]) * before.at("g_over_rt");
    const long double g1 = static_cast<long double>(b.amount[0]) * remaining.at("g_over_rt");
    const long double g2 = static_cast<long double>(b.amount[1]) * trial.at("g_over_rt");
    const auto endpoint = g1 + g2 - g0;
    const double energy = a.amount[donor] * energy_estimate(before) + b.amount[0] * energy_estimate(remaining)
        + b.amount[1] * energy_estimate(trial);
    const double gamma = (ns + 3) * std::numeric_limits<double>::epsilon();
    const double sum_error = gamma / (1 - gamma) * (std::abs(g0) + std::abs(g1) + std::abs(g2));
    const double feasible = parent.feasibility_error + after.feasibility_error;
    const auto endpoint_error = energy + sum_error + feasible + parent.repair_error + after.repair_error
        + std::abs(plane_work) + parent_uncertainty + standard_uncertainty;
    const auto [integral, floor, quadrature, qualified, n] = integrate_motion(c, a, plane, v0, dv, n0, dn, direction);
    const auto delta = integral + b.amount[1] * trial_g + plane_work;
    const auto error = uncertainty + floor + quadrature;
    out.quantities = {{"gibbs_change_over_rt_mol", delta}, {"complete_error_over_rt_mol", error},
        {"endpoint_gibbs_change_over_rt_mol", endpoint}, {"endpoint_error_over_rt_mol", endpoint_error},
        {"endpoint_energy_error_over_rt_mol", energy}, {"endpoint_summation_error_over_rt_mol", sum_error},
        {"endpoint_feasibility_error_over_rt_mol", feasible},
        {"repair_error_over_rt_mol", parent.repair_error + after.repair_error},
        {"parent_error_over_rt_mol", parent_uncertainty}, {"standard_error_over_rt_mol", standard_uncertainty},
        {"inventory_plane_over_rt_mol", plane_work},
        {"reference_error_over_rt_mol", standards}, {"quadrature_error_over_rt_mol", quadrature},
        {"integration_floor_over_rt_mol", floor}, {"integral_qualified", qualified}, {"quadrature_panels", n}};
    if (qualified && std::isfinite(error)) out.status = delta < -error ? GibbsDifferenceStatus::Decrease
        : delta > error ? GibbsDifferenceStatus::NoDecrease : GibbsDifferenceStatus::Overlap;
    else {
        out.cause = "incomplete Gibbs integral refinement";
        if (capped_gibbs_descent(delta, error, endpoint, endpoint_error, end.standard_over_rt, plane.standard_over_rt)
            == CappedGibbsDescent::Resolved) out.status = GibbsDifferenceStatus::Decrease;
    }
    return out;
}

} // namespace
// At fixed T,P the solid Gibbs terms are linear. Subtract the same
// conserved plane from both phases before summing their small changes.
// A subtraction of two extensive endpoint objectives loses this decrease
// near onset, even when the material and stationarity rows are resolved.
std::pair<double,double> solid_gibbs_change(const CompiledSystem& c, const PhasePoint& before,
    const PhasePoint& after, const std::vector<double>& cost_errors) {
    [[maybe_unused]] const core::ScopedX87Precision precision;
    StabilityReport plane, endpoint;
    const auto repair = [&](const PhasePoint& at, StabilityReport& report) {
        std::vector<double> amounts;
        for (const auto& solid : c.solids) amounts.push_back(solid.column ? at.point[*solid.column] : 0.);
        return repair_inventory(c, {at, {}}, report, nullptr,
            {at.point.begin() + c.primal_size, at.point.end()}, amounts);
    };
    const auto parent = repair(before, plane), child = repair(after, endpoint);
    const auto& a = parent.at;
    const auto& b = child.at;
    const auto ns = c.n_feed.size();
    long double delta = 0, error = parent.repair_error + child.repair_error;
    for (std::size_t p = 0; p < a.amount.size(); ++p) {
        const long double v0 = static_cast<long double>(a.amount[p]) * a.volume[p];
        const long double dv = static_cast<long double>(b.amount[p]) * b.volume[p] - v0;
        std::vector<long double> n0(ns), dn(ns);
        std::vector<double> direction(ns);
        for (std::size_t i = 0; i < ns; ++i) {
            n0[i] = static_cast<long double>(a.amount[p]) * a.composition[p][i];
            dn[i] = static_cast<long double>(b.amount[p]) * b.composition[p][i] - n0[i];
            direction[i] = dn[i];
        }
        const auto integral = integrate_motion(c, a, plane, v0, dv, n0, dn, direction);
        if (!integral.qualified) throw std::domain_error("incomplete solid Gibbs integral refinement");
        delta += integral.value;
        error += integral.floor + integral.quadrature;
    }
    for (std::size_t s = 0; s < c.solids.size(); ++s) if (const auto column = c.solids[s].column) {
        const double dn = after.point[*column] - before.point[*column];
        delta -= dn * c.solid_affinity(before,s);
        error += std::abs(dn) * cost_errors[s];
    }
    return {delta, error};
}

// EqID michelsen_modified_tangent_plane: J_ij = F_ij + 1 + p_i p_j / p_V, p_i = 1/v - F_iV, p_V = -F_VV - 1/v^2.
std::vector<double> tangent_plane_jacobian(const HelmholtzDerivatives& d, double v, const std::vector<std::size_t>& support) {
    const std::size_t width = d.gradient.size(), n = support.size();
    const double pv = -d.hessian[width + 1] - 1.0 / (v * v);
    std::vector<double> p(n), J(n * n);
    for (std::size_t a = 0; a < n; ++a) p[a] = 1.0 / v - d.hessian[(2 + support[a]) * width + 1];
    for (std::size_t a = 0; a < n; ++a) for (std::size_t b = 0; b < n; ++b)
        J[a * n + b] = d.hessian[(2 + support[a]) * width + 2 + support[b]] + 1.0 + p[a] * p[b] / pv;
    return J;
}

// Preserve the chemical rows of a fitting trial already within the charge tolerance.
std::vector<double> reconstruct_trial_composition(std::vector<double> w,
    const std::vector<std::size_t>& support, const std::vector<int>& z, PhaseKind kind, bool* pivot_only, bool keep_charge) {
    if (support.empty() || z.size() != w.size()) throw std::invalid_argument("invalid reconstruction support");
    double positive = 0, negative = 0;
    std::optional<std::size_t> plus, minus;
    for (auto i : support) {
        if (i >= w.size()) throw std::invalid_argument("trial support index out of range");
        if (!(std::isfinite(w[i]) && w[i] > 0)) throw std::domain_error("nonpositive/nonfinite trial composition");
        if (z[i] > 0) {
            positive += z[i] * w[i];
            if (!plus || w[i] > w[*plus]) plus = i;
        }
        if (z[i] < 0) {
            negative -= z[i] * w[i];
            if (!minus || w[i] > w[*minus]) minus = i;
        }
    }
    if (plus.has_value() != minus.has_value()) throw std::domain_error("one-sign trial support");
    const auto sum = [&] {
        return std::accumulate(support.begin(), support.end(), 0.0, [&](double s, auto i) { return s + w[i]; });
    };
    const auto charge = [&](double total) {
        return std::accumulate(support.begin(), support.end(), 0.0,
            [&](double q, auto i) { return q + z[i] * (w[i] / total); });
    };
    const auto normalize = [&](double total) {
        if (!(std::isfinite(total) && total > 0)) throw std::domain_error("trial normalization failed");
        for (auto i : support) w[i] /= total;
    };
    const double total = sum();
    if (!(std::isfinite(total) && total > 0)) throw std::domain_error("trial normalization failed");
    const double tolerance = policy::COMPOSITION_SUM_TOLERANCE.value;
    bool close_charge = plus && (!keep_charge || std::abs(charge(total)) > tolerance);
    if (close_charge && kind == PhaseKind::Liquid) {
        std::vector<double> charges(w.size(), 0.0);
        for (auto i : support) charges[i] = z[i];
        close_charge = !exact_zero_dot(charges, w);
    }
    if (close_charge && kind == PhaseKind::Vapor) {
        const double shift = 0.5 * (std::log(negative) - std::log(positive));
        for (auto i : support) if (z[i]) w[i] = std::exp(std::log(w[i]) + (z[i] > 0 ? shift : -shift));
    } else if (close_charge) {
        const double ratio = std::sqrt(negative / positive);
        if (pivot_only && std::isfinite(ratio) && ratio > 0
            && std::any_of(support.begin(), support.end(), [&](auto i) {
                return (z[i] > 0 && w[i] * ratio == 0) || (z[i] < 0 && w[i] / ratio == 0);
            })) *pivot_only = std::abs(total - 1) <= tolerance && std::abs(charge(1)) <= tolerance;
        if (!pivot_only || !*pivot_only)
            for (auto i : support) {
                if (z[i] > 0) w[i] *= ratio;
                if (z[i] < 0) w[i] /= ratio;
            }
    }
    normalize(close_charge ? sum() : total);
    if (close_charge && kind == PhaseKind::Liquid) {
        const double q = charge(1);
        if (q > 0) w[*minus] += q / (-z[*minus]);
        if (q < 0) w[*plus] += (-q) / z[*plus];
        normalize(sum());
    } else if (!plus) {
        const auto pivot = *std::max_element(support.begin(), support.end(), [&](auto a, auto b) { return w[a] < w[b]; });
        w[pivot] += 1 - sum();
    }
    if (!std::all_of(support.begin(), support.end(), [&](auto i) { return std::isfinite(w[i]) && w[i] > 0; }))
        throw std::domain_error("reconstruction destroys support");
    if (std::abs(sum() - 1) > tolerance || std::abs(charge(1)) > tolerance)
        throw std::domain_error("trial reconstruction arithmetic residual");
    return w;
}

namespace {
void spend_credit(const DriverLimits& limits, Quantities& work) {
    if (!limits.spend(limits.evaluations, limits.evaluation_cap)) limits.check();
    ++work["recovery_density_credits"];
}
struct Reservoir {
    const CompiledSystem& system;
    std::size_t liquid;
    const std::vector<double>& retry;
    EquilibriumResult& restart;
    Eigen::MatrixXd transfer;
    const DriverLimits* declaration_limits = nullptr;
};

// Factor the scaled vapor columns once. Factoring against all species gives the
// withdrawal map and its transpose maps the vapor chemical potentials to the plane.
void reservoir_plane(Reservoir& r, const CompiledSystem& vapor, const EquilibriumResult& solved,
    const ParentPlane& candidate, StabilityReport& report) {
    const auto& c = r.system;
    const auto& support = vapor.problem.phases.front().support;
    Eigen::MatrixXd balances(c.rank, c.n_feed.size());
    for (std::size_t k = 0; k < c.rank; ++k) {
        auto row = balances.row(k);
        row = Eigen::Map<const Eigen::RowVectorXd>(c.B[k].data(), row.size());
        row /= row.cwiseAbs().maxCoeff();
    }
    const Eigen::MatrixXd vapor_balances = balances(Eigen::all, support);
    const auto factor = vapor_balances.completeOrthogonalDecomposition();
    if (factor.rank() != vapor_balances.cols()) throw std::domain_error("vapor inventory is underdetermined");
    const Eigen::MatrixXd map = factor.solve(balances);
    const Eigen::MatrixXd defect = vapor_balances * map - balances;
    Eigen::VectorXd charge = Eigen::VectorXd::Zero(balances.cols());
    const auto& liquid = c.problem.phases[r.liquid].support;
    for (auto i : liquid) charge[i] = c.model->parameters().charge_number[i];
    const Eigen::VectorXd gauge = defect * charge / charge.squaredNorm();
    double reach = 0;
    for (auto i : liquid)
        reach = std::max(reach, (defect.col(i) - gauge * charge[i]).lpNorm<Eigen::Infinity>());
    if (!(reach <= policy::ADDITION_MATERIAL_BALANCE.value))
        throw std::domain_error("neutral liquid directions outside vapor inventory span");

    r.transfer = Eigen::MatrixXd::Zero(balances.cols(), balances.cols());
    r.transfer(support, Eigen::all) = map;
    const auto& mu = candidate.chemical.front();
    const Eigen::VectorXd plane = r.transfer.transpose() * Eigen::Map<const Eigen::VectorXd>(mu.data(), mu.size());
    report.plane_over_rt.assign(plane.data(), plane.data() + plane.size());
    auto& q = report.present_phases.front();
    q["reservoir_reachability_residual"] = reach;
    double residual = 0;
    for (auto i : support)
        residual = std::max(residual, std::abs(plane[i] - mu[i]));
    q["reservoir_plane_residual_over_rt"] = residual;
    if (!(residual <= c.problem.solver_options.value(policy::row)))
        throw std::domain_error("vapor reservoir plane residual exceeds row criterion");
    auto amount = solved.mole_fractions;
    for (auto& n : amount) n *= solved.amounts[0];
    const double inventory_error = largest_difference(matvec(c.B, amount), c.balance);
    q["reservoir_inventory_error_mol"] = inventory_error;
    if (!(inventory_error <= material_tolerance(c.feed_total)))
        throw std::domain_error("closed vapor fails original inventory");
}

GibbsDifference relaxed_split(const CompiledSystem& c, const PhasePoint& at, const StabilityTrial& trial, std::size_t p,
    const ParentPlane& parent, const StabilityReport& plane, const std::vector<double>& rows, const StabilityOptions& options, Quantities& work) {
    GibbsDifference out;
    StageWork stages;
    try {
        EquilibriumProblem local;
        local.temperature = FreeValue::fixed(at.temperature);
        local.pressure = FreeValue::fixed(at.pressure);
        local.reactions = c.problem.reactions;
        local.standard_gibbs_j_per_mol = c.problem.standard_gibbs_j_per_mol;
        local.source_reference = c.problem.source_reference;
        local.solver_options = c.problem.solver_options;
        local.phases = {c.problem.phases[p], trial.phase};
        local.phases[1].kind = PhaseKind::Vapor;
        local.phases[1].name = "reaction-relaxed-trial";
        const std::vector<double>* guess[] = {&at.composition[p], &trial.composition};
        const double volume[] = {at.volume[p], trial.quantities.at("volume_m3_per_mol")};
        for (std::size_t j = 0; j < 2; ++j) {
            local.phases[j].amount = AmountSpec{};
            local.phases[j].composition_guess.clear();
            for (const auto i : local.phases[j].support)  // compilation reads guesses in support order
                local.phases[j].composition_guess.push_back((*guess[j])[i]);
            local.phases[j].packing_guess = c.model->packing_fraction_coefficient(at.temperature, *guess[j]) / volume[j];
        }
        for (const double x : at.composition[p]) local.feed.values.push_back(at.amount[p] * x);
        auto compiled = compile_reaction_relaxed_split(*c.model, local);
        // The donor split fixes the parent's intensives and reaction references.
        compiled.fixed_standard = at.standard;
        const auto limits = DriverLimits::recovery_allowance(std::chrono::steady_clock::time_point::max(),
            static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value));
        const auto start = [&] {
            try { return boundary_start(compiled, true, &limits, &stages); }
            catch (...) {  // a refused initialization keeps its sub-solve work, with no driver invocation
                work["iterations"] += stages.iterations;
                work["evaluations"] += stages.evaluations;
                work["hessian_calls"] += stages.hessian_calls;
                throw;
            }
        }();
        core::Scope scope("reaction_relaxed_split");
        auto split = run_driver(compiled, start, structural_result(compiled, scope), scope, nullptr,
            &limits, Attempt::Cold, {}, false, false, Retry::None);
        std::move(stages).report(split);
        count_driver(work, split, "split_driver_invocations");
        if (!split.success) throw std::runtime_error(split.message);
        limits.check();
        out = integrate_split(c, parent, plane, compiled, split, p, options, rows);
    } catch (const std::exception& error) { rethrow_driver_defect(error); out.cause = error.what(); }
    return out;
}

// The one mapping of a split comparison to trial evidence: decrease, no decrease, or unavailable with its cause.
void classify_split(const CompiledSystem& c, const StabilityReport& report, StabilityTrial& trial, const GibbsDifference& d) {
    auto check = d.quantities;
    check["admitted"] = d.status != GibbsDifferenceStatus::Unavailable;
    trial.evidence = d.status == GibbsDifferenceStatus::Decrease ? "numerically_resolved_descending_split_with_estimated_uncertainty"
        : d.status == GibbsDifferenceStatus::NoDecrease ? "no_resolved_descent" : "indeterminate";
    trial.resolved_descent = d.status == GibbsDifferenceStatus::Decrease;
    if (d.status == GibbsDifferenceStatus::Overlap) trial.message += "; reaction-relaxed split: split Gibbs difference overlaps zero";
    if (!d.cause.empty()) trial.message += "; reaction-relaxed split: " + d.cause;
    if (d.status != GibbsDifferenceStatus::Unavailable) {
        // Parent phases in their order with the repaired local donor substituted, then the repaired trial.
        const auto offset = phase_offset(c, *trial.donor), width = c.problem.phases[*trial.donor].support.size() + 2;
        trial.split_coordinates = report.candidate_coordinates;
        std::copy(d.coordinates.begin(), d.coordinates.begin() + width, trial.split_coordinates.begin() + offset);
        trial.split_coordinates.insert(trial.split_coordinates.end(), d.coordinates.begin() + width, d.coordinates.end());
        auto& q = trial.quantities;
        q["split_beta_mol"] = check["beta_mol"] = d.coordinates.end()[-2];
        const bool integral = check.at("integral_qualified");
        q["split_delta_g_over_rt"] = check.at(integral ? "gibbs_change_over_rt_mol" : "endpoint_gibbs_change_over_rt_mol");
        q["split_error_estimate_over_rt"] = check.at(integral ? "complete_error_over_rt_mol" : "endpoint_error_over_rt_mol");
    }
    trial.split_checks.push_back(std::move(check));
}

void optimize_trial(const CompiledSystem& compiled, const std::vector<double>& seed, double eta,
    StabilityTrial& trial, Quantities& work, const DriverLimits* limits) {
    core::Scope scope("tangent_plane_trial");
    auto optimizer = run_driver(compiled, trial_coordinates(compiled, seed, eta), structural_result(compiled, scope),
        scope, &trial.raw_coordinates, limits, Attempt::Cold, {}, false, true);
    core::retain_first(trial.optimizer.first_numerical_failure, optimizer.first_numerical_failure);
    optimizer.first_numerical_failure = std::move(trial.optimizer.first_numerical_failure);
    trial.optimizer = std::move(optimizer);
    count_driver(work, trial.optimizer, "trial_driver_invocations");
    trial.message = trial.optimizer.message;
}

void dominant_charge_pair_midpoint(std::vector<double>& x, const std::vector<std::size_t>& support,
                                  const std::vector<int>& z) {
    std::size_t positive = support.front(), negative = support.front();
    double largest_positive = 0.0, largest_negative = 0.0;
    for (auto i : support) {
        const double charge = z[i] * x[i];
        if (charge > largest_positive) {
            largest_positive = charge;
            positive = i;
        }
        if (charge < largest_negative) {
            largest_negative = charge;
            negative = i;
        }
        x[i] *= 0.5;
    }
    const double difference = static_cast<double>(z[positive]) - z[negative];
    x[positive] -= 0.5 * z[negative] / difference;
    x[negative] += 0.5 * z[positive] / difference;
}

// Check what the driver will read, including rounding through the log-fraction chart.
void check_seed_inventory(const CompiledSystem& c, const std::vector<PhaseSpec>& phases,
    const std::vector<double>& seed, Quantities& checks, const PhasePoint* before = nullptr) {
    const auto& z = c.model->parameters().charge_number;
    std::vector<double> inventory(z.size());
    double total = 0, charge = 0, largest = 0;
    std::size_t offset = 0;
    for (const auto& phase : phases) {
        const double amount = seed[offset + phase.support.size()];
        std::vector<double> x(z.size());
        for (auto i : phase.support) {
            x[i] = std::exp(seed[offset++]);
            inventory[i] += amount * x[i];
        }
        offset += 2;
        const auto rows = composition_rows(x, z);
        if (!(amount >= 0 && rows.closed())) throw std::domain_error("invalid phase inventory in seed");
        largest = std::max(largest, std::abs(rows.charge));
        charge += rows.charge * amount;
        total += amount;
    }
    checks["max_phase_charge_residual"] = largest;
    checks["total_charge_mol"] = charge;
    // For explicit tests, fixed solids retain their original share of the inventory.
    if (before && !c.solids.empty()) {
        for (std::size_t p = 0; p < before->amount.size(); ++p)
            for (std::size_t i = 0; i < inventory.size(); ++i)
                inventory[i] -= before->amount[p] * before->composition[p][i];
    } else {
        for (std::size_t i = 0; i < inventory.size(); ++i) inventory[i] -= c.n_feed[i];
    }
    const double moiety = maximum_abs(matvec(c.B, inventory));
    checks["moiety_error_mol"] = moiety;
    if (!c.has_reaction) checks["component_error_mol"] = maximum_abs(inventory);
    if (!(std::abs(charge) <= policy::COMPOSITION_SUM_TOLERANCE.value * total
        && moiety <= material_tolerance(c.feed_total)
        && (c.has_reaction || maximum_abs(inventory) <= material_tolerance(c.feed_total))))
        throw std::domain_error("seed loses conserved inventory");
}

void conserved_split_check(const CompiledSystem& c, const ParentPlane& parent, StabilityTrial& trial, StabilityReport& report,
    const StabilityOptions& options, const DriverLimits* limits, const Reservoir* reservoir, bool relaxed = false, bool fitting = false) {
    auto& q = trial.quantities;
    const auto& at = parent.at;
    const auto& w = trial.composition;
    auto withdraw = w;
    if (reservoir) Eigen::Map<Eigen::VectorXd>(withdraw.data(), withdraw.size()) =
        reservoir->transfer * Eigen::Map<const Eigen::VectorXd>(w.data(), w.size());
    const double transferred = std::accumulate(withdraw.begin(), withdraw.end(), 0.0);
    double capacity = 0;
    for (std::size_t p = 0; p < at.amount.size(); ++p) {
        if (!(at.amount[p] > 0)) continue;
        double beta = transferred > 0 ? at.amount[p] / transferred : INFINITY;
        for (std::size_t i = 0; i < w.size(); ++i)
            if (withdraw[i] > 0) beta = std::min(beta, at.amount[p] * at.composition[p][i] / withdraw[i]);
        if (std::isfinite(beta) && beta > capacity) {
            capacity = beta;
            trial.donor = p;
        }
    }
    // The reservoir has its own signed transfer. Supplied points never start a search.
    const bool collective = !trial.donor && !reservoir && !options.evaluate_supplied_trials && !fitting;
    std::vector<std::vector<double>> takes(at.amount.size());
    if (trial.donor) takes[*trial.donor] = withdraw;
    else if (collective) {
        auto transfer = donor_transfer(c, at, w);
        if (transfer.status != InventoryStatus::Optimal) {
            trial.evidence = "indeterminate";
            trial.message = inventory_cause(transfer.status);
            return;
        }
        capacity = transfer.capacity;
        takes = std::move(transfer.per_mole);
    }
    if (!(capacity > 0)) {
        trial.evidence = options.evaluate_supplied_trials ? "evaluated_without_positive_donor" : "negative_plane_without_positive_donor";
        trial.message = collective ? "no positive conserved withdrawal" : "no_positive_full_support_donor";
        return;
    }
    const auto& system = reservoir ? reservoir->system : c;
    const double inventory_limit = material_tolerance(c.feed_total);
    const auto& z = c.model->parameters().charge_number;
    const auto transfer_work = [&](const std::vector<double>& y, double amount) {
        auto defect = y;
        for (std::size_t p = 0; p < takes.size(); ++p) {
            const auto& take = takes[p];
            if (take.empty()) continue;
            const auto rows = composition_rows(take, z);
            if (!(std::abs(rows.charge) <= policy::COMPOSITION_SUM_TOLERANCE.value * rows.sum))
                throw std::domain_error("charged donor withdrawal");
            for (std::size_t i = 0; i < y.size(); ++i) {
                const double available = at.amount[p] * at.composition[p][i];
                if (!(take[i] >= 0 && amount * take[i] <= available + inventory_limit))
                    throw std::domain_error("donor withdrawal outside inventory");
                defect[i] -= take[i];
            }
        }
        if (!(amount * maximum_abs(matvec(c.B, defect)) <= inventory_limit))
            throw std::domain_error("donor withdrawal loses conserved inventory");
        if (!c.has_reaction) for (std::size_t i = 0; i < y.size(); ++i)
            if (!(std::abs(defect[i]) <= policy::ADDITION_MATERIAL_BALANCE.value * y[i]))
                throw std::domain_error("donor withdrawal loses component inventory");
        return std::abs(std::inner_product(defect.begin(), defect.end(), report.plane_over_rt.begin(), 0.0));
    };
    double exchange = 0;
    if (collective) {
        trial.evidence = "indeterminate";
        exchange = transfer_work(w, capacity);
        trial.evidence = "no_resolved_descent";
    }
    const double feasibility = collective ? parent.feasibility_error : 0;
    double chemical = 0, pressure = 0, association = 0, standard = 0;
    const double gamma = (w.size() + 3) * std::numeric_limits<double>::epsilon();
    double arithmetic = 0;
    for (std::size_t p = 0; p < takes.size(); ++p) {
        const auto& take = takes[p];
        if (take.empty()) continue;
        const auto& old = report.present_phases[p];
        chemical += std::inner_product(take.begin(), take.end(), parent.chemical[p].begin(), 0.0);
        const double correction = sum(take) * old.at("pressure_row");
        pressure += correction;
        arithmetic += gamma * (std::abs(q.at("g_over_rt")) + std::abs(correction));
        double norm = 0;
        for (std::size_t i = 0; i < w.size(); ++i) {
            norm += std::abs(take[i]);
            arithmetic += gamma * std::abs(take[i] * parent.chemical[p][i]);
            if (!options.standard_uncertainty_over_rt.empty())
                standard += (std::abs(take[i]) + (collective ? 0 : w[i])) * options.standard_uncertainty_over_rt[i];
        }
        association += norm * old.at("association_energy_estimate_over_rt");
        if (collective) q["donor_" + std::to_string(p) + "_withdrawal_mol"] = capacity * sum(take);
    }
    if (collective && !options.standard_uncertainty_over_rt.empty())
        standard += magnitude_dot(w, options.standard_uncertainty_over_rt);
    const double slope = q.at("g_over_rt") - chemical + pressure;
    if (reservoir) exchange = std::abs(q.at("g_over_rt") - q.at("tpd_over_rt") - chemical);
    if (reservoir && (largest_difference(matvec(system.B, w), matvec(system.B, withdraw)) > inventory_limit
        || exchange > system.problem.solver_options.value(policy::row)))
        throw std::domain_error("vapor transfer does not close inventory or plane");
    const double uncertainty = energy_estimate(q) + association + arithmetic + standard + exchange + feasibility / capacity;
    q["donor_capacity_mol"] = capacity;
    q["donor_chemical_contraction_over_rt"] = chemical;
    q["donor_correction_over_rt"] = slope - q.at("tpd_over_rt");
    q["donor_slope_over_rt"] = slope;
    q["descent_error_estimate_over_rt"] = uncertainty;
    q["standard_error_estimate_over_rt"] = standard;
    q["feasibility_error_estimate_over_rt"] = parent.feasibility_error;
    if (options.evaluate_supplied_trials) {
        trial.evidence = "evaluated";
        return;
    }
    const auto arithmetic_tpd = q.at("summation_estimate_over_rt") + plane_roundoff(trial, report, 2 * w.size() + 1);
    q["tpd_arithmetic_error_estimate_over_rt"] = arithmetic_tpd;
    const bool witness = descent_resolved(q.at("tpd_over_rt"), slope, uncertainty);
    if (witness || (relaxed && q.at("tpd_over_rt") < -arithmetic_tpd)) trial.evidence = "indeterminate";
    if ((relaxed && !collective) || !witness) return;
    const auto write_seed = [&](double beta, const PhaseSpec& added, const std::vector<double>& y,
        const std::vector<std::vector<double>>& withdrawals, Quantities& check, bool evaluate, double& volume) {
        auto point = report.candidate_coordinates;
        std::vector<double> defect(w.size());
        for (std::size_t i = 0; i < w.size(); ++i) defect[i] = beta * y[i];
        const auto check_transfer = [&] {
            const double component = maximum_abs(defect), moiety = maximum_abs(matvec(system.B, defect));
            const bool conserve_species = !reservoir && !(collective && c.has_reaction);
            if (conserve_species) check["component_error_mol"] = component;
            check["moiety_error_mol"] = moiety;
            if ((conserve_species && component > inventory_limit) || moiety > inventory_limit)
                throw std::domain_error("finite split arithmetic conservation failed");
        };
        long double rest = 0, original = 0, magnitude = 0, plane_work = 0;
        if (collective) for (std::size_t i = 0; i < y.size(); ++i)
            plane_work += static_cast<long double>(beta) * y[i] * report.plane_over_rt[i];
        double rest_error = 0, initial_error = 0;
        for (std::size_t p = 0; p < withdrawals.size(); ++p) {
            const auto& take = withdrawals[p];
            if (take.empty()) continue;
            const auto& phase = c.problem.phases[p];
            const double remaining = at.amount[p] - beta * sum(take);
            std::vector<double> x(w.size());
            for (auto i : phase.support) {
                x[i] = (at.amount[p] * at.composition[p][i] - beta * take[i]) / remaining;
                if (!(x[i] > 0 && remaining > 0)) throw std::domain_error("split destroys donor support");
                defect[i] = remaining * x[i] + defect[i] - at.amount[p] * at.composition[p][i];
                if (collective) plane_work += (static_cast<long double>(remaining) * x[i]
                    - static_cast<long double>(at.amount[p]) * at.composition[p][i]) * report.plane_over_rt[i];
            }
            const auto rows = composition_rows(x, z);
            check["normalization_residual"] = rows.sum - 1;
            check["charge_residual"] = rows.charge;
            // Retain balance evidence even if the donor density branch is refused.
            if (!collective) check_transfer();
            if (!rows.closed()) throw std::domain_error("finite split arithmetic conservation failed");
            if (collective) volume = at.volume[p];
            if (evaluate) {
                ++report.work["finite_split_evaluations"];
                if (!collective) {
                    if (reservoir && limits) spend_credit(*limits, report.work);
                    volume = 1 / declared_root(*c.model, at.temperature, at.pressure, x, phase.kind).molar_density;
                }
                if (reservoir && limits) spend_credit(*limits, report.work);
                const auto changed = phase_energy(*c.model, at.temperature, at.pressure, volume, x, report.standard_over_rt);
                const auto& old = report.present_phases[p];
                const auto after = static_cast<long double>(remaining) * changed.at("g_over_rt");
                const auto before = static_cast<long double>(at.amount[p]) * old.at("g_over_rt");
                rest += after;
                original += before;
                magnitude += std::abs(after) + std::abs(before);
                rest_error += remaining * energy_estimate(changed);
                initial_error += at.amount[p] * energy_estimate(old);
            }
            std::vector<double> local;
            append_phase(local, *c.model, at.temperature, phase, x, remaining, volume);
            std::copy(local.begin(), local.end(), point.begin() + phase_offset(c, p));
        }
        if (collective) check_transfer();
        append_phase(point, *c.model, at.temperature, added, y, beta, q.at("volume_m3_per_mol"));
        if (collective) {
            auto phases = c.problem.phases;
            phases.push_back(added);
            check_seed_inventory(c, phases, point, check, &at);
        }
        if (evaluate) {
            const long double moved = static_cast<long double>(beta) * q.at("g_over_rt");
            if (collective) check["inventory_plane_over_rt_mol"] = plane_work;
            check["delta_g_over_rt"] = rest + moved - original;
            check["error_estimate_over_rt"] = rest_error + beta * energy_estimate(q)
                + initial_error + parent.repair_error + feasibility + std::abs(plane_work) + beta * (standard + exchange)
                + gamma * (collective ? magnitude + std::abs(moved) : std::abs(rest) + std::abs(moved) + std::abs(original));
        }
        return point;
    };
    double beta = capacity / 2;
    for (int i = 0; i <= 8; ++i, beta /= 2) {
        auto& check = trial.split_checks.emplace_back(Quantities{{"beta_mol", beta}, {"admitted", 0}});
        if (limits) limits->check();
        try {
            double v = 0;
            auto seed = write_seed(beta, trial.phase, w, takes, check, true, v);
            const auto delta = check.at("delta_g_over_rt"), error = check.at("error_estimate_over_rt");
            check["admitted"] = 1;
            if (!descent_resolved(q.at("tpd_over_rt"), delta, error)) continue;
            trial.resolved_descent = true;
            trial.evidence = "numerically_resolved_descending_split_with_estimated_uncertainty";
            trial.split_coordinates = std::move(seed);
            q["split_beta_mol"] = beta;
            q["split_delta_g_over_rt"] = delta;
            q["split_error_estimate_over_rt"] = error;
            if (!reservoir && !trial.optimizer.bound_species.empty()) {
                const auto& omitted = trial.optimizer.bound_species;
                if (std::any_of(omitted.begin(), omitted.end(), [&](auto j) { return z[j] != 0; })) return;
                auto reduced = trial.phase;
                auto y = w;
                for (auto j : omitted) y[j] = 0.0;
                reduced.support.erase(std::remove_if(reduced.support.begin(), reduced.support.end(),
                    [&](auto j) { return y[j] == 0.0; }), reduced.support.end());
                const double share = std::accumulate(y.begin(), y.end(), 0.0);
                if (share > 0) {
                    for (auto& value : y) value /= share;
                    Quantities reduced_checks;
                    try {
                        if (collective) {
                            retain_transfers(takes, omitted, share);
                            transfer_work(y, beta * share);
                        } else takes[*trial.donor] = y;
                        trial.reduced_split_coordinates = write_seed(beta * share, reduced, y, takes, reduced_checks, false, v);
                    } catch (const std::domain_error& error) {
                        trial.message += "; reduced split: " + std::string(error.what());
                    }
                }
            }
            return;
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            trial.message += "; finite split: " + std::string(error.what());
        }
    }
}

enum class TrialMode { Supplied, Optimize, Grid, Refine };

using TrialSystems = std::map<std::pair<PhaseKind, std::vector<std::size_t>>,
    std::pair<CompiledSystem, std::vector<std::vector<double>>>>;

CompiledSystem& supplied_system(TrialSystems& systems, const HelmholtzModel& model, double T, double P,
    const PhaseSpec& phase, const std::vector<double>& seed, const std::vector<double>& shift,
    std::vector<std::vector<double>>& transformation) {
    auto key = std::make_pair(phase.kind, phase.support);
    auto found = systems.find(key);
    if (found == systems.end()) {
        auto c = compile_stability_trial(model, T, P, phase, seed, shift, transformation);
        found = systems.emplace(std::move(key), std::make_pair(std::move(c), transformation)).first;
    } else {
        transformation = found->second.second;
        auto& c = found->second.first;
        c.problem.feed.values = seed;
        c.n_feed = resolve_feed(model, c.problem.feed);
        admit_trial_feed(c);
        normalize_trial_feed(c);
    }
    return found->second.first;
}

std::vector<double> supplied_seed(const HelmholtzModel& model, const PhaseSpec& phase,
    const std::vector<double>& seed, Quantities& work) {
    const auto& charges = model.parameters().charge_number;
    if (seed.size() != charges.size()) throw std::domain_error("supplied trial composition size");
    for (std::size_t i = 0; i < seed.size(); ++i)
        if (seed[i] != 0 && std::find(phase.support.begin(), phase.support.end(), i) == phase.support.end())
            throw std::domain_error("supplied trial composition outside support");
    auto x = reconstruct_trial_composition(seed, phase.support, charges, phase.kind);
    ++work["reconstruction_evaluations"];
    return x;
}

class TrialEvaluator {
public:
    TrialEvaluator(const CompiledSystem& compiled, const ParentPlane& parent, StabilityReport& report,
        const StabilityOptions& options, Reservoir* reservoir = nullptr, bool warm_density = false)
        : c(compiled), model(*c.model), parent(parent), at(parent.at), report(report), options(options), reservoir(reservoir),
          shift(report.standard_over_rt), charges(model.parameters().charge_number), warm_density(warm_density) {
        for (std::size_t i = 0; i < shift.size(); ++i) shift[i] -= report.plane_over_rt[i];
    }

    void evaluate_trial(StabilityTrial& trial, const std::vector<double>& seed, TrialMode mode,
        const DriverLimits* limits = nullptr, std::optional<double> eta = {}, bool explicit_search = false,
        bool fitting = false, const PreparedSuppliedPoints::Entry* cached = nullptr) {
        const auto& phase = trial.phase;
        const bool supplied = mode == TrialMode::Supplied;
        const bool grid = mode == TrialMode::Grid || mode == TrialMode::Refine;
        const bool condensed = requires_condensed_domain(model, phase);
        const bool quotient = model.parameters().permittivity_form.is(PermittivityForm::DensityTemperatureIonSuppression);
        auto& q = trial.quantities;
        trial.evidence = "unresolved";
        try {
            if (limits) limits->check();
            auto x = cached && !cached->seed.empty() ? cached->seed : supplied ? supplied_seed(model, phase, seed, report.work)
                : reconstruct_trial_composition(seed, phase.support, charges, phase.kind);
            double rho = 0;
            if (!eta) {
                const auto& root = roots_at(phase.kind, x, limits);
                if (grid && properties::reported_density_branch(root.density_side()) == DensityBranch::Unspecified)
                    throw std::domain_error(density_refusal);
                if (condensed) condensed_admission(&root, quotient, &q);
                if (supplied) q["density_side"] = static_cast<double>(properties::reported_density_branch(root.density_side()));
                rho = root.molar_density;
                eta = model.packing_fraction_coefficient(at.temperature, x) * rho;
            }
            packing_admission(*eta);
            ++report.work["trial_invocations"];

            TrialPoint optimum{x, {}, {}, 0, warm_density};
            if (mode == TrialMode::Optimize && !c.has_ions && !c.has_reaction && !reservoir) {
                if (warm_density || model.has_association()) tangent_plane_trial<true>(model, at.temperature, at.pressure, phase,
                    optimum, rho, shift, trial, report.work, limits);
                else tangent_plane_trial<false>(model, at.temperature, at.pressure, phase,
                    optimum, rho, shift, trial, report.work, limits);
            }
            std::optional<CompiledSystem> optimized;
            CompiledSystem* system = nullptr;
            PhasePoint rows;
            double dual = optimum.stationary_dual.value_or(0);
            double stationarity = NAN;
            if (optimum.stationary_dual) {
                x = std::move(optimum.composition);
                eta = optimum.packing;
                stationarity = trial.optimizer.convergence.residual;
            } else if (mode != TrialMode::Grid) {
                if (limits) limits->check();
                if (supplied) system = &supplied_system(supplied_systems, model, at.temperature, at.pressure, phase, x, shift,
                    trial.row_transformation);
                else system = &optimized.emplace(compile_stability_trial(model, at.temperature, at.pressure, phase, x, shift,
                    trial.row_transformation));
                trial.basis = system->B;
                if (supplied) trial.raw_coordinates = trial_coordinates(*system, x, *eta);
                else optimize_trial(*system, x, *eta, trial, report.work, limits);
                if (trial.raw_coordinates.empty()) throw std::domain_error("no admitted nonfatal optimizer point");
                if (cached && cached->raw) {
                    rows = *cached->raw;
                    rows.pressure = at.pressure;
                    rows.standard = *system->fixed_standard;
                } else rows = system->prepare(trial.raw_coordinates, true);
                trial.raw_residuals = system->evaluate_at(rows).values;
                x = rows.composition[0];
                eta = rows.eta[0];
                dual = std::inner_product(system->balance.begin(), system->balance.end(),
                    trial.raw_coordinates.begin() + system->primal_size, 0.0);
            }
            const bool repair = !supplied && phase.kind == PhaseKind::Liquid && trial.optimizer.success
                && trial.optimizer.convergence.stop == core::Stop::converged;
            if (cached && cached->energy) trial.composition = cached->composition;
            else {
                trial.composition = reconstruct_trial_composition(std::move(x), phase.support, charges, phase.kind,
                    repair ? &trial.pivot_only : nullptr, fitting);
                if (supplied) ++report.work["reconstruction_evaluations"];
            }
            const auto& w = trial.composition;
            double v = model.packing_fraction_coefficient(at.temperature, w) / *eta;
            if (reservoir && coincident_trial_point(w, v, at.composition[0], at.volume[0])) {
                trial.disposition = StabilityTrial::Disposition::ReturnedToParent;
                q["volume_m3_per_mol"] = v;
                return;
            }
            const bool vapor_has_charge = phase.kind == PhaseKind::Vapor && has_charge_support(phase, charges);
            if (vapor_has_charge) {
                const auto state = cached && cached->vapor_state ? *cached->vapor_state : model.state(at.temperature, 1 / v, w);
                q["pressure_pa"] = state.pressure;
                q["pressure_density_derivative"] = state.pressure_density_derivative;
                if (!(state.pressure_density_derivative > 0))
                    throw std::domain_error("charged Vapor point outside its own vapor pressure-root window");
            }
            if (grid || reservoir || condensed || vapor_has_charge) {
                const auto& root = roots_at(phase.kind, w, limits);
                const auto side = properties::reported_density_branch(root.density_side());
                const bool on_root = root.convergence.criterion && root.convergence.residual <= root.convergence.criterion->value
                    && root.pressure_density_derivative > 0;
                const double distance = std::abs(std::log(root.molar_density * v));
                const bool anchored = distance <= policy::DENSITY_ANCHOR_LOG_WINDOW.value;
                if (grid && side == DensityBranch::Unspecified) throw std::domain_error(density_refusal);
                if (condensed) {
                    q["condensed_root_log_displacement"] = distance;
                    q["condensed_root_residual"] = root.convergence.residual;
                    condensed_admission(on_root && anchored ? &root : nullptr, quotient, &q);
                }
                if (reservoir) {
                    q["liquid_root_residual"] = root.convergence.residual;
                    q["liquid_root_log_displacement"] = distance;
                }
                if ((grid || reservoir || phase.kind == PhaseKind::Vapor) && !on_root)
                    throw std::domain_error("trial pressure root not closed");
                if (grid && side != branch_of(phase.kind))
                    throw std::domain_error("grid pressure root on wrong or unresolved density side");
                if (!grid && (reservoir || vapor_has_charge) && !anchored)
                    throw std::domain_error("trial endpoint outside its declared pressure-root window");
                if (grid || reservoir) v = 1 / root.molar_density;
                q["root_density_side"] = q["density_side"] = static_cast<double>(side);
            }
            auto* derivative = system && trial.optimizer.success ? &rows.derivative[0] : nullptr;
            const auto* energy = cached && cached->energy ? &*cached->energy : nullptr;
            q.merge(phase_energy(model, at.temperature, at.pressure, v, w, report.standard_over_rt, derivative, energy));
            if (derivative) {
                rows.volume[0] = v;
                stationarity = std::abs(q.at("pressure_row"));
                for (auto i : phase.support)
                    stationarity = std::max(stationarity, std::abs(system->chemical_row(rows, 0, i, w[i])));
            }
            const auto distance = q.at("g_over_rt") - std::inner_product(w.begin(), w.end(), report.plane_over_rt.begin(), 0.0);
            if (!std::isfinite(distance)) throw std::domain_error("nonfinite TPD");
            q["tpd_over_rt"] = distance;
            q["tpd_error_estimate_over_rt"] = energy_estimate(q) + plane_roundoff(trial, report, 2 * w.size() + 2);
            if (optimum.stationary_dual) {
                // G(T,P) uses the specified pressure, while the dual uses the trial's chemical potentials.
                dual -= q.at("pressure_row");
                stationarity = std::max(stationarity, std::abs(q.at("pressure_row")));
            }
            if (!supplied && mode != TrialMode::Grid) q["trial_identity_defect_over_rt"] = distance - dual;
            if (std::isfinite(stationarity)) q["reconstructed_stationarity_residual"] = stationarity;
            q["packing_fraction"] = *eta;
            q["molar_density_mol_m3"] = 1 / v;
            q["normalization_residual"] = std::accumulate(w.begin(), w.end(), -1.0);
            q["charge_residual"] = std::inner_product(w.begin(), w.end(), charges.begin(), 0.0);
            if (supplied) q["input_reconstruction_l1"] = std::inner_product(w.begin(), w.end(), seed.begin(), 0.0,
                std::plus<>{}, [](double a, double b) { return std::abs(a - b); });
            trial.evidence = supplied ? "evaluated" : "no_resolved_descent";
            if (supplied || distance < 0 || reservoir) {
                const bool relaxed = explicit_search && !supplied && distance < 0 && relaxed_candidate(trial, v, limits);
                if (relaxed) q["reaction_relaxed"] = 1;
                conserved_split_check(c, parent, trial, report, options, limits, reservoir, relaxed, fitting);
                if (!trial.diagnostic_cause.empty() && c.has_reaction && trial.evidence == "no_resolved_descent")
                    trial.evidence = "indeterminate";
            }
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            retain_density_failure(report.first_numerical_failure, error, "stability trial");
            if (trial.message.empty()) trial.message = error.what();
            else trial.message += "; " + std::string(error.what());
        }
        core::retain_first(report.first_numerical_failure, trial.optimizer.first_numerical_failure);
    }

    const std::vector<double>& standard_minus_plane() const { return shift; }

    std::optional<std::string> condensed_guard(const PhasePoint& point, const DriverLimits& limits) {
        const auto key = recovery_point_key(point);
        if (const auto found = guarded.find(key); found != guarded.end()) return found->second;
        auto x = point.composition.front();
        const double total = std::accumulate(x.begin(), x.end(), 0.0);
        for (auto& value : x) value /= total;
        std::optional<std::string> cause;
        try {
            const auto& root = roots_at(PhaseKind::Liquid, x, &limits);
            condensed_admission(&root, false);
            const double rho = total / point.volume.front();
            if (!root.density_loop.outer(DensityBranch::Liquid)
                || !(rho > *root.density_loop.outer(DensityBranch::Liquid))
                || std::abs(std::log(rho / root.molar_density)) > policy::DENSITY_ANCHOR_LOG_WINDOW.value
                || !(model.state(at.temperature, rho, x).pressure_density_derivative > 0))
                cause = "trial leaves the admitted condensed branch";
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            cause = error.what();
        }
        if (cause) ++report.work["recovery_guard_refusals"];
        return guarded.emplace(key, std::move(cause)).first->second;
    }

private:
    bool relaxed_candidate(StabilityTrial& trial, double v, const DriverLimits* limits) {
        const auto& w = trial.composition;
        const auto kind = trial.phase.kind;
        const auto& preferred = roots_at(kind, w, limits);
        const auto distance = std::abs(std::log(preferred.molar_density * v));
        const auto root = distance <= policy::DENSITY_ANCHOR_LOG_WINDOW.value
            && preferred.convergence.criterion && preferred.convergence.residual <= preferred.convergence.criterion->value
            ? std::optional(preferred) : anchored_root(model, at.temperature, at.pressure, w, v, kind);
        if (root) report_density_side(trial.quantities, *root, kind, v);
        else trial.diagnostic_cause = density_refusal;
        bool parent_vapor = false;
        for (std::size_t p = 0; p < at.amount.size(); ++p) {
            const auto& phase = c.problem.phases[p];
            const auto& support = trial.phase.support;
            auto& comparison = trial.present_phase_comparisons.emplace_back();
            comparison.phase = p;
            std::set_difference(support.begin(), support.end(), phase.support.begin(), phase.support.end(),
                std::back_inserter(comparison.added_species));
            std::set_difference(phase.support.begin(), phase.support.end(), support.begin(), support.end(),
                std::back_inserter(comparison.missing_species));
            comparison.composition_max_distance = largest_difference(w, at.composition[p]);
            comparison.volume_log_distance = std::abs(std::log(v / at.volume[p]));
            parent_vapor |= phase.kind == PhaseKind::Vapor && support == phase.support
                && coincident_trial_point(w, v, at.composition[p], at.volume[p]);
        }
        return c.has_reaction && trial.optimizer.success && root && root->density_side() == properties::DensitySide::Vapor
            && !parent_vapor;
    }

    const DensityRoot& roots_at(PhaseKind kind, const std::vector<double>& x, const DriverLimits* limits) {
        const auto key = std::make_pair(kind, x);
        const auto found = roots.find(key);
        if (found != roots.end()) return found->second;
        if (limits && (reservoir || limits->admit)) spend_credit(*limits, report.work);
        auto root = stability_root(model, at.temperature, at.pressure, x, kind);
        core::retain_first(report.first_numerical_failure, root.first_numerical_failure);
        return roots.emplace(key, std::move(root)).first->second;
    }

    const CompiledSystem& c;
    const HelmholtzModel& model;
    const ParentPlane& parent;
    const PhasePoint& at;
    StabilityReport& report;
    const StabilityOptions& options;
    TrialSystems supplied_systems;
    Reservoir* reservoir;
    std::vector<double> shift;
    const std::vector<int>& charges;
    bool warm_density;
    std::map<std::pair<PhaseKind, std::vector<double>>, DensityRoot> roots;
    std::map<std::vector<double>, std::optional<std::string>, ReferenceTaylorKeyLess> guarded;
};
struct Seed {
    std::string name;
    std::vector<double> x;
};
using RemovedPhases = std::vector<std::pair<PhaseSpec, std::vector<double>>>;

std::vector<Seed> trial_seeds(const PhaseSpec& phase, const ParentPlane& parent, const CompiledSystem& c,
    const StabilityOptions& options, const std::vector<double>& shift, const RemovedPhases& removed,
    const Reservoir* reservoir) {
    if (options.evaluate_supplied_trials) return {{"supplied-composition", phase.composition_guess}};
    const auto& z = c.model->parameters().charge_number;
    const auto& support = phase.support;
    auto unit = std::vector<double>(z.size());
    for (auto i : support) unit[i] = 1;
    const auto base = reconstruct_trial_composition(unit, support, z, phase.kind);
    auto center = base;
    for (const auto& x : parent.at.composition)
        if (std::all_of(support.begin(), support.end(), [&](auto i) { return x[i] > 0; })) {
            for (auto i : support) unit[i] = x[i];
            center = reconstruct_trial_composition(unit, support, z, phase.kind);
            break;
        }
    std::vector<Seed> seeds;
    for (const auto& [previous, x] : removed)
        if (previous.kind == phase.kind && previous.support == support) seeds.push_back({"removed-phase", x});
    if (reservoir) {
        if (phase.declared_composition_guess && phase.composition_guess.size() == support.size()) {
            auto guess = std::vector<double>(z.size());
            for (std::size_t j = 0; j < support.size(); ++j) guess[support[j]] = phase.composition_guess[j];
            seeds.push_back({"declared-liquid", std::move(guess)});
        }
        if (!reservoir->retry.empty()) seeds.push_back({"physical-mol-liquid", reservoir->retry});
    }
    const bool fast = options.mode == DiscoveryMode::Fast;
    const bool has_charge = has_charge_support(phase, z);
    if (!fast || has_charge) seeds.push_back({"positive-neutral-base", base});
    if (fast && phase.kind == PhaseKind::Liquid && support.size() == 1)
        seeds.push_back({"near-pure-" + std::to_string(support.front()), base});
    if (support.size() > 1 && !(fast && phase.kind == PhaseKind::Vapor))
        for (auto j : support) if (!z[j]) {
            auto start = center;
            const double remainder = std::accumulate(start.begin(), start.end(), -start[j]);
            for (auto i : support) start[i] = i == j ? 0.99 : 0.01 * start[i] / remainder;
            seeds.push_back({"near-pure-" + std::to_string(j), std::move(start)});
        }
    if (phase.kind == PhaseKind::Vapor) {
        auto start = base;
        const auto pivot = *std::min_element(support.begin(), support.end(), [&](auto i, auto j) { return shift[i] < shift[j]; });
        for (auto i : support) start[i] = std::exp(shift[pivot] - shift[i]);
        seeds.push_back({"ideal-gas", std::move(start)});
    }
    if (!reservoir && options.mode == DiscoveryMode::Full && phase.kind == PhaseKind::Liquid && has_charge
        && std::any_of(support.begin(), support.end(), [&](auto i) { return z[i] == 0; })) {
        dominant_charge_pair_midpoint(center, support, z);
        seeds.push_back({"dominant-charge-pair-midpoint", std::move(center)});
    }
    return seeds;
}

template <bool WarmDensity = false>
StabilityReport test_stability(const CompiledSystem& c, const EquilibriumResult& result, StabilityOptions options,
    const DriverLimits* limits = nullptr, const RemovedPhases& removed = {}, Reservoir* reservoir = nullptr,
    bool explicit_search = false, DriverLimits* retry_budget = nullptr, bool fitting = false) {
    core::CalculationWork work;
    StabilityReport report;
    if (options.prepared_trials) {
        const auto& prepared = *options.prepared_trials;
        if (options.trials) throw std::invalid_argument("prepared trials given together with trials");
        if (prepared.model != c.model->identity()) throw std::invalid_argument("prepared trials model mismatch");
        if (!result.temperature || !core::bitwise_equal(prepared.temperature, *result.temperature))
            throw std::invalid_argument("prepared trials temperature mismatch");
        options.evaluate_supplied_trials = true;
    }
    if (options.evaluate_supplied_trials && !options.trials && !options.prepared_trials)
        throw std::invalid_argument("supplied trial evaluation requires explicit trials");
    check_standard_uncertainty(options, c.n_feed.size());
    std::set<std::size_t> outside;
    const auto supports = stability_supports(reservoir ? reservoir->system : c, options, options.evaluate_supplied_trials ? &outside : nullptr);
    const auto parent = parent_plane(c, result, report, reservoir ? &*reservoir->system.fixed_standard : nullptr);
    if (reservoir) reservoir_plane(*reservoir, c, result, parent, report);
    TrialEvaluator evaluator(c, parent, report, options, reservoir, WarmDensity);
    const auto& at = parent.at;
    std::optional<std::vector<double>> row_errors;
    std::vector<std::pair<std::size_t, GibbsDifference>> compared;
    std::vector<std::pair<std::size_t, std::vector<double>>> retries;
    const auto check_relaxed = [&](StabilityTrial& trial) {
        if (!trial.donor || !trial.quantities.count("reaction_relaxed") || trial.evidence != "indeterminate") return;
        const auto donor = *trial.donor;
        if (coincident_trial_point(trial.composition, trial.quantities.at("volume_m3_per_mol"),
                at.composition[donor], at.volume[donor])) return;
        try {
            auto found = std::find_if(compared.begin(), compared.end(), [&](const auto& item) {
                return same_split_trial(report.trials[item.first], trial);
            });
            if (found == compared.end()) {
                if (!row_errors) row_errors = plane_row_errors(c, result);
                found = compared.emplace(compared.end(), report.trials.size() - 1,
                    relaxed_split(c, at, trial, donor, parent, report, *row_errors, options, report.work));
            }
            if (found->second.cause.rfind("phase count exceeds balance rank", 0) == 0)
                conserved_split_check(c, parent, trial, report, options, limits, nullptr);
            else classify_split(c, report, trial, found->second);
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            trial.message += "; Gibbs split: " + std::string(error.what());
        }
    };
    report.completed = true;
    std::vector<std::set<std::vector<double>>> seen(supports.size());
    const auto trials_spent = [&] { return options.trial_budget && report.work["trial_invocations"] >= *options.trial_budget; };
    const auto exhausted = [&] {
        report.completed = false;
        report.message = limits && limits->expired()
            ? "search-incomplete: work budget exhausted" : "search-incomplete: trial budget exhausted";
    };
    for (std::size_t visit = 0; report.completed && visit < 2 * supports.size(); ++visit) {
        const auto k = visit % supports.size();
        const auto& phase = supports[k];
        const auto seeds = trial_seeds(phase, parent, c, options, evaluator.standard_minus_plane(), removed, reservoir);
        for (const auto& seed : seeds) {
            if ((seed.name == "dominant-charge-pair-midpoint") != (visit >= supports.size())) continue;
            if (outside.count(k)) {
                auto& trial = report.trials.emplace_back();
                trial.phase = phase;
                trial.seed = seed.name;
                trial.evidence = "not_applicable";
                trial.message = "stability support outside fed/reaction union";
                continue;
            }
            if (!options.evaluate_supplied_trials) {
                if (!seen[k].insert(reconstruct_trial_composition(seed.x, phase.support,
                        c.model->parameters().charge_number, phase.kind)).second)
                    continue;
            }
            if (trials_spent() || (limits && limits->expired())) {
                exhausted();
                break;
            }
            auto& trial = report.trials.emplace_back();
            trial.phase = phase;
            trial.seed = seed.name;
            const auto* cached = options.prepared_trials ? &options.prepared_trials->points->entries.at(k) : nullptr;
            evaluator.evaluate_trial(trial, seed.x, options.evaluate_supplied_trials ? TrialMode::Supplied : TrialMode::Optimize,
                limits, options.evaluate_supplied_trials ? phase.packing_guess : std::nullopt, explicit_search, fitting, cached);
            if (retry_budget && !options.evaluate_supplied_trials && !trial.quantities.count("tpd_over_rt")
                && trial.message.find("outside the condensed domain of density-independent permittivity") != std::string::npos) {
                auto next = seed.x;
                if (trial.raw_coordinates.empty()) for (const auto& x : at.composition)
                    if (std::all_of(phase.support.begin(), phase.support.end(), [&](auto i) { return x[i] > 0; })) {
                        next = x;
                        break;
                    }
                retries.emplace_back(report.trials.size() - 1, std::move(next));
            }
            if (limits && limits->expired()) {
                exhausted();
                trial.evidence = "unresolved";
                break;
            }
            check_relaxed(trial);
            if (reservoir && trial.resolved_descent) {
                const auto* declaration_limits = reservoir->declaration_limits;
                if (declaration_limits && declaration_limits->attempts >= declaration_limits->attempt_cap) {
                    report.completed = false;
                    report.message = "search-incomplete: declaration budget exhausted before vanished-liquid restart";
                    break;
                }
                auto point = trial.split_coordinates;
                if (reservoir->liquid == 0)
                    std::rotate(point.begin(), point.end() - phase.support.size() - 2, point.end());
                const auto& declared = reservoir->system;
                core::Scope scope("vanished_liquid_restart");
                auto audit = structural_result(declared, scope);
                auto seed = add_multipliers(declared, point, &audit);
                EquilibriumAttemptReporting reporting;
                reporting.positive_liquid_restart = true;
                auto restart = continue_compiled(declared, {}, scope, declaration_limits ? declaration_limits : limits, {}, false,
                    std::move(audit), {}, std::move(seed), {}, false, reporting);
                count_driver(report.work, restart, "vanished_liquid_restarts");
                auto& q = trial.quantities;
                q["restart_residual"] = restart.convergence.residual;
                q["restart_liquid_amount_mol"] = restart.success ? restart.amounts[reservoir->liquid] : restart.vanished_amount;
                q["restart_g_over_rt_mol"] = restart.objective;
                bool accepted = false;
                try {
                    if (restart.success && restart.requested_tolerance_met.value_or(false)) {
                        const auto& donor = report.present_phases.front();
                        double delta = -at.amount[0] * donor.at("g_over_rt");
                        double error = at.amount[0] * energy_estimate(donor) + parent.feasibility_error;
                        StabilityReport endpoint;
                        const auto admitted = parent_plane(declared, restart, endpoint);
                        for (std::size_t p = 0; p < restart.phase_count; ++p) {
                            delta += admitted.at.amount[p] * endpoint.present_phases[p].at("g_over_rt");
                            error += admitted.at.amount[p] * energy_estimate(endpoint.present_phases[p]);
                        }
                        error += admitted.feasibility_error;
                        q["restart_delta_g_over_rt_mol"] = delta;
                        q["restart_error_over_rt_mol"] = error;
                        const auto& liquid = admitted.at.composition[reservoir->liquid];
                        q["restart_liquid_tpd_over_rt"] = endpoint.present_phases[reservoir->liquid].at("g_over_rt")
                            - std::inner_product(liquid.begin(), liquid.end(), report.plane_over_rt.begin(), 0.0);
                        accepted = descent_resolved(q.at("tpd_over_rt"), delta, error);
                    }
                } catch (const std::exception& error) {
                    rethrow_driver_defect(error);
                    core::retain_failure(report.first_numerical_failure, error, "vanished liquid restart");
                }
                if (accepted) reservoir->restart = std::move(restart);
                else trial.message += "; positive-amount restart unresolved: " + restart.message;
            }
            if ((options.mode == DiscoveryMode::Fast && trial.resolved_descent) || (reservoir && reservoir->restart.success)) {
                report.completed = false;
                break;
            }
        }
    }
    if (retry_budget) {
        retry_budget->admit = [&evaluator, retry_budget](const PhasePoint& point) {
            return evaluator.condensed_guard(point, *retry_budget);
        };
        for (const auto& [index, seed] : retries) {
            auto& previous = report.trials[index];
            previous.message += "; second pass";
            if (retry_budget->expired() || trials_spent()) {
                previous.message += ": recovery allowance exhausted";
                if (trials_spent()) exhausted();
                break;
            }
            StabilityTrial trial;
            trial.phase = previous.phase;
            trial.seed = previous.seed;
            evaluator.evaluate_trial(trial, seed, TrialMode::Optimize, retry_budget, {}, explicit_search);
            if (trial.optimizer.success && (trial.resolved_descent || trial.evidence == "no_resolved_descent")) {
                const bool present = std::any_of(at.composition.begin(), at.composition.end(), [&](const auto& x) {
                    return largest_difference(trial.composition, x) <= policy::PHASE_COINCIDENCE_DISTANCE.value;
                });
                trial.message = previous.message + (present ? " returned a present phase: " : ": ") + trial.message;
                previous = std::move(trial);
            } else previous.message += ": " + trial.message;
        }
        retry_budget->admit = {};
    }
    if (options.plane_value_errors) try {
        if (!row_errors) row_errors = plane_row_errors(c, result);
        retain_plane_value_errors(report, options, *row_errors);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(report.first_numerical_failure, error, "parent plane estimate");
    }
    const bool descending = report.descent() == StabilityDescent::ResolvedDescent;
    report.no_descent_in_trial_set = !options.evaluate_supplied_trials && report.completed && !report.trials.empty()
        && !descending && std::none_of(report.trials.begin(), report.trials.end(), undecided_trial);
    if (report.message.empty()) report.message = descending ? "numerically resolved descending split with estimated uncertainty"
        : "no witness in the recorded trial set; unresolved trials "
            + std::to_string(std::count_if(report.trials.begin(), report.trials.end(), undecided_trial))
            + "; not a global stability certificate: a split outside this finite trial set is not excluded";
    report_work(report.work, work);
    return report;
}

void admit_explicit_test(const CompiledSystem& c, const StabilityOptions& options) {
    if (options.mode != DiscoveryMode::Full) throw std::invalid_argument("discovery mode is only admitted in Discover");
    if (c.model->parameters().ideal_gas) throw std::invalid_argument("ideal-gas stability testing is deferred");
    if (c.ideal || !c.problem.solids.empty()) throw std::invalid_argument("stability testing requires a nonideal fluid declaration without solids");
}
} // namespace

std::shared_ptr<const PreparedSuppliedTrials> prepare_supplied_trials(const HelmholtzModel& model, double temperature,
    const std::vector<PhaseSpec>& trials) {
    core::Scope scope("prepare_supplied_trials");
    auto prepared = std::shared_ptr<PreparedSuppliedTrials>(new PreparedSuppliedTrials);
    prepared->model = model.identity();
    prepared->temperature = temperature;
    prepared->trials = trials;
    prepared->work["reconstruction_evaluations"] = 0;
    auto points = std::make_shared<PreparedSuppliedPoints>();
    prepared->points = points;
    TrialSystems systems;
    core::CalculationWork work;
    const auto& charges = model.parameters().charge_number;
    const std::vector<double> shift(charges.size());
    for (auto& phase : prepared->trials) {
        if (phase.support.empty()) throw std::invalid_argument("prepared trial requires declared support");
        phase.support = resolve_support(phase, phase.support, model.parameters().charge_number, &model.parameters());
        auto& point = points->entries.emplace_back();
        try {
            point.seed = supplied_seed(model, phase, phase.composition_guess, prepared->work);
            if (!phase.packing_guess) continue;
            packing_admission(*phase.packing_guess);
            std::vector<std::vector<double>> transformation;
            auto& system = supplied_system(systems, model, temperature, 1e5, phase, point.seed, shift, transformation);
            point.raw = system.prepare(trial_coordinates(system, point.seed, *phase.packing_guess), true);
            point.raw->derivative[0].complete_hessian = {};
            point.composition = reconstruct_trial_composition(point.raw->composition[0], phase.support, charges, phase.kind);
            ++prepared->work["reconstruction_evaluations"];
            const double v = model.packing_fraction_coefficient(temperature, point.composition) / point.raw->eta[0];
            if (phase.kind == PhaseKind::Vapor && has_charge_support(phase, charges))
                point.vapor_state = model.state(temperature, 1 / v, point.composition);
            point.energy = phase_energy_derivatives(model, temperature, v, point.composition, false);
            point.energy->complete_hessian = {};
            point.energy->hessian.clear();
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
        }
    }
    report_work(prepared->work, work);
    return prepared;
}

GibbsDifference conserved_split_difference(const CompiledSystem& c, const EquilibriumResult& parent,
    const CompiledSystem& split_c, const EquilibriumResult& split, std::size_t donor, const StabilityOptions& options) {
    check_standard_uncertainty(options, c.n_feed.size());
    if (!parent.has_state() || parent.model_identity != c.model->identity() || !parent.declaration)
        return {GibbsDifferenceStatus::Unavailable, {}, {}, "stability test requires this model's accepted declared result"};
    try {
        StabilityReport report;
        const auto plane = parent_plane(c, parent, report);
        return integrate_split(c, plane, report, split_c, split, donor, options,
            plane_row_errors(c, parent));
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        return {GibbsDifferenceStatus::Unavailable, {}, {}, error.what()};
    }
}

StabilityReport stability_test(const CompiledSystem& c, const EquilibriumResult& result, const StabilityOptions& options) {
    core::Scope scope("stability_test");
    admit_explicit_test(c, options);
    auto retry = DriverLimits::recovery_allowance(std::chrono::steady_clock::time_point::max(), policy::EQUILIBRIUM_RECOVERY_WORK.value);
    return test_stability(c, result, options, nullptr, {}, nullptr, true, options.retry_condensed_refusals ? &retry : nullptr);
}

StabilityReport recovered_stability_test(const CompiledSystem& c, const EquilibriumResult& result,
    const StabilityOptions& options, DriverLimits recovery) {
    admit_explicit_test(c, options);
    return test_stability(c, result, options, nullptr, {}, nullptr, true, &recovery);
}
std::pair<StabilityReport, bool> supplied_trial_measure(const CompiledSystem& c, const EquilibriumResult& parent,
    const std::shared_ptr<const PreparedSuppliedTrials>& supplied, const std::vector<double>& standard_uncertainty_over_rt) {
    if (!supplied) throw std::invalid_argument("supplied trial measure requires a prepared bank");
    StabilityOptions options;
    options.prepared_trials = supplied;
    options.standard_uncertainty_over_rt = standard_uncertainty_over_rt;
    StabilityReport report;
    try { report = stability_test(c, parent, options); }
    catch (const std::exception& error) { rethrow_driver_defect(error); report.message = error.what(); }
    const bool available = parent.has_state() && report.completed
        && report.trials.size() == supplied->trials.size() && std::all_of(report.trials.begin(), report.trials.end(),
            [](const auto& t) { return t.evidence == "evaluated"; });
    return {std::move(report), available};
}

StabilityGridResult stability_grid(const CompiledSystem& c, const EquilibriumResult& parent,
    const std::vector<PhaseSpec>& phases, std::uint64_t denominator, std::uint64_t ceiling,
    bool refine, std::optional<std::size_t> trial_budget) {
    core::Scope scope("stability_grid");
    using namespace stability_grid_detail;
    const auto start = std::chrono::steady_clock::now();
    if (!denominator || phases.empty() || c.ideal || c.model->parameters().ideal_gas || !c.problem.solids.empty()
        || c.problem.temperature.free || c.problem.pressure.free)
        throw std::invalid_argument("stability grid requires a fixed-T/P fluid parent, schedules and a positive denominator");
    const auto& z = c.model->parameters().charge_number;
    const auto participating = reaction_participants(z.size(), c.problem.reactions);
    StabilityGridResult out;
    out.ceiling = ceiling;
    out.raw.work = {{"trial_invocations", 0}, {"root_calls", 0}, {"root_evaluations", 0},
        {"energy_evaluations", 0}};
    std::vector<std::vector<Vertex>> vertices;
    Integer attempts = 0, multiple = 1;
    const auto finish = [&] {
        out.elapsed_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        return std::move(out);
    };
    for (const auto& phase : phases) {
        auto& row = out.coverage.emplace_back();
        row.phase = phase;
        if (phase.kind != PhaseKind::Liquid && phase.kind != PhaseKind::Vapor)
            throw std::invalid_argument("stability grid requires a liquid or vapor density side");
        auto support = phase;
        support.kind = PhaseKind::Liquid;
        support.support_declared = true;
        row.phase.support = resolve_support(support, {}, z);
        auto& list = vertices.emplace_back();
        for (auto i : row.phase.support) {
            if (std::find(c.removed_species.begin(), c.removed_species.end(), i) != c.removed_species.end()) {
                row.omitted_species.push_back(i);
                continue;
            }
            if (!(c.n_feed[i] > 0 || participating[i])) throw std::invalid_argument("grid support outside fed/reaction union");
            if (!z[i]) list.push_back({i, i, 1, 1});
            if (z[i] <= 0) continue;
            for (auto j : row.phase.support) if (z[j] < 0
                && std::find(c.removed_species.begin(), c.removed_species.end(), j) == c.removed_species.end()) {
                const auto a = static_cast<Integer>(z[i]), b = static_cast<Integer>(-static_cast<std::int64_t>(z[j]));
                const auto divisor = std::gcd(a, b);
                list.push_back({i, j, b / divisor, (a + b) / divisor});
            }
        }
        if (list.empty()) row.cause = "no feasible grid composition";
    }
    try {
        for (const auto& list : vertices) {
            const auto n = count(denominator, list.size());
            if (attempts > grid_integer_max - n) throw std::overflow_error("raw grid count overflow");
            attempts += n;
        }
        out.raw_attempts = attempts;
        if (attempts > ceiling) throw std::domain_error("raw grid ceiling exceeded");
        for (const auto& list : vertices) for (const auto& v : list) {
            multiple /= std::gcd(multiple, v.denominator);
            if (multiple > grid_integer_max / v.denominator) throw std::overflow_error("grid rational scale overflow");
            multiple *= v.denominator;
        }
        if (multiple > grid_integer_max / 2 / denominator) throw std::overflow_error("grid rational scale overflow");
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        out.raw.message = error.what();
        return finish();
    }
    if (!attempts) { out.raw.message = "no feasible grid composition"; return finish(); }
    [[maybe_unused]] const core::ScopedX87Precision precision;
    const auto scale = denominator * multiple;
    const auto fraction = [scale](Integer numerator) { return static_cast<double>(WiderScalar(numerator) / WiderScalar(scale)); };
    const auto up = [](double x) { return std::nextafter(x, INFINITY); };
    const auto upper_ratio = [&](Integer numerator, Integer denominator) {
        const auto divisor = std::gcd(numerator, denominator), reduced = denominator / divisor;
        const double value = static_cast<double>(WiderScalar(numerator) / WiderScalar(denominator));
        return (reduced & (reduced - 1)) == 0 && numerator / divisor <= (Integer{1} << 53) ? value : up(value);
    };
    const auto limits = DriverLimits::recovery_allowance(std::chrono::steady_clock::time_point::max(),
        policy::EQUILIBRIUM_MAX_ITERATIONS.value);
    std::size_t launched = 0;
    const auto spent = [&] { return trial_budget && launched >= *trial_budget; };
    core::CalculationWork work;
    const auto plane = parent_plane(c, parent, out.raw);
    StabilityOptions options;
    TrialEvaluator raw_evaluator(c, plane, out.raw, options);
    const auto& model = *c.model;
    std::map<std::pair<PhaseKind, Node>, std::size_t> indices;
    std::vector<std::size_t> best_nodes;
    for (std::size_t s = 0; s < phases.size(); ++s) {
        auto& row = out.coverage[s];
        const auto& list = vertices[s];
        if (list.empty()) continue;
        row.rounding_bound = std::min(2.0, upper_ratio(list.size(), denominator));
        std::vector<Node> nodes;
        std::vector<bool> admitted;
        std::set<std::size_t> seen;
        std::optional<std::size_t> best;
        enumerate(list, denominator, multiple, z.size(), [&](Node node) {
            const auto [found, fresh] = indices.try_emplace({row.phase.kind, node}, out.raw.trials.size());
            const auto index = found->second;
            if (!seen.insert(index).second) return;
            row.nodes.push_back(index);
            if (fresh) {
                auto& trial = out.raw.trials.emplace_back();
                trial.phase = row.phase;
                trial.evidence = "unresolved";
                trial.phase.support.clear();
                trial.phase.support_declared = true;
                for (std::size_t i = 0; i < z.size(); ++i) if (node[i]) trial.phase.support.push_back(i);
                for (auto n : node) trial.composition.push_back(fraction(n));
                core::CalculationWork node_work;
                if (spent()) trial.message = "raw grid trial budget exhausted";
                else try {
                    ++launched;
                    trial.seed = "grid";
                    resolve_support(trial.phase, {}, z, &model.parameters());
                    trial.composition = reconstruct_trial_composition(trial.composition, trial.phase.support, z, trial.phase.kind);
                    double mapping = 0;
                    for (auto i : trial.phase.support) {
                        const double x = fraction(node[i]), y = trial.composition[i];
                        mapping = up(mapping + up(std::max(std::abs(up(x) - y), std::abs(std::nextafter(x, -INFINITY) - y))));
                    }
                    trial.quantities["grid_mapping_allowance"] = mapping;
                    raw_evaluator.evaluate_trial(trial, trial.composition, TrialMode::Grid);
                } catch (const std::exception& error) {
                    rethrow_driver_defect(error);
                    trial.message = error.what();
                    retain_density_failure(out.raw.first_numerical_failure, error, "raw stability grid node");
                }
                report_work(trial.quantities, node_work);
            }
            const auto& trial = out.raw.trials[index];
            row.visited += !trial.seed.empty();
            const bool accepted = trial.quantities.count("tpd_over_rt");
            admitted.push_back(accepted);
            nodes.push_back(std::move(node));
            if (!accepted) return;
            ++row.admitted;
            row.mapping_allowance = std::max(row.mapping_allowance.value_or(0), trial.quantities.at("grid_mapping_allowance"));
            if (!best || trial.quantities.at("tpd_over_rt") < out.raw.trials[*best].quantities.at("tpd_over_rt")) best = index;
        });
        row.planned = nodes.size();
        if (best) best_nodes.push_back(*best);
        if (const auto gap = coverage(nodes, admitted, scale)) {
            row.h = upper_ratio(gap->distance, scale);
            row.worst_gap = row.nodes[gap->gap];
            row.nearest_admitted = row.nodes[gap->admitted];
            row.uninformative = up(up(*row.rounding_bound + *row.h) + *row.mapping_allowance) >= 2;
        } else row.cause = "no admitted grid node";
    }
    report_work(out.raw.work, work);
    out.raw.work["trial_invocations"] = launched;
    out.raw.work["unvisited_nodes"] = out.raw.trials.size() - launched;
    out.raw.completed = launched == out.raw.trials.size();
    if (!out.raw.completed) out.raw.message = "raw grid trial budget exhausted";
    if (!refine) return finish();
    auto& refined = out.refined;
    refined.standard_over_rt = out.raw.standard_over_rt;
    refined.plane_over_rt = out.raw.plane_over_rt;
    refined.present_phases = out.raw.present_phases;
    core::CalculationWork refinement_work;
    TrialEvaluator refine_evaluator(c, plane, refined, options);
    for (auto index : best_nodes) {
        if (spent()) { refined.message = "refinement trial budget exhausted"; break; }
        ++launched;
        const auto& raw = out.raw.trials[index];
        auto& trial = refined.trials.emplace_back();
        trial.phase = raw.phase;
        auto allowance = limits;
        const auto eta = model.packing_fraction_coefficient(plane.at.temperature, raw.composition)
            / raw.quantities.at("volume_m3_per_mol");
        refine_evaluator.evaluate_trial(trial, raw.composition, TrialMode::Refine, &allowance, eta);
        if (!trial.optimizer.success && (allowance.iterations_spent() || allowance.caps_spent())) {
            trial.diagnostic_cause = allowance.iterations_spent() ? "refinement iteration limit exhausted"
                : allowance.evaluations >= allowance.evaluation_cap ? "refinement evaluation limit exhausted"
                : "refinement Hessian limit exhausted";
        }
    }
    refined.work["trial_invocations"] = refined.trials.size();
    refined.work["unvisited_refinements"] = best_nodes.size() - refined.trials.size();
    refined.completed = refined.trials.size() == best_nodes.size() && refined.message.empty();
    report_work(refined.work, refinement_work);
    return finish();
}

namespace {
const char* omitted_species_cause(const CompiledSystem& c, const StabilityReport& report,
    const StabilityTrial& smaller, const StabilityTrial& larger, const std::vector<double>& rows, double resolution) {
    const auto& z = c.model->parameters().charge_number;
    const auto& w = larger.composition;
    std::vector<double> change(w.size());
    double retained = 0.0, omitted = 0.0, omitted_charge = 0.0;
    for (auto i : smaller.phase.support) { change[i] = w[i]; retained += w[i]; }
    for (auto i : larger.phase.support) if (change[i] == 0.0) {
        omitted += w[i]; omitted_charge += std::abs(z[i] * w[i]);
    }
    const double tolerance = policy::COMPOSITION_SUM_TOLERANCE.value;
    double sum = -1.0, charge = 0.0, value = 0.0;
    for (std::size_t i = 0; i < w.size(); ++i) {
        const double projected = change[i] / retained;
        sum += projected; charge += z[i] * projected;
        change[i] = projected - w[i];
        value += std::abs(change[i]) * (std::abs(report.standard_over_rt[i] - report.plane_over_rt[i]) + rows[i]
            + std::numeric_limits<double>::epsilon() * std::abs(report.plane_over_rt[i]));
    }
    if (!(std::max({omitted, omitted_charge, std::abs(sum), std::abs(charge)}) <= tolerance))
        return "omitted species projection exceeds composition or charge resolution";
    for (const auto& row : c.B)
        if (std::abs(std::inner_product(row.begin(), row.end(), change.begin(), 0.0))
            > policy::ADDITION_MATERIAL_BALANCE.value * std::max(1.0, maximum_abs(row)))
            return "omitted species change a conserved moiety";
    return value <= resolution ? nullptr : "omitted species exceed tangent-plane value resolution";
}

StabilityMeasure measure_value(const CompiledSystem& c, const EquilibriumResult& result, const StabilityOptions& options,
    const std::vector<double>& rows) {
    StabilityMeasure out;
    if (options.mode != DiscoveryMode::Full || options.evaluate_supplied_trials || options.prepared_trials)
        throw std::invalid_argument("stability requirements need Full optimized trials");
    admit_explicit_test(c, options);
    out.report = test_stability(c, result, options, nullptr, {}, nullptr, true, nullptr, true);
    if (!out.report.completed || out.report.trials.empty()) { out.cause = "incomplete trial schedule"; return out; }
    for (std::size_t i = 0; i < out.report.trials.size(); ++i) {
        const auto& t = out.report.trials[i];
        const auto at = t.quantities.find("tpd_over_rt");
        if (!t.optimizer.success || at == t.quantities.end() || !std::isfinite(at->second)
            || (t.evidence != "no_resolved_descent" && !t.resolved_descent)) {
            out.cause = t.message.empty() ? "failed final trial optimizer or undetermined evidence: " + std::to_string(i)
                : "trial " + std::to_string(i) + " (" + t.evidence + "): " + t.message;
        }
        if (at == t.quantities.end() || !std::isfinite(at->second)) continue;
        if (!out.raw_minimum || at->second < *out.raw_minimum) {
            out.raw_minimum = at->second; out.minimizing_trial = i;
        }
    }
    if (!out.cause.empty()) return out;
    try {
        const auto at = c.prepare(result.coordinates, true);
        for (std::size_t p = 0; p < out.report.present_phases.size(); ++p)
            if (!retain_density_side(*c.model, at.temperature, at.pressure, at.composition[p], at.volume[p],
                c.problem.phases[p].kind, out.report.present_phases[p])) { out.cause = density_refusal; return out; }
        for (auto& t : out.report.trials)
            if (!t.quantities.count("root_density_side") && !retain_density_side(*c.model, at.temperature, at.pressure, t.composition,
                t.quantities.at("volume_m3_per_mol"), t.phase.kind, t.quantities)) { out.cause = density_refusal; return out; }
    } catch (const std::exception& error) { rethrow_driver_defect(error); out.cause = error.what(); return out; }
    const auto numerical_errors = retain_plane_value_errors(out.report, options, rows);
    const auto error = [&](std::size_t j) { return out.report.trials[j].quantities.at("plane_value_error_estimate_over_rt"); };
    const auto numerical = [&](std::size_t j) { return numerical_errors[j]; };
    const auto best = *out.minimizing_trial; out.uncertainty = error(best);
    for (std::size_t j = 0; j < out.report.trials.size(); ++j) {
        const auto& t = out.report.trials[j];
        if (t.quantities.at("tpd_over_rt") - *out.raw_minimum > error(j) + error(best)) continue;
        out.minima.push_back(j);
        out.coincident_supports |= t.phase.support != out.report.trials[best].phase.support;
    }
    constexpr auto tie = "distinct stationary minima have overlapping value intervals";
    constexpr auto stationarity = "stationarity unavailable at reconstructed trial minimum";
    out.available = out.report.no_descent_in_trial_set;
    if (out.available) out.value = 0.0;
    auto& rank_refusal = out.available ? out.event : out.cause;
    if (out.coincident_supports) {
        for (auto j : out.minima) {
            auto& t = out.report.trials[j];
            auto& q = t.quantities;
            const auto row = q.find("reconstructed_stationarity_residual");
            const auto& stop = t.optimizer.convergence;
            if (t.pivot_only || stop.stop != core::Stop::converged || !stop.criterion || row == q.end()
                || core::classify(row->second, *stop.criterion, {}, {}, false) != core::Stop::converged
                || !(std::abs(q.at("charge_residual")) <= policy::COMPOSITION_SUM_TOLERANCE.value
                    && std::abs(q.at("normalization_residual")) <= policy::COMPOSITION_SUM_TOLERANCE.value)) {
                rank_refusal = stationarity; return out;
            }
            if (!(std::abs(q.at("trial_identity_defect_over_rt")) <= numerical(j))) {
                rank_refusal = "trial primal-dual defect exceeds tangent-plane value resolution"; return out;
            }
            q["numerical_plane_value_error_over_rt"] = numerical(j);
        }
        for (auto i : out.minima) for (auto j : out.minima) {
            const auto& a = out.report.trials[i];
            const auto& b = out.report.trials[j];
            const auto& low = a.phase.support, &high = b.phase.support;
            if (low.size() > high.size() || (low.size() == high.size() && j <= i)) continue;
            // An unspecified anchored side comes from the sole stable root in the finite search.
            if (a.quantities.at("root_density_side") != b.quantities.at("root_density_side") || !coincident_trial_point(a, b)
                || std::abs(a.quantities.at("tpd_over_rt") - b.quantities.at("tpd_over_rt")) > error(i) + error(j)
                || !std::includes(high.begin(), high.end(), low.begin(), low.end())) {
                rank_refusal = out.event = tie; return out;
            }
            if (const auto cause = low == high ? nullptr : omitted_species_cause(c, out.report, a, b, rows, numerical(i) + numerical(j))) {
                rank_refusal = out.event = cause; return out;
            }
        }
    } else for (auto j : out.minima) if (!same_stationary_trial(out.report.trials[j], out.report.trials[best], false)) {
        rank_refusal = out.event = tie; return out;
    }
    if (std::any_of(out.minima.begin(), out.minima.end(), [&](auto j) { return out.report.trials[j].pivot_only; })) {
        rank_refusal = stationarity;
        return out;
    }
    if (!out.value) out.value = out.raw_minimum;
    out.available = true;
    return out;
}
} // namespace

// Work totals include the search and every evaluation after it.
StabilityMeasure stability_measure(const CompiledSystem& c, const EquilibriumResult& result, const StabilityOptions& options) {
    core::Scope scope("stability_measure");
    core::CalculationWork work;
    StabilityMeasure out;
    try { out = measure_value(c, result, options, plane_row_errors(c, result)); }
    catch (const std::domain_error& error) { out.cause = error.what(); }
    out.options = options;
    report_work(out.report.work, work);
    return out;
}

// ALG-STABILITY before neutral recovery (#987): the Full trial set on the lower-objective single-phase L1/V1

StabilityReport recovery_stability(const CompiledSystem& input, const DriverLimits& limits) {
    auto single = input.problem;
    single.phase_calculation = PhaseCalculation::Discovery;
    StabilityReport attempts;
    std::optional<std::pair<CompiledSystem, EquilibriumResult>> best;
    for (auto kind : {PhaseKind::Liquid, PhaseKind::Vapor}) {
        single.phases = {{kind == PhaseKind::Liquid ? "L1" : "V1", kind, {}, false, {}, {}, true, {}}};
        auto compiled = compile_problem(*input.model, single);
        auto parent = try_solve_compiled(compiled, std::nullopt, nullptr, &limits);
        count_driver(attempts.work, parent, "parent_declarations");
        core::retain_first(attempts.first_numerical_failure, parent.first_numerical_failure);
        if (parent.success && (!best || parent.objective < best->second.objective))
            best.emplace(std::move(compiled), std::move(parent));
        else if (!parent.success) attempts.message += "; " + single.phases[0].name + ": " + parent.message;
    }
    StabilityReport report;
    core::CalculationWork work;
    try {
        if (!best) throw std::runtime_error("no single-phase candidate");
        report = test_stability(best->first, best->second, {}, &limits);
        report.message = " from single-phase " + best->first.problem.phases[0].name + ", "
            + std::to_string(report.trials.size()) + " trials: " + report.message;
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        report.message = std::string(": ") + error.what();
        core::retain_failure(report.first_numerical_failure, error, "recovery stability");
        report_work(report.work, work);
    }
    for (const auto& [name, value] : attempts.work) report.work[name] += value;
    core::retain_first(report.first_numerical_failure, attempts.first_numerical_failure, true);
    report.message = "tangent-plane search before recovery" + report.message + attempts.message;
    return report;
}

bool reservoir_applicable(const CompiledSystem& input, std::size_t phase) {
    if (!input.has_reaction || input.problem.phases.size() != 2 || input.pinned_count != 0) return false;
    const auto& phases = input.problem.phases;
    const auto& z = input.model->parameters().charge_number;
    return phases[phase].kind == PhaseKind::Liquid && phases[1 - phase].kind == PhaseKind::Vapor
        && std::any_of(phases[phase].support.begin(), phases[phase].support.end(), [&](auto i) { return z[i] != 0; });
}

static CompiledSystem surviving_declaration(const CompiledSystem& input, std::size_t phase, bool use_reservoir) {
    auto declaration = input.problem;
    declaration.phases.erase(declaration.phases.begin() + static_cast<std::ptrdiff_t>(phase));
    if (use_reservoir) {
        const auto& z = input.model->parameters().charge_number;
        const auto& support = declaration.phases[0].support;
        if (!std::all_of(support.begin(), support.end(), [&](auto i) { return z[i] == 0; }))
            throw std::domain_error("charged vapor reservoir unresolved");
        for (const auto& reaction : declaration.reactions)
            if (std::count_if(reaction.stoichiometry.begin(), reaction.stoichiometry.end(), [](double v) { return v != 0.0; })
                == std::count_if(support.begin(), support.end(), [&](auto i) { return reaction.stoichiometry[i] != 0.0; }))
                throw std::domain_error("retained vapor reactions unresolved");
        for (std::size_t i = 0; i < input.n_feed.size(); ++i)
            if (input.n_feed[i] > 0.0 && std::find(support.begin(), support.end(), i) == support.end())
                throw std::domain_error("feed outside neutral vapor support; vapor inventory reconstruction unresolved");
        declaration.reactions.clear();
        declaration.source_reference.reset();
        declaration.standard_gibbs_j_per_mol = input.standard_gibbs;
    }
    return compile_problem(*input.model, declaration);
}

// ALG-STABILITY: can the declared vanished phase appear? The parent is the declaration without it, accepted only on
// success; one explicit trial of its kind and declared support, its existing seeds, every solve charged to `limits`.
StabilityReport vanished_phase_stability(const CompiledSystem& input, std::size_t phase, const DriverLimits& limits,
    const std::vector<double>& first, EquilibriumResult& result) {
    const auto& vanished = input.problem.phases[phase];
    const std::string kind = vanished.kind == PhaseKind::Vapor ? "vapor" : "liquid";
    StabilityReport report;
    EquilibriumResult parent, restart;
    const bool use_reservoir = reservoir_applicable(input, phase);
    try {
        const auto compiled = surviving_declaration(input, phase, use_reservoir);
        parent = try_solve_compiled(compiled, std::nullopt, nullptr, &limits, {}, !use_reservoir);
        if (!parent.success) throw std::runtime_error(parent.message);
        StabilityOptions options;
        options.trials = std::vector<PhaseSpec>{vanished};
        if (use_reservoir) {
            const auto& retry = result.vanished_composition;
            const std::vector<double> distinct = first == retry ? std::vector<double>{} : retry;
            Reservoir reservoir{input, phase, distinct, restart, {}};
            std::vector<std::pair<PhaseSpec, std::vector<double>>> removed;
            if (!first.empty()) removed.emplace_back(vanished, first);
            report = test_stability(compiled, parent, options, &limits, removed, &reservoir);
        } else report = test_stability(compiled, parent, options, &limits);
        std::optional<double> raw;  // descending trials, or all scored trials in a completed no-witness search
        std::string support;
        for (const auto& t : report.trials)
            if (t.resolved_descent || (report.no_descent_in_trial_set && t.disposition != StabilityTrial::Disposition::ReturnedToParent))
                raw = std::min(raw.value_or(t.quantities.at("tpd_over_rt")), t.quantities.at("tpd_over_rt"));
        for (const auto i : report.trials.empty() ? vanished.support : report.trials.front().phase.support) support += (support.empty() ? "" : ", ") + std::to_string(i);
        if (!restart.success) report.message = report.no_descent_in_trial_set ? "no descent against " + kind + " trials of support {" + support
                + "} in this finite search: minimum TPD/RT = " + core::optional_number(raw) + "; not a stability certificate"
            : raw ? "a " + kind + " trial descends from the surviving declaration: TPD/RT = " + core::optional_number(raw)
            : kind + " trial search unresolved: " + report.message;
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        report.message = (parent.success ? kind + " trial search unresolved: " : "surviving declaration unresolved: ") + error.what();
    }
    if (restart.success) {
        restart.iterations = result.iterations;
        restart.evaluations = result.evaluations;
        restart.hessian_calls = result.hessian_calls;
        result = std::move(restart);
    }
    count_driver(report.work, parent, "parent_declarations");
    core::retain_first(report.first_numerical_failure, parent.first_numerical_failure, true);
    return report;
}

std::pair<EquilibriumResult, std::vector<StabilityReport>> cooling_onset(const CompiledSystem& input) {
    core::Scope scope("cooling_onset");
    auto c = input; c.phase_calculation = c.problem.phase_calculation = PhaseCalculation::Discovery;
    if (c.ideal) throw std::invalid_argument("ideal cooling onset unavailable");
    if (c.model->parameters().ideal_gas) throw std::invalid_argument("ideal-gas cooling onset is deferred");
    const auto& request = c.problem;
    if (c.has_reaction || c.has_ions || request.discovery || request.critical || request.spinodal || request.envelope
        || request.enthalpy_j || request.entropy_j_per_k || !request.temperature.free || request.pressure.free
        || request.phases.size() != 2 || c.feed_composition.size() < 2)
        throw std::invalid_argument("cooling onset requires a neutral fixed-pressure dew declaration");
    const auto& phases = request.phases;
    const auto liquid = phases[0].kind == PhaseKind::Liquid ? 0u : 1u, vapor = 1u - liquid;
    if (phases[liquid].kind != PhaseKind::Liquid || phases[vapor].kind != PhaseKind::Vapor
        || !phases[liquid].is_zero_pinned()
        || phases[vapor].amount.kind != AmountKind::Free
        || !std::all_of(phases.begin(), phases.end(), [&](const auto& phase) {
            return phase.composition_guess.empty() && !phase.packing_guess && phase.support.size() == c.feed_composition.size();
        }) || !std::all_of(c.feed_composition.begin(), c.feed_composition.end(), [](double z) { return z > 0.0; }))
        throw std::invalid_argument("cooling onset requires full supports and generated phase starts");
    auto failed = solve_compiled(c, std::nullopt, nullptr, nullptr, {}, true);
    // Search only after a resolved local instability or the optimizer's own infeasibility at a point with no
    // topology event; a rejected publication (coalesced, vanished), an unavailable phase spectrum and a
    // structurally rank-deficient declaration (no solve run) return unchanged.
    if (!failed.success && failed.candidate != equilibrium::Candidate::Unstable
        && !(c.feasible && failed.convergence.stop == core::Stop::stalled && failed.convergence.cause == "LOCAL_INFEASIBILITY"
             && failed.topology_event == TopologyEvent::None)) {
        if (failed.convergence.stop == core::Stop::budget_exhausted && failed.topology_event == TopologyEvent::None) {
            core::CalculationWork scan;
            try {
                const auto root = stability_root(*c.model, c.seed_temperature(), request.pressure.value, c.feed_composition, PhaseKind::Vapor);
                if (const auto cause = root.density_loop.density_reference_refusal(root.branch, root.molar_density, DensityBranch::Vapor)) {
                    refuse(failed);
                    failed.message += "; vapor reference at the temperature seed: " + *cause;
                }
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                core::retain_failure(failed.first_numerical_failure, error, "cooling onset seed vapor reference");
            }
            failed.evaluations += scan.counts().root_evaluations;
        }
        return {std::move(failed), {}};
    }
    std::vector<StabilityReport> reports; StageWork work; std::vector<double> composition;
    auto reference = c.problem;
    reference.phases = {c.problem.phases[vapor]};
    reference.temperature = FreeValue::fixed(c.seed_temperature());
    const auto vapor_template = compile_problem(*c.model, reference, std::vector<std::string>{});
    StabilityOptions options; options.trials = std::vector<PhaseSpec>{c.problem.phases[liquid]};
    options.trial_budget = c.model->parameters().component_count() + 1;
    const auto sample = [&](double temperature) {
        reference.temperature = FreeValue::fixed(temperature);
        // Sufficient, not necessary, vapor-side evidence: more than one stable root, or a sole root below a negative-slope sample (#423).
        const auto root = [&] {  // the whole added scan counts, work before a throw included
            core::CalculationWork scan;
            const auto count = [&] { work.evaluations += scan.counts().root_evaluations; };
            try { auto found = stability_root(*c.model, temperature, request.pressure.value, c.feed_composition, PhaseKind::Vapor); count(); return found; }
            catch (...) { count(); throw; }
        }();
        const auto compiled = refresh_problem(*c.model, reference, {}, vapor_template);
        // Solve the neutral one-phase reference through the shared cold driver and keep its chart for the test.
        DriverLimits limit{};
        limit.iterations = policy::EQUILIBRIUM_MAX_ITERATIONS.value;
        limit.deadline = std::chrono::steady_clock::time_point::max();
        const auto central = try_solve_compiled(compiled, std::nullopt, nullptr, &limit, {}, false);
        work.add(central);
        if (!central.success || (root.stable_root_count.value_or(0) < 2
            && !(root.density_loop.outer(DensityBranch::Vapor)
                && root.density_side() == properties::DensitySide::Vapor)))
            throw std::runtime_error("vapor reference unavailable: " + (central.success ? "sole density root not below a negative-slope sample" : central.message));
        reports.push_back(stability_test(compiled, central, options));
        auto& report = reports.back();
        work.iterations += report.work["iterations"]; work.evaluations += report.work["evaluations"]; work.hessian_calls += report.work["hessian_calls"];
        if (!report.completed || report.trials.empty()) throw std::runtime_error("incomplete liquid trial family: " + report.message);
        double best = std::numeric_limits<double>::infinity();
        for (const auto& trial : report.trials) {
            const auto distance = trial.quantities.find("tpd_over_rt");
            if (!trial.optimizer.success || distance == trial.quantities.end() || !std::isfinite(distance->second))
                throw std::runtime_error("liquid trial unavailable: " + trial.message);
            if (distance->second < best) { best = distance->second; composition = trial.composition; }
        }
        return best;
    };
    const auto competing = [&](double temperature) {
        sample(temperature);
        return reports.back().descent() == StabilityDescent::ResolvedDescent;
    };
    EquilibriumResult recovered;
    try {
        // An ordinary dew stands only when no competing liquid descends at its temperature.
        if (failed.success && !competing(*failed.temperature)) {
            std::move(work).report(failed);
            return {std::move(failed), std::move(reports)};
        }
        double upper = c.seed_temperature();
        for (int step = 1; sample(upper) <= 0.0; ++step) {
            if (step == 16) throw std::runtime_error("no vapor-side upper bound in 16 heating samples");
            upper *= 1.01;
        }
        const double increment = 0.005 * upper;
        double lower = upper - increment;
        for (int step = 1; sample(lower) > 0.0; ++step) {
            if (step == 64) throw std::runtime_error("no cooling onset in 64 downward samples");
            upper = lower; lower = upper - increment;
        }
        auto boundary = c.problem;
        boundary.temperature = FreeValue::variable(0.5 * (upper + lower));
        boundary.phases[liquid].composition_guess = composition;
        boundary.phases[liquid].declared_composition_guess = false;
        boundary.phases[vapor].composition_guess = c.feed_composition;
        boundary.phases[vapor].declared_composition_guess = false;
        auto attempt = solve_equilibrium_starts(*c.model, boundary, {EquilibriumStart{}}, {});
        if (!attempt.results[0]) throw std::runtime_error(attempt.causes[0]);
        recovered = std::move(*attempt.results[0]);
        if (!recovered.success) throw std::runtime_error("boundary corrector unavailable: " + recovered.message);
        if (*recovered.temperature < lower - 1e-10 * upper || *recovered.temperature > upper + 1e-10 * upper)
            throw std::runtime_error("boundary corrector left cooling-onset bracket");
        if (competing(*recovered.temperature)) throw std::runtime_error("competing liquid descent at corrected dew");
        work.add(failed);
        std::move(work).report(recovered);
        return {std::move(recovered), std::move(reports)};
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        work.add(recovered);
        if (failed.success) {
            failed.message = "ordinary dew unconfirmed";
            refuse(failed);
        }
        failed.message += "; cooling onset refused: " + std::string(error.what());
        std::move(work).report(failed);
        return {std::move(failed), std::move(reports)};
    }
}

// The event belongs solely to check_topology. Merge finite inventories and extensive volumes,
// then reclose the recipient on its declared density branch before the reduced solve.
std::pair<EquilibriumProblem, std::vector<double>> remove_discovery_phase(
    const CompiledSystem& c, const std::vector<double>& coordinates, Quantities* retained_work) {
    Quantities local_work;
    auto& work = retained_work ? *retained_work : local_work;
    const auto event = check_topology(c, coordinates);
    if (event.event == TopologyEvent::None) throw std::invalid_argument("no topology removal event");
    const auto at = c.prepare(coordinates, true);
    std::size_t dropped = event.phase.value_or(event.pair ? event.pair->second : 0);
    std::optional<std::size_t> recipient;
    if (event.pair) recipient = event.pair->first;
    const auto contains = [&](std::size_t p) {
        const auto& support = c.problem.phases[p].support;
        const auto& removed = c.problem.phases[dropped].support;
        return std::includes(support.begin(), support.end(), removed.begin(), removed.end());
    };
    if (!recipient) for (std::size_t p = 0; p < at.amount.size(); ++p)
        if (p != dropped && contains(p)) { recipient = p; break; }
    if (!recipient || !contains(*recipient)) throw std::domain_error("removal has no inventory recipient");
    if (!(at.amount[dropped] >= 0.0 && at.amount[*recipient] > 0.0))
        throw std::domain_error("removal attempt has invalid amounts");
    const std::size_t keep = *recipient;
    EquilibriumProblem reduced = c.problem;
    reduced.phases.erase(reduced.phases.begin() + static_cast<std::ptrdiff_t>(dropped));
    std::vector<double> seed, error(c.n_feed.size());
    const auto& z = c.model->parameters().charge_number;
    for (std::size_t p = 0; p < at.amount.size(); ++p) {
        if (p == dropped) continue;
        auto x = at.composition[p];
        for (std::size_t i = 0; i < x.size(); ++i) {
            x[i] *= at.amount[p];
            if (p == keep) x[i] += at.amount[dropped] * at.composition[dropped][i];
        }
        const double amount = std::accumulate(x.begin(), x.end(), 0.0);
        for (std::size_t i = 0; i < x.size(); ++i) {
            const double before = x[i];
            x[i] /= amount;
            error[i] += amount * x[i] - before;
        }
        const auto& phase = c.problem.phases[p];
        if (!composition_rows(x, z).closed() || std::any_of(phase.support.begin(), phase.support.end(),
            [&](auto i) { return !(x[i] > 0 && std::isfinite(x[i])); }))
            throw std::domain_error("removal arithmetic feasibility failed");
        double volume = at.volume[p];
        if (p == keep) {
            packing_admission(c.model->packing_fraction_coefficient(at.temperature, x)
                * amount / (at.amount[p] * volume + at.amount[dropped] * at.volume[dropped]));
            volume = 1 / declared_root(*c.model, at.temperature, at.pressure, x, phase.kind).molar_density;
        } else packing_admission(c.model->packing_fraction_coefficient(at.temperature, x) / volume);
        append_phase(seed, *c.model, at.temperature, phase, x, amount, volume);
    }
    work["removal_component_error_mol"] = maximum_abs(error);
    work["removal_moiety_error_mol"] = maximum_abs(matvec(c.B, error));
    if (std::max(work["removal_component_error_mol"], work["removal_moiety_error_mol"]) > material_tolerance(c.feed_total))
        throw std::domain_error("removal loses inventory");
    return {std::move(reduced), std::move(seed)};
}

namespace {
// An interior Rachford--Rice root requires opposite, strict endpoint signs.
std::optional<double> vapor_fraction(const std::vector<double>& z, const std::vector<double>& k,
    const std::vector<std::size_t>& support) {
    double liquid_sum = 0.0, vapor_sum = 0.0;
    for (auto i : support) {
        if (!(std::isfinite(k[i]) && k[i] > 0.0)) return {};
        liquid_sum += z[i] * (k[i] - 1.0);
        vapor_sum += z[i] / k[i] - z[i];
    }
    if (!(liquid_sum > 0.0 && vapor_sum > 0.0)) return {};

    double lower = 0.0, upper = 1.0;
    for (double beta = (lower + upper) / 2; beta > lower && beta < upper; beta = (lower + upper) / 2) {
        double f = 0.0;
        for (auto i : support) f += z[i] * (k[i] - 1.0) / ((1.0 - beta) + beta * k[i]);
        if (f == 0.0) return beta;
        if (f > 0.0) lower = beta;
        else upper = beta;
    }
    const double beta = (lower + upper) / 2;
    return beta > 0.0 && beta < 1.0 ? std::optional{beta} : std::nullopt;
}

std::vector<double> k_seed(const HelmholtzModel& model, double T, double P, const std::vector<double>& z,
    double amount, const std::vector<PhaseSpec>& phases, double rho_l, std::optional<double> vapor_density) {
    core::Scope scope("discovery_k_seed");
    const auto& support = phases.front().support;
    auto x = z, y = z;
    double rho_v = vapor_density.value_or(P / (GAS_CONSTANT_J_PER_MOL_K * T));
    std::vector<double> k(z.size(), 1.0);
    const auto update = [&](bool ideal_vapor) {
        const auto l = model.evaluate(T, 1.0 / rho_l, x, DerivativeOrder::FixedParameterGradient);
        const auto v = ideal_vapor ? HelmholtzDerivatives{}
            : model.evaluate(T, 1.0 / rho_v, y, DerivativeOrder::FixedParameterGradient);
        const double log_ratio = std::log(rho_l / rho_v);
        for (auto i : support)
            k[i] = std::exp(log_ratio + l.gradient[2 + i] - (ideal_vapor ? 0.0 : v.gradient[2 + i]));
    };
    // Two declarations of the same root have an undetermined RR fraction.
    if (!vapor_density || !coincident_trial_point(z, 1.0 / rho_l, z, 1.0 / rho_v)) update(!vapor_density);
    auto beta = vapor_fraction(z, k, support);
    const auto split = [&] {
        for (auto i : support) {
            x[i] = z[i] / ((1.0 - *beta) + *beta * k[i]);
            y[i] = k[i] * x[i];
        }
    };
    bool close_l = false, close_v = false;
    for (std::size_t step = 0; beta && step < policy::TANGENT_PLANE_SUBSTITUTIONS.value; ++step) {
        split();
        const auto l = warm_stability_root(model, T, P, x, PhaseKind::Liquid, rho_l, close_l);
        const auto v = warm_stability_root(model, T, P, y, PhaseKind::Vapor, rho_v, close_v);
        const auto window = policy::DENSITY_ANCHOR_LOG_WINDOW.value;
        close_l = std::abs(std::log(l.molar_density / rho_l)) <= window;
        close_v = std::abs(std::log(v.molar_density / rho_v)) <= window;
        rho_l = l.molar_density;
        rho_v = v.molar_density;
        update(false);
        beta = vapor_fraction(z, k, support);
    }
    if (!beta) return {};
    split();
    std::vector<double> coordinates;
    for (const auto& phase : phases) {
        if (phase.kind == PhaseKind::Liquid)
            append_phase(coordinates, model, T, phase, x, (1.0 - *beta) * amount, 1.0 / rho_l);
        else
            append_phase(coordinates, model, T, phase, y, *beta * amount, 1.0 / rho_v);
    }
    return coordinates;
}

} // namespace

std::vector<double> replacement_seed(const CompiledSystem& current, const StabilityReport& report,
    StabilityTrial& trial, EquilibriumProblem& next, const PhaseSpec& entering, double uncertainty) {
    auto& q = trial.quantities;
    const auto& model = *current.model;
    const double temperature = next.temperature.value;
    const double volume = q.at("volume_m3_per_mol");
    auto w = trial.composition;
    double cost = q.at("tpd_over_rt");
    if (entering.support != trial.phase.support) {
        for (auto i : trial.optimizer.bound_species) w[i] = 0;
        const double share = sum(w);
        for (auto& x : w) x /= share;
        const auto reduced = phase_energy(model, temperature, next.pressure.value, volume, w, report.standard_over_rt);
        cost = reduced.at("g_over_rt") - std::inner_product(w.begin(), w.end(), report.plane_over_rt.begin(), 0.0);
    }
    std::vector<std::vector<double>> columns;
    for (std::size_t p = 0; p < next.phases.size(); ++p) {
        std::vector<double> x(w.size());
        auto offset = phase_offset(current, p);
        for (auto i : next.phases[p].support) x[i] = std::exp(report.candidate_coordinates[offset++]);
        columns.push_back(matvec(current.B, x));
    }
    columns.push_back(matvec(current.B, w));
    if (!(cost < -policy::EQUILIBRIUM_ROW_RESIDUAL.value))
        throw std::domain_error("replacement cost does not clear entry criterion");
    const auto solution = frozen_assemblage(current.balance, columns, {cost});
    if (solution.status != InventoryStatus::Optimal) throw std::domain_error(inventory_cause(solution.status));
    const auto& amounts = solution.amounts;
    const double gain = -amounts.back() * cost;
    q["replacement_predicted_gain_over_rt_mol"] = gain;
    q["addition_gibbs_estimate_over_rt_mol"] = uncertainty;
    if (!(gain > uncertainty)) throw std::domain_error("replacement seed Gibbs decrease does not exceed the admission margin");
    std::vector<double> seed;
    next.phases.clear();
    for (std::size_t p = 0; p < current.problem.phases.size(); ++p) {
        if (amounts[p] == 0) continue;
        const auto& phase = next.phases.emplace_back(current.problem.phases[p]);
        const auto start = report.candidate_coordinates.begin() + phase_offset(current, p);
        seed.insert(seed.end(), start, start + phase.support.size() + 2);
        seed.end()[-2] = amounts[p];
    }
    next.phases.push_back(entering);
    append_phase(seed, model, temperature, entering, w, amounts.back(), volume);
    check_seed_inventory(current, next.phases, seed, q);
    return seed;
}

EquilibriumResult discover_phases(const HelmholtzModel& model, const EquilibriumProblem& input) {
    if (model.parameters().ideal_gas) throw std::invalid_argument("ideal-gas phase discovery is deferred");
    if (!input.discovery || input.topology_declared || !input.phases.empty()
        || !input.temperature.is_positive() || !input.pressure.is_positive() || input.temperature.free
        || input.pressure.free || !input.solids.empty() || has_molar_targets(input))
        throw std::invalid_argument("discovery requires explicit unknown fluid topology at fixed positive T/P");
    const auto& options = *input.discovery;
    const bool fast = options.mode != DiscoveryMode::Full;
    if (options.prepared_trials) throw std::invalid_argument("prepared trials are not phase discovery");
    if (options.evaluate_supplied_trials || (fast && (!input.reactions.empty() || options.trials)))
        throw std::invalid_argument("invalid discovery trial schedule");
    auto declaration = input;
    declaration.discovery.reset();
    declaration.phase_calculation = PhaseCalculation::Discovery;
    declaration.topology_declared = true;
    declaration.phases = {PhaseSpec{}};
    declaration.phases.front().name = "L1";
    const auto& z = model.parameters().charge_number;
    if (!declaration.reactions.empty()) {
        auto& initial = declaration.phases.front();
        const auto feed = resolve_feed(model, declaration.feed);
        const auto participant = reaction_participants(feed.size(), declaration.reactions);
        for (std::size_t i = 0; i < feed.size(); ++i)
            if (feed[i] > 0.0 || participant[i]) initial.support.push_back(i);
        initial.support_declared = true;
        initial.declared_composition_guess = false;
        const auto base = reconstruct_trial_composition(std::vector<double>(feed.size(), 1.0), initial.support, z, initial.kind);
        for (auto i : initial.support) initial.composition_guess.push_back(base[i]);
    }
    return discover_from(model, std::move(declaration), options);
}

EquilibriumResult discover_from(const HelmholtzModel& model, EquilibriumProblem declaration,
    const StabilityOptions& options, const EquilibriumResult* initial, std::optional<StabilityReport> first_round) {
    core::CalculationWork work;
    auto current = compile_problem(model, declaration);
    const auto& z = model.parameters().charge_number;
    const bool fast = options.mode != DiscoveryMode::Full;
    stability_supports(current, options);
    const auto rank = current.rank;
    const auto cap = options.declaration_budget.value_or(2 * rank);
    const bool ions = has_charge_support(current.problem.phases.front(), z);
    auto record = std::make_shared<DiscoveryRecord>();
    record->mode = options.mode;
    if (fast) record->unsearched = {"alternative descending additions", "post-flash stability", "three-or-more-phase topologies"};
    std::size_t calls = 0;
    EquilibriumResult best;
    const auto retain_attempt = [&](const EquilibriumResult& result, const std::string& role, std::vector<double> endpoint) {
        record->declarations.push_back(result);
        record->declaration_roles.push_back(role);
        record->declaration_attempt_coordinates.push_back(std::move(endpoint));
    };
    const auto solve = [&](const CompiledSystem& c, std::vector<double> coordinates, const std::string& role,
                           EquilibriumAttemptReporting reporting = {}) {
        core::Scope scope("phase_discovery_declaration");
        if (calls >= cap) {
            EquilibriumResult result;
            result.message = "declaration budget exhausted";
            return result;
        }
        auto result = structural_result(c, scope);
        std::vector<double> endpoint;
        ++calls;
        try {
            if (coordinates.empty()) coordinates = boundary_start(c);
            else coordinates = add_multipliers(c, coordinates, &result);
            result = discovery_newton_eligible(c) ? newton_attempt(c, coordinates, result, nullptr, &endpoint) : result;
            // A successful Newton attempt has already passed density-branch admission.
            if (!result.success) {
                result = run_driver(c, coordinates, result, scope, &endpoint, nullptr,
                    Attempt::Cold, {}, false, false, Retry::None, reporting);
                if (result.success) {
                    const auto admitted = check_density_branches(c, result, {}, true, scope);
                    if (!admitted.accepted) {
                        result.message = admitted.message;
                        refuse(result);
                    }
                }
            }
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            result.message = error.what();
            refuse(result);
        }
        count_driver(record->work, result, "declaration_invocations");
        retain_attempt(result, role, endpoint);
        if (!fast && result.retry == Retry::PhysicalAmounts) {
            std::vector<double> retry_point;
            const auto before = calls;
            auto retry = recover_physical_amounts(c, result, true, scope, &coordinates, nullptr, &retry_point, true,
                &calls, cap, nullptr, Work::Invocation, reporting);
            if (calls != before) {
                count_driver(record->work, retry, "declaration_invocations");
                retain_attempt(retry, role + "-physical-mol", retry_point);
                if (retry.success || result.topology_event == TopologyEvent::None || retry.topology_event != TopologyEvent::None) {
                    result = std::move(retry);
                    endpoint = std::move(retry_point);
                }
            }
        }
        if (result.coordinates.empty() && !endpoint.empty()) result.coordinates = std::move(endpoint);
        return result;
    };
    best = initial ? *initial : solve(current, {}, "initial");
    const auto liquid_density = best.success ? std::optional{best.molar_densities.front()} : std::nullopt;
    std::optional<double> vapor_density;
    if (!initial && !ions && calls < cap) {
        declaration.phases.front().name = "V1";
        declaration.phases.front().kind = PhaseKind::Vapor;
        auto vapor = compile_problem(model, declaration);
        auto state = solve(vapor, {}, "initial");
        if (state.success) vapor_density = state.molar_densities.front();
        if (state.success && (!best.success || state.objective < best.objective)) {
            best = std::move(state);
            current = std::move(vapor);
        }
    }
    const auto finish = [&](bool success, std::string termination, const std::string& message) {
        record->declaration = current.problem;
        record->candidate = best;
        record->termination = std::move(termination);
        if (best.has_state()) for (std::size_t p = 0; p < best.phase_count; ++p) {
            auto& phase = record->declaration.phases[p];
            phase.composition_guess.clear();
            for (auto j : phase.support) phase.composition_guess.push_back(best.mole_fractions[p * z.size() + j]);
            phase.declared_composition_guess = false;
            phase.packing_guess = best.packing_fractions[p];
        }
        report_work(record->work, work);
        auto result = best;
        result.model_identity = model.identity();
        result.discovery = record;
        result.message = message;
        if (!success) {
            refuse(result);
            if (!best.success) result.declaration.reset();
        }
        return result;
    };
    if (!best.success) {
        if (fast) record->unsearched.push_back("entire trial search (positive-neutral-base, near-pure Liquid/Vapor, ideal-gas Vapor starts)");
        return finish(false, "incomplete", cap == 0 ? "declaration budget exhausted" : "discovery has no accepted initial candidate");
    }
    const auto lower_gibbs_addition = [&](const EquilibriumResult& result, double uncertainty) {
        return result.success && result.convergence.residual <= current.problem.solver_options.value(policy::row)
            && result.objective < best.objective - uncertainty;
    };
    bool seeded = false;
    if (!initial && !ions && !current.has_reaction && rank > 1 && !options.trials && !options.trial_budget
        && !options.declaration_budget && liquid_density && calls < cap) {
        const auto before = record->declarations.size();
        const auto fallback_calls = calls;
        EquilibriumResult result;
        try {
            auto next = current.problem;
            auto other = next.phases.front();
            other.kind = other.kind == PhaseKind::Liquid ? PhaseKind::Vapor : PhaseKind::Liquid;
            other.name = other.kind == PhaseKind::Vapor ? "V2" : "L2";
            next.phases.push_back(std::move(other));
            auto coordinates = k_seed(model, next.temperature.value, next.pressure.value, current.feed_composition,
                current.feed_total, next.phases, *liquid_density, vapor_density);
            if (coordinates.empty()) result.message = "no interior Rachford–Rice root";
            else {
                auto c = compile_problem(model, next);
                StabilityReport parent;
                const auto plane = parent_plane(current, best, parent);
                const double uncertainty = plane.at.amount.front() * energy_estimate(parent.present_phases.front());
                auto candidate = solve(c, std::move(coordinates), "k-seed");
                if (candidate.success) record->work["k_seed_gibbs_gain_over_rt_mol"] = best.objective - candidate.objective;
                if (lower_gibbs_addition(candidate, uncertainty)) {
                    best = std::move(candidate);
                    current = std::move(c);
                    seeded = true;
                } else if (candidate.success) {
                    candidate.message = "k-seed Gibbs decrease does not exceed the admission margin";
                    refuse(candidate);
                    record->declarations.back() = std::move(candidate);
                }
            }
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            result.message = error.what();
            core::retain_failure(result.first_numerical_failure, error, "k-seed");
        }
        if (!seeded) {
            if (record->declarations.size() == before) retain_attempt(result, "k-seed", {});
            // A speculative rejection must leave the original search budget available.
            calls = fallback_calls;
            ++record->work["k_seed_rejected"];
        }
    }
    if (seeded && options.mode == DiscoveryMode::Fast)
        return finish(true, "admitted_two_phase", "locally admitted two-phase state; post-flash stability unsearched");
    const auto remaining_trials = [&] {
        auto search = options;
        if (options.trial_budget) {
            const auto used = static_cast<std::size_t>(record->work["trial_invocations"]);
            search.trial_budget = used < *options.trial_budget ? *options.trial_budget - used : 0;
        }
        return search;
    };
    const auto retain_round = [&](StabilityReport searched) -> StabilityReport& {
        auto& report = record->rounds.emplace_back(std::move(searched));
        for (const auto& [name, value] : report.work) record->work[name] += value;
        return report;
    };
    RemovedPhases removed;
    bool check_only = seeded && options.mode == DiscoveryMode::FastTested;
    for (std::size_t round = seeded; round < 2 * rank + 1; ++round) {
        auto search = remaining_trials();
        search.mode = fast && !check_only ? DiscoveryMode::Fast : DiscoveryMode::Full;
        auto& report = retain_round(initial && round == 0 && first_round ? std::move(*first_round)
            : seeded ? test_stability<true>(current, best, search, nullptr, removed)
            : test_stability(current, best, search, nullptr, removed));
        std::vector<std::size_t> witnesses;
        for (std::size_t i = 0; i < report.trials.size(); ++i)
            if (report.trials[i].resolved_descent && std::none_of(witnesses.begin(), witnesses.end(), [&](auto j) {
                return same_stationary_trial(report.trials[i], report.trials[j], false);
            })) witnesses.push_back(i);
        // An unresolved collective withdrawal has no slope to compare.
        for (const auto& t : report.trials) {
            if (t.evidence == "indeterminate" && !t.quantities.count("donor_slope_over_rt")
                && t.quantities.count("tpd_over_rt") && t.quantities.at("tpd_over_rt") < 0) {
                report.completed = false;
                report.message = "unresolved donor transfer: " + t.message;
                return finish(false, "incomplete", report.message);
            }
        }
        const bool indeterminate = std::any_of(report.trials.begin(), report.trials.end(), [](const auto& t) {
            return t.evidence == "indeterminate" && t.quantities.count("donor_slope_over_rt")
                && descent_resolved(t.quantities.at("tpd_over_rt"), t.quantities.at("donor_slope_over_rt"),
                    t.quantities.at("descent_error_estimate_over_rt"));
        });
        if (check_only) {
            if (!report.completed) return finish(false, "incomplete", report.message);
            if (!witnesses.empty() || indeterminate)
                return finish(false, "descent_after_split", best.phase_count > 1
                    ? "descent at the fast admitted split" : "descent at the fast single-phase candidate");
            record->unsearched.erase(std::remove(record->unsearched.begin(), record->unsearched.end(),
                "post-flash stability"), record->unsearched.end());
            return finish(true, best.phase_count > 1 ? "admitted_two_phase" : "no_admitted_split",
                "no witness in the Full endpoint trial set");
        }
        if (witnesses.empty() && options.mode == DiscoveryMode::FastTested) {
            check_only = true;
            continue;
        }
        if ((!fast && !report.completed) || (witnesses.empty() && (indeterminate || !report.completed)))
            return finish(false, "incomplete", report.message);
        if (witnesses.empty())
            return finish(!fast || report.no_descent_in_trial_set, best.phase_count > 1 ? "admitted_two_phase" : "no_admitted_split",
                "no admitted split in the recorded trial set");
        const bool replace = best.phase_count >= rank;
        std::string cause = "unresolved replacement at the balance-rank phase limit";
        if (!fast) std::stable_sort(witnesses.begin(), witnesses.end(), [&](auto a, auto b) {
            return report.trials[a].quantities.at("donor_slope_over_rt") < report.trials[b].quantities.at("donor_slope_over_rt");
        });
        std::vector<PhaseAddition> attempted;
        bool added = false;
        double uncertainty = 0;
        for (std::size_t p = 0; p < best.phase_count; ++p) uncertainty += best.amounts[p] * energy_estimate(report.present_phases[p]);
        const bool quotient = model.parameters().permittivity_form.is(PermittivityForm::DensityTemperatureIonSuppression);
        for (auto& [i, addition] : phase_addition_attempts(report, witnesses)) {
            auto& trial = report.trials[i];
            if (calls >= cap) break;
            auto phase = trial.phase;
            try {
                const double volume = trial.quantities.at("volume_m3_per_mol");
                const auto root = anchored_root(model, *best.temperature, *best.pressure, trial.composition, volume,
                    phase.kind);
                if (!root) throw std::domain_error("descending trial has no admitted density branch");
                if (requires_condensed_domain(model, phase)) condensed_admission(&*root, quotient);
                const auto side = properties::reported_density_branch(root->density_side());
                if (side != DensityBranch::Unspecified) phase.kind = side == DensityBranch::Liquid ? PhaseKind::Liquid : PhaseKind::Vapor;
                if (phase.kind == PhaseKind::Vapor && has_charge_support(phase, z)) continue;
                auto next = current.problem;
                std::size_t index = next.phases.size();
                do {
                    phase.name = (phase.kind == PhaseKind::Liquid ? "L" : "V") + std::to_string(++index);
                } while (std::any_of(next.phases.begin(), next.phases.end(), [&](const auto& p) { return p.name == phase.name; }));
                phase.composition_guess.clear();
                phase.declared_composition_guess = false;
                phase.packing_guess.reset();
                addition.kind = phase.kind;
                if (!remember_phase_addition(attempted, addition)) continue;
                const auto& omitted = addition.omitted_species;
                phase.support = addition.support;
                auto* seed = addition.seed;
                std::vector<double> replacement;
                if (replace) {
                    replacement = replacement_seed(current, report, trial, next, phase, uncertainty);
                    seed = &replacement;
                } else next.phases.push_back(phase);
                CompiledSystem c;
                try {
                    if (replace || !omitted.empty()) {
                        // The parent's effective supports already exclude zero-inventory species.
                        std::vector<bool> required(z.size()), covered(z.size());
                        for (const auto& present : current.problem.phases)
                            for (auto j : present.support) required[j] = true;
                        admit_phase_supports(next.phases, z, required, covered);
                    }
                    c = compile_problem(model, next);
                } catch (const std::invalid_argument& error) {
                    if (!replace && omitted.empty()) throw;
                    if (replace) cause = "unresolved replacement: " + std::string(error.what());
                    trial.message += (omitted.empty() ? "; replacement support refused: " : "; reduced support refused: ")
                        + std::string(error.what());
                    continue;
                }
                EquilibriumAttemptReporting reporting;
                if (const auto liquid = root->density_loop.outer(DensityBranch::Liquid);
                    liquid && phase.kind == PhaseKind::Liquid && requires_condensed_domain(model, phase))
                    reporting.log_packing_lower_bound = {c.problem.phases.size() - 1, std::log(
                        model.packing_fraction_coefficient(*best.temperature, trial.composition) * *liquid)};
                auto result = solve(c, *seed, replace ? "replacement" : "addition", reporting);
                if (!omitted.empty() && result.topology_event != TopologyEvent::None) continue;
                while (!fast && !result.success && result.topology_event != TopologyEvent::None
                    && !result.coordinates.empty() && calls < cap) {
                    const auto topology = check_topology(c, result.coordinates);
                    const auto removed_index = topology.phase.value_or(topology.pair ? topology.pair->second : 0);
                    removed.emplace_back(c.problem.phases[removed_index], topology.compositions[removed_index]);
                    if (topology.event == TopologyEvent::PhaseDisappeared && reservoir_applicable(c, removed_index)
                        && !has_charge_support(c.problem.phases[1 - removed_index], z)) try {
                        trial.quantities["addition_gibbs_estimate_over_rt_mol"] = uncertainty;
                        auto vapor = surviving_declaration(c, removed_index, true);
                        auto parent = solve(vapor, {}, "vapor-reservoir");
                        if (!parent.success || parent.convergence.residual > current.problem.solver_options.value(policy::row))
                            return finish(false, "incomplete", "vapor reservoir declaration unresolved: " + parent.message);

                        const auto vanished = removed.back().first;
                        auto liquid = remaining_trials();
                        liquid.trials = std::vector<PhaseSpec>{vanished};
                        DriverLimits declarations{std::numeric_limits<std::size_t>::max(), std::chrono::steady_clock::time_point::max()};
                        declarations.attempt_cap = cap;
                        declarations.attempts = calls;
                        EquilibriumResult restart;
                        const auto& first = removed.back().second;
                        const auto retry = first == result.vanished_composition ? std::vector<double>{} : result.vanished_composition;
                        Reservoir reservoir{c, removed_index, retry, restart, {}, &declarations};
                        const auto& tested = retain_round(test_stability(vapor, parent, liquid, nullptr, removed, &reservoir));
                        record->work["declaration_invocations"] += declarations.attempts - calls;
                        calls = declarations.attempts;
                        if (restart.success) retain_attempt(restart, "liquid-restart", restart.coordinates);
                        if (tested.descent() != StabilityDescent::NoWitness)
                            return finish(false, "incomplete", "vapor reservoir liquid check: " + tested.message);

                        auto remaining = remaining_trials();
                        remaining.trials = stability_supports(current, options);
                        auto& families = *remaining.trials;
                        families.erase(std::remove_if(families.begin(), families.end(), [&](const auto& p) {
                            return p.kind == vanished.kind && p.support == vanished.support;
                        }), families.end());
                        if (!families.empty()) {
                            const auto& checked = retain_round(test_stability(vapor, parent, remaining, nullptr, removed));
                            if (checked.descent() != StabilityDescent::NoWitness)
                                return finish(false, "incomplete", "vapor reservoir neutral check: " + checked.message);
                        }
                        if (!(parent.objective < best.objective - uncertainty))
                            return finish(false, "incomplete", "vapor reservoir Gibbs decrease does not exceed the admission margin");
                        best = std::move(parent);
                        current = std::move(vapor);
                        return finish(true, "no_admitted_split", "no admitted split in the recorded trial set");
                    } catch (const std::exception& error) {
                        rethrow_driver_defect(error);
                        return finish(false, "incomplete", "vapor reservoir removal unresolved: " + std::string(error.what()));
                    }
                    auto [reduced, start] = remove_discovery_phase(c, result.coordinates, &record->work);
                    c = compile_problem(model, reduced);
                    result = solve(c, std::move(start), "removal");
                }
                if (!lower_gibbs_addition(result, uncertainty)) {
                    if (replace) cause = result.success ? "replacement failed row or Gibbs decrease criterion"
                        : "unresolved replacement: " + result.message;
                    continue;
                }
                for (std::size_t p = 0; p < c.problem.phases.size(); ++p) {
                    const auto& spec = c.problem.phases[p];
                    if (spec.kind != PhaseKind::Liquid || !requires_condensed_domain(model, spec)) continue;
                    const auto x = result.mole_fractions.begin() + p * z.size();
                    const double volume = 1.0 / result.molar_densities[p];
                    const auto liquid = anchored_root(model, *result.temperature, *result.pressure, {x, x + z.size()}, volume, spec.kind);
                    const auto prefix = "addition_" + spec.name;
                    if (liquid) {
                        trial.quantities[prefix + "_root_residual"] = liquid->convergence.residual;
                        trial.quantities[prefix + "_root_log_displacement"] = std::abs(std::log(liquid->molar_density * volume));
                    }
                    condensed_admission(liquid ? &*liquid : nullptr, quotient);
                }
                if (!omitted.empty() && c.problem.phases.size() == next.phases.size()) {
                    const auto at = c.prepare(result.coordinates);
                    const auto box = composition_box(c);
                    if (!std::all_of(omitted.begin(), omitted.end(), [&](auto i) {
                        const auto estimate = -c.chemical_row(at, c.problem.phases.size() - 1, i, 1.0);
                        const auto bound = std::log(box[i]);
                        const auto species = std::to_string(i);
                        trial.quantities["addition_omitted_log_fraction_" + species] = estimate;
                        trial.quantities["addition_omitted_log_bound_" + species] = bound;
                        return std::isfinite(estimate) && estimate < bound;
                    })) continue;
                }
                trial.quantities["addition_gibbs_estimate_over_rt_mol"] = uncertainty;
                best = std::move(result);
                current = std::move(c);
                added = true;
                break;
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                if (replace) {
                    cause = "unresolved replacement: " + std::string(error.what());
                    trial.message += "; " + cause;
                }
                core::retain_failure(report.first_numerical_failure, error, replace ? "phase replacement" : "phase addition");
            }
        }
        if (!added) return finish(false, "incomplete", calls >= cap ? "resolved descent with exhausted declaration budget"
            : replace ? cause : "resolved descent without an admitted lower-G declaration");
        if (options.mode == DiscoveryMode::Fast) return finish(true, "admitted_two_phase", "locally admitted two-phase state; post-flash stability unsearched");
        check_only = options.mode == DiscoveryMode::FastTested;
    }
    return finish(false, "incomplete", "trial-round budget exhausted");
}

} // namespace epcsaft::equilibrium
