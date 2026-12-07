#include "equilibrium/gibbs_minimizer.hpp"

#include "core/bitwise_equal.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"
#include "equilibrium/stoichiometry.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

// Instantiated in singular_value_decompositions.cpp.
extern template class Eigen::JacobiSVD<Eigen::MatrixXd>;

namespace epcsaft::equilibrium {

bool supports_split_seed(const CompiledSystem& compiled) {
    const auto& p = compiled.problem;
    const auto components = compiled.model->parameters().component_count();
    return components > 1 && p.phases.size() == 2
        && compiled.model->parameters().site_component.empty()
        && p.phases[0].kind != p.phases[1].kind
        && !p.temperature.free && !p.pressure.free
        && !compiled.has_ions && !compiled.has_reaction && !compiled.feasibility_cell()
        && std::all_of(compiled.feed_composition.begin(), compiled.feed_composition.end(),
            [](double z) { return std::isfinite(z) && z > 0.0; })
        && p.phases[0].support.size() == components && p.phases[1].support.size() == components;
}

namespace {
bool ideal_speciation(const std::vector<std::vector<double>>& B, const std::vector<double>& b,
                      const std::vector<double>& c, std::vector<double>& n, StageWork* observations) {
    const std::size_t r = B.size(), m = c.size();
    const double trace = -std::log(policy::EQUILIBRIUM_COMPOSITION_BOX.value);
    std::vector<double> ln_n(m), g(m);
    for (std::size_t j = 0; j < m; ++j) ln_n[j] = std::log(n[j]);
    double ln_total = std::log(std::accumulate(n.begin(), n.end(), 0.0));
    for (int iteration = 0; iteration < 100; ++iteration) {
        Eigen::MatrixXd A = Eigen::MatrixXd::Zero(r + 1, r + 1);
        Eigen::VectorXd rhs = Eigen::VectorXd::Zero(r + 1);
        rhs(r) = std::exp(ln_total);
        A(r, r) = -rhs(r);
        for (std::size_t k = 0; k < r; ++k) rhs(k) = b[k];
        for (std::size_t j = 0; j < m; ++j) {
            n[j] = std::exp(ln_n[j]);
            g[j] = c[j] + ln_n[j] - ln_total;
            for (std::size_t k = 0; k <= r; ++k) {
                const double a = k < r ? B[k][j] : 1.0;
                for (std::size_t i = 0; i < r; ++i) A(k, i) += a * B[i][j] * n[j];
                A(k, r) += a * n[j];
                rhs(k) += a * n[j] * (g[j] - 1.0);
            }
        }
        const auto lu = A.fullPivLu();
        if (observations) core::retain_rank(observations->rank_records, core::numerical_rank(lu, "ideal_speciation"));
        const Eigen::VectorXd x = lu.solve(rhs);
        double change = std::abs(x(r)), major = 5.0 * change, control = 1.0;
        for (std::size_t j = 0; j < m; ++j) {
            double step = x(r) - g[j];
            for (std::size_t i = 0; i < r; ++i) step += B[i][j] * x(i);
            change = std::max(change, std::abs(step));
            if (ln_n[j] - ln_total > -trace) major = std::max(major, std::abs(step));
            else if (step > std::max(0.0, x(r)))
                control = std::min(control, (ln_total - ln_n[j] - 0.5 * trace) / (step - x(r)));
            g[j] = step;
        }
        if (!std::isfinite(change)) { if (observations) core::retain_failure(observations->first_numerical_failure, "nonfinite ideal speciation change", "seed"); return false; }
        if (change <= policy::EQUILIBRIUM_START_SPECIATION_STEP.value) return true;
        control = std::max(0.0, std::min(control, 2.0 / std::max(major, 2.0)));
        for (std::size_t j = 0; j < m; ++j) ln_n[j] += control * g[j];
        ln_total += control * x(r);
    }
    if (observations) core::retain_failure(observations->first_numerical_failure, "ideal speciation iteration cap", "seed");
    return false;
}

// A reacting declaration of one free phase starts from the ideal-solution speciation of the feed balances,
// with the residual, volume and standard terms of its chemical rows frozen at the seeded composition and
// refreshed over sweeps (#154, #157): an unspeciated start leaves the log chart's trace
// species without restoring force and the optimizer cycles. Zero guesses enter at the optimizer box; a
// failed sweep keeps the last speciation.
// Returns the speciated amount and the last sweep's density root, which seeds the start's packing.
// `index` selects the speciated phase; its chemical rows alone supply c_j, so other phases' coordinates stay as given.
std::optional<std::pair<double, double>> speciate_single_phase(const CompiledSystem& compiled, std::vector<double>& point,
                                                               std::vector<double> composition, core::Scope& scope,
                                                               std::size_t index = 0, StageWork* observations = nullptr, bool selected_chemical_phase = false) {
    const auto& phase = compiled.problem.phases[index];
    const auto& layout = compiled.shape[index];
    const auto m = layout.x.size();
    std::vector<std::size_t> chemical;  // phase `index`'s chemical rows, in support order
    for (std::size_t row = 0; row < compiled.rows.size(); ++row)
        if (compiled.rows[row].kind == RowKind::Chemical && compiled.rows[row].phase == index) chemical.push_back(row);
    const double t = compiled.seed_temperature(), p = compiled.seed_pressure();
    std::vector<std::vector<double>> B(compiled.rank, std::vector<double>(m));
    for (std::size_t k = 0; k < compiled.rank; ++k)
        for (std::size_t j = 0; j < m; ++j) B[k][j] = compiled.B[k][phase.support[j]];
    for (const std::size_t i : phase.support) composition[i] = std::max(composition[i], policy::EQUILIBRIUM_COMPOSITION_BOX.value);
    std::vector<double> n(m), speciated, trial = point;
    for (std::size_t j = 0; j < m; ++j) n[j] = compiled.feed_total * composition[phase.support[j]];
    std::optional<double> density, speciated_density;
    try {
        const auto root = [&](std::optional<double> anchor) {
            const auto root = solve_density(*compiled.model, t, p, composition,
                branch_of(phase.kind), anchor);
            if (observations) core::retain_first(observations->first_numerical_failure, root.first_numerical_failure);
            return root.molar_density;
        };
        for (int sweep = 0; sweep < 2; ++sweep) {
            const double total = std::accumulate(composition.begin(), composition.end(), 0.0);
            for (double& value : composition) value /= total;
            try {  // continue the previous sweep's root; a speciation jump beyond its window solves it anew
                density = root(density);
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                if (observations) retain_density_failure(observations->first_numerical_failure, error, "speciation density");
                if (!density) throw;
                density = root(std::nullopt);
            }
            for (std::size_t j = 0; j < m; ++j) trial[layout.x[j]] = std::log(composition[phase.support[j]]);
            trial[*layout.amount] = compiled.feed_total;
            trial[layout.volume] = std::log((compiled.model->parameters().ideal_gas ? 1.0 : compiled.model->packing_fraction_coefficient(t, composition)) * *density);
            std::fill(trial.begin() + static_cast<std::ptrdiff_t>(compiled.primal_size), trial.end(), 0.0);
            const auto selected = selected_chemical_phase ? std::optional<std::size_t>(index) : std::nullopt;
            const auto& parameters = compiled.model->parameters();
            const bool gradient_only = selected && parameters.site_pathway.empty() && parameters.site_correction.empty();
            const auto prepared = compiled.prepare_values(trial, true, observations ? &observations->first_numerical_failure : nullptr,
                selected, {}, false, gradient_only);
            const auto rows = compiled.evaluate_at(prepared, selected).values;
            std::vector<double> c(m);
            for (std::size_t j = 0; j < m; ++j) c[j] = rows[chemical[j]] - trial[layout.x[j]];
            if (!ideal_speciation(B, compiled.balance, c, n, observations)) break;
            speciated = n;
            speciated_density = density;
            for (std::size_t j = 0; j < m; ++j) composition[phase.support[j]] = n[j];
        }
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        if (observations) retain_density_failure(observations->first_numerical_failure, error, "speciation seed");
    }
    if (speciated.empty()) return std::nullopt;
    n = speciated;
    const double total = std::accumulate(n.begin(), n.end(), 0.0);
    for (std::size_t j = 0; j < m; ++j) point[layout.x[j]] = std::log(n[j] / total);
    scope.probe("speciated_amount", total);
    return std::make_pair(total, *speciated_density);
}

template<class Root> bool liquid_feed(const Root& root) {
    return root.density_side() == properties::DensitySide::Liquid;
}
struct PhaseStart {
    std::vector<std::vector<double>> x;
    std::vector<double> amount, density;
    double pressure = 0;
};

void write_guess(const CompiledSystem& c, std::size_t p, std::vector<double>& x,
    std::vector<double>& point, bool declared) {
    const auto& phase = c.problem.phases[p];
    for (std::size_t i = 0; i < x.size(); ++i)
        if (!std::binary_search(phase.support.begin(), phase.support.end(), i)) x[i] = 0;
    double total = 0;
    for (auto i : phase.support) {
        if (!(x[i] > 0)) x[i] = 1.0 / phase.support.size();
        if (declared) x[i] = std::max(x[i], policy::EQUILIBRIUM_TRACE_MOIETY_FRACTION.value);
        total += x[i];
    }
    double clipped = 0;
    double recipients = 0;
    std::vector<double> bounds(x.size(), INFINITY);
    for (auto i : phase.support) {
        x[i] /= total;
        const double cap = declared ? c.inventory_upper_bounds.at(i) : INFINITY;
        if (declared && cap > 0 && cap < policy::EQUILIBRIUM_TRACE_MOIETY_FRACTION.value) {
            bounds[i] = cap;
            clipped += x[i] - std::min(x[i], cap);
        } else recipients += x[i];
    }
    for (std::size_t j = 0; j < phase.support.size(); ++j) {
        const auto i = phase.support[j];
        if (clipped > 0 && recipients > 0)
            x[i] = std::isfinite(bounds[i]) ? std::min(x[i], bounds[i]) : x[i] * (1 + clipped / recipients);
        point[c.shape[p].x[j]] = std::log(x[i]);
    }
}

std::optional<PhaseStart> rachford_rice(const CompiledSystem& c, const std::vector<double>& z,
    const std::vector<double>& k, double total) {
    const auto balance = [&](double beta) {
        double value = 0;
        for (std::size_t i = 0; i < z.size(); ++i)
            if (z[i] > 0) value += z[i] * (k[i] - 1) / (1 - beta + beta * k[i]);
        return value;
    };
    if (!(balance(0) > 0 && balance(1) < 0)) return {};
    double a = 0;
    double b = 1;
    for (int i = 0; i < std::numeric_limits<double>::digits; ++i) {
        const double m = (a + b) / 2;
        if (balance(m) > 0) a = m;
        else b = m;
    }
    const double beta = (a + b) / 2;
    if (total * std::min(beta, 1 - beta) / c.feed_total <= policy::PHASE_DISAPPEARANCE_AMOUNT.value) return {};
    PhaseStart split;
    for (const auto& phase : c.problem.phases) {
        const bool vapor = phase.kind == PhaseKind::Vapor;
        auto& x = split.x.emplace_back(z.size());
        for (auto i : phase.support) {
            x[i] = z[i] * (vapor ? k[i] : 1) / (1 - beta + beta * k[i]);
            if (!(x[i] > 0 && std::isfinite(x[i]))) return {};
        }
        split.amount.push_back(total * (vapor ? beta : 1 - beta));
    }
    return split;
}

PhaseStart phase_start(const CompiledSystem& c, std::vector<double>& point, bool speciate, bool correct_dense,
    const DriverLimits* limits, StageWork* work, core::Scope& scope) {
    const auto& problem = c.problem;
    const auto& model = *c.model;
    const double t = c.seed_temperature();
    PhaseStart seed;
    auto feed = c.feed_composition;
    feed.resize(c.component_count());
    seed.x.resize(problem.phases.size(), feed);
    seed.amount.resize(seed.x.size(), c.feed_total);
    seed.pressure = c.seed_pressure();
    const bool pair = seed.x.size() == 2 && problem.phases[0].kind != problem.phases[1].kind;
    const bool guesses = std::all_of(problem.phases.begin(), problem.phases.end(),
        [](const auto& phase) { return phase.support.size() == phase.composition_guess.size(); });
    const auto l = problem.phases.front().kind == PhaseKind::Liquid ? 0u : 1u;
    const auto v = 1 - l;
    const bool pure = c.component_count() == 1;
    const bool loop = pair && problem.pressure.free && !problem.temperature.free && newton_eligible(c)
        && recovery_eligible(c) && (pure || !problem.pressure.is_positive());
    if (!guesses && seed.x.size() > 1 && !pair)
        throw core::DeclarationError("phases without a composition_guess; give each phase a composition_guess or use phases=Discover()");
    for (std::size_t p = 0; p < seed.x.size(); ++p) {
        const auto& phase = problem.phases[p];
        if (phase.support.size() == phase.composition_guess.size())
            for (std::size_t j = 0; j < phase.support.size(); ++j) seed.x[p][phase.support[j]] = phase.composition_guess[j];
        auto original = seed.x[p];
        write_guess(c, p, seed.x[p], point, guesses && phase.declared_composition_guess && !problem.prescribed_liquid_composition);
        if (speciate && c.has_reaction && seed.x.size() == 1 && c.shape[p].amount) {
            if (const auto state = speciate_single_phase(c, point, original, scope, p, work)) {
                seed.amount[0] = state->first;
                seed.density = {state->second};
                for (std::size_t j = 0; j < c.shape[0].x.size(); ++j)
                    seed.x[0][problem.phases[0].support[j]] = std::exp(point[c.shape[0].x[j]]);
            }
        }
    }
    if (!pair) return seed;
    if (loop) if (auto rho = superancillary_densities(model, t)) {
        seed.pressure = model.pure_isothermal(t, 1 / (*rho)[1]).pressure;
        seed.density = l == 0 ? std::vector<double>{(*rho)[0], (*rho)[1]} : std::vector<double>{(*rho)[1], (*rho)[0]};
        return seed;
    }
    if (speciate && c.has_reaction && !problem.temperature.free && !problem.pressure.free
        && c.pinned_count == 0 && !c.feasibility_cell()
        && std::all_of(problem.phases.begin(), problem.phases.end(), [](const auto& phase) { return phase.composition_guess.empty(); })
        && std::includes(problem.phases[l].support.begin(), problem.phases[l].support.end(),
            problem.phases[v].support.begin(), problem.phases[v].support.end())) {
        auto center = c.feed_composition;
        auto trial = point;
        if (const auto parent = speciate_single_phase(c, trial, center, scope, l, work, true)) {
            std::fill(center.begin(), center.end(), 0);
            const auto& liquid = problem.phases[l].support;
            for (std::size_t j = 0; j < liquid.size(); ++j) center[liquid[j]] = std::exp(trial[c.shape[l].x[j]]);
            try {
                const auto donor = model.state_at_pressure(t, seed.pressure, center, DensityBranch::Liquid);
                std::vector<double> gas(center.size()), k(center.size());
                const auto& support = problem.phases[v].support;
                for (int pass = 0; pass < 2; ++pass) {
                    double sum = 0;
                    for (auto i : support) sum += gas[i] = center[i] * std::exp(require_component_property((*donor.log_fugacity_coefficient)[i]) - k[i]);
                    for (auto i : support) gas[i] /= sum;
                    const auto incipient = model.state_at_pressure(t, seed.pressure, gas, DensityBranch::Vapor);
                    for (auto i : support) k[i] = require_component_property((*incipient.log_fugacity_coefficient)[i]);
                }
                for (auto i : support) k[i] = std::exp(require_component_property((*donor.log_fugacity_coefficient)[i]) - k[i]);
                if (auto split = rachford_rice(c, center, k, parent->first)) {
                    split->pressure = seed.pressure;
                    for (std::size_t p = 0; p < 2; ++p) write_guess(c, p, split->x[p], point, false);
                    return *split;
                }
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                if (work) retain_density_failure(work->first_numerical_failure, error, "split seed");
            }
        }
    }

    if (!guesses) {
        const auto& z = c.feed_composition;
        DensityRoot liquid;
        const auto vapor = solve_density(model, t, seed.pressure, z, DensityBranch::Vapor, {}, &liquid);
        const bool distinct = vapor.stable_root_count.value_or(0) > 1;
        const bool dense = liquid.density_side() == properties::DensitySide::Liquid;
        if (!distinct && vapor.density_loop.negative_slope_density
            && ((pure && problem.pressure.free && !problem.temperature.free) || (loop && !dense))) {
            const double p = model.state(t, *vapor.density_loop.negative_slope_density, z).pressure;
            if (p > 0) seed.pressure = p;
        }
        const auto liquid_state = model.state(t, liquid.molar_density, z);
        const auto vapor_state = distinct ? std::optional{model.state(t, vapor.molar_density, z)} : std::nullopt;
        std::vector<double> k(z.size(), 1);
        for (std::size_t i = 0; i < z.size(); ++i) if (z[i] > 0) {
            const double log_l = require_component_property(liquid_state.log_fugacity_coefficient.value()[i]);
            const double log_v = vapor_state ? require_component_property(vapor_state->log_fugacity_coefficient.value()[i]) : 0;
            k[i] = std::exp(log_l - log_v);
        }
        if (supports_split_seed(c)) if (auto split = rachford_rice(c, z, k, c.feed_total)) {
            split->pressure = seed.pressure;
            for (std::size_t p = 0; p < 2; ++p) write_guess(c, p, split->x[p], point, false);
            return *split;
        }
        for (std::size_t p = 0; p < 2; ++p) {
            const auto& phase = problem.phases[p];
            const auto& other = problem.phases[1 - p];
            const bool confined = std::any_of(phase.support.begin(), phase.support.end(), [&](auto i) {
                return z[i] > 0 && !std::binary_search(other.support.begin(), other.support.end(), i);
            });
            auto& x = seed.x[p];
            if (!c.has_reaction && phase.is_free() && other.is_zero_pinned() && ((p == l && dense) || confined)) x = z;
            else {
                for (std::size_t i = 0; i < x.size(); ++i) x[i] = p == l ? z[i] / k[i] : z[i] * k[i];
                const double total = std::accumulate(x.begin(), x.end(), 0.0);
                for (auto& value : x) value /= total;
            }
            write_guess(c, p, x, point, false);
        }
    }

    const bool bubble = problem.phases[v].is_zero_pinned();
    if (!problem.pressure.free || problem.temperature.free || (!loop && (!bubble || pure))) return seed;
    const auto pinned = bubble ? v : l;
    const auto& support = problem.phases[pinned].support;
    auto x = seed.x;
    if (loop) {
        for (auto i : problem.phases[1 - pinned].support) x[1 - pinned][i] = c.feed_composition[i];
    } else {
        for (std::size_t p = 0; p < 2; ++p)
            for (std::size_t j = 0; j < c.shape[p].x.size(); ++j)
                x[p][problem.phases[p].support[j]] = std::exp(point[c.shape[p].x[j]]);
    }
    double pressure = seed.pressure;
    bool reduced = false;
    try {
        const auto passes = loop ? policy::EQUILIBRIUM_START_PRESSURE_PASSES.value : 1;
        for (int pass = 0; pass < passes; ++pass) {
            if (limits) limits->check();
            auto gas = model.state_at_pressure(t, pressure, x[v], DensityBranch::Vapor);
            if (correct_dense && gas.stable_root_count == 1 && gas.density_side() == properties::DensitySide::Liquid) {
                for (int attempt = 0; attempt < policy::EQUILIBRIUM_START_PRESSURE_PASSES.value; ++attempt) {
                    if (limits) limits->check();
                    reduced = true;
                    pressure /= 2;
                    gas = model.state_at_pressure(t, pressure, x[v], DensityBranch::Vapor);
                    scope.probe("dense_vapor_density", gas.molar_density);
                    if (gas.density_side() != properties::DensitySide::Liquid) break;
                }
                if (gas.density_side() != properties::DensitySide::Vapor)
                    throw std::domain_error("dense vapor start: no vapor side at reduced pressure");
            }
            const auto liquid = model.state_at_pressure(t, pressure, x[l], DensityBranch::Liquid);
            const bool ideal = loop && gas.stable_root_count == 1 && gas.density_side() == properties::DensitySide::Liquid;
            const double dz = (ideal ? 1 : gas.compressibility_factor) - liquid.compressibility_factor;
            if (loop && (dz <= 0 || liquid.density_side() != properties::DensitySide::Liquid)) break;
            double sum = 0;
            auto next = x[pinned];
            for (auto i : support) {
                const double k = require_component_property(liquid.log_fugacity_coefficient.value()[i])
                    - (ideal ? 0 : require_component_property(gas.log_fugacity_coefficient.value()[i]));
                sum += next[i] = x[1 - pinned][i] * std::exp(bubble ? k : -k);
            }
            const double step = (bubble ? std::log(sum) : -std::log(sum)) / dz;
            const double target = pressure * (loop ? std::exp(step) : sum);
            if (!(target > 0 && std::isfinite(target))) break;
            for (auto i : support) next[i] /= sum;
            const double change = largest_difference(next, x[pinned]);
            x[pinned] = std::move(next);
            pressure = target;
            if (!loop || std::max(std::abs(step), change) < policy::EQUILIBRIUM_START_PRESSURE_STEP.value) {
                if (!ideal) {
                    seed.pressure = pressure;
                    if (loop || guesses) {
                        seed.x = std::move(x);
                        for (std::size_t p = 0; p < 2; ++p) write_guess(c, p, seed.x[p], point, false);
                    }
                }
                break;
            }
        }
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        if (reduced) throw;
        if (work) retain_density_failure(work->first_numerical_failure, error, "pressure seed");
    }
    return seed;
}
bool same_intensive(const FreeValue& a, const FreeValue& b, bool endpoint) {
    if (a.free != b.free) return false;
    return !a.free || !endpoint || (a.absent == b.absent && a.value == b.value);
}

std::string layout_difference(const CompiledSystem& a, const CompiledSystem& b) {
    for (std::size_t p = 0; p < a.problem.phases.size(); ++p)
        if (a.problem.phases[p].support != b.problem.phases[p].support)
            return "admitted support of phase " + a.problem.phases[p].name + " differs";
    if (a.rows.size() != b.rows.size()) return "row count differs";
    for (std::size_t r = 0; r < a.rows.size(); ++r)
        if (a.rows[r].kind != b.rows[r].kind || a.rows[r].phase != b.rows[r].phase
            || a.rows[r].index != b.rows[r].index)
            return "row " + std::to_string(r) + " identity differs";
    if (a.primal_size != b.primal_size || a.rank != b.rank
        || a.charge_row_count != b.charge_row_count || a.pinned_count != b.pinned_count
        || a.free_intensive_count != b.free_intensive_count)
        return "coordinate layout differs";
    return "";
}

struct Path final {
    EquilibriumProblem base;
    std::vector<double> feed_start, feed_target;
    std::vector<double> parameter_start, parameter_target;
    double t1 = 0.0, p1 = 0.0;
    std::array<double, equilibrium_targets.size()> targets{};

    EquilibriumProblem at(double q) const {
        EquilibriumProblem problem = base;
        problem.feed.kind = FeedKind::Amounts;
        problem.feed.values.resize(feed_start.size());
        for (std::size_t i = 0; i < feed_start.size(); ++i)
            problem.feed.values[i] = (1.0 - q) * feed_start[i] + q * feed_target[i];
        if (!problem.temperature.free) problem.temperature = FreeValue::fixed((1.0 - q) * base.temperature.value + q * t1);
        if (!problem.pressure.free) problem.pressure = FreeValue::fixed((1.0 - q) * base.pressure.value + q * p1);
        for (std::size_t i = 0; i < targets.size(); ++i) {
            const auto& field = equilibrium_targets[i];
            const auto member = base.*field.molar ? field.molar : field.extensive;
            if (base.*member) problem.*member = (1.0 - q) * *(base.*member) + q * targets[i];
        }
        return problem;
    }

    std::vector<double> lever(const CompiledSystem& compiled) const {
        std::vector<double> result(compiled.control_width(), 0.0);
        result[0] = base.temperature.free ? 0.0 : t1 - base.temperature.value;
        result[1] = base.pressure.free ? 0.0 : p1 - base.pressure.value;
        for (std::size_t i = 0; i < feed_start.size(); ++i) result[2 + i] = feed_target[i] - feed_start[i];
        for (std::size_t i = 0; i < parameter_target.size(); ++i)
            result[2 + feed_start.size() + i] = parameter_target[i] - parameter_start[i];
        if (!compiled.has_caloric_condition() && !compiled.problem.volume_m3) return result;
        result.resize(compiled.extended_control_width(), 0.0);
        const auto target = result.size() - 2 - compiled.problem.volume_m3.has_value() - compiled.problem.internal_energy_j.has_value();
        for (std::size_t i = 0; i < targets.size(); ++i) {
            const auto& field = equilibrium_targets[i];
            const auto& value = base.*field.molar ? base.*field.molar : base.*field.extensive;
            if (value) result[target + i] = targets[i] - *value;
        }
        return result;
    }
};

// Molar density of a prepared phase on the driver's log-composition chart.
double chart_density(const HelmholtzModel& model, const PhasePoint& prepared, std::size_t phase) {
    const auto& x = prepared.composition[phase];
    return (model.parameters().ideal_gas ? std::accumulate(x.begin(), x.end(), 0.0) : 1.0) / prepared.volume[phase];
}

// (dP/drho)_T of the normalized phase (ALG-DENSITY): the prepared Hessian holds `total`
// moles and scales to one mole by degree-one homogeneity where its rounding cannot change the slope's sign.
double phase_pressure_slope(const HelmholtzModel& model, const PhasePoint& point, std::size_t phase,
    double total, double density, const std::vector<double>& composition) {
    const auto& parameters = model.parameters();
    const auto& derivative = point.derivative[phase];
    const double rho = total * density;
    const double slope = HelmholtzModel::pressure_density_slope(
        point.temperature, rho, total * derivative.volume_second_derivative);
    // A polar Pade term can have a pole within one rounding of the prepared point.
    const bool polar = !parameters.dipole_moment_debye.empty() || !parameters.quadrupole_moment_debye_angstrom.empty();
    if (point.state_model == model.identity() && !derivative.complete_hessian && !model.pure_volume_series(false)
        && std::abs(total - 1.0) <= static_cast<double>(composition.size() - 1) * std::ldexp(1.0, -53)
        && (!polar || (core::bitwise_equal(1.0 / density, point.volume[phase])
            && core::bitwise_equal(composition, point.composition[phase])))
        && 2.0 * slope >= HelmholtzModel::pressure_density_slope(point.temperature, rho, 0.0)) return slope;
    return model.state(point.temperature, density, composition, false).pressure_density_derivative;
}

// A predicted free amount below zero is projected onto its bound rather than rejected: the
// amount bound is the disappearance boundary itself, and only the bound-constrained corrector
// can report the typed event there (counted in `projected`). A log mole fraction above zero is
// projected onto its corrector bound zero. Every other coordinate outside its domain is rejected.
bool inside_domain(const CompiledSystem& compiled, std::vector<double>& y, std::size_t& projected, bool affine = false) {
    if (!std::all_of(y.begin(), y.end(), [](double v) { return std::isfinite(v); })) return false;
    for (const auto& phase : compiled.shape) {
        for (auto i : phase.x) if (y[i] > 0.0) {
            y[i] = 0.0;
            ++projected;
        }
        if (phase.amount && y[*phase.amount] < 0.0) {
            y[*phase.amount] = 0.0;
            ++projected;
        }
        const double coordinate = std::exp(y[phase.volume]);
        if (compiled.model->parameters().ideal_gas) {
            if (!(coordinate > 0.0) || !std::isfinite(coordinate)
                || !std::isfinite(1.0 / coordinate)) return false;
        } else if (!admitted_packing_fraction(coordinate)) return false;
    }
    if (affine) {
        const double loading = y[compiled.loading_column()];
        if (loading < compiled.problem.loading->lower || loading > compiled.problem.loading->upper) return false;
    }
    return std::all_of(y.begin() + compiled.primal_size - compiled.free_intensive_count,
        y.begin() + compiled.primal_size, [](double value) { return value > 0.0; });
}

// Passage through a critical point between consecutive accepted states swaps a pair's
// identities: every nonzero component of the inter-phase difference vector (delta ln eta and
// each delta x_i) changes sign while both states pass the coincidence predicate. That is the
// pair's coalescence (owner decision 2026-09-16); zero components carry no sign information.
std::optional<std::pair<std::size_t, std::size_t>> swapped_pair(
    const CompiledSystem& compiled, const std::vector<double>& before, const std::vector<double>& after
) {
    // Accepted states only: every chart composition has a positive total.
    const auto a = check_topology(compiled, before);
    const auto b = check_topology(compiled, after);
    for (std::size_t left = 0; left + 1 < a.compositions.size(); ++left) {
        for (std::size_t right = left + 1; right < a.compositions.size(); ++right) {
            bool informative = false, swapped = true;
            const auto compare = [&](double before, double after) {
                if (before == 0.0 || after == 0.0) return;
                informative = true;
                swapped &= (before > 0.0) != (after > 0.0);
            };
            compare(a.log_packing[left] - a.log_packing[right], b.log_packing[left] - b.log_packing[right]);
            for (std::size_t i = 0; swapped && i < a.compositions[left].size(); ++i)
                compare(a.compositions[left][i] - a.compositions[right][i], b.compositions[left][i] - b.compositions[right][i]);
            if (informative && swapped) return std::make_pair(left, right);
        }
    }
    return std::nullopt;
}



const PhasePoint* published_point(const CompiledSystem& compiled, const EquilibriumResult& result) {
    const auto& at = result.prepared_endpoint;
    return result.has_state() && at && same_result_origin(compiled, result)
        && core::bitwise_equal(at->point, result.coordinates) ? at.get() : nullptr;
}
// Log-coordinate values and slopes in the envelope chart. Use the packing terms
// already prepared for the Jacobian: V = coefficient(T, x) / eta, rho = sum(x) / V.
std::vector<std::array<double, 2>> envelope_coordinates(const CompiledSystem& compiled, const PhasePoint& prepared,
                                                        const std::vector<double>& tangent) {
    const auto& y = prepared.point;
    const double dt = tangent[compiled.primal_size - 2];
    std::vector<std::array<double, 2>> coordinates{
        {std::log(prepared.temperature), dt / prepared.temperature},
        {std::log(prepared.pressure), tangent[compiled.primal_size - 1] / prepared.pressure}};
    for (std::size_t p = 0; p < prepared.shape.size(); ++p) {
        const auto& layout = prepared.shape[p];
        const auto& packing = prepared.packing[p];
        const auto& support = compiled.problem.phases[p].support;
        const auto& x = prepared.composition[p];
        const double amount = std::accumulate(x.begin(), x.end(), 0.0);
        double dn = 0.0, dk = packing.temperature_derivative * dt;
        for (std::size_t j = 0; j < support.size(); ++j) {
            const double motion = tangent[layout.x[j]];
            dn += x[support[j]] * motion;
            dk += packing.component[support[j]] * motion;
        }
        coordinates.push_back({std::log(amount / prepared.volume[p]),
            dn / amount - dk / packing.coefficient + tangent[layout.volume]});
    }
    const std::size_t pin = compiled.problem.phases[0].is_pinned() ? 0 : 1;  // the zero-pinned phase
    const auto &pinned = prepared.shape[pin].x, &feed = prepared.shape[1 - pin].x;
    for (std::size_t i = 0; i < feed.size(); ++i)
        coordinates.push_back({y[pinned[i]] - y[feed[i]], tangent[pinned[i]] - tangent[feed[i]]});
    return coordinates;
}
// Cubic Hermite value at s = 0 from (value, d/ds) at s0 and s1 in one coordinate.
double hermite(double s0, double s1, const std::array<double, 2>& a, const std::array<double, 2>& b) {
    const double h = s1 - s0, t = -s0 / h;
    return (2 * t * t * t - 3 * t * t + 1) * a[0] + (t * t * t - 2 * t * t + t) * h * a[1]
        + (-2 * t * t * t + 3 * t * t) * b[0] + (t * t * t - t * t) * h * b[1];
}

// The feed's critical cell seeded at (ln T, ln P, ln rho*) with u = D^-1 dn of the common-volume displacement
// dn = V*(rho_inc x_inc - rho_feed x_feed) at `state` (V* scales out; orientation kept).
EquilibriumResult critical_candidate(const HelmholtzModel& model, const CompiledSystem& compiled,
                                     const EquilibriumResult& state, const std::array<double, 3>& seed) {
    const std::size_t c = compiled.n_feed.size(), pin = compiled.problem.phases[0].is_pinned() ? 0 : 1;
    EquilibriumProblem cell = compiled.problem;
    cell.envelope.reset();
    cell.phases = {compiled.problem.phases[1 - pin]};
    cell.temperature = FreeValue::variable(std::exp(seed[0]));
    cell.pressure = FreeValue::variable(std::exp(seed[1]));
    cell.critical = CriticalDeclaration{std::exp(seed[2]), std::vector<double>(c)};
    for (std::size_t i = 0; i < c; ++i)
        cell.critical->mode_guess[i] = (state.molar_densities[pin] * state.mole_fractions[pin * c + i]
            - state.molar_densities[1 - pin] * state.mole_fractions[(1 - pin) * c + i])
            / std::sqrt(compiled.feed_composition[i]);
    return solve_compiled(compile_problem(model, cell));
}
std::vector<double> tangent(const CompiledSystem& c, const PhasePoint& at,
    const std::vector<double>& controls, std::optional<core::Convergence>& failure,
    const std::vector<double>& orientation = {}) {
    if (c.problem.envelope) {
        std::vector<double> rhs(c.rows.size());
        rhs.back() = -1.0;
        if (orientation.empty()) return solve_implicit(c, at, rhs, &failure);
        auto jacobian = c.jacobian_at(at);
        auto border = jacobian.end() - at.point.size();
        // Use log-intensive scales for the arclength metric in the linearized chart.
        for (std::size_t i = 0; i < at.point.size(); ++i)
            border[i] = orientation[i];
        border[c.primal_size - 2] /= at.temperature * at.temperature;
        border[c.primal_size - 1] /= at.pressure * at.pressure;
        return solve_implicit(c, at, rhs, &failure, std::move(jacobian));
    }
    const auto rows = c.row_series(at, {at.point, std::vector<double>(at.point.size())}, controls, 1, false, false, {}, true);
    return solve_implicit(c, at, rows.rows[1], &failure);
}

bool admit(const CompiledSystem& c, EquilibriumResult& state, const std::vector<double>& anchors,
    bool supplied, core::Scope& scope, const DriverLimits* limits) {
    if (!state.has_state()) return false;
    if (!state.held_species.empty()) return false;
    if (supplied) {
        const auto at = c.prepare(state.coordinates);
        const auto rows = c.evaluate_at(at);
        auto& convergence = state.convergence;
        core::stopping_criterion(convergence, c.problem.solver_options, policy::row);
        convergence.residual = maximum_abs(c.classified_residuals(at, rows.values));
        convergence.floor = rows.floor;
        convergence.stop = core::classify(convergence.residual, *convergence.criterion, convergence.floor, {}, false);
        if (convergence.stop != core::Stop::converged && convergence.stop != core::Stop::converged_to_floor) {
            state.message = "supplied state: " + core::describe(convergence);
            return false;
        }
    }
    const auto topology = check_topology(c, state.coordinates);
    if (topology.event != TopologyEvent::None) {
        state.topology_event = topology.event;
        state.topology_phase = topology.phase;
        state.topology_pair = topology.pair;
        state.message = "candidate fails the phase topology predicate";
        return false;
    }
    try {
        const auto branch = c.mode_count ? admit_null_mode(c, state)
            : check_density_branches(c, state, anchors, anchors.empty(), scope, limits);
        if (branch.accepted) return true;
        state.message = "branch lost: " + branch.message;
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        state.message = "branch lost: " + std::string(error.what());
    }
    return false;
}

ContinuationStop stop_of(const EquilibriumResult& state) {
    if (!state.held_species.empty()) return ContinuationStop::held_species;
    if (state.topology_event == TopologyEvent::PhaseDisappeared) return ContinuationStop::phase_disappeared;
    if (state.topology_event == TopologyEvent::PhasesCoalesced) return ContinuationStop::phases_coalesced;
    if (state.message.rfind("branch lost:", 0) == 0 || (state.spinodal && !state.has_state()))
        return ContinuationStop::branch_lost;
    switch (state.convergence.stop) {
    case core::Stop::nonfinite: return ContinuationStop::nonfinite;
    case core::Stop::infeasible: return ContinuationStop::infeasible;
    case core::Stop::left_domain: return ContinuationStop::left_domain;
    case core::Stop::singular: return ContinuationStop::singular_jacobian;
    default: return ContinuationStop::stalled;
    }
}

EquilibriumResult correct(const CompiledSystem& c, std::vector<double> point,
    const DriverLimits* limits, StageWork& work, const EquilibriumResult* previous = nullptr) {
    auto result = solve_equilibrium_from_coordinates(c, point, nullptr, limits,
        previous ? previous->optimizer_state : nullptr);
    work.add(result);
    if (result.failure) with_failure(result.failure, [&](const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(result.first_numerical_failure, error, "boundary corrector");
    });
    return result;
}

ContinuationResult trace_path(const HelmholtzModel& model, const ContinuationRequest& request,
    const DriverLimits* limits = nullptr, std::vector<double> initial_anchors = {}, StageWork* outer = nullptr) {
    core::Scope scope("continue_equilibrium");
    ContinuationResult out;
    StageWork& work = outer ? *outer : out.observations;
    const auto finish = [&](ContinuationStop stop, std::string cause = {}) {
        out.stop = stop;
        out.success = stop == ContinuationStop::reached_target || stop == ContinuationStop::critical_endpoint;
        out.message = continuation_stop_name(stop);
        if (!cause.empty()) out.message += ": " + cause;
        return std::move(out);
    };
    const auto reject = [&](EquilibriumResult state, double value, ContinuationStop stop) {
        out.attempted_path = value;
        out.cause_stop = stop;
        out.cause_convergence = state.convergence;
        out.cause_message = state.message;
        out.event_phase = state.topology_phase;
        out.event_pair = state.topology_pair;
        core::retain_failure(work.first_numerical_failure, state.message, "continuation");
        state.optimizer_state.reset();
        out.last_result = std::move(state);
    };
    auto a = request.start_problem;
    auto b = request.target_problem;
    const bool envelope = a.envelope.has_value();
    const auto& options = request.options;
    const double window = policy::DENSITY_ANCHOR_LOG_WINDOW.value;
    if (request.start_result && !request.start_result->held_species.empty()) {
        reject(*request.start_result, 0.0, ContinuationStop::held_species);
        return finish(ContinuationStop::held_species, "supplied start holds a species");
    }
    if (!a.solids.empty() || !b.solids.empty() || a.prescribed_liquid_composition || b.prescribed_liquid_composition)
        throw std::invalid_argument("continuation unavailable with solids or prescribed liquid composition");
    if (!(options.minimum_step > 0 && options.max_steps)
        || (envelope ? !(options.envelope_straddle > 0 && 2 * options.envelope_straddle <= options.envelope_max_log_step)
                     : !(options.initial_step >= options.minimum_step && options.initial_step <= 1)))
        throw std::invalid_argument("invalid continuation options");
    a.solver_options = a.solver_options.resolved(model.solver_options());
    b.solver_options = b.solver_options.resolved(model.solver_options());
    if (!envelope) if (const auto difference = declaration_difference(a, b); !difference.empty())
        return finish(ContinuationStop::invalid_path, difference);
    auto current = compile_problem(model, a);
    if (!current.feasible) return finish(ContinuationStop::invalid_path, "endpoint is not full rank: " + structural_result(current, scope).message);
    const bool pure = current.n_feed.size() == 1;
    const bool parameters_move = !request.parameter_targets.empty();
    const auto parameter_start = model.active_parameter_values();
    const auto parameter_model = [&](double q) -> std::unique_ptr<HelmholtzModel> {
        if (!parameters_move) return {};
        auto parameters = model.parameters();
        for (std::size_t i = 0; i < parameter_start.size(); ++i) {
            const auto& coordinate = model.active_parameters()[i];
            for (const auto index : coordinate.indices)
                detail::family_values(parameters, coordinate.family).first[index] =
                    (1 - q) * parameter_start[i] + q * request.parameter_targets[i];
        }
        return std::make_unique<HelmholtzModel>(std::move(parameters), model.active_parameters(),
            model.thermochemistry(), model.solver_options());
    };
    Path path;
    if (!envelope) {
        if (parameters_move && (request.parameter_targets.size() != parameter_start.size()
            || !all_numeric(request.parameter_targets)))
            return finish(ContinuationStop::invalid_path, "invalid physical parameter endpoints");
        auto last_model = parameter_model(1.0);
        const auto target = compile_problem(last_model ? *last_model : model, b);
        if (const auto difference = layout_difference(current, target); !difference.empty())
            return finish(ContinuationStop::invalid_path, difference);
        if (!target.feasible) return finish(ContinuationStop::invalid_path, "endpoint is not full rank: " + structural_result(target, scope).message);
        path = Path{a, current.n_feed, target.n_feed};
        path.t1 = b.temperature.value;
        path.p1 = b.pressure.value;
        bool moving = path.feed_start != path.feed_target || (!a.temperature.free && a.temperature.value != path.t1)
            || (!a.pressure.free && a.pressure.value != path.p1);
        for (std::size_t i = 0; i < path.targets.size(); ++i) {
            const auto& field = equilibrium_targets[i];
            const auto member = a.*field.molar ? field.molar : field.extensive;
            path.targets[i] = (b.*member).value_or(0);
            moving |= a.*member != b.*member;
        }
        if (current.problem.spinodal && (parameters_move || path.feed_start != path.feed_target))
            return finish(ContinuationStop::invalid_path, "spinodal continuation holds composition and parameters fixed");
        if (parameters_move && moving)
            return finish(ContinuationStop::invalid_path, "parameter path must hold intensives and resolved feed fixed");
        if (parameters_move ? parameter_start == request.parameter_targets : !moving)
            return finish(ContinuationStop::invalid_path, parameters_move ? "no active parameter differs" : "no fixed intensive or resolved feed differs");
        if (parameters_move) {
            path.parameter_start = parameter_start;
            path.parameter_target = request.parameter_targets;
        }
    }

    const bool supplied = request.start_result && !envelope && !parameters_move;
    EquilibriumResult initial;
    double q = envelope ? a.envelope->target : 0.0;
    if (request.start_result && (request.start_result->coordinates.size() != current.unknown_count()
        || request.start_result->rows.size() != current.rows.size() || request.start_result->phase_count != a.phases.size()))
        return finish(ContinuationStop::invalid_path, "supplied start result layout differs");
    try {
        initial = supplied ? *request.start_result : correct(current,
            request.start_result ? request.start_result->coordinates : boundary_start(current, true, limits, &work),
            limits, work);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        if (!current.problem.spinodal || !current.spinodal_diagnostics()) throw;
        initial = spinodal_search_failure(current, structural_result(current, scope), error.what());
    }
    if (!admit(current, initial, initial_anchors, supplied, scope, limits)) {
        const auto cause = stop_of(initial);
        reject(std::move(initial), q, cause);
        return finish(cause == ContinuationStop::held_species ? cause : ContinuationStop::initial_failure, *out.cause_message);
    }
    if (parameters_move) out.parameter_values.push_back(parameter_start);
    const double closing_pressure = std::log(*initial.pressure);
    const auto publish = [&](EquilibriumResult state, const CompiledSystem& c) {
        if (c.problem.envelope) out.conditions.push_back(*c.problem.envelope);
        if (!out.states.empty()) {
            ++out.accepted_steps;
            out.reached_path = q;
        }
        out.path_values.push_back(q);
        out.states.push_back(std::move(state));
    };
    publish(std::move(initial), current);
    std::unique_ptr<HelmholtzModel> current_model;
    std::vector<double> direction, heading, orientation;
    std::vector<std::array<double, 2>> coordinates;
    double step = envelope ? 0 : options.initial_step;
    double previous_q = NAN, previous_weight = NAN, first_refused = NAN;
    bool passed = false, closing = false;
    std::size_t retries = 0;
    while (out.accepted_steps < options.max_steps && !(limits && (limits->expired() || out.attempts >= options.max_steps))) {
        const auto& state = out.states.back();
        const auto& y = state.coordinates;
        if (direction.empty()) {
            const auto* prepared = published_point(current, state);
            const auto local = prepared ? std::optional<PhasePoint>{} : std::make_optional(current.prepare(y));
            const auto& at = prepared ? *prepared : *local;
            direction = tangent(current, at, envelope ? std::vector<double>{} : path.lever(current),
                out.cause_convergence, orientation);
            if (direction.empty()) {
                core::retain_first(work.first_numerical_failure, out.cause_convergence);
                return finish(ContinuationStop::singular_jacobian, "implicit tangent is unavailable at the accepted state");
            }
            if (envelope) coordinates = envelope_coordinates(current, at, direction);
        }
        auto prediction = direction;
        auto chart = coordinates;
        auto problem = a;
        auto anchors = state.molar_densities;
        double from = q, to = std::min(q + step, 1.0);
        std::vector<double> next_heading;
        bool straddle = false;
        if (envelope) {
            next_heading = {chart[0][1], chart[1][1]};
            for (std::size_t i = 4; i < chart.size(); ++i) next_heading.push_back(chart[i][1]);
            double sign = heading.empty() || std::inner_product(heading.begin(), heading.end(), next_heading.begin(), 0.0) >= 0 ? 1 : -1;
            for (auto& v : next_heading) v *= sign;
            std::size_t axis = 1;
            for (std::size_t i = 0; !closing && i < chart.size(); ++i)
                if (i != 2 && i != 3 && std::abs(chart[i][1]) > std::abs(chart[axis][1])) axis = i;
            const EnvelopeCondition condition{axis == 0 ? EnvelopeCoordinate::LogTemperature
                : axis == 1 ? EnvelopeCoordinate::LogPressure : EnvelopeCoordinate::LogK,
                axis < 4 ? 0 : current.problem.phases[0].support[axis - 4], chart[axis][0]};
            const double scale = chart[axis][1];
            if (scale == 0) return finish(ContinuationStop::singular_jacobian, "envelope tangent has no selected component");
            for (auto& v : prediction) v /= scale;
            for (auto& entry : chart) entry[1] /= scale;
            sign = std::copysign(sign > 0 ? 1.0 : -1.0, scale * sign);
            from = condition.target;
            const double gap = chart[2][0] - chart[3][0];
            if (pure && std::abs(gap) <= 4 * window) {
                const std::array<double, 3> seed{chart[0][0], chart[1][0], (chart[2][0] + chart[3][0]) / 2};
                out.critical_seeds.push_back({seed.begin(), seed.end()});
                auto point = critical_candidate(model, current, state, seed);
                if (!point.success) return finish(ContinuationStop::stalled, point.message);
                out.critical_points.push_back(std::move(point));
                return finish(ContinuationStop::critical_endpoint, "last distinct saturation state retained");
            }
            const bool toward_zero = condition.kind == EnvelopeCoordinate::LogK && !passed && from * sign < 0;
            straddle = toward_zero && std::abs(from) <= options.envelope_straddle;
            double delta = step > 0 ? step : std::min(options.envelope_max_log_step,
                0.9 * window / std::max(std::abs(chart[2][1]), std::abs(chart[3][1])));
            if (pure) delta = std::min(delta, 0.375 * std::abs(gap / (chart[2][1] - chart[3][1])));
            to = closing ? closing_pressure : straddle ? -from : from + sign * delta;
            if (toward_zero && !straddle && (std::abs(to) < options.envelope_straddle || to * from <= 0))
                to = std::copysign(options.envelope_straddle, from);
            problem.phases = current.problem.phases;
            if (straddle) for (auto& phase : problem.phases)
                phase.kind = phase.kind == PhaseKind::Liquid ? PhaseKind::Vapor : PhaseKind::Liquid;
            problem.envelope = condition;
            problem.envelope->target = to;
            for (std::size_t i = 0; i < anchors.size(); ++i) anchors[i] = std::exp(chart[2 + i][0] + (to - from) * chart[2 + i][1]);
        } else problem = path.at(to);
        auto next_model = parameter_model(to);
        auto next = compile_problem(next_model ? *next_model : model, problem);
        if (const auto difference = layout_difference(current, next); !difference.empty())
            return finish(ContinuationStop::invalid_path, difference);
        if (!next.feasible) return finish(ContinuationStop::singular_jacobian, structural_result(next, scope).message);
        ++out.attempts;
        auto predicted = shifted_coordinates(y, prediction, to - from);
        std::size_t projected = 0;
        EquilibriumResult candidate;
        bool accepted = false;
        if (inside_domain(next, predicted, projected)) {
            SpinodalSearch attempted;
            try {
                if (next.problem.spinodal) {
                    next = spinodal_corrector(next, limits, anchors[0], state.spinodal ? &state.spinodal->search : nullptr, attempted);
                    predicted[next.shape[0].volume] = std::log(attempted.seed
                        * model.packing_fraction_coefficient(next.seed_temperature(), next.feed_composition));
                }
                candidate = correct(next, predicted, limits, work, retries ? nullptr : &state);
                accepted = admit(next, candidate, anchors, false, scope, limits);
                if (!accepted && parameters_move && candidate.has_state()) {
                    const auto at = next.prepare(predicted, true);
                    for (std::size_t i = 0; i < anchors.size(); ++i) anchors[i] = chart_density(*next.model, at, i);
                    accepted = admit(next, candidate, anchors, false, scope, limits);
                }
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                if (next.problem.spinodal)
                    candidate = spinodal_search_failure(next, structural_result(next, scope), error.what(), &attempted);
                else {
                    candidate.message = error.what();
                    candidate.convergence = core::refusal(error.what());
                    if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error))
                        candidate.convergence = failure->record;
                    core::retain_failure(candidate.first_numerical_failure, error, "continuation corrector");
                }
            }
        } else {
            candidate.convergence.stop = core::Stop::left_domain;
            candidate.message = "predicted coordinates leave the admitted domain";
        }

        const auto pair = accepted ? swapped_pair(next, y, candidate.coordinates) : std::nullopt;
        if (pair && !straddle) {
            accepted = false;
            candidate.topology_event = TopologyEvent::PhasesCoalesced;
            candidate.topology_pair = pair;
            candidate.message = "phases swapped identity between accepted states";
        }
        if (accepted && straddle && !pair) {
            accepted = false;
            candidate.message = "requested ln K sign change produced no identity swap";
        }
        const double weight = 1.0 / (1.0 + std::inner_product(direction.begin(), direction.end(), direction.begin(), 0.0));
        if (!accepted) {
            const auto stop = stop_of(candidate);
            reject(std::move(candidate), to, stop);
            if (straddle || closing || stop == ContinuationStop::phase_disappeared || (pair && !straddle)
                || stop == ContinuationStop::nonfinite || stop == ContinuationStop::infeasible)
                return finish(stop, *out.cause_message);
            if (!retries) first_refused = to;
            step = std::abs(to - from) / 2;
            if (step < options.minimum_step || retries >= options.max_retries_per_step) {
                const double fold = q + (q - previous_q) * weight / (previous_weight - weight);
                if (!envelope && previous_weight > weight && fold <= first_refused)
                    return finish(ContinuationStop::turning_point, "path component of the tangent vanishes near " + core::optional_number(fold));
                return finish(stop == ContinuationStop::held_species ? stop : step < options.minimum_step
                    ? ContinuationStop::step_too_small : ContinuationStop::budget_exhausted, *out.cause_message);
            }
            ++retries;
            ++out.retries;
            continue;
        }
        if (envelope) orientation = direction;
        direction.clear();
        if (envelope) {
            if (straddle) {
                const auto at = next.prepare(candidate.coordinates);
                direction = tangent(next, at, {}, out.cause_convergence);
                if (direction.empty()) return finish(ContinuationStop::singular_jacobian, "passage tangent unavailable");
                coordinates = envelope_coordinates(next, at, direction);
                const auto& there = coordinates;
                const std::array<double, 3> seed{hermite(from, to, chart[0], there[0]), hermite(from, to, chart[1], there[1]),
                    (hermite(from, to, chart[2], there[2]) + hermite(from, to, chart[3], there[3])) / 2};
                out.critical_seeds.push_back({seed.begin(), seed.end()});
                auto point = critical_candidate(model, next, candidate, seed);
                if (!point.success) return finish(ContinuationStop::stalled, point.message);
                out.critical_points.push_back(std::move(point));
                passed = true;
            }
            double error = 0;
            for (std::size_t i = 0; i < anchors.size(); ++i)
                error = std::max(error, std::abs(std::log(candidate.molar_densities[i] / anchors[i])));
            step = std::min(options.envelope_max_log_step, std::abs(to - from) * std::min(2.0, std::sqrt(window / (2 * error))));
            heading = std::move(next_heading);
        } else if (next.problem.spinodal) {
            const auto offset = current.mode_offset();
            if (std::inner_product(y.begin() + offset, y.begin() + offset + current.mode_count,
                    candidate.coordinates.begin() + offset, 0.0) < 0) {
                for (std::size_t i = 0; i < current.mode_count; ++i) {
                    candidate.coordinates[offset + i] *= -1;
                    candidate.spinodal->mode[i] *= -1;
                    candidate.residuals[current.mode_row() + i] *= -1;
                    candidate.classified_residuals[current.mode_row() + i] *= -1;
                }
                candidate.prepared_endpoint.reset();
                candidate.optimizer_state.reset();
            }
        }
        previous_q = q;
        previous_weight = weight;
        q = to;
        retries = 0;
        const bool reached = envelope ? closing : q == 1;
        closing = envelope && passed && (chart[1][0] - closing_pressure) * (std::log(*candidate.pressure) - closing_pressure) <= 0;
        if (parameters_move) out.parameter_values.push_back(next.model->active_parameter_values());
        publish(std::move(candidate), next);
        current = std::move(next);
        current_model = std::move(next_model);
        if (reached) return finish(ContinuationStop::reached_target);
    }
    return finish(ContinuationStop::budget_exhausted, "continuation steps or work exhausted");
}

} // namespace

struct SpinodalKey final {
    struct Request { const CompiledSystem& compiled; const DriverLimits* limits; bool corrector; };
    using Entry = core::Retained<SpinodalKey, SpinodalSearch>;
    std::shared_ptr<const char> producer;
    double temperature, guess;
    std::vector<double> feed, nodes;
    std::vector<std::size_t> support;
    bool corrector;

    bool matches(const Request& r) const {
        const auto& c = r.compiled;
        return c.model && producer == c.model->identity() && c.problem.spinodal && corrector == r.corrector
            && core::bitwise_equal(temperature, c.seed_temperature())
            && core::bitwise_equal(guess, c.problem.spinodal->density_guess_mol_per_m3)
            && core::bitwise_equal(feed, c.feed_composition) && core::bitwise_equal(nodes, c.problem.spinodal->density_nodes)
            && support == c.problem.phases[0].support;
    }
    static bool admits(const Request& r, const SpinodalSearch& result) {
        return std::isfinite(result.seed) && !(r.limits && r.limits->expired());
    }
    static auto resolve(const CompiledSystem& c, const DriverLimits* limits) {
        return c.spinodal_selection_.resolve(Request{c, limits, c.spinodal_corrector_});
    }
    static void publish(const CompiledSystem& c, const SpinodalSearch& report, bool corrector) {
        c.spinodal_selection_ = Entry::publish({c.model->identity(), c.seed_temperature(), c.problem.spinodal->density_guess_mol_per_m3,
            c.feed_composition, c.problem.spinodal->density_nodes, c.problem.phases[0].support, corrector}, report);
        c.spinodal_corrector_ = corrector;
    }
    static auto& begin_diagnostics(const CompiledSystem& c) { return c.spinodal_diagnostics_.emplace(); }
    static void require_ordinary_search(const CompiledSystem& c, const DriverLimits* limits) {
        if (!c.spinodal_corrector_) return;
        begin_diagnostics(c);
        if (limits) limits->check();
        throw std::domain_error("spinodal corrector crossing unavailable");
    }
};

SpinodalSearch spinodal_search(const CompiledSystem& compiled, const DriverLimits* limits, double anchor, const SpinodalSearch* carried, SpinodalSearch* attempted) {
    if (!carried) {
        if (const auto admitted = SpinodalKey::resolve(compiled, limits)) return *admitted;
        SpinodalKey::require_ordinary_search(compiled, limits);
    }
    const auto previous_selection = carried && carried == attempted ? std::optional(*carried) : std::nullopt;
    if (previous_selection) carried = &*previous_selection;
    SpinodalSearch local;
    auto& scan = carried ? (attempted ? *attempted : local) : SpinodalKey::begin_diagnostics(compiled);
    if (carried && attempted) scan = {};
    const auto& declaration = *compiled.problem.spinodal;
    if (!carried) anchor = declaration.density_guess_mol_per_m3;
    const auto& x = compiled.feed_composition;
    const double T = compiled.seed_temperature();
    scan.geometric_cap = compiled.model->molar_density_upper_bound(T, x);
    const auto sample = [&](double rho) {
        if (limits) limits->check();
        ++scan.evaluations;
        if (!admitted_packing_fraction(compiled.model->packing_fraction_coefficient(T, x) * rho))
            throw std::domain_error("density outside packing domain (Hessian request)");
        return helmholtz_spectrum(compiled.model->evaluate(T, 1 / rho, x, DerivativeOrder::Hessian), x,
            compiled.problem.phases[0].support);
    };
    std::optional<HelmholtzSpectrum> previous;
    double last = NAN;
    for (double rho : declaration.density_nodes) {
        std::optional<HelmholtzSpectrum> at;
        try { at = sample(rho); }
        catch (const BudgetExhausted&) { throw; }
        catch (const std::exception& error) {
            rethrow_driver_defect(error);
            DensityDiagnosticPoint limit;
            limit.lower = previous ? last : NAN; limit.upper = rho;
            limit.cause = error.what(); limit.stop = "hessian_unavailable";
            scan.finite_limits.push_back(std::move(limit));
        }
        if (at && std::abs(at->values[0]) <= at->band) { scan.unresolved_densities.push_back(rho); continue; }
        if (previous && at && ((previous->values[0] > previous->band && at->values[0] < -at->band)
            || (previous->values[0] < -previous->band && at->values[0] > at->band))) {
            scan.brackets.push_back({last, rho, previous->values[0], at->values[0]});
        }
        previous = std::move(at); last = rho;
    }
    double distance = INFINITY;
    for (const auto& bracket : scan.brackets) {
        if (carried) {
            const auto prior = std::find_if(carried->brackets.begin(), carried->brackets.end(),
                [&](const auto& b) { return b.lower == carried->lower; });
            if (prior == carried->brackets.end() || std::signbit(prior->lower_eigenvalue) != std::signbit(bracket.lower_eigenvalue)
                || bracket.lower > carried->upper || bracket.upper < carried->lower) continue;
            const double middle = std::sqrt(bracket.lower * bracket.upper);
            if (std::any_of(scan.finite_limits.begin(), scan.finite_limits.end(), [&](const auto& gap) {
                return gap.upper >= std::min(anchor, middle) && (!std::isfinite(gap.lower) || gap.lower <= std::max(anchor, middle));
            })) continue;
        }
        const double d = std::abs(std::log(std::sqrt(bracket.lower * bracket.upper) / anchor));
        if (d < distance) { distance = d; scan.lower = bracket.lower; scan.upper = bracket.upper; }
    }
    if (!std::isfinite(scan.lower)) throw std::domain_error(carried ? "spinodal search lost the carried crossing" : "no resolved connected spinodal bracket in declared scan");
    double a = scan.lower, b = scan.upper, fa = sample(a).values[0];
    for (std::size_t k = 0; k < static_cast<std::size_t>(policy::DENSITY_MAX_ITERATIONS.value); ++k) {
        const double m = std::sqrt(a * b);
        HelmholtzSpectrum at;
        try { at = sample(m); }
        catch (const std::bad_alloc&) { throw; }
        catch (const BudgetExhausted&) { scan.seed = NAN; throw; }
        catch (const std::exception& error) {
            DensityDiagnosticPoint limit;
            limit.lower = a; limit.upper = m; limit.cause = error.what(); limit.stop = "hessian_unavailable";
            scan.finite_limits.push_back(std::move(limit)); scan.seed = NAN; throw;
        }
        scan.seed = m;
        if (std::abs(at.values[0]) <= at.band || m == a || m == b) break;
        if (std::signbit(fa) != std::signbit(at.values[0])) b = m;
        else { a = m; fa = at.values[0]; }
    }
    if (limits && limits->expired()) { scan.seed = NAN; limits->check(); }
    if (!carried) SpinodalKey::publish(compiled, scan, false);
    return scan;
}

CompiledSystem spinodal_corrector(const CompiledSystem& compiled, const DriverLimits* limits, double anchor,
    const SpinodalSearch* carried, SpinodalSearch& attempted) {
    attempted = spinodal_search(compiled, limits, anchor, carried, &attempted);
    auto selected = compiled;
    SpinodalKey::begin_diagnostics(selected) = attempted;
    SpinodalKey::publish(selected, attempted, true);
    return selected;
}

std::vector<double> boundary_start(const CompiledSystem& compiled, bool speciate, const DriverLimits* limits, StageWork* stages,
                                   const std::vector<bool>& packed, bool correct_dense) {
    core::Scope scope("boundary_start");
    if (limits) limits->check();
    std::vector<double> point = compiled.generic_point();
    if (compiled.mode_count) {
        // The declared T and density at the feed, P there, and u declared or the lowest mode of M (the
        // mode rows' u columns at this point).
        const auto& z = compiled.feed_composition;
        const double t = compiled.seed_temperature(), rho = compiled.problem.spinodal ? spinodal_search(compiled, limits).seed : compiled.mode_seed().density_guess_mol_per_m3;
        const auto& layout = compiled.shape.front();
        const std::size_t c = z.size(), mode = compiled.mode_offset();
        auto guess = z;
        write_guess(compiled, 0, guess, point, false);
        point[*layout.amount] = compiled.feed_total;
        point[layout.volume] = std::log(compiled.model->packing_fraction_coefficient(t, z) * rho);
        if (compiled.problem.temperature.free) point[compiled.primal_size - 2] = t;
        point[compiled.primal_size - 1] = compiled.model->state(t, rho, z).pressure;
        auto u = compiled.mode_seed().mode_guess;
        if (u.empty()) {
            const auto eigen = helmholtz_spectrum(compiled.model->evaluate(t, 1 / rho, z, DerivativeOrder::Hessian),
                z, compiled.problem.phases[0].support);
            u.assign(eigen.mode.data(), eigen.mode.data() + c);
        }
        const double norm = std::sqrt(std::inner_product(u.begin(), u.end(), u.begin(), 0.0));
        for (std::size_t i = 0; i < c; ++i) point[mode + i] = u[i] / norm;
        return point;
    }
    if (compiled.problem.volume_m3 && compiled.problem.phases.size() == 1) {
        const auto& a = compiled.shape.front();
        auto guess = compiled.feed_composition;
        write_guess(compiled, 0, guess, point, false);
        point[*a.amount] = compiled.feed_total;
        const auto rho = compiled.feed_total / *compiled.problem.volume_m3;
        point[a.volume] = std::log(compiled.model->packing_fraction_coefficient(compiled.seed_temperature(), compiled.feed_composition) * rho);
        point[compiled.primal_size - 1] = compiled.model->state(compiled.seed_temperature(), rho, compiled.feed_composition).pressure;
        return point;
    }
    if (compiled.has_caloric_condition() || compiled.problem.volume_m3) {
        auto seed_problem = compiled.problem;
        seed_problem.volume_m3.reset();
        seed_problem.internal_energy_j.reset();
        if (compiled.problem.internal_energy_j) seed_problem.temperature = FreeValue::fixed(compiled.seed_temperature());
        seed_problem.enthalpy_j.reset();
        seed_problem.entropy_j_per_k.reset();
        const bool pure = compiled.model->parameters().component_count() == 1 && seed_problem.phases.size() == 2;
        if (pure) seed_problem.phases[1].amount = AmountSpec::pinned(0.0);
        else seed_problem.temperature = FreeValue::fixed(compiled.seed_temperature());
        if (compiled.problem.volume_m3) {
            seed_problem.pressure = pure ? FreeValue::variable(compiled.seed_pressure()) : FreeValue::fixed(compiled.seed_pressure());
        }
        const auto source = compile_problem(*compiled.model, seed_problem);
        // The seed alone stops at its own budget; a seed without a state is discarded either way (#579).
        auto seed_initial = boundary_start(source, true, limits, stages);
        DriverLimits budget = limits ? *limits : DriverLimits{std::numeric_limits<std::size_t>::max(), std::chrono::steady_clock::time_point::max()};
        budget.iterations = std::min(budget.iterations, budget.consumed + static_cast<std::size_t>(policy::EQUILIBRIUM_CALORIC_SEED_ITERATIONS.value));
        auto seed = structural_result(source, scope);
        const auto retain_seed_work = [&] {
            if (limits) {
                limits->consumed = budget.consumed;
                limits->evaluations = budget.evaluations;
                limits->hessian_calls = budget.hessian_calls;
                limits->exhausted = budget.exhausted;
                limits->deny(budget.refused);
            }
            if (stages) stages->add(seed);
        };
        try {
            seed = solve_equilibrium_from_coordinates(source, seed_initial, nullptr, &budget);
        } catch (...) { retain_seed_work(); throw; }
        retain_seed_work();
        if (seed.failure) std::rethrow_exception(seed.failure);
        scope.probe("caloric_seed_cause", {}, 0, seed.message.c_str());
        if (compiled.problem.volume_m3) {
            if (!seed.has_state()) return point;
            point[compiled.primal_size - 1] = *seed.pressure;
            const auto a = source.prepare(seed.coordinates);
            for (std::size_t p = 0; p < a.shape.size(); ++p) {
                const auto& b = compiled.shape[p];
                for (std::size_t i = 0; i < a.shape[p].x.size(); ++i) point[b.x[i]] = seed.coordinates[a.shape[p].x[i]];
                point[b.volume] = seed.coordinates[a.shape[p].volume];
                if (!pure || !compiled.problem.internal_energy_j) point[*b.amount] = a.amount[p];
            }
            if (pure) {
                const double split = (*compiled.problem.volume_m3 / compiled.feed_total - a.volume[0]) / (a.volume[1] - a.volume[0]);
                if (split > 0.0 && split < 1.0) {
                    point[*compiled.shape[0].amount] = compiled.feed_total * (1.0 - split);
                    point[*compiled.shape[1].amount] = compiled.feed_total * split;
                } else if (!compiled.problem.internal_energy_j) throw std::domain_error("volume target outside declared coexistence interval");
            }
            return point;
        }
        const bool anchored = compiled.anchored_calorics();
        const auto inside = [&](double t) {  // every declared species' caloric record admits t
            if (anchored) try {  // records, reaction laws and completion
                return reference_calorics(compiled, t, compiled.seed_pressure(), {}).status == SolvedStateActionStatus::Available;
            } catch (const std::invalid_argument&) { return false; }
            for (const auto& phase : compiled.problem.phases)
                for (auto i : phase.support) {
                    const auto& intervals = compiled.model->thermochemistry()->component_intervals[i];
                    if (std::none_of(intervals.begin(), intervals.end(), [&](const auto& v) { return ideal_interval_contains(v, t); })) return false;
                }
            return true;
        };
        // #610: a mixture seed without a state starts at the first liquid-sided T_s r^j in the records, else at T_s.
        std::optional<CompiledSystem> cooled;
        try {
            const auto liquid_sided = [&](double t) {
                DensityRoot root;
                solve_density(*compiled.model, t, compiled.seed_pressure(), compiled.feed_composition, DensityBranch::Vapor, std::nullopt, &root);
                return liquid_feed(root);
            };
            double t = compiled.seed_temperature();
            while (!seed.has_state() && !pure && !liquid_sided(t) && inside(t)) t *= policy::COOLING_RATIO.value;
            seed_problem.temperature = FreeValue::fixed(t);
            if (t != compiled.seed_temperature() && inside(t)) cooled = compile_problem(*compiled.model, seed_problem);
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            if (stages) retain_density_failure(stages->first_numerical_failure, error, "cooled seed");
        }
        if (seed.has_state() || cooled) {
            const auto coordinates = cooled ? boundary_start(*cooled, true, limits, stages) : seed.coordinates;
            double T = cooled ? cooled->seed_temperature() : *seed.temperature;
            const auto prepared = (cooled ? *cooled : source).prepare(coordinates);
            point[compiled.primal_size - 1] = T;  // admits the records at the seed T, or names the refusal
            const auto destination = compiled.prepare(point);
            std::vector<double> values, capacities;
            for (std::size_t p = 0; p < prepared.shape.size(); ++p) {
                const auto& a = prepared.shape[p];
                const auto& b = destination.shape[p];
                for (std::size_t i = 0; i < a.x.size(); ++i) point[b.x[i]] = coordinates[a.x[i]];
                point[b.volume] = coordinates[a.volume];
                point[*b.amount] = prepared.amount[p];
                if (cooled) continue;
                const auto state = compiled.model->state(T, seed.molar_densities[p], prepared.composition[p]);
                if (destination.calorics) {  // anchored ideal plus the residual parts of the frozen phase
                    const auto ideal = anchored_ideal(*destination.calorics, compiled.problem.phases[p].support,
                        prepared.composition[p], 1.0 / seed.molar_densities[p], T, 0.0);
                    values.push_back(compiled.problem.enthalpy_j ? ideal.enthalpy + state.residual_enthalpy : ideal.entropy + state.residual_entropy);
                    capacities.push_back(ideal.isobaric_heat_capacity + state.residual_isobaric_heat_capacity.value_or(std::numeric_limits<double>::quiet_NaN()));
                    continue;
                }
                const auto& value = compiled.problem.enthalpy_j ? state.total_enthalpy : state.total_entropy;
                if (!value) throw std::domain_error("caloric seed state has no finite total caloric value");
                values.push_back(*value);
                capacities.push_back(state.total_isobaric_heat_capacity.value_or(std::numeric_limits<double>::quiet_NaN()));
            }
            const double target = compiled.problem.enthalpy_j ? *compiled.problem.enthalpy_j : *compiled.problem.entropy_j_per_k;
            if (pure) {
                const double split = (target / compiled.feed_total - values[0]) / (values[1] - values[0]);
                if (!(split > 0.0 && split < 1.0)) throw std::domain_error("caloric target outside declared coexistence interval");
                point[*destination.shape[0].amount] = compiled.feed_total * (1.0 - split);
                point[*destination.shape[1].amount] = compiled.feed_total * split;
            } else if (!cooled) {
                const double value = std::inner_product(values.begin(), values.end(), prepared.amount.begin(), 0.0);
                const double cp = std::inner_product(capacities.begin(), capacities.end(), prepared.amount.begin(), 0.0);
                const double next = compiled.problem.enthalpy_j ? T + (target - value) / cp : T * std::exp((target - value) / cp);
                if (cp > 0.0 && std::isfinite(next) && next > 0.0 && inside(next)) T = next;
            }
            point[compiled.primal_size - 1] = T;
            return point;
        }
    }
    const auto& problem = compiled.problem;
    correct_dense = correct_dense && compiled.has_reaction && !compiled.model->parameters().ideal_gas
        && problem.solids.empty() && !problem.discovery && !compiled.has_caloric_condition() && !problem.volume_m3
        && !problem.azeotrope && !problem.critical && !problem.spinodal && !problem.envelope && !problem.loading
        && problem.phases.size() == 2 && compiled.pinned_count == 1;
    auto seed = phase_start(compiled, point, speciate, correct_dense, limits, stages, scope);
    if (problem.pressure.free) point[compiled.primal_size - 1] = seed.pressure;
    const auto& model = *compiled.model;
    const double t = compiled.seed_temperature();
    for (std::size_t p = 0; p < problem.phases.size(); ++p) {
        const auto& spec = problem.phases[p];
        const auto& layout = compiled.shape[p];
        if (layout.amount) point[*layout.amount] = seed.amount[p];
        if (spec.packing_guess && (supports_split_seed(compiled) || (p < packed.size() && packed[p]))) {
            if (!admitted_packing_fraction(*spec.packing_guess))
                throw std::invalid_argument("packing guess is outside the admitted range");
            point[layout.volume] = std::log(*spec.packing_guess);
        }
    }
    compiled.pin_liquid_composition(point);
    for (std::size_t p = 0; p < problem.phases.size(); ++p) {
        if (limits) limits->check();
        const auto& spec = problem.phases[p];
        const auto& layout = compiled.shape[p];
        if (spec.packing_guess && (supports_split_seed(compiled) || (p < packed.size() && packed[p]))) continue;
        std::vector<double> x(compiled.component_count());
        for (std::size_t i = 0; i < layout.x.size(); ++i) x[spec.support[i]] = std::exp(point[layout.x[i]]);
        double rho;
        if (p < seed.density.size()) rho = seed.density[p];
        else try {
            const auto root = solve_density(model, t, seed.pressure, x, branch_of(spec.kind), {});
            if (stages) core::retain_first(stages->first_numerical_failure, root.first_numerical_failure);
            if (x.size() == 1 && problem.phases.size() > 1 && root.stable_root_count.value_or(0) < 2)
                throw DensityStructureError("boundary seed has no coexisting density roots at T = " + core::optional_number(t));
            rho = root.molar_density;
            scope.probe("branch_density", rho, static_cast<std::uint32_t>(p));
        } catch (const std::runtime_error& error) {
            std::optional<core::Convergence> first;
            retain_density_failure(stages ? stages->first_numerical_failure : first, error, "boundary density");
            throw DensityStructureError("boundary seed has no density root: " + std::string(error.what()),
                stages ? stages->first_numerical_failure : first);
        }
        point[layout.volume] = std::log(rho * (model.parameters().ideal_gas ? 1.0 : model.packing_fraction_coefficient(t, x)));
    }
    return point;
}

std::string declaration_difference(const EquilibriumProblem& a, const EquilibriumProblem& b, bool endpoint, bool structural) {
    if (a.prescribed_liquid_composition != b.prescribed_liquid_composition) return "prescribed liquid composition differs";
    if (structural && a.azeotrope != b.azeotrope) return "azeotrope condition differs";
    if (a.critical.has_value() != b.critical.has_value() || a.spinodal.has_value() != b.spinodal.has_value())
        return "null-mode declaration differs";
    if (a.spinodal && (a.spinodal->density_nodes != b.spinodal->density_nodes
        || a.spinodal->density_guess_mol_per_m3 != b.spinodal->density_guess_mol_per_m3)) return "spinodal search differs";
    if (!(a.source_reference == b.source_reference)) return "source reference declaration differs";
    if (a.internal_energy_j.has_value() != b.internal_energy_j.has_value() || a.volume_m3.has_value() != b.volume_m3.has_value()) return "volume condition kind differs";
    if (a.enthalpy_j.has_value() != b.enthalpy_j.has_value()
        || a.entropy_j_per_k.has_value() != b.entropy_j_per_k.has_value()) return "caloric condition kind differs";
    for (const auto& field : equilibrium_targets)
        if ((a.*field.molar).has_value() != (b.*field.molar).has_value()) return "molar target condition kind differs";
    if (a.phases.empty() || b.phases.empty()) return "endpoint declares no phases";
    if (a.phases.size() != b.phases.size()) return "phase count differs";
    for (std::size_t p = 0; p < a.phases.size(); ++p) {
        const auto& x = a.phases[p];
        const auto& y = b.phases[p];
        if ((endpoint && x.name != y.name) || x.kind != y.kind) return "phase " + x.name + " identity differs";
        if (x.support != y.support || (endpoint && x.support_declared != y.support_declared))
            return "phase " + x.name + " support differs";
        if (x.amount.kind != y.amount.kind || (x.is_pinned() && x.amount.fraction != y.amount.fraction))
            return "phase " + x.name + " amount declaration differs";
    }
    if (a.reactions.size() != b.reactions.size()) return "reaction count differs";
    for (std::size_t r = 0; r < a.reactions.size(); ++r) {
        const auto& x = a.reactions[r];
        const auto& y = b.reactions[r];
        if (!same_reaction(x, y, true, structural)) return "reaction " + reaction_name(x, r) + " differs";
    }
    if (structural ? a.standard_gibbs_j_per_mol.size() != b.standard_gibbs_j_per_mol.size() : a.standard_gibbs_j_per_mol != b.standard_gibbs_j_per_mol) return "standard Gibbs input differs";
    if (a.solids.size() != b.solids.size()) return "solid count differs";
    for (std::size_t s = 0; s < a.solids.size(); ++s)
        if (a.solids[s].stoichiometry != b.solids[s].stoichiometry || a.solids[s].amount.kind != b.solids[s].amount.kind)
            return "solid " + a.solids[s].name + " differs";
    if (endpoint && a.topology_declared != b.topology_declared) return "topology declaration differs";
    if (a.feed.kind != b.feed.kind || a.feed.solvent != b.feed.solvent
        || a.feed.solvent_mass_kg != b.feed.solvent_mass_kg || a.feed.values.size() != b.feed.values.size())
        return "feed basis, solvent set or component count differs";
    if (endpoint && a.solver_options.value(policy::row) != b.solver_options.value(policy::row)) return "row_tolerance differs";
    if (!same_intensive(a.temperature, b.temperature, endpoint)) return "temperature free/fixed declaration differs";
    if (!same_intensive(a.pressure, b.pressure, endpoint)) return "pressure free/fixed declaration differs";
    return "";
}

std::string declared_state_difference(const EquilibriumProblem& a, const EquilibriumProblem& b, bool structural) {
    auto difference = declaration_difference(a, b, false, structural);
    if (a.feed.values != b.feed.values) difference = "feed values differ";
    if (!b.temperature.free && a.temperature.value != b.temperature.value) difference = "fixed temperature differs";
    if (!b.pressure.free && a.pressure.value != b.pressure.value) difference = "fixed pressure differs";
    return difference;
}

namespace {

bool check_declared_side(const DensityRoot& root, DensityBranch branch, bool witness = false) {
    if (const auto refusal = root.density_loop.density_reference_refusal(root.branch, root.molar_density, branch)) {
        if (witness && root.density_loop.outer(branch)) return false;
        throw std::runtime_error(*refusal);
    }
    return true;
}

}  // namespace

DensityRoot declared_root(const HelmholtzModel& model, double T, double P, const std::vector<double>& x,
    PhaseKind kind, bool* same_side) {
    const auto branch = branch_of(kind);
    auto root = solve_density(model, T, P, x, branch, std::nullopt);
    if (!check_declared_side(root, branch, same_side != nullptr)) *same_side = false;
    return root;
}

namespace {

// Corrected-phase branch identity: the corrected density and the selected stable
// root must share the anchor's window, with a positive corrected pressure slope. The physical
// state is recomputed from the coordinates, never taken from the supplied result's arrays.
BranchCheck density_branches_at(const CompiledSystem& c, const PhasePoint& at,
    const std::vector<double>& anchors, bool initial, core::Scope& scope, const DriverLimits* limits,
    std::optional<BranchEndCondition>* witness = nullptr) {
    const auto& model = *c.model;
    const bool pure = one_component_two_density_eligible(c);
    if (initial) for (std::size_t l = 0; l < at.eta.size(); ++l)
        for (std::size_t v = 0; v < at.eta.size(); ++v)
            if (c.problem.phases[l].kind == PhaseKind::Liquid && c.problem.phases[v].kind == PhaseKind::Vapor
                && !(at.eta[l] > at.eta[v]))
                return {false, false, "declared liquid is not more densely packed than declared vapor: swapped phase labels"};
    for (std::size_t index = 0; index < c.shape.size(); ++index) {
        const auto p = witness && c.problem.phases[0].kind == PhaseKind::Vapor ? 1 - index : index;
        const auto& phase = c.problem.phases[p];
        const auto branch = branch_of(phase.kind);
        if (limits) limits->check();
        if (witness && core::CalculationWork::stop_at("branch-end density")) return {};
        auto x = at.composition[p];
        const double total = std::accumulate(x.begin(), x.end(), 0.0);
        for (auto& value : x) value /= total;
        const double rho = chart_density(model, at, p);
        const double slope = pure ? at.pure[p].pressure_density_derivative : phase_pressure_slope(model, at, p, total, rho, x);
        scope.probe("corrected_density", rho, static_cast<std::uint32_t>(p));
        scope.probe("corrected_slope", slope, static_cast<std::uint32_t>(p));
        if (!(slope > 0 && std::isfinite(slope))) {
            if (witness && branch == DensityBranch::Vapor && std::isfinite(slope)) *witness = BranchEndCondition::VaporMechanicalLimit;
            return {false, true, "phase " + phase.name + " is mechanically unstable"};
        }
        try {
            const auto root = solve_density(model, at.temperature, at.pressure, x, branch,
                initial ? std::nullopt : std::make_optional(anchors.at(p)));
            const bool between = c.shape.size() == 1 && !c.has_ions && phase.kind == PhaseKind::Liquid
                && root.density_side() == properties::DensitySide::BetweenLoops;
            if (initial && !between && !check_declared_side(root, branch, witness && branch == DensityBranch::Vapor)) {
                *witness = BranchEndCondition::VaporKindRefused;
                return {};
            }
            if (pure && initial && root.stable_root_count.value_or(0) < 2)
                return {false, true, "one-component two-density requires two distinct stable density branches"};
            const double anchor = initial ? root.molar_density : anchors[p];
            const auto window = policy::DENSITY_ANCHOR_LOG_WINDOW.value;
            if (!root.convergence.criterion || !(root.convergence.residual <= root.convergence.criterion->value)
                || !(std::abs(std::log(rho / anchor)) <= window && std::abs(std::log(root.molar_density / anchor)) <= window))
                return {false, true, "phase " + phase.name + " corrected density left the anchored branch window"};
            scope.probe("selected_density", root.molar_density, static_cast<std::uint32_t>(p));
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            return {false, false, "phase " + phase.name + " has no locally unique anchored root: " + error.what()};
        }
    }
    if (limits) limits->check();
    return {true, false, {}};
}

} // namespace

BranchCheck check_density_branches(const CompiledSystem& c, const EquilibriumResult& result,
    const std::vector<double>& anchors, bool initial, core::Scope& scope, const DriverLimits* limits) {
    if (core::CalculationWork::active_limit())
        scope.probe("density_admission_work", static_cast<double>(core::CalculationWork::current()->units()));
    if (core::CalculationWork::stop_at("density admission")) return {false, false, "work allowance exhausted"};
    const auto* at = published_point(c, result);
    if (at && (!one_component_two_density_eligible(c) || !at->pure.empty()))
        return density_branches_at(c, *at, anchors, initial, scope, limits);
    return density_branches_at(c, c.prepare(result.coordinates, true), anchors, initial, scope, limits);
}

const char* continuation_stop_name(ContinuationStop stop) noexcept {
    switch (stop) {
    case ContinuationStop::reached_target: return "reached_target";
    case ContinuationStop::initial_failure: return "initial_failure";
    case ContinuationStop::invalid_path: return "invalid_path";
    case ContinuationStop::singular_jacobian: return "singular_jacobian";
    case ContinuationStop::branch_lost: return "branch_lost";
    case ContinuationStop::phase_disappeared: return "phase_disappeared";
    case ContinuationStop::phases_coalesced: return "phases_coalesced";
    case ContinuationStop::left_domain: return "left_domain";
    case ContinuationStop::infeasible: return "infeasible";
    case ContinuationStop::nonfinite: return "nonfinite";
    case ContinuationStop::stalled: return "stalled";
    case ContinuationStop::step_too_small: return "step_too_small";
    case ContinuationStop::budget_exhausted: return "budget_exhausted";
    case ContinuationStop::critical_endpoint: return "critical_endpoint";
    case ContinuationStop::turning_point: return "turning_point";
    case ContinuationStop::held_species: return "held_species";
    }
    return "unknown";
}

// `limits` (recovery, #565) also caps attempted steps at max_steps; a supplied start with `anchors` is admitted on them.
ContinuationResult continue_equilibrium(const HelmholtzModel& model, const ContinuationRequest& request) {
    return trace_path(model, request);
}

bool supports_work_limit(const EquilibriumProblem& p) {
    if (p.phase_calculation != PhaseCalculation::Declared || p.phases.size() != 2 || p.temperature.free || !p.pressure.free || p.feed.kind != FeedKind::Amounts
        || p.discovery || p.critical || p.spinodal || p.envelope || p.azeotrope || p.loading
        || !p.solids.empty() || p.volume_m3 || p.internal_energy_j || p.enthalpy_j || p.entropy_j_per_k || has_molar_targets(p))
        return false;
    const auto& liquid = p.phases[p.phases[0].kind == PhaseKind::Liquid ? 0 : 1];
    const auto& vapor = p.phases[p.phases[0].kind == PhaseKind::Liquid ? 1 : 0];
    return liquid.kind == PhaseKind::Liquid && liquid.is_free() && vapor.kind == PhaseKind::Vapor && vapor.is_zero_pinned();
}

namespace {

struct BubbleBranchSample final {
    std::vector<double> coordinates, tangent;
    double log_density;
    std::optional<BranchEndCondition> refusal;
};

std::optional<BubbleBranchSample> correct_branch_density(
    const CompiledSystem& c, std::vector<double> y, std::size_t v, double lambda,
    core::Scope& scope, bool admitted_seed = false) try {
    const auto tolerance = c.problem.solver_options.value(policy::row);
    const auto admissible = [&](auto& point) {
        std::size_t projected = 0;
        return inside_domain(c, point, projected, true) && !projected;
    };
    const auto evaluate = [&](const auto& point) {
        auto prepared = c.prepare(point, true);
        auto rows = c.evaluate_at(prepared).values;
        rows.back() = std::log(chart_density(*c.model, prepared, v)) - lambda;
        return std::pair{std::move(prepared), std::move(rows)};
    };
    if (core::CalculationWork::stop_at("branch-end preparation") || !admissible(y)) return {};
    auto [at, f] = evaluate(y);
    const auto predicted = at.volume;
    while (true) {
        const auto norm = maximum_abs(f);
        if (!std::isfinite(norm) || core::CalculationWork::stop_at("branch-end Jacobian")) return {};
        auto jac = c.jacobian_at(at);
        auto row = jac.end() - at.point.size();
        std::fill(row, jac.end(), 0.0);
        row[at.shape[v].volume] = 1.0;
        for (std::size_t j = 0; j < at.shape[v].x.size(); ++j)
            row[at.shape[v].x[j]] = -at.packing[v].component[c.problem.phases[v].support[j]] / at.packing[v].coefficient;
        const auto error = std::max(norm, maximum_abs(c.classified_residuals(at, f)));
        const bool corrected = error <= tolerance;
        if (corrected) { f.assign(at.point.size(), 0.0); f.back() = -1.0; }
        else if (admitted_seed) return {};
        auto direction = solve_implicit(c, at, f, nullptr, std::move(jac));
        if (direction.empty()) return {};
        if (corrected) {
            if (check_topology(c, at.point).event != TopologyEvent::None) return {};
            for (std::size_t phase = 0; phase < 2; ++phase)
                if (std::abs(std::log(predicted[phase] / at.volume[phase])) > policy::DENSITY_ANCHOR_LOG_WINDOW.value) return {};
            std::optional<BranchEndCondition> witness;
            if (!admitted_seed && !density_branches_at(c, at, {}, true, scope, nullptr, &witness).accepted && !witness) return {};
            scope.probe("branch_end_sample", {at.point[c.loading_column()], at.pressure, chart_density(*c.model, at, v),
                direction[c.loading_column()], direction[c.primal_size - 1], error});
            return BubbleBranchSample{std::move(at.point), std::move(direction), lambda, witness};
        }
        const auto trial = [&](double damping, std::uint32_t, const auto& coordinates, const auto& contracts) {
            if (core::CalculationWork::stop_at("branch-end damping")) return NewtonTrial::Stop;
            auto candidate = coordinates(damping);
            if (!admissible(candidate) || candidate == at.point) return NewtonTrial::Refused;
            try {
                auto [prepared, rows] = evaluate(candidate);
                if (!contracts(maximum_abs(rows))) return NewtonTrial::Refused;
                at = std::move(prepared);
                f = std::move(rows);
                return NewtonTrial::Accepted;
            } catch (const std::exception& error) { rethrow_driver_defect(error); return NewtonTrial::Refused; }
        };
        if (damped_newton_step(at.point, direction, norm, trial) != NewtonTrial::Accepted) return {};
    }
} catch (const std::exception& error) { rethrow_driver_defect(error); return {}; }

std::optional<BubbleBranchEnd> classify_branch_end(
    const CompiledSystem& source, const CompiledSystem& target, const EquilibriumResult& seed,
    std::size_t component, std::size_t v, core::Scope& scope) {
    const auto q0 = source.n_feed[component], q1 = target.n_feed[component];
    if (source.model->parameters().ideal_gas || !(q0 > 0)) return {};
    auto request = source.problem;
    request.loading = AffineLoading{source.n_feed, std::vector<double>(source.n_feed.size()), q0, q1, q0, *seed.pressure};
    request.loading->initial[component] = 0.0;
    request.loading->direction[component] = 1.0;
    const auto c = compile_problem(*source.model, request);
    const auto column = c.loading_column();
    auto y = seed.coordinates;
    y.insert(y.begin() + column, q0);
    auto left = correct_branch_density(c, std::move(y), v, std::log(seed.molar_densities[v]), scope, true);
    if (!left || left->tangent[column] == 0) return {};
    const auto sign = std::copysign(1.0, left->tangent[column]);
    const auto resolution = policy::DENSITY_ANCHOR_LOG_WINDOW.value / 4;
    const double step = sign * 0.05; // r1 MEA trace spacing.
    std::optional<double> upper;
    while (!core::CalculationWork::stop_at("branch-end bracket")) {
        const auto delta = upper ? (*upper - left->log_density) / 2 : step;
        const auto lambda = left->log_density + delta;
        if (lambda == left->log_density || (upper && lambda == *upper)) return {};
        auto predicted = shifted_coordinates(left->coordinates, left->tangent, delta);
        predicted[column] = std::clamp(predicted[column], q0, q1);
        auto right = correct_branch_density(c, std::move(predicted), v, lambda, scope);
        if (right && right->coordinates[column] < q1 && !swapped_pair(c, left->coordinates, right->coordinates)) {
            const auto directed = sign * right->tangent[column];
            const bool admitted = !right->refusal;
            if (admitted && directed > 0) {
                left = std::move(right);
                continue;
            }
            if (std::abs(delta) <= resolution && (admitted ? directed < 0 : directed > 0)) {
                const auto bracket = std::pair{left->coordinates[column], right->coordinates[column]};
                const auto& estimate = admitted && bracket.second > bracket.first ? *right : *left;
                const auto variation = std::abs(delta) * (std::abs(left->tangent[column]) + std::abs(right->tangent[column]));
                if (admitted && !(estimate.coordinates[column] + variation < q1)) return {};
                auto feed = source.n_feed;
                feed[component] = estimate.coordinates[column];
                return BubbleBranchEnd{right->refusal.value_or(BranchEndCondition::LoadingFold), bracket,
                    std::move(feed), estimate.coordinates[column + 1]};
            }
        } else if (std::abs(delta) <= resolution) return {};
        upper = lambda;
    }
    return {};
}

}  // namespace

EquilibriumResult solve_from_feed_increment(const CompiledSystem& target, const EquilibriumResult& seed,
    core::Scope& scope, std::optional<std::size_t> branch_end_limit) {
    if (!seed.held_species.empty()) throw std::invalid_argument("held_species: bubble source holds a species");
    if (!seed.has_state() || seed.model_identity != target.model->identity() || !seed.declaration
        || !supports_work_limit(*seed.declaration))
        throw std::invalid_argument("bubble source must be admitted on the target model");
    if (const auto difference = declaration_difference(*seed.declaration, target.problem); !difference.empty())
        throw std::invalid_argument("bubble source: " + difference);
    if (seed.declaration->temperature.value != target.problem.temperature.value)
        throw std::invalid_argument("bubble source temperature differs");
    const auto source = compile_problem(*target.model, *seed.declaration);
    if (const auto difference = layout_difference(source, target); !difference.empty())
        throw std::invalid_argument("bubble source: " + difference);
    if (seed.coordinates.size() != source.unknown_count())
        throw std::invalid_argument("bubble source coordinates differ from compiled layout");
    std::optional<std::size_t> component;
    const auto& charge = target.model->parameters().charge_number;
    for (std::size_t i = 0; i < target.n_feed.size(); ++i) {
        if (target.n_feed[i] == source.n_feed[i]) continue;
        if (component || target.n_feed[i] < source.n_feed[i] || (!charge.empty() && charge[i]))
            throw std::invalid_argument("bubble source differs by more than a neutral feed addition");
        component = i;
    }
    if (!component) throw std::invalid_argument("bubble source needs one increased neutral feed amount");
    auto admitted = seed;
    auto failed = structural_result(target, scope);
    if (core::CalculationWork::stop_at("source admission") || !admit(source, admitted, {}, true, scope, nullptr)) {
        failed.message = "bubble source: " + admitted.message;
        return failed;
    }
    Path path{source.problem, source.n_feed, target.n_feed};
    path.t1 = target.problem.temperature.value;
    auto motion = tangent(source, source.prepare(seed.coordinates), path.lever(source), failed.first_numerical_failure);
    bool corrected = false;
    if (!motion.empty() && !core::CalculationWork::stop_at("feed prediction")) {
        auto point = shifted_coordinates(seed.coordinates, motion, 1.0);
        std::size_t projected = 0;
        if (inside_domain(target, point, projected)) {
            StageWork work;
            corrected = true;
            failed = correct(target, std::move(point), nullptr, work, &seed);
            if (admit(target, failed, {}, false, scope, nullptr)) {
                failed = refine_selected_endpoint(target, std::move(failed), scope);
                if (!branch_end_limit || (failed.has_state() && !core::CalculationWork::stopped()
                    && core::CalculationWork::current()->units() <= core::CalculationWork::active_limit()->units))
                    return failed;
            }
        }
    }
    if (branch_end_limit && corrected && failed.topology_event == TopologyEvent::None) {
        core::CalculationWork::Limit limit{*branch_end_limit};
        core::CalculationWork work(true, &limit);
        const auto vapor = source.problem.phases.front().kind == PhaseKind::Vapor ? 0 : 1;
        try { failed.branch_end = classify_branch_end(source, target, seed, *component, vapor, scope); }
        catch (const std::exception& error) { rethrow_driver_defect(error); }
        if (!limit.boundary && work.units() <= limit.units && failed.branch_end) {
            failed.topology_event = TopologyEvent::BranchEnd;
            failed.topology_phase = vapor;
            failed.solver_status = "BRANCH_END";
            failed.message = "branch end at " + core::optional_number(failed.branch_end->limiting_feed_mol[*component])
                + " mol of increased feed; " + failed.message;
        } else failed.branch_end.reset();
        scope.probe("branch_end_work", {static_cast<double>(work.units()), static_cast<double>(limit.units)}, 0,
            limit.boundary ? limit.boundary : "");
    }
    refuse(failed);
    return failed;
}

EquilibriumResult recover_from_source(const CompiledSystem& target, const DriverLimits& limits) {
    core::Scope scope("equilibrium_recovery");
    StageWork work;
    EquilibriumResult last;
    auto declaration = target.problem;
    declaration.phase_calculation = PhaseCalculation::Discovery;
    for (auto& phase : declaration.phases) {
        phase.composition_guess.clear();
        phase.packing_guess.reset();
    }
    const bool pure = one_component_two_density_eligible(target);
    if (declaration.pressure.free) declaration.pressure = target.has_reaction
        ? FreeValue::variable(100 * target.seed_pressure()) : FreeValue::variable();
    auto source = declaration;
    if (declaration.temperature.free) source.pressure = FreeValue::variable();
    const double cooling = policy::COOLING_RATIO.value;
    const std::array<double, 4> pure_ratios{cooling, 1 / cooling, 1.25, 1.5};
    const int samples = pure ? pure_ratios.size() : target.has_reaction ? 2 : policy::EQUILIBRIUM_RECOVERY_SOURCES.value;
    for (int i = 0; i < samples && !limits.expired(); ++i) {
        const double ratio = pure ? pure_ratios[i] : std::pow(cooling, target.has_reaction ? i - 0.5 : i + 1);
        source.temperature = FreeValue::fixed(target.seed_temperature() * ratio);
        try {
            last = try_solve_compiled(compile_problem(*target.model, source), std::nullopt, nullptr, &limits);
            work.observe(last);
            if (last.failure) std::rethrow_exception(last.failure);
            if (!last.success) continue;
            if (pure) {
                last = try_solve_compiled(target, last, nullptr, &limits);
                work.observe(last);
                if (last.success) break;
                continue;
            }
            ContinuationRequest request{source, declaration, last,
                {0.05, 1e-6, static_cast<std::size_t>(policy::EQUILIBRIUM_RECOVERY_WORK.value), 10}, {}};
            if (declaration.temperature.free) {
                request.start_problem = declaration;
                request.start_problem.pressure = FreeValue::fixed(*last.pressure);
                auto point = last.coordinates;
                point[target.primal_size - 1] = *last.temperature;
                const auto chart = compile_problem(*target.model, request.start_problem);
                auto changed = correct(chart, std::move(point), &limits, work);
                double drift = changed.success ? std::max(std::abs(*changed.temperature / *last.temperature - 1),
                    largest_difference(changed.mole_fractions, last.mole_fractions)) : INFINITY;
                for (std::size_t p = 0; changed.success && p < last.amounts.size(); ++p)
                    drift = std::max({drift, std::abs(changed.amounts[p] - last.amounts[p]) / target.feed_total,
                        std::abs(changed.molar_densities[p] / last.molar_densities[p] - 1)});
                if (!(drift <= declaration.solver_options.value(policy::row))) {
                    last.message = "free-temperature chart correction left the source state";
                    refuse(last);
                    break;
                }
                request.start_result = std::move(changed);
            }
            auto traced = trace_path(*target.model, request, &limits, last.molar_densities, &work);
            if (traced.success) {
                last = std::move(traced.states.back());
                if (admit(target, last, {}, true, scope, &limits)) {
                    last.declaration = std::make_shared<const EquilibriumProblem>(target.problem);
                    break;
                }
            } else {
                last.message = traced.message;
                if (traced.stop == ContinuationStop::budget_exhausted) limits.deny(core::WorkLimit::recovery_path);
            }
            refuse(last);
            break;
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            retain_density_failure(work.first_numerical_failure, error, "temperature source");
            last.message = error.what();
            refuse(last);
        }
    }
    if (!last.success && limits.expired()) last.message = "elapsed work budget exhausted";
    if (!last.success && last.message.empty()) last.message = "no admitted temperature source";
    std::move(work).publish_observations(last);
    return last;
}

EquilibriumResult recover_from_source(const CompiledSystem& target, EquilibriumResult failed,
    const DriverLimits* allowance, std::optional<core::Convergence>* refusal) {
    if (failed.success || std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE")) return failed;
    if (target.has_reaction) {
        const auto& p = target.problem;
        if (failed.linear_solver != "ma57" || failed.retry != Retry::Source || failed.topology_event != TopologyEvent::None || !supports_work_limit(p)
            || !p.topology_declared || p.prescribed_liquid_composition || p.solver_options.nested_solve
            || core::CalculationWork::active_limit()) return failed;
    } else if (!one_component_two_density_eligible(target)) return failed;
    auto own = DriverLimits::recovery_allowance(std::chrono::steady_clock::time_point::max(), policy::EQUILIBRIUM_RECOVERY_WORK.value);
    const auto& work = allowance ? *allowance : own;
    auto recovered = recover_from_source(target, work);
    if (refusal && !recovered.success && work.refused != core::WorkLimit::none)
        *refusal = core::refusal(recovered.message, work.refused);
    StageWork observations; observations.observe(failed); observations.observe(recovered);
    std::move(observations).publish_observations(recovered.success ? recovered : failed);
    failed.iterations += work.consumed; failed.evaluations += work.evaluations; failed.hessian_calls += work.hessian_calls;
    if (!recovered.success) { failed.message += "; recovery: " + recovered.message; return failed; }
    recovered.message += "; recovered after: " + failed.message;
    recovered.rejected_reduction = failed.rejected_reduction;
    recovered.iterations = failed.iterations; recovered.evaluations = failed.evaluations; recovered.hessian_calls = failed.hessian_calls;
    return recovered;
}


void compare_loading_candidates(SaturationSearch& out, ComparisonEligibility eligibility) {
    const auto usable = [](const NumericalEstimate& e) {
        return e.available && e.resolved && std::isfinite(e.absolute) && e.absolute >= 0
            && std::isfinite(e.chart) && e.chart >= 0;
    };
    for (std::size_t i = 0; i < out.candidates.size(); ++i) {
        if (!out.candidates[i].admitted) continue;
        for (std::size_t j = 0; j < i; ++j) {
            if (!out.candidates[j].admitted) continue;
            SaturationComparison comparison{i, j, {}, "duplicate"};
            const auto& a = out.candidates[i].operands;
            const auto& b = out.candidates[j].operands;
            if (!eligibility.valid() || a.empty() || a.size() != b.size()) comparison.identity = "unresolved";
            for (std::size_t k = 0; k < a.size() && k < b.size(); ++k) {
                auto e = eligibility;
                e.admission_a = e.admission_a && usable(a[k].error) && a[k].quantity == b[k].quantity;
                e.admission_b = e.admission_b && usable(b[k].error);
                const auto c = compare_equilibrium_quantity(a[k].quantity, a[k].value, b[k].value, 0,
                    a[k].error, b[k].error, e, ComparisonMode::EstimatedError);
                comparison.operands.push_back(c);
                if (c.judgment == "failed") {
                    if (e.valid() && (c.cause == "outside_estimates" || c.cause == "ordinary_achievable")) {
                        if (comparison.identity != "unresolved") comparison.identity = "distinct";
                    } else comparison.identity = "unresolved";
                }
            }
            out.comparisons.push_back(std::move(comparison));
        }
        std::vector<std::size_t> duplicates;
        for (std::size_t g = 0; g < out.groups.size(); ++g) {
            std::size_t count = 0;
            for (auto member : out.groups[g]) for (const auto& c : out.comparisons)
                if (c.left == i && c.right == member) count += c.identity == "duplicate";
            if (count && count != out.groups[g].size()) out.causes.push_back("root_comparison_unresolved");
            if (count) duplicates.push_back(g);
        }
        if (duplicates.empty()) out.groups.push_back({i});
        else if (duplicates.size() == 1) out.groups[duplicates[0]].push_back(i);
        else out.causes.push_back("root_comparison_unresolved");
    }
    for (const auto& c : out.comparisons)
        if (c.identity == "unresolved") out.causes.push_back("root_comparison_unresolved");
    if (out.groups.size() > 1 || out.brackets > 1) out.causes.push_back("multiple_roots");
}

static int sign(double value) { return (value > 0) - (value < 0); }

static unsigned loading_slope_reversals(const SaturationNode& node, const SaturationNode* previous) {
    if (!std::isfinite(node.mismatch)) return 0;
    unsigned count = !std::isfinite(node.slope) || node.slope == 0;
    if (previous) {
        const double delta = node.mismatch - previous->mismatch;
        if (sign(node.slope) != sign(previous->slope) || (std::abs(delta) > node.estimates.pressure.absolute + previous->estimates.pressure.absolute
            && sign(delta) != sign(node.slope))) ++count;
    }
    return count;
}

static bool loading_pressure_event(const SaturationNode& node) {
    return std::abs(node.mismatch) <= node.estimates.pressure.absolute;
}

static bool loading_maximum_reaches_target(const SaturationNode& left, const SaturationNode& right) {
    if (!(left.mismatch < 0 && right.mismatch < 0 && left.slope > 0 && right.slope < 0)) return false;
    // Distances in loading from each endpoint to its tangent's crossing of the target.
    const double from_left = -left.mismatch / left.slope;
    const double from_right = right.mismatch / right.slope;
    return from_left + from_right <= right.loading - left.loading;
}

void admit_loading_search(SaturationSearch& out, std::optional<double> loading_cap) {
    compare_loading_candidates(out, {});
    for (std::size_t i = 0; i < out.nodes.size(); ++i) {
        const auto& node = out.nodes[i];
        if (loading_cap && !loading_pressure_event(node)) {
            if (!i) continue;
            const auto& prior = out.nodes[i - 1];
            if (!loading_pressure_event(prior) && std::signbit(node.mismatch) == std::signbit(prior.mismatch)
                && !loading_maximum_reaches_target(prior, node)) continue;
        }
        out.causes.insert(out.causes.end(), loading_slope_reversals(out.nodes[i], i ? &out.nodes[i - 1] : nullptr), "unresolved_slope_reversal");
    }
    const bool covered_cap = loading_cap && out.complete && !out.nodes.empty() && out.nodes.back().loading >= *loading_cap;
    if (!covered_cap && out.groups.empty() && out.causes.empty()) out.causes.push_back("no_resolved_root");
    if (out.complete && out.causes.empty() && out.groups.size() == 1) out.accepted = out.groups[0][0];
}

SaturationSearch search_loading(const HelmholtzModel& model, EquilibriumProblem declaration, const AffineLoading& affine,
    const std::vector<double>& grid, const DriverLimits* supplied, std::chrono::steady_clock::time_point deadline,
    std::optional<double> loading_cap, const SaturationSearch* earlier) {
    if (grid.size() < 2 || grid.front() != affine.lower || grid.back() != affine.upper)
        throw std::invalid_argument("saturation grid must include both declared bounds");
    for (std::size_t i = 0; i < grid.size(); ++i)
        if (!(std::isfinite(grid[i]) && grid[i] > 0 && (!i || grid[i] > grid[i - 1])))
            throw std::invalid_argument("saturation grid must be positive and strictly increasing");
    const auto cap = static_cast<std::size_t>(policy::EQUILIBRIUM_RECOVERY_WORK.value);
    auto allowance = DriverLimits::recovery_allowance(deadline, cap);
    allowance.attempt_cap = cap;
    const auto& work = supplied ? *supplied : allowance;
    SaturationSearch out;
    out.grid = grid;
    out.declaration = affine;
    out.loading_cap = loading_cap;
    if (loading_cap) out.uniqueness_scope = "first detected crossing through the source cap";
    out.work_at_entry = {work.consumed, work.evaluations, work.hessian_calls, work.attempts};
    auto operation = RefusedOperation::search_node_solve;
    const auto refuse = [&](const std::string& cause, core::Convergence record) {
        work.retain_denial(record);
        retain_limit(out.refusal_convergence, record);
        out.refused_operation = record.limit != core::WorkLimit::none && record.limit == work.refused
            ? RefusedOperation::loading_search : operation;
        out.causes.push_back(cause);
        out.causes.push_back("unexamined_gap");
    };
    const auto problem_at = [&](double loading) {
        auto p = declaration;
        p.feed.kind = FeedKind::Amounts;
        p.feed.values = affine.initial;
        for (std::size_t i = 0; i < p.feed.values.size(); ++i) p.feed.values[i] += loading * affine.direction[i];
        p.loading.reset();
        return p;
    };
    if (earlier) {
        const auto& old = earlier->declaration;
        if (!core::bitwise_equal(earlier->grid, grid) || earlier->loading_cap != loading_cap
            || !core::bitwise_equal(old.initial, affine.initial) || !core::bitwise_equal(old.direction, affine.direction)
            || !core::bitwise_equal(old.lower, affine.lower) || !core::bitwise_equal(old.upper, affine.upper)
            || !core::bitwise_equal(old.pressure, affine.pressure)) throw std::invalid_argument("start: loading search declaration differs");
        for (std::size_t i = 0; i < std::min(earlier->nodes.size(), grid.size()); ++i)
            if (earlier->nodes[i].state.has_state())
                if (const auto cause = start_difference(earlier->nodes[i].state, compile_problem(model, problem_at(grid[i]))); !cause.empty())
                    throw std::invalid_argument("start: loading node " + std::to_string(i) + ": " + cause);
    }
    const auto solve = [&](const CompiledSystem& c, const std::optional<EquilibriumResult>& start) {
        if (work.attempt_cap && work.attempts >= work.attempt_cap) work.deny(core::WorkLimit::attempts);
        work.check();
        auto state = try_solve_compiled(c, start, nullptr, &work);
        core::retain_first(out.first_numerical_failure, state.first_numerical_failure);
        return state;
    };
    const auto usable = [](const NumericalEstimate& error) {
        return error.available && error.resolved && std::isfinite(error.absolute) && error.absolute >= 0;
    };
    try {
        for (std::size_t i = 0; i < grid.size(); ++i) {
            const auto alpha = grid[i];
            work.check();
            auto& node = out.nodes.emplace_back();
            node.loading = alpha;
            const auto c = compile_problem(model, problem_at(alpha));
            const bool prior = earlier && i < earlier->nodes.size() && earlier->nodes[i].state.has_state();
            std::optional<EquilibriumResult> start;
            if (prior) start = earlier->nodes[i].state;
            else if (i) start = out.nodes[i - 1].state;
            if (start) start->multipliers.clear();
            node.prior_start = prior ? "earlier_prediction" : "not_supplied";
            operation = RefusedOperation::search_node_solve;
            const auto attempts = work.attempts;
            node.state = solve(c, start);
            node.driver_attempts = work.attempts - attempts;
            if (!node.state.success && loading_cap && start && !work.expired()) {
                out.rejected_starts.push_back(node);
                node.state = solve(c, std::nullopt);
                node.driver_attempts = work.attempts - attempts - out.rejected_starts.back().driver_attempts;
                node.prior_start = prior ? "cold_after_refused_earlier_prediction" : "cold_after_refused_continuation";
            }
            if (!node.state.success || !node.state.has_state()) {
                refuse("loading " + core::optional_number(alpha) + ": " + node.state.message, solve_refusal(node.state));
                break;
            }
            node.mismatch = *node.state.pressure - affine.pressure;
            SolvedStateActionDirection direction;
            direction.feed_amounts_mol = affine.direction;
            direction.active_parameters.resize(model.active_parameters().size());
            operation = RefusedOperation::search_node_action;
            const auto action_start = std::chrono::steady_clock::now();
            const auto actions = solved_state_first_actions(c, node.state, {{SolvedStateObservableKind::Pressure}}, {direction});
            node.action_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - action_start).count();
            const auto* entry = actions.empty() || actions[0].results.empty() ? nullptr : &actions[0].results[0];
            if (!actions.empty()) node.action_diagnostics = std::make_shared<SolvedStateActionDiagnostics>(actions[0].diagnostics);
            if (!entry || !entry->action || entry->status != SolvedStateActionStatus::Available) {
                node.action_cause = entry ? entry->diagnostic_message.value_or(solved_state_status_name(entry->status)) : "action_unavailable";
                refuse(node.action_cause, entry && entry->refusal ? *entry->refusal : core::refusal(node.action_cause));
                break;
            }
            node.slope = *entry->action;
            operation = RefusedOperation::search_node_estimate;
            const auto estimates_start = std::chrono::steady_clock::now();
            node.estimates = equilibrium_numerical_estimates(c, node.state, node.state.prepared_endpoint.get(), false, false, {}, true);
            auto p = c.problem;
            p.loading = affine;
            p.loading->seed = alpha;
            p.loading->pressure = *node.state.pressure;
            const auto augmented = compile_problem(model, p);
            auto mapped = node.state;
            mapped.coordinates.insert(mapped.coordinates.begin() + augmented.loading_column(), alpha);
            mapped.declaration = std::make_shared<EquilibriumProblem>(augmented.problem);
            mapped.prepared_endpoint.reset();
            mapped.numerical_estimates.reset();
            node.local_estimates = equilibrium_numerical_estimates(augmented, mapped, nullptr, false, false, {}, true);
            node.estimates.loading = node.local_estimates.loading;
            node.estimate_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - estimates_start).count();
            if (!usable(node.estimates.loading) || !usable(node.estimates.pressure)) {
                const auto cause = usable(node.estimates.loading) ? node.estimates.cause : node.local_estimates.cause;
                refuse(cause, core::refusal(cause));
                break;
            }
            if (loading_pressure_event(node)) out.events.push_back({i ? i - 1 : i, std::min(i + 1, grid.size() - 1)});
            else if (i && !loading_pressure_event(out.nodes[i - 1]) && sign(node.mismatch) != sign(out.nodes[i - 1].mismatch)) {
                ++out.brackets;
                out.events.push_back({i - 1, i});
            }
            if (loading_cap && (alpha >= *loading_cap || !out.events.empty())) break;
        }
        if (out.causes.empty()) for (const auto& event : out.events) {
            const double low = grid[event[0]];
            const double high = grid[event[1]];
            double guess = (low + high) / 2;
            auto start = event[0];
            for (std::size_t i = event[0]; i <= event[1] && i < out.nodes.size(); ++i)
                if (loading_pressure_event(out.nodes[i])) {
                    guess = grid[i];
                    start = i;
                }
            auto p = problem_at(guess);
            p.loading = affine;
            p.loading->lower = low;
            p.loading->upper = high;
            p.loading->seed = guess;
            const auto c = compile_problem(model, p);
            auto& candidate = out.candidates.emplace_back();
            operation = RefusedOperation::search_candidate_solve;
            candidate.state = solve(c, out.nodes[start].state);
            if (!candidate.state.success || !candidate.state.has_state()) {
                refuse(candidate.state.message, solve_refusal(candidate.state));
                continue;
            }
            operation = RefusedOperation::search_candidate_estimate;
            const auto e = equilibrium_numerical_estimates(c, candidate.state);
            candidate.state.numerical_estimates = e;
            if (!usable(e.loading) || e.densities.size() != candidate.state.phase_count
                || e.composition.size() != candidate.state.mole_fractions.size()) {
                refuse(e.cause, core::refusal(e.cause));
                continue;
            }
            candidate.admitted = true;
            const auto append = [&](double value, const NumericalEstimate& error, Quantity quantity = Quantity::Linear) {
                candidate.operands.push_back({quantity, value, error});
                if (!usable(error)) candidate.admitted = false;
            };
            const auto& state = candidate.state;
            const auto alpha = state.coordinates[c.loading_column()];
            append(alpha, e.loading);
            append(*state.temperature, e.temperature);
            append(*state.pressure, e.pressure);
            for (std::size_t j = 0; j < state.phase_count; ++j) {
                append(state.molar_densities[j], e.densities[j], Quantity::Positive);
                append(state.packing_fractions[j], e.packing[j], Quantity::Positive);
                append(state.amounts[j], e.amounts[j]);
            }
            for (std::size_t j = 0; j < state.mole_fractions.size(); ++j) append(state.mole_fractions[j], e.composition[j]);
            if (!candidate.admitted) out.causes.push_back("root_comparison_unresolved");
            const auto residual = std::max(c.classified_residual_norm(state.coordinates), std::abs(*state.pressure / affine.pressure - 1));
            if (!(alpha >= low && alpha <= high && residual <= policy::EQUILIBRIUM_ROW_RESIDUAL.value)) {
                operation = RefusedOperation::search_candidate_admission;
                auto record = core::refusal("central_residual_refused");
                record.residual = residual;
                core::stopping_criterion(record, c.problem.solver_options, policy::row);
                refuse(record.cause, record);
                candidate.admitted = false;
            }
        }
        out.complete = out.candidates.size() == out.events.size()
            && std::find(out.causes.begin(), out.causes.end(), "unexamined_gap") == out.causes.end();
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(out.first_numerical_failure, error, "saturation search");
        const auto* record = dynamic_cast<const core::ConvergenceFailure*>(&error);
        refuse(dynamic_cast<const BudgetExhausted*>(&error) ? "budget_exhausted" : error.what(),
            record ? record->record : core::refusal(error.what()));
    }
    admit_loading_search(out, loading_cap);
    if (!out.causes.empty() && !out.refusal_convergence) {
        out.refusal_convergence = core::refusal(out.causes.front());
        out.refused_operation = RefusedOperation::search_root_selection;
    }
    out.iterations = work.consumed;
    out.evaluations = work.evaluations;
    out.hessian_calls = work.hessian_calls;
    out.attempts = work.attempts;
    return out;
}

} // namespace epcsaft::equilibrium
