#include "equilibrium/continuation.hpp"
#include "equilibrium/gibbs_minimizer.hpp"

#include "core/bitwise_equal.hpp"
#include "core/numerical_policy.hpp"
#include "core/trace.hpp"
#include "equilibrium/stoichiometry.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>

namespace epcsaft::equilibrium {

bool supports_split_seed(const CompiledSystem& c) {
    const auto& p = c.problem;
    const auto& model = c.model->parameters();
    const auto n = model.component_count();
    return n > 1 && p.phases.size() == 2 && p.phases[0].kind != p.phases[1].kind
        && model.site_component.empty() && !p.temperature.free && !p.pressure.free
        && !c.has_ions && !c.has_reaction && !c.feasibility_cell()
        && p.phases[0].support.size() == n && p.phases[1].support.size() == n
        && std::all_of(c.feed_composition.begin(), c.feed_composition.end(), [](double x) { return std::isfinite(x) && x > 0; });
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
        const Eigen::VectorXd x = A.fullPivLu().solve(rhs);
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
        if (!std::isfinite(change)) {
            if (observations) core::retain_failure(observations->first_numerical_failure, "nonfinite ideal speciation change", "seed");
            return false;
        }
        if (change <= policy::EQUILIBRIUM_START_SPECIATION_STEP.value) return true;
        control = std::max(0.0, std::min(control, 2.0 / std::max(major, 2.0)));
        for (std::size_t j = 0; j < m; ++j) ln_n[j] += control * g[j];
        ln_total += control * x(r);
    }
    if (observations) core::retain_failure(observations->first_numerical_failure, "ideal speciation iteration cap", "seed");
    return false;
}

// Freeze the nonideal chemical terms, solve the ideal balance problem, and refresh.
std::optional<std::pair<double, double>> speciate_feed(const CompiledSystem& c, std::vector<double>& point,
    std::vector<double> x, std::size_t p, StageWork* work, bool selected = false) {
    const auto& phase = c.problem.phases[p];
    const auto& layout = c.shape[p];
    const auto& support = phase.support;
    const auto n = support.size();
    std::vector<std::size_t> chemical;
    for (std::size_t i = 0; i < c.rows.size(); ++i)
        if (c.rows[i].kind == RowKind::Chemical && c.rows[i].phase == p) chemical.push_back(i);
    std::vector<std::vector<double>> B(c.rank, std::vector<double>(n));
    std::vector<double> amounts(n), chemical_terms(n), last;
    for (std::size_t j = 0; j < n; ++j) {
        auto& fraction = x[support[j]];
        fraction = std::max(fraction, policy::EQUILIBRIUM_COMPOSITION_BOX.value);
        amounts[j] = c.feed_total * fraction;
        for (std::size_t k = 0; k < c.rank; ++k) B[k][j] = c.B[k][support[j]];
    }
    const auto& model = *c.model;
    const auto& parameters = model.parameters();
    const double T = c.seed_temperature(), P = c.seed_pressure();
    std::optional<double> density, last_density;
    auto trial = point;
    trial[*layout.amount] = c.feed_total;
    std::fill(trial.begin() + c.primal_size, trial.end(), 0);
    try {
        for (int sweep = 0; sweep < 2; ++sweep) {
            const double total = std::accumulate(x.begin(), x.end(), 0.0);
            for (auto& value : x) value /= total;
            const auto solve = [&](std::optional<double> anchor) {
                const auto root = solve_density(model, T, P, x, branch_of(phase.kind), anchor);
                if (work) core::retain_first(work->first_numerical_failure, root.first_numerical_failure);
                return root.molar_density;
            };
            try { density = solve(density); }
            catch (const std::exception& error) {
                rethrow_driver_defect(error);
                if (work) retain_density_failure(work->first_numerical_failure, error, "speciation density");
                if (!density) throw;
                density = solve({});
            }
            for (std::size_t j = 0; j < n; ++j) trial[layout.x[j]] = std::log(x[support[j]]);
            trial[layout.volume] = std::log(*density * (parameters.ideal_gas ? 1 : model.packing_fraction_coefficient(T, x)));
            const auto phase_only = selected ? std::optional(p) : std::nullopt;
            const bool gradient = selected && parameters.site_pathway.empty() && parameters.site_correction.empty();
            const auto rows = c.evaluate_at(c.prepare_values(trial, true, work ? &work->first_numerical_failure : nullptr,
                phase_only, {}, false, gradient), phase_only).values;
            for (std::size_t j = 0; j < n; ++j) chemical_terms[j] = rows[chemical[j]] - trial[layout.x[j]];
            if (!ideal_speciation(B, c.balance, chemical_terms, amounts, work)) break;
            last = amounts;
            last_density = density;
            for (std::size_t j = 0; j < n; ++j) x[support[j]] = amounts[j];
        }
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        if (work) retain_density_failure(work->first_numerical_failure, error, "speciation seed");
    }
    if (!last_density) return {};
    const double total = std::accumulate(last.begin(), last.end(), 0.0);
    for (std::size_t j = 0; j < n; ++j) point[layout.x[j]] = std::log(last[j] / total);
    return std::pair{total, *last_density};
}

template<class State> bool liquid_side(const State& state) {
    return state.density_side() == properties::DensitySide::Liquid;
}

void write_guess(const CompiledSystem& c, std::size_t p, std::vector<double>& x, std::vector<double>& point, bool declared = false) {
    const auto& support = c.problem.phases[p].support;
    for (std::size_t i = 0; i < x.size(); ++i)
        if (std::find(support.begin(), support.end(), i) == support.end()) x[i] = 0;
    const double trace = policy::EQUILIBRIUM_TRACE_MOIETY_FRACTION.value;
    double total = 0;
    for (auto i : support) total += x[i] = std::max(x[i] > 0 ? x[i] : 1.0 / support.size(), declared ? trace : 0);
    const auto cap = [&](auto i) {
        const double limit = declared ? c.inventory_upper_bounds.at(i) : INFINITY;
        return limit > 0 && limit < trace ? limit : INFINITY;
    };
    double clipped = 0, recipients = 0;
    for (auto i : support) {
        x[i] /= total;
        if (std::isfinite(cap(i))) clipped += x[i] - std::min(x[i], cap(i));
        else recipients += x[i];
    }
    for (std::size_t j = 0; j < support.size(); ++j) {
        const auto i = support[j];
        if (clipped > 0 && recipients > 0)
            x[i] = std::isfinite(cap(i)) ? std::min(x[i], cap(i)) : x[i] * (1 + clipped / recipients);
        point[c.shape[p].x[j]] = std::log(x[i]);
    }
}

double rachford_rice(const std::vector<double>& z, const std::vector<double>& k, double amount_floor) {
    const auto balance = [&](double beta) {
        double value = 0;
        for (std::size_t i = 0; i < z.size(); ++i)
            if (z[i] > 0) value += z[i] * (k[i] - 1) / (1 - beta + beta * k[i]);
        return value;
    };
    if (!(balance(0) > 0 && balance(1) < 0)) return NAN;
    double a = 0, b = 1;
    for (int i = 0; i < std::numeric_limits<double>::digits; ++i) {
        const double mid = (a + b) / 2;
        (balance(mid) > 0 ? a : b) = mid;
    }
    const double beta = (a + b) / 2;
    return std::min(beta, 1 - beta) > amount_floor ? beta : NAN;
}

std::vector<double> chart_composition(const CompiledSystem& c, std::size_t p, const std::vector<double>& point) {
    std::vector<double> x(c.component_count());
    for (std::size_t j = 0; j < c.shape[p].x.size(); ++j) x[c.problem.phases[p].support[j]] = std::exp(point[c.shape[p].x[j]]);
    return x;
}

template<class State> double log_phi(const State& state, std::size_t i) {
    return require_component_property(state.log_fugacity_coefficient.value()[i]);
}

struct Seed {
    double pressure;
    std::vector<double> densities;
};

Seed phase_start(const CompiledSystem& c, std::vector<double>& point, bool speciate, bool correct_dense,
    const DriverLimits* limits, StageWork* work) {
    const auto& problem = c.problem;
    const auto& phases = problem.phases;
    const auto& model = *c.model;
    const auto& z = c.feed_composition;
    const auto t = c.seed_temperature();
    Seed seed{c.seed_pressure(), {}};
    const bool pair = phases.size() == 2 && phases[0].kind != phases[1].kind;
    const auto l = phases[0].kind == PhaseKind::Liquid ? 0u : 1u, v = 1 - l;
    const bool guesses = std::all_of(phases.begin(), phases.end(),
        [](const auto& p) { return p.support.size() == p.composition_guess.size(); });
    if (!guesses && phases.size() > 1 && !pair)
        throw core::DeclarationError("phases without a composition_guess; give each phase a composition_guess or use phases=Discover()");
    std::vector x(phases.size(), z);
    for (std::size_t p = 0; p < phases.size(); ++p) {
        const auto& phase = phases[p];
        x[p].resize(c.component_count());
        if (phase.support.size() == phase.composition_guess.size())
            for (std::size_t j = 0; j < phase.support.size(); ++j) x[p][phase.support[j]] = phase.composition_guess[j];
        if (c.shape[p].amount) point[*c.shape[p].amount] = c.feed_total;
        const bool speciating = speciate && c.has_reaction && phases.size() == 1 && c.shape[p].amount;
        auto original = speciating ? x[p] : std::vector<double>{};
        write_guess(c, p, x[p], point, guesses && phase.declared_composition_guess && !problem.prescribed_liquid_composition);
        if (speciating) if (const auto state = speciate_feed(c, point, std::move(original), p, work)) {
            point[*c.shape[p].amount] = state->first;
            seed.densities = {state->second};
        }
    }
    if (!pair) return seed;
    const bool pure = c.component_count() == 1;
    const bool loop = problem.pressure.free && !problem.temperature.free && newton_eligible(c)
        && recovery_eligible(c) && (pure || !problem.pressure.is_positive());
    if (loop) if (const auto rho = superancillary_densities(model, t)) {
        seed.pressure = model.pure_isothermal(t, 1 / (*rho)[1]).pressure;
        seed.densities = {(*rho)[l], (*rho)[v]};
        return seed;
    }
    const auto split = [&](const auto& center, const auto& k, double total) {
        const auto beta = rachford_rice(center, k, policy::PHASE_DISAPPEARANCE_AMOUNT.value * c.feed_total / total);
        if (!std::isfinite(beta)) return false;
        auto y = x;
        for (std::size_t p = 0; p < 2; ++p)
            for (auto i : phases[p].support) {
                y[p][i] = center[i] * (p == v ? k[i] : 1) / (1 - beta + beta * k[i]);
                if (!(y[p][i] > 0 && std::isfinite(y[p][i]))) return false;
            }
        point[*c.shape[l].amount] = total * (1 - beta);
        point[*c.shape[v].amount] = total * beta;
        for (std::size_t p = 0; p < 2; ++p) write_guess(c, p, y[p], point);
        return true;
    };

    if (speciate && c.has_reaction && !problem.temperature.free && !problem.pressure.free && !c.pinned_count && !c.feasibility_cell()
        && phases[l].composition_guess.empty() && phases[v].composition_guess.empty()
        && std::includes(phases[l].support.begin(), phases[l].support.end(), phases[v].support.begin(), phases[v].support.end())) {
        auto trial = point;
        if (const auto parent = speciate_feed(c, trial, z, l, work, true)) try {
            const auto liquid = chart_composition(c, l, trial);
            const auto state = model.state_at_pressure(t, seed.pressure, liquid, DensityBranch::Liquid);
            std::vector<double> gas(z.size()), k(z.size());
            for (int pass = 0; pass < 2; ++pass) {
                double sum = 0;
                for (auto i : phases[v].support) sum += gas[i] = liquid[i] * std::exp(log_phi(state, i) - k[i]);
                for (auto i : phases[v].support) gas[i] /= sum;
                const auto vapor = model.state_at_pressure(t, seed.pressure, gas, DensityBranch::Vapor);
                for (auto i : phases[v].support) k[i] = log_phi(vapor, i);
            }
            for (auto i : phases[v].support) k[i] = std::exp(log_phi(state, i) - k[i]);
            if (split(liquid, k, parent->first)) return seed;
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            if (work) retain_density_failure(work->first_numerical_failure, error, "split seed");
        }
    }

    if (!guesses) {
        DensityRoot liquid;
        const auto vapor = solve_density(model, t, seed.pressure, z, DensityBranch::Vapor, {}, &liquid);
        const bool distinct = vapor.stable_root_count.value_or(0) > 1;
        if (!distinct && vapor.density_loop.negative_slope_density
            && ((pure && problem.pressure.free && !problem.temperature.free) || (loop && !liquid_side(liquid)))) {
            const auto pressure = model.state(t, *vapor.density_loop.negative_slope_density, z).pressure;
            if (pressure > 0) seed.pressure = pressure;
        }
        const auto donor = model.state(t, liquid.molar_density, z);
        const auto gas = distinct ? std::optional{model.state(t, vapor.molar_density, z)} : std::nullopt;
        std::vector<double> k(z.size(), 1);
        for (std::size_t i = 0; i < z.size(); ++i)
            if (z[i] > 0) k[i] = std::exp(log_phi(donor, i) - (gas ? log_phi(*gas, i) : 0));
        if (supports_split_seed(c) && split(z, k, c.feed_total)) return seed;
        for (std::size_t p = 0; p < 2; ++p) {
            const auto& support = phases[1 - p].support;
            const bool confined = std::any_of(phases[p].support.begin(), phases[p].support.end(),
                [&](auto i) { return z[i] > 0 && std::find(support.begin(), support.end(), i) == support.end(); });
            x[p] = z;
            if (c.has_reaction || !phases[p].is_free() || !phases[1 - p].is_zero_pinned() || !((p == l && liquid_side(liquid)) || confined)) {
                for (std::size_t i = 0; i < z.size(); ++i) x[p][i] = p == l ? z[i] / k[i] : z[i] * k[i];
                const double total = std::accumulate(x[p].begin(), x[p].end(), 0.0);
                for (auto& value : x[p]) value /= total;
            }
            write_guess(c, p, x[p], point);
        }
    }

    const bool vapor_pinned = phases[v].is_zero_pinned();
    if (!problem.pressure.free || problem.temperature.free || (!loop && (!vapor_pinned || pure))) return seed;
    const auto pinned = vapor_pinned ? v : l;
    if (loop) {
        for (auto i : phases[1 - pinned].support) x[1 - pinned][i] = z[i];
    } else {
        for (std::size_t p = 0; p < 2; ++p) x[p] = chart_composition(c, p, point);
    }
    const auto passes = policy::EQUILIBRIUM_START_PRESSURE_PASSES.value;
    double pressure = seed.pressure;
    bool reduced = false;
    try {
        for (int i = 0; i < (loop ? passes : 1); ++i) {
            if (limits) limits->check();
            auto gas = model.state_at_pressure(t, pressure, x[v], DensityBranch::Vapor);
            if (correct_dense && gas.stable_root_count == 1 && liquid_side(gas)) {
                reduced = true;
                for (int j = 0; j < passes && liquid_side(gas); ++j) {
                    if (limits) limits->check();
                    gas = model.state_at_pressure(t, pressure /= 2, x[v], DensityBranch::Vapor);
                }
                if (gas.density_side() != properties::DensitySide::Vapor)
                    throw std::domain_error("dense vapor start: no vapor side at reduced pressure");
            }
            const auto liquid = model.state_at_pressure(t, pressure, x[l], DensityBranch::Liquid);
            const bool ideal = loop && gas.stable_root_count == 1 && liquid_side(gas);
            const double dz = (ideal ? 1 : gas.compressibility_factor) - liquid.compressibility_factor;
            if (loop && (dz <= 0 || !liquid_side(liquid))) break;
            auto next = x[pinned];
            double sum = 0;
            for (auto j : phases[pinned].support) {
                const double log_k = log_phi(liquid, j) - (ideal ? 0 : log_phi(gas, j));
                sum += next[j] = x[1 - pinned][j] * std::exp(vapor_pinned ? log_k : -log_k);
            }
            const double delta = (vapor_pinned ? std::log(sum) : -std::log(sum)) / dz;
            pressure *= loop ? std::exp(delta) : sum;
            if (!(pressure > 0 && std::isfinite(pressure))) break;
            for (auto j : phases[pinned].support) next[j] /= sum;
            const auto change = largest_difference(next, x[pinned]);
            x[pinned] = std::move(next);
            if (loop && std::max(std::abs(delta), change) >= policy::EQUILIBRIUM_START_PRESSURE_STEP.value) continue;
            if (!ideal) {
                seed.pressure = pressure;
                if (loop || guesses) for (std::size_t p = 0; p < 2; ++p) write_guess(c, p, x[p], point);
            }
            break;
        }
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        if (reduced) throw;
        if (work) retain_density_failure(work->first_numerical_failure, error, "pressure seed");
    }
    return seed;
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

} // namespace

struct SpinodalKey final {
    struct Request { const CompiledSystem& c; const DriverLimits* limits; };
    std::shared_ptr<const char> model;
    double temperature, guess;
    std::vector<double> feed, nodes;
    std::vector<std::size_t> support;

    bool matches(const Request& r) const {
        const auto& c = r.c;
        const auto& spinodal = c.problem.spinodal;
        return c.model && model == c.model->identity() && spinodal
            && core::bitwise_equal(temperature, c.seed_temperature())
            && core::bitwise_equal(guess, spinodal->density_guess_mol_per_m3)
            && core::bitwise_equal(feed, c.feed_composition) && core::bitwise_equal(nodes, spinodal->density_nodes)
            && support == c.problem.phases[0].support;
    }
    static bool admits(const Request& r, const SpinodalSearch& result) {
        return std::isfinite(result.seed) && !(r.limits && r.limits->expired());
    }
    static void publish(SpinodalWorkspace& workspace, const CompiledSystem& c, const SpinodalSearch& scan) {
        const auto& s = *c.problem.spinodal;
        workspace.selection = core::Retained<SpinodalKey, SpinodalSearch>::publish(
            {c.model->identity(), c.seed_temperature(), s.density_guess_mol_per_m3, c.feed_composition,
                s.density_nodes, c.problem.phases[0].support}, scan);
    }
    static SpinodalSearch scan(const CompiledSystem&, const DriverLimits*, double anchor,
        const SpinodalSearch* carried, SpinodalSearch* attempted, SpinodalWorkspace*);
};

SpinodalSearch SpinodalKey::scan(const CompiledSystem& c, const DriverLimits* limits, double anchor,
    const SpinodalSearch* carried, SpinodalSearch* attempted, SpinodalWorkspace* workspace) {
    if (!carried && workspace) {
        if (const auto cached = workspace->selection.resolve(Request{c, limits})) return *cached;
        workspace->diagnostics.emplace();
        if (workspace->corrector) {
            if (limits) limits->check();
            throw std::domain_error("spinodal corrector crossing unavailable");
        }
    }
    const auto saved = carried && carried == attempted ? std::optional(*carried) : std::nullopt;
    if (saved) carried = &*saved;
    SpinodalSearch local;
    auto& out = attempted ? *attempted : !carried && workspace ? *workspace->diagnostics : local;
    out = {};
    const auto& declared = *c.problem.spinodal;
    if (!carried) anchor = declared.density_guess_mol_per_m3;
    const double T = c.seed_temperature();
    const auto& x = c.feed_composition;
    out.geometric_cap = c.model->molar_density_upper_bound(T, x);
    const auto sample = [&](double rho, double lower, bool refining = false) -> std::optional<HelmholtzSpectrum> {
        if (limits) limits->check();
        ++out.evaluations;
        try {
            if (!admitted_packing_fraction(c.model->packing_fraction_coefficient(T, x) * rho))
                throw std::domain_error("density outside packing domain (Hessian request)");
            return helmholtz_spectrum(c.model->evaluate(T, 1 / rho, x, DerivativeOrder::Hessian), x, c.problem.phases[0].support);
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            if (dynamic_cast<const BudgetExhausted*>(&error)) throw;
            DensityDiagnosticPoint gap;
            gap.lower = lower;
            gap.upper = rho;
            gap.cause = error.what();
            gap.stop = "hessian_unavailable";
            out.finite_limits.push_back(std::move(gap));
            if (refining) throw;
            return {};
        }
    };
    double last = NAN, value = NAN;
    for (double rho : declared.density_nodes) {
        const auto at = sample(rho, last);
        if (!at) { last = value = NAN; continue; }
        const double eigenvalue = at->values[0];
        if (std::abs(eigenvalue) <= at->band) { out.unresolved_densities.push_back(rho); continue; }
        if (std::isfinite(value) && std::signbit(value) != std::signbit(eigenvalue))
            out.brackets.push_back({last, rho, value, eigenvalue});
        last = rho;
        value = eigenvalue;
    }
    double distance = INFINITY;
    const SpinodalBracket* selected = nullptr;
    for (const auto& bracket : out.brackets) {
        const auto mid = std::sqrt(bracket.lower * bracket.upper);
        if (carried) {
            const auto prior = std::find_if(carried->brackets.begin(), carried->brackets.end(),
                [&](const auto& b) { return b.lower == carried->lower; });
            if (prior == carried->brackets.end() || std::signbit(prior->lower_eigenvalue) != std::signbit(bracket.lower_eigenvalue)
                || bracket.lower > carried->upper || bracket.upper < carried->lower
                || std::any_of(out.finite_limits.begin(), out.finite_limits.end(), [&](const auto& gap) {
                    return gap.upper >= std::min(anchor, mid) && (!std::isfinite(gap.lower) || gap.lower <= std::max(anchor, mid));
                })) continue;
        }
        const double d = std::abs(std::log(mid / anchor));
        if (d < distance) { distance = d; selected = &bracket; }
    }
    if (!selected) throw std::domain_error(carried ? "spinodal search lost the carried crossing" : "no resolved connected spinodal bracket in declared scan");
    double a = out.lower = selected->lower, b = out.upper = selected->upper;
    const bool lower_sign = std::signbit(selected->lower_eigenvalue);
    double seed = NAN;
    for (int i = 0; i < policy::DENSITY_MAX_ITERATIONS.value; ++i) {
        seed = std::sqrt(a * b);
        const auto at = sample(seed, a, true);
        if (std::abs(at->values[0]) <= at->band || seed == a || seed == b) break;
        (std::signbit(at->values[0]) == lower_sign ? a : b) = seed;
    }
    if (limits) limits->check();
    out.seed = seed;
    if (!carried && workspace) publish(*workspace, c, out);
    return out;
}

SpinodalSearch spinodal_search(const CompiledSystem& c, const DriverLimits* limits, double anchor,
    const SpinodalSearch* carried, SpinodalSearch* attempted, SpinodalWorkspace* workspace) {
    return SpinodalKey::scan(c, limits, anchor, carried, attempted, workspace);
}

void spinodal_corrector(const CompiledSystem& c, const DriverLimits* limits, double anchor,
    const SpinodalSearch* carried, SpinodalWorkspace& workspace) {
    auto& attempted = workspace.diagnostics.emplace();
    spinodal_search(c, limits, anchor, carried, &attempted);
    workspace.corrector = true;
    SpinodalKey::publish(workspace, c, attempted);
}

namespace {

void transfer_phases(const CompiledSystem& c, std::vector<double>& point, const PhasePoint& source,
    bool amounts = true) {
    for (std::size_t p = 0; p < c.shape.size(); ++p) {
        const auto& from = source.shape[p];
        const auto& to = c.shape[p];
        for (std::size_t j = 0; j < to.x.size(); ++j) point[to.x[j]] = source.point[from.x[j]];
        point[to.volume] = source.point[from.volume];
        if (amounts) point[*to.amount] = source.amount[p];
    }
}

void seed_split(const CompiledSystem& c, std::vector<double>& point, double split, const char* refusal) {
    if (split > 0 && split < 1) {
        point[*c.shape[0].amount] = c.feed_total * (1 - split);
        point[*c.shape[1].amount] = c.feed_total * split;
    } else if (refusal) throw std::domain_error(refusal);
}

bool caloric_seed(const CompiledSystem& c, std::vector<double>& point, const DriverLimits* limits, StageWork* stages) {
    auto problem = c.problem;
    const auto& model = *c.model;
    const double T = c.seed_temperature(), P = c.seed_pressure();
    const auto volume = std::exchange(problem.volume_m3, {});
    const auto energy = std::exchange(problem.internal_energy_j, {});
    const auto enthalpy = std::exchange(problem.enthalpy_j, {});
    const auto entropy = std::exchange(problem.entropy_j_per_k, {});
    const bool pure = model.parameters().component_count() == 1 && problem.phases.size() == 2;
    // The auxiliary TP cell cannot seed a split whose amounts need the target rows.
    if (c.flash_pair && !pure && c.shape.size() > c.rank) return false;
    if (pure) problem.phases[1].amount = AmountSpec::pinned(0);
    if (c.flash_pair) {
        // Seed from TP, or from saturation at the fixed intensive for a pure split.
        problem.temperature = pure && !problem.pressure.free ? FreeValue::variable(T) : FreeValue::fixed(T);
        problem.pressure = pure && c.problem.pressure.free ? FreeValue::variable(P) : FreeValue::fixed(P);
    } else {
        if (energy || !pure) problem.temperature = FreeValue::fixed(T);
        if (volume) problem.pressure = pure ? FreeValue::variable(P) : FreeValue::fixed(P);
    }
    auto source = compile_problem(model, problem);
    auto initial = boundary_start(source, true, limits, stages);
    auto budget = limits ? *limits : DriverLimits{std::numeric_limits<std::size_t>::max(), std::chrono::steady_clock::time_point::max()};
    budget.iterations = std::min(budget.iterations, budget.consumed + static_cast<std::size_t>(policy::EQUILIBRIUM_CALORIC_SEED_ITERATIONS.value));
    const auto retain_work = [&] {
        if (!limits) return;
        limits->consumed = budget.consumed;
        limits->evaluations = budget.evaluations;
        limits->hessian_calls = budget.hessian_calls;
        limits->exhausted = budget.exhausted;
        limits->deny(budget.refused);
    };
    EquilibriumResult seed;
    try { seed = solve_equilibrium_from_coordinates(source, initial, nullptr, &budget); }
    catch (...) { retain_work(); throw; }
    retain_work();
    if (stages) stages->add(seed);
    if (seed.failure) std::rethrow_exception(seed.failure);
    if (c.flash_pair) {
        if (!seed.has_state()) return false;
        const auto at = source.prepare(seed.coordinates);
        transfer_phases(c, point, at, !pure);
        std::copy(seed.multipliers.begin(), seed.multipliers.end(), point.begin() + c.primal_size);
        if (c.problem.temperature.free) point[c.primal_size - c.free_intensive_count] = at.temperature;
        if (c.problem.pressure.free) point[c.primal_size - 1] = at.pressure;
        if (pure) {
            const auto property = enthalpy ? PropertyObservable::TotalEnthalpy
                : entropy ? PropertyObservable::TotalEntropy : PropertyObservable::TotalInternalEnergy;
            const auto endpoint = [&](std::size_t p) {
                return volume ? at.volume[p] : model.state(at.temperature, seed.molar_densities[p], at.composition[p]).caloric(property).value();
            };
            const double first = endpoint(0), second = endpoint(1);
            const double target = volume ? *volume : enthalpy ? *enthalpy : entropy ? *entropy : *energy;
            seed_split(c, point, (target / c.feed_total - first) / (second - first), nullptr);
        }
        return true;
    }
    if (volume) {
        if (!seed.has_state()) return true;
        const auto at = source.prepare(seed.coordinates);
        transfer_phases(c, point, at, !pure || !energy);
        point[c.primal_size - 1] = *seed.pressure;
        if (pure) seed_split(c, point, (*volume / c.feed_total - at.volume[0]) / (at.volume[1] - at.volume[0]),
            energy ? nullptr : "volume target outside declared coexistence interval");
        return true;
    }
    const auto inside = [&](double t) {
        if (c.anchored_calorics()) try {
            return reference_calorics(c, t, P, {}).status == SolvedStateActionStatus::Available;
        } catch (const std::invalid_argument&) { return false; }
        for (const auto& phase : c.problem.phases)
            for (auto i : phase.support) {
                const auto& intervals = model.thermochemistry()->component_intervals[i];
                if (std::none_of(intervals.begin(), intervals.end(), [&](const auto& v) { return ideal_interval_contains(v, t); })) return false;
            }
        return true;
    };
    if (!seed.has_state()) {
        std::optional<CompiledSystem> cooled;
        try {
            double t = T;
            while (!pure) {
                DensityRoot root;
                solve_density(model, t, P, c.feed_composition, DensityBranch::Vapor, {}, &root);
                if (liquid_side(root) || !inside(t)) break;
                t *= policy::COOLING_RATIO.value;
            }
            if (t != T && inside(t)) {
                problem.temperature = FreeValue::fixed(t);
                cooled = compile_problem(model, problem);
            }
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            if (stages) retain_density_failure(stages->first_numerical_failure, error, "cooled seed");
        }
        if (!cooled) return false;
        const auto at = cooled->prepare(boundary_start(*cooled, true, limits, stages));
        point[c.primal_size - 1] = cooled->seed_temperature();
        c.prepare(point);
        transfer_phases(c, point, at);
        return true;
    }
    const auto at = source.prepare(seed.coordinates);
    double t = *seed.temperature;
    point[c.primal_size - 1] = t;
    const auto destination = c.prepare(point);
    transfer_phases(c, point, at);
    double value = 0, cp = 0;
    std::array<double, 2> endpoints{};
    const double target = enthalpy ? *enthalpy : *entropy;
    for (std::size_t p = 0; p < at.shape.size(); ++p) {
        const double rho = seed.molar_densities[p];
        const auto state = model.state(t, rho, at.composition[p]);
        double part, capacity;
        if (destination.calorics) {
            const auto ideal = anchored_ideal(*destination.calorics, c.problem.phases[p].support, at.composition[p], 1 / rho, t, 0.0);
            part = enthalpy ? ideal.enthalpy + state.caloric(epcsaft::PropertyObservable::ResidualEnthalpy).value() : ideal.entropy + state.caloric(epcsaft::PropertyObservable::ResidualEntropy).value();
            capacity = ideal.isobaric_heat_capacity + state.caloric(epcsaft::PropertyObservable::ResidualIsobaricHeatCapacity).value_or(NAN);
        } else {
            const auto& property = enthalpy ? state.caloric(epcsaft::PropertyObservable::TotalEnthalpy) : state.caloric(epcsaft::PropertyObservable::TotalEntropy);
            if (!property) throw std::domain_error("caloric seed state has no finite total caloric value");
            part = *property;
            capacity = state.caloric(epcsaft::PropertyObservable::TotalIsobaricHeatCapacity).value_or(NAN);
        }
        if (pure) endpoints[p] = part;
        else { value += at.amount[p] * part; cp += at.amount[p] * capacity; }
    }
    if (pure) seed_split(c, point, (target / c.feed_total - endpoints[0]) / (endpoints[1] - endpoints[0]),
        "caloric target outside declared coexistence interval");
    else if (cp > 0) {
        const double delta = (target - value) / cp;
        const double next = enthalpy ? t + delta : t * std::exp(delta);
        if (std::isfinite(next) && next > 0 && inside(next)) point[c.primal_size - 1] = next;
    }
    return true;
}

} // namespace

std::vector<double> boundary_start(const CompiledSystem& c, bool speciate, const DriverLimits* limits,
    StageWork* stages, const std::vector<bool>& packed, bool correct_dense, SpinodalWorkspace* spinodal) {
    if (limits) limits->check();
    auto point = c.generic_point();
    const auto& problem = c.problem;
    const auto& model = *c.model;
    const auto& z = c.feed_composition;
    const double t = c.seed_temperature();
    const auto packing = [&](double rho, const auto& x) {
        return std::log(rho * (model.parameters().ideal_gas ? 1 : model.packing_fraction_coefficient(t, x)));
    };
    if (c.mode_count || (problem.volume_m3 && c.shape.size() == 1)) {
        const double rho = problem.spinodal ? spinodal_search(c, limits, NAN, nullptr, nullptr, spinodal).seed
            : c.mode_count ? c.mode_seed().density_guess_mol_per_m3 : c.feed_total / *problem.volume_m3;
        auto guess = z;
        write_guess(c, 0, guess, point);
        point[*c.shape[0].amount] = c.feed_total;
        point[c.shape[0].volume] = packing(rho, z);
        if (problem.pressure.free) point[c.primal_size - 1] = model.state(t, rho, z).pressure;
        if (!c.mode_count) return point;
        if (problem.temperature.free) point[c.primal_size - 2] = t;
        auto u = c.mode_seed().mode_guess;
        if (u.empty()) {
            const auto spectrum = helmholtz_spectrum(model.evaluate(t, 1 / rho, z, DerivativeOrder::Hessian), z, problem.phases[0].support);
            u.assign(spectrum.mode.data(), spectrum.mode.data() + z.size());
        }
        const double norm = std::sqrt(std::inner_product(u.begin(), u.end(), u.begin(), 0.0));
        for (std::size_t i = 0; i < z.size(); ++i) point[c.mode_offset() + i] = u[i] / norm;
        return point;
    }
    if ((c.has_caloric_condition() || problem.volume_m3) && caloric_seed(c, point, limits, stages)) return point;
    correct_dense = correct_dense && c.has_reaction && !model.parameters().ideal_gas && problem.solids.empty()
        && !problem.discovery && !c.has_caloric_condition() && !problem.volume_m3 && !problem.azeotrope
        && !problem.critical && !problem.spinodal && !problem.envelope && !problem.loading && c.shape.size() == 2 && c.pinned_count == 1;
    const auto seed = phase_start(c, point, speciate, correct_dense, limits, stages);
    if (problem.pressure.free) point[c.primal_size - 1] = seed.pressure;
    const bool split_seed = supports_split_seed(c);
    c.pin_liquid_composition(point);
    for (std::size_t p = 0; p < c.shape.size(); ++p) {
        if (limits) limits->check();
        const auto& phase = problem.phases[p];
        const auto& layout = c.shape[p];
        if (phase.packing_guess && (split_seed || (p < packed.size() && packed[p]))) {
            if (!admitted_packing_fraction(*phase.packing_guess)) throw std::invalid_argument("packing guess is outside the admitted range");
            point[layout.volume] = std::log(*phase.packing_guess);
            continue;
        }
        const auto x = chart_composition(c, p, point);
        double rho;
        if (p < seed.densities.size()) rho = seed.densities[p];
        else try {
            const auto root = solve_density(model, t, seed.pressure, x, branch_of(phase.kind), {});
            if (stages) core::retain_first(stages->first_numerical_failure, root.first_numerical_failure);
            if (x.size() == 1 && c.shape.size() > 1 && root.stable_root_count.value_or(0) < 2)
                throw DensityStructureError("boundary seed has no coexisting density roots at T = " + core::optional_number(t));
            rho = root.molar_density;
        } catch (const std::runtime_error& error) {
            std::optional<core::Convergence> first;
            auto& failure = stages ? stages->first_numerical_failure : first;
            retain_density_failure(failure, error, "boundary density");
            throw DensityStructureError("boundary seed has no density root: " + std::string(error.what()), failure);
        }
        point[layout.volume] = packing(rho, x);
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
    const auto same_intensive = [endpoint](const FreeValue& x, const FreeValue& y) {
        return x.free == y.free && (!x.free || !endpoint || (x.absent == y.absent && x.value == y.value));
    };
    if (!same_intensive(a.temperature, b.temperature)) return "temperature free/fixed declaration differs";
    if (!same_intensive(a.pressure, b.pressure)) return "pressure free/fixed declaration differs";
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

static std::optional<std::pair<std::size_t, std::size_t>> swapped_phase_labels(const CompiledSystem& c, const PhasePoint& at) {
    for (std::size_t l = 0; l < at.eta.size(); ++l)
        for (std::size_t v = 0; v < at.eta.size(); ++v)
            if (c.problem.phases[l].kind == PhaseKind::Liquid && c.problem.phases[v].kind == PhaseKind::Vapor
                && !(at.eta[l] > at.eta[v]))
                return std::pair{l, v};
    return std::nullopt;
}

const char* phase_packing_order_refusal(const CompiledSystem& c, const PhasePoint& at) {
    return swapped_phase_labels(c, at) ? "declared liquid is not more densely packed than declared vapor: swapped phase labels" : nullptr;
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
    if (const auto swapped = initial ? swapped_phase_labels(c, at) : std::nullopt) {
        const auto [l, v] = *swapped;
        return {false, false, "declared liquid " + c.problem.phases[l].name + " (packing fraction " + core::optional_number(at.eta[l])
            + ") is not more densely packed than declared vapor " + c.problem.phases[v].name + " ("
            + core::optional_number(at.eta[v]) + "): swapped phase labels", BranchFailure::PackingInversion};
    }
    for (std::size_t index = 0; index < c.shape.size(); ++index) {
        const auto p = witness && c.problem.phases[0].kind == PhaseKind::Vapor ? 1 - index : index;
        const auto& phase = c.problem.phases[p];
        const auto branch = branch_of(phase.kind);
        if (limits) limits->check();
        if (witness && core::CalculationWork::stop_at("branch-end density")) return {};
        auto x = at.composition[p];
        const double total = std::accumulate(x.begin(), x.end(), 0.0);
        for (auto& value : x) value /= total;
        const double rho = continuation_detail::chart_density(model, at, p);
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
    const auto* at = continuation_detail::published_point(c, result);
    if (at && (!one_component_two_density_eligible(c) || !at->pure.empty()))
        return density_branches_at(c, *at, anchors, initial, scope, limits);
    return density_branches_at(c, c.prepare(result.coordinates, true), anchors, initial, scope, limits);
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
    const auto evaluate = [&](const auto& point) {
        auto prepared = c.prepare(point, true);
        auto rows = c.evaluate_at(prepared).values;
        rows.back() = std::log(continuation_detail::chart_density(*c.model, prepared, v)) - lambda;
        return std::pair{std::move(prepared), std::move(rows)};
    };
    if (core::CalculationWork::stop_at("branch-end preparation") || !continuation_detail::inside_domain(c, y, false)) return {};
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
            scope.probe("branch_end_sample", {at.point[c.loading_column()], at.pressure, continuation_detail::chart_density(*c.model, at, v),
                direction[c.loading_column()], direction[c.primal_size - 1], error});
            return BubbleBranchSample{std::move(at.point), std::move(direction), lambda, witness};
        }
        const auto trial = [&](double damping, std::uint32_t, const auto& coordinates, const auto& contracts) {
            if (core::CalculationWork::stop_at("branch-end damping")) return NewtonTrial::Stop;
            auto candidate = coordinates(damping);
            if (!continuation_detail::inside_domain(c, candidate, false) || candidate == at.point) return NewtonTrial::Refused;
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
        const double from = left->log_density;
        const double delta = upper ? continuation_detail::Step{from, *upper}.half() : step;
        const double lambda = from + delta;
        if (lambda == from || (upper && lambda == *upper)) return {};
        auto predicted = shifted_coordinates(left->coordinates, left->tangent, delta);
        predicted[column] = std::clamp(predicted[column], q0, q1);
        auto right = correct_branch_density(c, std::move(predicted), v, lambda, scope);
        if (right && right->coordinates[column] < q1 && !continuation_detail::swapped_pair(c, left->coordinates, right->coordinates)) {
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
    if (const auto difference = continuation_detail::layout_difference(source, target); !difference.empty())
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
    if (core::CalculationWork::stop_at("source admission") || !continuation_detail::admit(source, admitted, {}, true, scope, nullptr)) {
        failed.message = "bubble source: " + admitted.message;
        return failed;
    }
    std::vector<double> controls(source.control_width());
    controls[2 + *component] = target.n_feed[*component] - source.n_feed[*component];
    const auto motion = continuation_detail::tangent(source, source.prepare(seed.coordinates), controls, failed.first_numerical_failure);
    bool corrected = false;
    if (!motion.empty() && !core::CalculationWork::stop_at("feed prediction")) {
        auto point = shifted_coordinates(seed.coordinates, motion, 1.0);
        if (continuation_detail::inside_domain(target, point)) {
            StageWork work;
            corrected = true;
            failed = continuation_detail::correct(target, std::move(point), nullptr, work, &seed);
            if (continuation_detail::admit(target, failed, {}, false, scope, nullptr)) {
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
    auto target_problem = target.problem;
    target_problem.phase_calculation = PhaseCalculation::Discovery;
    for (auto& phase : target_problem.phases) {
        phase.composition_guess.clear();
        phase.packing_guess.reset();
    }
    if (target_problem.pressure.free)
        target_problem.pressure = target.has_reaction ? FreeValue::variable(100 * target.seed_pressure()) : FreeValue::variable();
    auto source = target_problem;
    if (source.temperature.free) source.pressure = FreeValue::variable();
    const bool pure = one_component_two_density_eligible(target);
    const double cooling = policy::COOLING_RATIO.value;
    const std::array pure_ratios{cooling, 1 / cooling, 1.25, 1.5};
    const int samples = pure ? pure_ratios.size() : target.has_reaction ? 2 : policy::EQUILIBRIUM_RECOVERY_SOURCES.value;
    EquilibriumResult last;
    std::optional<core::Convergence> first_failure;
    const auto retain = [&] {
        core::retain_first(first_failure, last.first_numerical_failure);
        last.first_numerical_failure = first_failure;
    };
    for (int i = 0; i < samples && !limits.expired(); ++i) try {
        source.temperature = FreeValue::fixed(target.seed_temperature()
            * (pure ? pure_ratios[i] : std::pow(cooling, target.has_reaction ? i - 0.5 : i + 1)));
        last = try_solve_compiled(compile_problem(*target.model, source), {}, nullptr, &limits);
        retain();
        if (last.failure) std::rethrow_exception(last.failure);
        if (!last.success) continue;
        if (pure) {
            last = try_solve_compiled(target, last, nullptr, &limits);
            retain();
            if (last.success) return last;
            continue;
        }
        ContinuationRequest request{source, target_problem, last,
            {0.05, 1e-6, static_cast<std::size_t>(policy::EQUILIBRIUM_RECOVERY_WORK.value), 10}, {}};
        if (target_problem.temperature.free) {
            request.start_problem = target_problem;
            request.start_problem.pressure = FreeValue::fixed(*last.pressure);
            auto point = last.coordinates;
            point[target.primal_size - 1] = *last.temperature;
            auto changed = solve_equilibrium_from_coordinates(compile_problem(*target.model, request.start_problem), point, nullptr, &limits);
            double drift = changed.success ? std::max(std::abs(*changed.temperature / *last.temperature - 1),
                largest_difference(changed.mole_fractions, last.mole_fractions)) : INFINITY;
            for (std::size_t p = 0; changed.success && p < last.amounts.size(); ++p)
                drift = std::max({drift, std::abs(changed.amounts[p] - last.amounts[p]) / target.feed_total,
                    std::abs(changed.molar_densities[p] / last.molar_densities[p] - 1)});
            if (!(drift <= target_problem.solver_options.value(policy::row))) {
                last.message = "free-temperature chart correction left the source state";
                refuse(last);
                break;
            }
            request.start_result = std::move(changed);
        }
        auto traced = continuation_detail::trace_path(*target.model, request, &limits, last.molar_densities);
        core::retain_first(first_failure, traced.observations.first_numerical_failure);
        if (traced.success) {
            last = std::move(traced.states.back());
            retain();
            if (continuation_detail::admit(target, last, {}, true, scope, &limits)) {
                if (!target.has_reaction || last.convergence.stop == core::Stop::converged) {
                    last.declaration = std::make_shared<const EquilibriumProblem>(target.problem);
                    return last;
                }
                last.message = "recovery endpoint: " + core::describe(last.convergence);
            }
        } else {
            last.message = traced.message;
            if (traced.stop == ContinuationStop::budget_exhausted) limits.deny(core::WorkLimit::recovery_path);
        }
        refuse(last);
        break;
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        retain_density_failure(first_failure, error, "temperature source");
        last.message = error.what();
        refuse(last);
    }
    retain();
    if (limits.refused == core::WorkLimit::evaluations) last.message = "recovery row evaluation limit";
    else if (limits.expired()) last.message = "elapsed work budget exhausted";
    if (last.message.empty()) last.message = "no admitted temperature source";
    return last;
}

EquilibriumResult recover_from_source(const CompiledSystem& target, EquilibriumResult failed,
    const DriverLimits* allowance, std::optional<core::Convergence>* refusal) {
    if (failed.success || std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE")) return failed;
    if (target.has_reaction) {
        const auto& p = target.problem;
        if (!uses_scaled_pivoting(failed.linear_solver) || !failed.source_recovery_requested() || failed.topology_event != TopologyEvent::None || !supports_work_limit(p)
            || !p.topology_declared || p.prescribed_liquid_composition || p.solver_options.nested_solve
            || core::CalculationWork::active_limit()) return failed;
        if (allowance && failed.retry != Retry::Source) {
            // A trial refusal does not supersede a caller's exhausted work limit.
            const auto limit = solve_refusal(failed).limit;
            if (limit != core::WorkLimit::none && (limit != core::WorkLimit::attempt_iterations
                || allowance->attempt_iterations != policy::EQUILIBRIUM_MAX_ITERATIONS.value)) return failed;
        }
    } else if (!one_component_two_density_eligible(target)) return failed;
    auto own = DriverLimits::recovery_allowance(std::chrono::steady_clock::time_point::max(), policy::EQUILIBRIUM_RECOVERY_WORK.value);
    const auto& work = allowance ? *allowance : own;
    auto recovered = recover_from_source(target, work);
    if (refusal && !recovered.success && work.refused != core::WorkLimit::none)
        *refusal = core::refusal(recovered.message, work.refused);
    core::retain_first(failed.first_numerical_failure, recovered.first_numerical_failure);
    recovered.first_numerical_failure = failed.first_numerical_failure;
    failed.iterations += work.consumed; failed.evaluations += work.evaluations; failed.hessian_calls += work.hessian_calls;
    if (!recovered.success) { failed.message += "; recovery: " + recovered.message; return failed; }
    recovered.message += "; recovered after: " + failed.message;
    recovered.rejected_reduction = failed.rejected_reduction;
    recovered.iterations = failed.iterations; recovered.evaluations = failed.evaluations; recovered.hessian_calls = failed.hessian_calls;
    return recovered;
}


namespace {
bool usable(const NumericalEstimate& e) {
    return e.available && e.resolved && std::isfinite(e.absolute) && e.absolute >= 0;
}
}

void compare_loading_candidates(SaturationSearch& out, ComparisonEligibility eligibility) {
    for (std::size_t i = 0; i < out.candidates.size(); ++i) {
        const auto& node = out.candidates[i];
        if (!node.admitted) continue;
        std::vector<bool> duplicate(i);
        for (std::size_t j = 0; j < i; ++j) {
            const auto& other = out.candidates[j];
            if (!other.admitted) continue;
            const auto& a = node.operands;
            const auto& b = other.operands;
            bool unresolved = !eligibility.valid() || a.empty() || a.size() != b.size(), distinct = false;
            auto& comparison = out.comparisons.emplace_back(SaturationComparison{i, j, {}, {}});
            for (std::size_t k = 0; k < std::min(a.size(), b.size()); ++k) {
                auto e = eligibility;
                const auto valid = [](const auto& x) { return usable(x) && std::isfinite(x.chart) && x.chart >= 0; };
                e.admission_a &= valid(a[k].error) && a[k].quantity == b[k].quantity;
                e.admission_b &= valid(b[k].error);
                auto c = compare_equilibrium_quantity(a[k].quantity, a[k].value, b[k].value, 0,
                    a[k].error, b[k].error, e, ComparisonMode::EstimatedError);
                if (c.judgment == "failed") {
                    if (e.valid() && (c.cause == "outside_estimates" || c.cause == "ordinary_achievable")) distinct = true;
                    else unresolved = true;
                }
                comparison.operands.push_back(std::move(c));
            }
            duplicate[j] = !unresolved && !distinct;
            comparison.identity = unresolved ? "unresolved" : distinct ? "distinct" : "duplicate";
        }
        std::vector<std::size_t>* group = nullptr;
        bool ambiguous = false;
        for (auto& g : out.groups) {
            const auto count = static_cast<std::size_t>(std::count_if(g.begin(), g.end(), [&](auto j) { return duplicate[j]; }));
            if (!count) continue;
            if (count != g.size() || group) out.causes.push_back("root_comparison_unresolved");
            ambiguous |= group != nullptr;
            group = &g;
        }
        if (!group) out.groups.push_back({i});
        else if (!ambiguous) group->push_back(i);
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

SaturationSearch search_loading(const HelmholtzModel& model, EquilibriumProblem problem, const AffineLoading& affine,
    const std::vector<double>& grid, const DriverLimits* supplied, std::chrono::steady_clock::time_point deadline,
    std::optional<double> loading_cap, const SaturationSearch* earlier) {
    if (grid.size() < 2 || grid.front() != affine.lower || grid.back() != affine.upper)
        throw std::invalid_argument("saturation grid must include both declared bounds");
    if (!all_numeric(grid) || grid.front() <= 0 || std::adjacent_find(grid.begin(), grid.end(), std::greater_equal<>()) != grid.end())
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
    const auto refuse = [&](std::string cause, core::Convergence record) {
        work.retain_denial(record);
        retain_limit(out.refusal_convergence, record);
        out.refused_operation = record.limit != core::WorkLimit::none && record.limit == work.refused
            ? RefusedOperation::loading_search : operation;
        if (out.refused_operation == RefusedOperation::loading_search && cause != "budget_exhausted")
            out.causes.push_back("budget_exhausted");
        out.causes.push_back(std::move(cause));
        out.causes.push_back("unexamined_gap");
    };
    const auto compile = [&](double alpha, std::optional<AffineLoading> loading = {}) {
        problem.feed.kind = FeedKind::Amounts;
        problem.feed.values = shifted_coordinates(affine.initial, affine.direction, alpha);
        problem.loading = std::move(loading);
        return compile_problem(model, problem);
    };
    const auto prior = [&](std::size_t i) -> const EquilibriumResult* {
        if (earlier && i < earlier->nodes.size() && earlier->nodes[i].state.has_state()) return &earlier->nodes[i].state;
        return nullptr;
    };
    if (earlier) {
        const auto& old = earlier->declaration;
        if (!core::bitwise_equal(earlier->grid, grid) || earlier->loading_cap != loading_cap
            || !core::bitwise_equal(old.initial, affine.initial) || !core::bitwise_equal(old.direction, affine.direction)
            || !core::bitwise_equal(old.lower, affine.lower) || !core::bitwise_equal(old.upper, affine.upper)
            || !core::bitwise_equal(old.pressure, affine.pressure)) throw std::invalid_argument("start: loading search declaration differs");
        for (std::size_t i = 0; i < std::min(earlier->nodes.size(), grid.size()); ++i) if (const auto* state = prior(i))
            if (const auto cause = start_difference(*state, compile(grid[i])); !cause.empty())
                throw std::invalid_argument("start: loading node " + std::to_string(i) + ": " + cause);
    }
    const auto solve = [&](const CompiledSystem& c, const std::optional<EquilibriumResult>& start) {
        if (work.attempt_cap && work.attempts >= work.attempt_cap) work.exhausted = work.deny(core::WorkLimit::attempts);
        work.check();
        auto state = try_solve_compiled(c, start, nullptr, &work);
        core::retain_first(out.first_numerical_failure, state.first_numerical_failure);
        return state;
    };
    SolvedStateActionDirection direction;
    direction.feed_amounts_mol = affine.direction;
    direction.active_parameters.resize(model.active_parameters().size());
    const auto sample = [&](std::size_t i) {
        work.check();
        const double alpha = grid[i];
        auto& node = out.nodes.emplace_back();
        node.loading = alpha;
        const auto c = compile(alpha);
        const auto* warm = prior(i);
        const auto* center = warm ? warm : i ? &out.nodes[i - 1].state : nullptr;
        std::optional<EquilibriumResult> start;
        if (center) {
            start = *center;
            start->multipliers.clear();
        }
        node.prior_start = warm ? "earlier_prediction" : "not_supplied";
        operation = RefusedOperation::search_node_solve;
        auto attempts = work.attempts;
        node.state = solve(c, start);
        node.driver_attempts = work.attempts - attempts;
        if (!node.state.success && loading_cap && start && !work.expired()) {
            out.rejected_starts.push_back(std::move(node));
            node = {};
            node.loading = alpha;
            attempts = work.attempts;
            node.state = solve(c, {});
            node.driver_attempts = work.attempts - attempts;
            node.prior_start = warm ? "cold_after_refused_earlier_prediction" : "cold_after_refused_continuation";
        }
        if (!node.state.success || !node.state.has_state()) {
            refuse("loading " + core::optional_number(alpha) + ": " + node.state.message, solve_refusal(node.state));
            return false;
        }
        node.mismatch = *node.state.pressure - affine.pressure;
        operation = RefusedOperation::search_node_action;
        const auto action_start = std::chrono::steady_clock::now();
        const auto actions = solved_state_first_actions(c, node.state, {{SolvedStateObservableKind::Pressure}}, {direction});
        node.action_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - action_start).count();
        if (!actions.empty()) node.action_diagnostics = std::make_shared<SolvedStateActionDiagnostics>(actions[0].diagnostics);
        const auto* action = actions.empty() || actions[0].results.empty() ? nullptr : &actions[0].results[0];
        if (!action || !action->action || action->status != SolvedStateActionStatus::Available) {
            node.action_cause = action ? action->diagnostic_message.value_or(solved_state_status_name(action->status)) : "action_unavailable";
            refuse(node.action_cause, action && action->refusal ? *action->refusal : core::refusal(node.action_cause));
            return false;
        }
        node.slope = *action->action;
        operation = RefusedOperation::search_node_estimate;
        const auto estimate_start = std::chrono::steady_clock::now();
        node.estimates = equilibrium_numerical_estimates(c, node.state, node.state.prepared_endpoint.get(), false, false, {}, true);
        auto bounded = affine;
        bounded.seed = alpha;
        bounded.pressure = *node.state.pressure;
        const auto augmented = compile(alpha, bounded);
        auto mapped = node.state;
        mapped.coordinates.insert(mapped.coordinates.begin() + augmented.loading_column(), alpha);
        mapped.declaration = std::make_shared<EquilibriumProblem>(augmented.problem);
        mapped.prepared_endpoint.reset();
        mapped.numerical_estimates.reset();
        node.local_estimates = equilibrium_numerical_estimates(augmented, mapped, nullptr, false, false, {}, true);
        node.estimates.loading = node.local_estimates.loading;
        node.estimate_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - estimate_start).count();
        if (usable(node.estimates.loading) && usable(node.estimates.pressure)) return true;
        const auto& cause = usable(node.estimates.loading) ? node.estimates.cause : node.local_estimates.cause;
        refuse(cause, core::refusal(cause));
        return false;
    };
    const auto cross = [&](auto event) {
        auto bounded = affine;
        bounded.lower = grid[event[0]];
        bounded.upper = grid[event[1]];
        bounded.seed = (bounded.lower + bounded.upper) / 2;
        auto start = event[0];
        for (auto i = event[0]; i <= event[1] && i < out.nodes.size(); ++i)
            if (loading_pressure_event(out.nodes[i])) {
                bounded.seed = grid[i];
                start = i;
            }
        const auto c = compile(bounded.seed, bounded);
        operation = RefusedOperation::search_candidate_solve;
        auto& candidate = out.candidates.emplace_back();
        auto& state = candidate.state;
        state = solve(c, out.nodes[start].state);
        if (!state.success || !state.has_state()) {
            refuse(state.message, solve_refusal(state));
            return;
        }
        operation = RefusedOperation::search_candidate_estimate;
        const auto e = equilibrium_numerical_estimates(c, state);
        state.numerical_estimates = e;
        if (!usable(e.loading) || e.densities.size() != state.phase_count || e.composition.size() != state.mole_fractions.size()) {
            refuse(e.cause, core::refusal(e.cause));
            return;
        }
        candidate.admitted = true;
        const auto append = [&](double value, const NumericalEstimate& error, Quantity quantity = Quantity::Linear) {
            candidate.operands.push_back({quantity, value, error});
            candidate.admitted &= usable(error);
        };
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
        const double residual = std::max(c.classified_residual_norm(state.coordinates), std::abs(*state.pressure / affine.pressure - 1));
        if (alpha >= bounded.lower && alpha <= bounded.upper && residual <= policy::EQUILIBRIUM_ROW_RESIDUAL.value) return;
        operation = RefusedOperation::search_candidate_admission;
        auto record = core::refusal("central_residual_refused");
        record.residual = residual;
        core::stopping_criterion(record, c.problem.solver_options, policy::row);
        refuse(record.cause, record);
        candidate.admitted = false;
    };
    try {
        for (std::size_t i = 0; i < grid.size() && sample(i); ++i) {
            const auto& node = out.nodes[i];
            if (loading_pressure_event(node)) out.events.push_back({i ? i - 1 : i, std::min(i + 1, grid.size() - 1)});
            else if (i && !loading_pressure_event(out.nodes[i - 1]) && sign(node.mismatch) != sign(out.nodes[i - 1].mismatch)) {
                ++out.brackets;
                out.events.push_back({i - 1, i});
            }
            if (loading_cap && (node.loading >= *loading_cap || !out.events.empty())) break;
        }
        if (out.causes.empty()) for (auto event : out.events) cross(event);
        out.complete = out.candidates.size() == out.events.size()
            && std::find(out.causes.begin(), out.causes.end(), "unexamined_gap") == out.causes.end();
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(out.first_numerical_failure, error, "saturation search");
        if (const auto* record = dynamic_cast<const core::ConvergenceFailure*>(&error))
            refuse(error.what(), record->record);
        else refuse(error.what(), core::refusal(error.what()));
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
