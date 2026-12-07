#include "equilibrium/gibbs_minimizer.hpp"
#include "equilibrium/stoichiometry.hpp"
#include "contributions/helmholtz.hpp"

#include "core/trace.hpp"

#include "core/numerical_policy.hpp"
#include "core/physical_constants.hpp"
#include "core/x87_precision.hpp"

#include <IpLibraryLoader.hpp>
#include <IpLinearSolvers.h>

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <cstring>
#include <exception>
#include <limits>
#include <memory>
#include <string>

// Instantiated once in equilibrium/singular_value_decompositions.cpp.
extern template class Eigen::JacobiSVD<Eigen::MatrixXd>;
extern template class Eigen::JacobiSVD<Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>;

namespace epcsaft::equilibrium {
namespace { constexpr double bound_infinity = 1.0e19; }

HelmholtzSpectrum helmholtz_spectrum(const HelmholtzDerivatives& derivative,
    const std::vector<double>& x, const std::vector<std::size_t>& support, const std::vector<double>& normalization) {
    const auto& z = normalization.empty() ? x : normalization;
    const auto c = static_cast<Eigen::Index>(support.size());
    const auto width = derivative.gradient.size();
    HelmholtzSpectrum out;
    out.matrix.resize(c, c);
    for (Eigen::Index a = 0; a < c; ++a)
        for (Eigen::Index b = 0; b < c; ++b)
            out.matrix(a, b) = std::sqrt(z[support[a]] * z[support[b]])
                * derivative.hessian[(2 + support[a]) * width + 2 + support[b]] + (a == b ? z[support[a]] / x[support[a]] : 0.0);
    if (!out.matrix.allFinite()) throw std::domain_error("nonfinite Helmholtz amount Hessian");
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen(out.matrix);
    if (eigen.info() != Eigen::Success) throw std::domain_error("Helmholtz eigensolve failed");
    out.values = eigen.eigenvalues(); out.mode = eigen.eigenvectors().col(0);
    out.band = (out.matrix * out.mode - out.values(0) * out.mode).norm()
        + static_cast<double>(c) * std::numeric_limits<double>::epsilon() * out.matrix.norm();
    return out;
}

namespace {

// EqID reduced_hessian_stability on the balance nullspace. `minimum` is the smallest eigenvalue in the solved
// chart. The decision reads the congruent equilibration D = diag(S)^-1/2, S = |objective| + |weighted constraint|
// curvature, whose inertia is the same, against the rounding band eps (n ||DSD|| + 2 kappa(AD) ||DHD||)
// (ALG-EQUILIBRIUM, #159): trace log-chart directions have curvature far below eps ||H||.
struct Curvature final { double minimum = 0.0, equilibrated = 1.0, band = 0.0, scale = 0.0; };

Curvature reduced_curvature_at(const CompiledSystem& compiled, const PhasePoint& at, const std::vector<double>& multipliers,
    std::vector<double>& jacobian) {
    if ((compiled.feasibility_cell() && !compiled.problem.volume_m3) || at.point.empty()) return {};
    if (jacobian.empty()) jacobian = compiled.jacobian_at(at);
    auto prepared = at;
    prepared.point.resize(compiled.primal_size);
    using Dense = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    const auto width = static_cast<Eigen::Index>(prepared.point.size());
    const auto n = width - compiled.problem.volume_m3.has_value();
    const auto stride = static_cast<Eigen::Index>(jacobian.size() / compiled.rows.size());
    const auto stays = [&](const Row& row) {
        return !stationarity_row(row.kind) || (row.kind == RowKind::SolidAffinity && !compiled.solids[row.index].present);
    };
    Eigen::MatrixXd constraints(std::count_if(compiled.rows.begin(), compiled.rows.end(), stays), n);
    Eigen::Index kept = 0;
    for (std::size_t row = 0; row < compiled.rows.size(); ++row)
        if (stays(compiled.rows[row]))
            constraints.row(kept++) = Eigen::Map<const Dense>(jacobian.data() + row * stride, 1, stride).leftCols(n);
    std::vector<double> entropy_magnitude;
    const Eigen::MatrixXd objective = Eigen::Map<const Dense>((compiled.problem.internal_energy_j ? compiled.entropy_hessian_at(prepared, &entropy_magnitude) : compiled.hessian_at(prepared, {}, compiled.problem.volume_m3.has_value())).data(), width, width).topLeftCorner(n, n);
    Eigen::MatrixXd weighted = Eigen::MatrixXd::Zero(n, n);
    if (!compiled.problem.internal_energy_j) weighted = Eigen::Map<const Dense>(
        compiled.constraint_hessian_at(prepared, multipliers, compiled.problem.volume_m3.has_value()).data(), width, width).topLeftCorner(n, n);
    const Eigen::MatrixXd hessian = objective + weighted;
    const auto reduce = [n](const Eigen::MatrixXd& h, const Eigen::MatrixXd& a) -> std::pair<double, double> {
        const auto svd = a.jacobiSvd(Eigen::ComputeFullV);
        const Eigen::Index rank = svd.rank();
        if (rank >= n) return {1.0, 1.0};
        const Eigen::MatrixXd z = svd.matrixV().rightCols(n - rank);
        const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen(z.transpose() * h * z, Eigen::EigenvaluesOnly);
        return {eigen.info() == Eigen::Success ? eigen.eigenvalues()(0) : std::numeric_limits<double>::quiet_NaN(),
                rank > 0 ? svd.singularValues()(0) / svd.singularValues()(rank - 1) : 1.0};
    };
    Eigen::MatrixXd magnitude = objective.cwiseAbs() + weighted.cwiseAbs();
    if (!entropy_magnitude.empty()) magnitude = Eigen::Map<const Dense>(entropy_magnitude.data(), width, width).topLeftCorner(n,n);
    Eigen::VectorXd d = magnitude.diagonal().unaryExpr([](double s) { return s > 0.0 ? 1.0 / std::sqrt(s) : 1.0; });
    const Eigen::MatrixXd scaled = d.asDiagonal() * hessian * d.asDiagonal();
    const auto [equilibrated, kappa] = reduce(scaled, constraints * d.asDiagonal());
    const double dsd = (d.asDiagonal() * magnitude * d.asDiagonal()).norm(), rounding = static_cast<double>(n) * dsd;
    return {reduce(hessian, constraints).first, equilibrated,
            std::numeric_limits<double>::epsilon() * (rounding + 2.0 * kappa * scaled.norm()), dsd};
}

// Extensive-objective constraint weights from the row multipliers of `point`: a material row (B n - b)/N_feed
// carries -N_feed lambda_j, a charge row sum z x carries -n_p phi_p (zero when `moiety_only`), and a free-amount
// phase's normalization row is zero because the objective and material rows obey joint extensive homogeneity in
// amount, composition and volume, together with stationarity in the free amount.
std::vector<double> constraint_weights(const CompiledSystem& compiled, const PhasePoint& at, const std::vector<double>& point,
    bool moiety_only) {
    std::vector<double> out;
    std::size_t electro = 0;
    const auto multiplier = point.begin() + static_cast<std::ptrdiff_t>(compiled.primal_size);
    for (const auto& row : compiled.rows) {
        if (stationarity_row(row.kind)) continue;
        out.push_back(row.kind == RowKind::Moiety ? -compiled.feed_total * multiplier[row.index] : 0.0);
        if (row.kind != RowKind::Electro || moiety_only) continue;
        const auto& free = at.shape[row.phase].amount;
        out.back() = -(free ? point[*free] : at.amount[row.phase]) * multiplier[compiled.rank + electro++];
    }
    return out;
}

// The polish's coordinate scale: a free phase amount, a free temperature and a free pressure by their own values.
template <typename Base>
auto coordinate_scale(const CompiledSystem& compiled, const PhasePointValues<Base>& at, Eigen::Index width) {
    auto scale = Eigen::Matrix<Base, Eigen::Dynamic, 1>::Ones(width).eval();
    for (std::size_t p = 0; p < at.shape.size(); ++p)
        if (at.shape[p].amount && at.amount[p] > 0.0) scale(static_cast<Eigen::Index>(*at.shape[p].amount)) = at.amount[p];
    auto intensive = static_cast<Eigen::Index>(compiled.primal_size - compiled.free_intensive_count);
    if (compiled.problem.temperature.free) scale(intensive++) = at.temperature;
    if (compiled.problem.pressure.free) scale(intensive) = at.pressure;
    return scale;
}

// Local phase stability (ALG-EQUILIBRIUM, #352) of a neutral nonreacting liquid/vapor pair with an incipient
// zero-amount phase: every phase's M = D Q D, Q = F_nn at unit amount as in EqID critical_equations, D = diag
// sqrt(x) on its support, may hold no resolved negative eigenvalue, lambda < -(||M v - lambda v|| + C eps ||M||_F).
// Returns the refusal, empty when admitted or outside that domain.
std::string local_phase_instability(const CompiledSystem& compiled, const PhasePoint& prepared, Candidate& disposition) {
    const auto& phases = compiled.problem.phases;
    if (compiled.has_ions || compiled.has_reaction || (!compiled.problem.volume_m3 && (phases.size() != 2 || phases[0].kind == phases[1].kind
        || std::none_of(phases.begin(), phases.end(), [](const PhaseSpec& phase) { return phase.is_zero_pinned(); })))) return {};
    for (std::size_t phase = 0; phase < phases.size(); ++phase) {
        const auto& support = phases[phase].support;
        const auto& x = prepared.composition[phase];
        HelmholtzSpectrum spectrum;
        try { spectrum = helmholtz_spectrum(prepared.derivative[phase], x, support); }
        catch (const std::exception& error) { rethrow_driver_defect(error); return "phase " + phases[phase].name + " spectrum unavailable: " + error.what(); }
        const double lowest = spectrum.values(0), band = spectrum.band;
        if (lowest < -band) { disposition = Candidate::Unstable; return "local phase instability: phase " + phases[phase].name + " has lowest eigenvalue " + core::optional_number(lowest)
            + " below the rounding band -" + core::optional_number(band); }
    }
    return {};
}

bool valid_previous_phase(
    const EquilibriumResult& start, std::size_t phase, std::size_t components
) {
    if (!start.success || phase >= start.phase_count
        || start.mole_fractions.size() != start.phase_count * components
        || start.molar_densities.size() != start.phase_count) return false;
    if (!(std::isfinite(start.molar_densities[phase])
          && start.molar_densities[phase] > 0.0)) return false;
    for (std::size_t species = 0; species < components; ++species) {
        const double value = start.mole_fractions[phase * components + species];
        if (!std::isfinite(value) || value < 0.0) return false;
    }
    return true;
}

void copy_previous_phase(
    const CompiledSystem& compiled, const EquilibriumResult& start,
    std::size_t phase, std::vector<double>& point) {
    const auto& spec = compiled.problem.phases[phase];
    const auto& layout = compiled.shape[phase];
    const auto nc = compiled.component_count();
    const auto first = start.mole_fractions.begin() + phase * nc;
    const std::vector<double> composition(first, first + nc);
    for (std::size_t i = 0; i < spec.support.size(); ++i) point[layout.x[i]] = std::log(composition[spec.support[i]]);
    if (layout.amount && start.amounts.size() == start.phase_count && std::isfinite(start.amounts[phase]) && start.amounts[phase] > 0.0)
        point[*layout.amount] = start.amounts[phase];
    double density = start.molar_densities[phase];
    if (spec.amount.kind == AmountKind::Pinned && start.temperature && start.pressure) {
        const auto branch = branch_of(spec.kind);
        density = solve_density(*compiled.model, *start.temperature, *start.pressure,
                                composition, branch, std::nullopt).molar_density;
    }
    point[layout.volume] = std::log((compiled.model->parameters().ideal_gas ? 1.0 : compiled.model->packing_fraction_coefficient(
        start.temperature.value_or(compiled.problem.temperature.value),
        composition)) * density);
}

std::vector<double> start_point(
    const CompiledSystem& compiled, const EquilibriumResult& start,
    std::vector<double> point
) {
    const std::size_t components = compiled.model->parameters().component_count();
    if (start.phase_count != compiled.problem.phases.size()) return point;
    if (compiled.problem.prescribed_liquid_composition) {
        compiled.pin_liquid_composition(point);
        const auto components = compiled.component_count();
        const std::vector<double> b(start.mole_fractions.begin() + components, start.mole_fractions.end());
        const auto& support = compiled.problem.phases[1].support;
        for (std::size_t i = 0; i < support.size(); ++i) point[compiled.shape[1].x[i]] = std::log(b[support[i]]);
        for (std::size_t p = 0; p < 2; ++p) {
            const auto& x = p == 0 ? *compiled.problem.prescribed_liquid_composition : b;
            point[compiled.shape[p].volume] = std::log(compiled.model->packing_fraction_coefficient(compiled.seed_temperature(), x)
                * start.molar_densities[p]);
        }
        point[compiled.primal_size - 1] = *start.pressure;
        if (start.multipliers.size() == compiled.rank + 1)
            std::copy(start.multipliers.begin(), start.multipliers.end(), point.begin() + compiled.primal_size);
        return point;
    }
    for (std::size_t phase = 0; phase < start.phase_count; ++phase)
        if (valid_previous_phase(start, phase, components)) copy_previous_phase(compiled, start, phase, point);
    std::size_t intensive = compiled.primal_size - compiled.free_intensive_count;
    if (compiled.problem.temperature.free && start.temperature) point[intensive++] = *start.temperature;
    if (compiled.problem.pressure.free && start.pressure) point[intensive++] = *start.pressure;
    if (compiled.feasibility_cell() && start.multipliers.size() == compiled.rank + compiled.charge_row_count) {
        std::copy(start.multipliers.begin(), start.multipliers.end(), point.begin() + compiled.primal_size);
    }
    return point;
}

bool usable_start(const CompiledSystem& compiled, const EquilibriumResult& start) {
    if (compiled.problem.prescribed_liquid_composition) {
        if (!start.has_state() || start.model_identity != compiled.model->identity() || !start.declaration
            || !start.declaration->prescribed_liquid_composition || start.declaration->phases.size() != 2
            || !start.amounts.empty() || !(*start.pressure > 0) || !std::isfinite(*start.pressure)) return false;
        for (std::size_t p = 0; p < 2; ++p) {
            if (start.declaration->phases[p].support != compiled.problem.phases[p].support
                || !valid_previous_phase(start, p, compiled.component_count())) return false;
            for (auto i : compiled.problem.phases[p].support)
                if (!(start.mole_fractions[p * compiled.component_count() + i] > 0)) return false;
        }
        return all_numeric(start.multipliers);
    }
    if (!supports_split_seed(compiled) || !start.success
        || start.phase_count != compiled.problem.phases.size()
        || start.amounts.size() != start.phase_count) return false;
    const std::size_t components = compiled.model->parameters().component_count();
    for (std::size_t phase = 0; phase < start.phase_count; ++phase) {
        if (!valid_previous_phase(start, phase, components)
            || !(std::isfinite(start.amounts[phase]) && start.amounts[phase] > 0.0)) return false;
        std::vector<double> composition(components);
        for (std::size_t i = 0; i < components; ++i) {
            composition[i] = start.mole_fractions[phase * components + i];
            if (!(composition[i] > 0.0)) return false;
        }
        const double packing = compiled.model->packing_fraction_coefficient(
            start.temperature.value_or(compiled.problem.temperature.value),
            composition) * start.molar_densities[phase];
        if (!admitted_packing_fraction(packing)) return false;
    }
    return true;
}

}  // namespace

void require_solution_shape(
    const EquilibriumResult& result, std::size_t phases, std::size_t components
) {
    const auto nonnegative = [](double value) { return std::isfinite(value) && value >= 0.0; };
    if (!std::all_of(result.amounts.begin(), result.amounts.end(), nonnegative))
        throw std::runtime_error("equilibrium result has invalid amount");
    if (!std::all_of(result.molar_densities.begin(), result.molar_densities.end(),
        [](double density) { return std::isfinite(density) && density > 0.0; }))
        throw std::runtime_error("equilibrium result has invalid density");
    if (!std::all_of(result.mole_fractions.begin(), result.mole_fractions.end(), nonnegative))
        throw std::runtime_error("equilibrium result has invalid composition");
    for (std::size_t phase = 0; phase < phases; ++phase) {
        const auto first = result.mole_fractions.begin() + phase * components;
        if (std::abs(std::accumulate(first, first + components, 0.0) - 1.0) > policy::COMPOSITION_SUM_TOLERANCE.value)
            throw std::runtime_error("equilibrium result is not normalized");
    }
}

double largest_difference(const std::vector<double>& left, const std::vector<double>& right) {
    if (left.size() != right.size()) return INFINITY;
    double result = 0.0;
    for (std::size_t i = 0; i < left.size(); ++i) result = std::max(result, std::abs(left[i] - right[i]));
    return result;
}

static void clear_state(EquilibriumResult& result) {
    result.phase_pressures.clear();
    result.optimizer_state.reset();
    result.prepared_endpoint.reset();
    result.temperature.reset();
    result.pressure.reset();
    result.electric_potential_difference_v.reset();
    result.amounts.clear();
    result.mole_fractions.clear();
    result.molar_densities.clear();
    result.packing_fractions.clear();
    result.multipliers.clear();
    result.constraint_multipliers.clear();
    result.coordinates.clear();
    result.solid_amounts.clear();
    result.solid_affinity_decades.clear();
}

void refuse(EquilibriumResult& result, Candidate as) {
    result.candidate = as;
    result.success = false;
    result.failure = nullptr;
    clear_state(result);
}

std::vector<double> add_multipliers(
    const CompiledSystem& compiled, const std::vector<double>& point, EquilibriumResult* observations,
    const PhasePoint* cached_prepared, const PointEvaluation* cached_rows
) {
    if (point.size() != compiled.primal_size) return point;
    const std::size_t width = compiled.rank + compiled.charge_row_count;
    std::vector<double> result = point;
    result.resize(point.size() + width, 0.0);
    if (width == 0) return result;
    // Recover the balance and charge multipliers by the KKT-weighted least squares of the
    // chemical rows: the free-amount minimizer's stationarity conditions carry the weights
    // N_p x_i / N_feed, so the weighted fit is the one whose classified residual is minimal.
    const auto recomputed = cached_prepared ? PhasePoint{} : compiled.prepare(result, true, observations ? &observations->first_numerical_failure : nullptr);
    const auto& prepared = cached_prepared ? *cached_prepared : recomputed;
    const auto recomputed_rows = cached_rows ? PointEvaluation{} : compiled.evaluate_at(prepared);
    const auto& values = cached_rows ? cached_rows->values : recomputed_rows.values;
    const auto chemical = [](const Row& row) { return row.kind == RowKind::Chemical; };
    const auto count = std::count_if(compiled.rows.begin(), compiled.rows.end(), chemical);
    Eigen::MatrixXd matrix(count, width);
    Eigen::VectorXd rhs(count);
    const auto& z = compiled.model->parameters().charge_number;
    Eigen::Index row = 0;
    for (std::size_t i = 0; i < compiled.rows.size(); ++i) {
        const auto& item = compiled.rows[i];
        if (!chemical(item)) continue;
        const double weight = prepared.amount[item.phase] * prepared.composition[item.phase][item.index] / compiled.feed_total;
        rhs(row) = weight * values[i];
        for (std::size_t column = 0; column < compiled.rank; ++column)
            matrix(row, column) = weight * compiled.B[column][item.index];
        for (std::size_t column = 0; column < compiled.charge_row_count; ++column)
            matrix(row, compiled.rank + column) = weight * z[item.index] * (compiled.charge_row[item.phase] == column ? 1.0 : 0.0);
        ++row;
    }
    const auto factor = matrix.colPivHouseholderQr();
    if (observations) core::retain_rank(observations->rank_records, factor, "weighted_multiplier_lift");
    Eigen::Map<Eigen::VectorXd>(result.data() + point.size(), width) = factor.solve(rhs);
    return result;
}

// TNLP endpoint before polish; duals use the normalized objective and feed-relative amounts.
struct OptimizerState final {
    core::ModelToken model;
    EquilibriumProblem declaration;
    std::vector<std::vector<double>> basis;
    std::vector<double> identity, point, lambda, lower, upper;
};

namespace {
EquilibriumProblem optimizer_declaration(EquilibriumProblem p) {
    p.temperature.value = p.pressure.value = 1.0;
    p.temperature.absent = p.pressure.absent = false;
    p.feed.solvent_mass_kg = 1.0;
    for (auto& phase : p.phases) if (phase.is_pinned()) phase.amount.fraction = phase.is_zero_pinned() ? 0.0 : 1.0;
    std::fill(p.standard_gibbs_j_per_mol.begin(), p.standard_gibbs_j_per_mol.end(), 0.0);
    for (auto& r : p.reactions) {
        if (r.equilibrium_constant) r.equilibrium_constant = 1.0;
        if (r.affinity_j_per_mol) r.affinity_j_per_mol = 0.0;
        if (r.correlation) r.correlation->a = r.correlation->b = r.correlation->c = r.correlation->d = 0.0;
    }
    return p;
}

}

GibbsMinimizer::~GibbsMinimizer() = default;

bool GibbsMinimizer::initialize_warm(const OptimizerState& state, double cap, bool predicted) {
    const auto refuse = [&](const char* cause) { if (scope_) scope_->probe("warm_ineligible", {}, 0, cause); return false; };
    if (compiled_.ideal) return refuse("ideal previous-result starts unsupported");
    if (!(cap > 0.0)) return refuse("explicit options file or nonpositive effective multiplier cap");
    if (state.identity != compiled_.optimizer_identity() || state.basis != compiled_.B
        || !declaration_difference(state.declaration, optimizer_declaration(compiled_.problem)).empty()) return refuse("layout changed");
    const auto n = chart_.size(), m = constraint_rows_.size();
    if (state.point.size() != n || state.lower.size() != n || state.upper.size() != n || state.lambda.size() != m)
        return refuse("tuple shape");
    auto chart = chart_;
    auto start = predicted ? std::vector<double>(start_.begin(), start_.begin() + n) : state.point;
    if (!predicted && !compiled_.feasibility_cell()) for (auto i : amount_columns_)
        chart[i] = std::max(start[i], policy::PHASE_DISAPPEARANCE_AMOUNT.value * compiled_.feed_total);
    std::vector<double> lower(n), upper(n), gl(m), gu(m);
    if (!get_bounds_info(n, lower.data(), upper.data(), m, gl.data(), gu.data())) return refuse("bounds unavailable");
    const double a = 1.0 / compiled_.feed_total, push = policy::EQUILIBRIUM_WARM_PUSH.value;
    double minimum = INFINITY, maximum = 0.0, sum = 0.0, products = 0.0;
    warm_lower_.assign(n, 0.0); warm_upper_.assign(n, 0.0); warm_lambda_.resize(m);
    for (std::size_t j = 0; j < m; ++j) {
        warm_lambda_[j] = state.lambda[j] / a;
        if (!std::isfinite(warm_lambda_[j]) || std::abs(state.lambda[j]) > cap) return refuse("equality multiplier cap or nonfinite");
    }
    for (std::size_t i = 0; i < n; ++i) {
        double y = start[i] / chart[i];
        const bool lo = lower[i] > -bound_infinity, hi = upper[i] < bound_infinity;
        const double width = hi && lo ? upper[i] - lower[i] : INFINITY;
        if (!(width > 0.0)) return refuse("fixed bound");
        if (lo) y = std::max(y, lower[i] + std::min(push * std::max(1.0, std::abs(lower[i])), push * width));
        if (hi) y = std::min(y, upper[i] - std::min(push * std::max(1.0, std::abs(upper[i])), push * width));
        if (!std::isfinite(y) || (lo && !(y > lower[i])) || (hi && !(y < upper[i]))) return refuse("unrepresentable interior");
        const double unit = std::find(amount_columns_.begin(), amount_columns_.end(), i) != amount_columns_.end() ? compiled_.feed_total : 1.0;
        for (int side = 0; side < 2; ++side) {
            if (!(side == 0 ? lo : hi)) continue;
            const double slack = side == 0 ? y - lower[i] : upper[i] - y;
            double z = (side == 0 ? state.lower[i] : state.upper[i]) * chart[i] / unit;
            if (!(z >= 0.0) || !std::isfinite(z)) return refuse("invalid bound multiplier");
            z = std::max(z, push);
            const double product = z * slack;
            if (!std::isfinite(product) || z > cap) return refuse("bound multiplier cap or nonfinite product");
            (side == 0 ? warm_lower_[i] : warm_upper_[i]) = z / a;
            minimum = std::min(minimum, product); maximum = std::max(maximum, product); sum += product; ++products;
        }
        start[i] = y * chart[i];
    }
    std::copy(start.begin(), start.end(), start_.begin());
    chart_ = std::move(chart);
    warm_ = true;
    if (scope_) scope_->probe("warm_initialized", {minimum, products ? sum / products : 0.0, maximum});
    return true;
}

GibbsMinimizer::GibbsMinimizer(
    const CompiledSystem& compiled, std::vector<double> start, core::Scope* scope, const DriverLimits* limits,
    bool physical_amounts, std::optional<std::pair<std::size_t, double>> log_packing_lower_bound
)
    : compiled_(compiled), start_(std::move(start)), scope_(scope), limits_(limits), log_packing_lower_bound_(log_packing_lower_bound) {
    for (std::size_t row = 0; row < compiled_.rows.size(); ++row)
        if (compiled_.feasibility_cell() || !stationarity_row(compiled_.rows[row].kind)) constraint_rows_.push_back(row);
    for (const auto& phase : compiled_.shape)
        if (phase.amount) amount_columns_.push_back(*phase.amount);
    // ALG-EQUILIBRIUM: Ipopt measures each free amount in its start amount, floored at the disappearance cutoff.
    const bool cell = compiled_.feasibility_cell();
    chart_.assign(cell ? compiled_.unknown_count() : compiled_.primal_size, 1.0);
    if (compiled_.problem.prescribed_liquid_composition)
        chart_[compiled_.primal_size - 1] = pressure_scale(start_[compiled_.primal_size - 1]);
    if (!cell && !physical_amounts) for (const auto i : amount_columns_)
        chart_[i] = std::max(start_[i], policy::PHASE_DISAPPEARANCE_AMOUNT.value * compiled_.feed_total);
    if (scope_) scope_->probe("amount_chart", {}, 0, physical_amounts ? "physical_mol" : cell ? "physical_cell" : "start_amount");
}

bool GibbsMinimizer::get_nlp_info(
    Ipopt::Index& n, Ipopt::Index& m, Ipopt::Index& nnz_jac_g,
    Ipopt::Index& nnz_h_lag, IndexStyleEnum& index_style
) {
    n = static_cast<Ipopt::Index>(chart_.size());
    m = static_cast<Ipopt::Index>(constraint_rows_.size());
    nnz_jac_g = n * m;
    nnz_h_lag = n * (n + 1) / 2;
    index_style = C_STYLE;
    return true;
}

std::vector<double> composition_box(const CompiledSystem& compiled) {
    const bool feasibility = compiled.feasibility_cell();
    std::vector<double> box(compiled.component_count(), feasibility ? std::numeric_limits<double>::min() : policy::EQUILIBRIUM_BOX_FLOOR.value);
    if (!feasibility)
        for (std::size_t i = 0; i < box.size(); ++i)
            if (!(compiled.reaction_relaxed_split && compiled.model->parameters().charge_number[i] != 0.0))
                box[i] = std::max(box[i], std::min(policy::EQUILIBRIUM_COMPOSITION_BOX.value,
                    policy::EQUILIBRIUM_BOX_INVENTORY_FRACTION.value * compiled.inventory_upper_bounds[i]));
    return box;
}

bool GibbsMinimizer::get_bounds_info(
    Ipopt::Index n, Ipopt::Number* x_l, Ipopt::Number* x_u,
    Ipopt::Index m, Ipopt::Number* g_l, Ipopt::Number* g_u
) {
    if (limits_ && limits_->expired()) return false;
    const double infinity = bound_infinity;
    std::fill(x_l, x_l + n, -infinity);
    std::fill(x_u, x_u + n, infinity);
    if (compiled_.problem.loading) {
        const auto i = compiled_.loading_column();
        x_l[i] = compiled_.problem.loading->lower;
        x_u[i] = compiled_.problem.loading->upper;
    }
    // Feasibility cells impose chemical equality, so their box is the representability limit. Other
    // cells cap the box at a fraction of each species' attainable inventory u_i/N_feed, the LP
    // max y_i s.t. B y = b/N_feed, y >= 0 on the supports (B has mixed signs, so no row ratio
    // bounds y_i): the phases are never forced to hold a trace species that does not exist (#172).
    if (limits_ && limits_->expired()) return false;
    const auto box = composition_box(compiled_);
    if (limits_ && limits_->expired()) return false;
    for (std::size_t p = 0; p < compiled_.problem.phases.size(); ++p) {
        const auto& phase = compiled_.problem.phases[p];
        // ALG-EQUILIBRIUM: a one-species phase's normalization row fixes ln x = 0, so an upper bound there is always
        // active; with unrelaxed bounds it would hold the solution on the barrier.
        const double top = phase.support.size() == 1 ? infinity : 0.0;
        for (std::size_t j = 0; j < phase.support.size(); ++j) {
            const auto i = phase.support[j], column = compiled_.ideal ? j : compiled_.shape[p].x[j];
            x_l[column] = std::log(box[i]);
            x_u[column] = compiled_.ideal ? std::log(compiled_.inventory_upper_bounds[i]) : top;
        }
        if (compiled_.ideal) continue;
        const auto& layout = compiled_.shape[p];
        if (layout.amount) x_l[*layout.amount] = 0.0;
        const auto offset = layout.volume;
        if (!compiled_.log_packing_unbounded()) {
            x_l[offset] = std::log(policy::PACKING_FRACTION_BOX_FLOOR.value);
            x_u[offset] = std::log(policy::PACKING_FRACTION_CEILING.value);
        }
        if (compiled_.problem.spinodal) {
            const double coefficient = compiled_.model->packing_fraction_coefficient(compiled_.seed_temperature(), compiled_.feed_composition);
            const auto& scan = spinodal_search(compiled_, limits_);
            x_l[offset] = std::max(x_l[offset], std::log(coefficient * scan.lower));
            x_u[offset] = std::min(x_u[offset], std::log(coefficient * scan.upper));
        }
        if (log_packing_lower_bound_ && log_packing_lower_bound_->first == p)
            x_l[offset] = std::max(x_l[offset], log_packing_lower_bound_->second);
    }
    for (const auto& solid : compiled_.solids)
        if (solid.column) x_l[*solid.column] = 0.0;
    if (compiled_.problem.temperature.free) x_l[compiled_.primal_size - compiled_.free_intensive_count] = std::numeric_limits<double>::epsilon();
    if (compiled_.problem.pressure.free) x_l[compiled_.primal_size - 1] = std::numeric_limits<double>::epsilon() / chart_[compiled_.primal_size - 1];
    std::fill(g_l, g_l + m, 0.0);
    std::fill(g_u, g_u + m, 0.0);
    return true;
}

bool GibbsMinimizer::physical_bounds(std::vector<double>& lower, std::vector<double>& upper) {
    const auto n = static_cast<Ipopt::Index>(chart_.size());
    const auto m = static_cast<Ipopt::Index>(constraint_rows_.size());
    std::vector<double> gl(m), gu(m);
    if (!get_bounds_info(n, lower.data(), upper.data(), m, gl.data(), gu.data())) return false;
    for (std::size_t i = 0; i < chart_.size(); ++i) {
        lower[i] = lower[i] <= -bound_infinity ? -INFINITY : lower[i] * chart_[i];
        upper[i] = upper[i] >= bound_infinity ? INFINITY : upper[i] * chart_[i];
    }
    return true;
}

bool GibbsMinimizer::get_starting_point(
    Ipopt::Index n, bool init_x, Ipopt::Number* x,
    bool init_z, Ipopt::Number* z_L, Ipopt::Number* z_U,
    Ipopt::Index m, bool init_lambda, Ipopt::Number* lambda
) {
    if (!init_x && !warm_) return false;
    const std::size_t size = !compiled_.feasibility_cell() ? compiled_.primal_size : start_.size();
    for (Ipopt::Index i = 0; init_x && i < n; ++i) x[i] = (static_cast<std::size_t>(i) < size ? start_[i] : 0.0) / chart_[i];
    if (init_z) {
        if (warm_) std::copy(warm_lower_.begin(), warm_lower_.end(), z_L); else std::fill(z_L, z_L + n, 0.0);
        if (warm_) std::copy(warm_upper_.begin(), warm_upper_.end(), z_U); else std::fill(z_U, z_U + n, 0.0);
    }
    if (init_lambda) { if (warm_) std::copy(warm_lambda_.begin(), warm_lambda_.end(), lambda); else std::fill(lambda, lambda + m, 0.0); }
    return true;
}

bool GibbsMinimizer::step_admitted(const Ipopt::Number* x) {
    if (limits_) limits_->check();
    // ALG-EQUILIBRIUM: a trial point keeps at least kappa_N of each free amount's distance to its relaxed lower bound.
    if (!base_.empty()) {
        bool refused = false;
        for (const std::size_t i : amount_columns_) {
            if (x[i] == base_[i]) continue;
            if (!std::isfinite(lower_[i])) {
                step_rule_error_ = "phase amount lower slack unavailable for a changed amount";
                return false;
            }
            refused = refused || (base_[i] > lower_[i]
                && x[i] - lower_[i] < policy::EQUILIBRIUM_AMOUNT_STEP_RETENTION.value * (base_[i] - lower_[i]));
        }
        if (refused) return false;
    }
    return true;
}

template <typename Evaluate>
bool GibbsMinimizer::evaluate_callback(const Ipopt::Number* x, const char* operation, const Evaluate& evaluate) {
    try {
        return (!x || step_admitted(x)) && evaluate();
    } catch (const std::exception& error) {
        retain_callback_failure(error, operation);
        return false;
    }
}

const PhasePoint& GibbsMinimizer::prepared(Ipopt::Index n, const Ipopt::Number* x, bool hessian) {
    if (!prepared_.has_value() || !std::equal(x, x + n, prepared_->point.begin(), prepared_->point.end(),
        [&, i = std::size_t{0}](double value, double stored) mutable { return core::bitwise_equal(value * chart_[i++], stored); })) {
        callback_point_.resize(n);
        for (Ipopt::Index i = 0; i < n; ++i) callback_point_[i] = x[i] * chart_[i];
        // Critical and spinodal mode rows consume curvature even at value order.
        prepared_ = compiled_.prepare_values(callback_point_, true, &observations_.first_numerical_failure,
            std::nullopt, {}, false, !hessian && !compiled_.mode_count);
        rows_.reset();
        objective_hessian_.reset();
        constraint_hessian_.reset();
        ++prepared_points_;
        if (limits_ && limits_->admit) if (const auto refused = limits_->admit(*prepared_)) {
            prepared_.reset();
            throw std::domain_error(*refused);
        }
    }
    // Start at the last phase while its zeroth-order tape state is still live.
    if (hessian) for (auto phase = prepared_->derivative.rbegin(); phase != prepared_->derivative.rend(); ++phase) {
        if (!phase->complete_hessian) continue;
        phase->complete_hessian(*compiled_.model, *phase);
        phase->complete_hessian = {};
    }
    if (limits_) limits_->check();
    return *prepared_;
}

const PointEvaluation& GibbsMinimizer::rows_at(Ipopt::Index n, const Ipopt::Number* x) {
    const auto& point = prepared(n, x);
    if (!rows_.has_value()) rows_ = compiled_.evaluate_at(point);
    return *rows_;
}

bool GibbsMinimizer::eval_f(
    Ipopt::Index n, const Ipopt::Number* x, bool /*new_x*/, Ipopt::Number& value
) {
    core::Scope callback("ipopt_eval_f");
    if (limits_ && !limits_->spend(limits_->evaluations, limits_->evaluation_cap)) return false;
    ++evaluations_;
    return evaluate_callback(compiled_.feasibility_cell() ? nullptr : x, "eval_f", [&] {
        value = !compiled_.feasibility_cell() ? rows_at(n, x).objective : 0.0;
        return std::isfinite(value);
    });
}

bool GibbsMinimizer::eval_grad_f(
    Ipopt::Index n, const Ipopt::Number* x, bool /*new_x*/, Ipopt::Number* grad_f
) {
    core::Scope callback("ipopt_eval_grad_f");
    return evaluate_callback(x, "eval_grad_f", [&] {
        const auto gradient = compiled_.objective_gradient_at(prepared(n, x));
        for (Ipopt::Index i = 0; i < n; ++i) grad_f[i] = gradient[i] * chart_[i];
        return true;
    });
}

bool GibbsMinimizer::eval_g(
    Ipopt::Index n, const Ipopt::Number* x, bool /*new_x*/,
    Ipopt::Index m, Ipopt::Number* g
) {
    core::Scope callback("ipopt_eval_g");
    return evaluate_callback(x, "eval_g", [&] {
        const auto& values = rows_at(n, x).values;
        const auto& rows = constraint_rows_;
        for (Ipopt::Index row = 0; row < m; ++row) g[row] = values[rows[row]];
        return true;
    });
}

bool GibbsMinimizer::eval_jac_g(
    Ipopt::Index n, const Ipopt::Number* x, bool /*new_x*/,
    Ipopt::Index m, Ipopt::Index nele_jac, Ipopt::Index* iRow,
    Ipopt::Index* jCol, Ipopt::Number* values
) {
    core::Scope callback("ipopt_eval_jac_g");
    if (values == nullptr) {
        Ipopt::Index entry = 0;
        for (Ipopt::Index row = 0; row < m; ++row) {
            for (Ipopt::Index column = 0; column < n; ++column) {
                iRow[entry] = row;
                jCol[entry++] = column;
            }
        }
        return entry == nele_jac;
    }
    return evaluate_callback(x, "eval_jac_g", [&] {
        const bool constraints_only = !core::CalculationWork::active_limit() && !compiled_.feasibility_cell() && !compiled_.problem.envelope && !compiled_.problem.azeotrope;
        const auto jacobian = compiled_.jacobian_at(prepared(n, x, !constraints_only), constraints_only);
        Ipopt::Index entry = 0;
        for (const std::size_t row : constraint_rows_) {
            for (Ipopt::Index column = 0; column < n; ++column) {
                values[entry++] = jacobian[row * static_cast<std::size_t>(n) + static_cast<std::size_t>(column)] * chart_[column];
            }
        }
        return entry == nele_jac;
    });
}

bool GibbsMinimizer::eval_h(
    Ipopt::Index n, const Ipopt::Number* x, bool /*new_x*/,
    Ipopt::Number obj_factor, Ipopt::Index m, const Ipopt::Number* lambda,
    bool /*new_lambda*/, Ipopt::Index nele_hess, Ipopt::Index* iRow,
    Ipopt::Index* jCol, Ipopt::Number* values
) {
    core::Scope callback("ipopt_eval_h");
    if (limits_ && !limits_->spend(limits_->hessian_calls, limits_->hessian_cap)) return false;
    ++hessian_calls_;
    if (values == nullptr) {
        Ipopt::Index entry = 0;
        for (Ipopt::Index row = 0; row < n; ++row) {
            for (Ipopt::Index column = 0; column <= row; ++column) {
                iRow[entry] = row;
                jCol[entry++] = column;
            }
        }
        return entry == nele_hess;
    }
    return evaluate_callback(x, "eval_h", [&] {
        const auto& point = prepared(n, x, true);
        // Objective curvature is multiplier independent; the weighted constraint curvature is
        // recombined whenever the optimizer multipliers change at the same point.
        if (!objective_hessian_ && (!compiled_.feasibility_cell() || compiled_.ideal || callback.on()
            || core::CalculationWork::active_limit()))
            objective_hessian_ = compiled_.hessian_at(point, {});
        if (!constraint_hessian_ || !std::equal(lambda, lambda + m, constraint_hessian_multipliers_.begin(),
                constraint_hessian_multipliers_.end())) {
            constraint_hessian_multipliers_.assign(lambda, lambda + m);
            constraint_hessian_.reset();  // a failed recombination must never mark the old Hessian current
            constraint_hessian_ = compiled_.constraint_hessian_at(point, constraint_hessian_multipliers_);
        }
        Ipopt::Index entry = 0;
        for (Ipopt::Index row = 0; row < n; ++row) {
            for (Ipopt::Index column = 0; column <= row; ++column) {
                const std::size_t index = static_cast<std::size_t>(row) * n
                    + static_cast<std::size_t>(column);
                values[entry++] = (obj_factor * (objective_hessian_ ? (*objective_hessian_)[index] : 0.0)
                    + (*constraint_hessian_)[index]) * chart_[row] * chart_[column];
            }
        }
        return entry == nele_hess;
    });
}

bool GibbsMinimizer::intermediate_callback(
    Ipopt::AlgorithmMode mode, Ipopt::Index iter, Ipopt::Number obj_value,
    Ipopt::Number inf_pr, Ipopt::Number inf_du, Ipopt::Number mu,
    Ipopt::Number d_norm, Ipopt::Number regularization_size,
    Ipopt::Number alpha_du, Ipopt::Number alpha_pr, Ipopt::Index ls_trials,
    const Ipopt::IpoptData* ip_data, Ipopt::IpoptCalculatedQuantities* ip_cq
) {
    core::Scope callback("ipopt_intermediate");
    observe_ipopt(*observations_.ipopt_diagnostics, scope_, {int(mode), iter, ls_trials, obj_value, inf_pr, inf_du, mu, d_norm, regularization_size, alpha_du, alpha_pr});
    restored_ = restored_ || mode == Ipopt::RestorationPhaseMode;
    if (amount_limited()) {
        // The public callbacks return the original-variable block in restoration mode.
        const auto n = static_cast<Ipopt::Index>(chart_.size());
        base_.resize(n);
        z_lower_.resize(n);
        z_upper_.resize(n);
        lower_.resize(n);
        if (!get_curr_iterate(ip_data, ip_cq, false, n, base_.data(), z_lower_.data(), z_upper_.data(), 0, nullptr, nullptr)
            || !get_curr_violations(ip_data, ip_cq, false, n, nullptr, nullptr, lower_.data(), nullptr, nullptr, 0, nullptr, nullptr)) {
            step_rule_error_ = "phase amount iterate or complementarity unavailable";
            return false;
        }
        for (const auto i : amount_columns_) {
            // Ipopt zeroes the bound multipliers at a converged square feasibility point.
            lower_[i] = z_lower_[i] > 0.0 ? base_[i] - lower_[i] / z_lower_[i] : NAN;
        }
    }
    iterations_ = static_cast<std::size_t>(iter);
    if (limits_) limits_->consumed = std::max(limits_->consumed, consumed_before_ + iterations_);
    regularization_size_ = regularization_size;
    if (warm_ && restored_) core::retain_failure(observations_.first_numerical_failure,
        "warm attempt stopped on restoration", "Ipopt callback");
    return !core::CalculationWork::stop_at("Ipopt iteration") && !(warm_ && restored_) && (!limits_ || !limits_->expired());  // max_iter owns iteration termination
}

void GibbsMinimizer::finalize_solution(
    Ipopt::SolverReturn status, Ipopt::Index n, const Ipopt::Number* x,
    const Ipopt::Number* z_L, const Ipopt::Number* z_U, Ipopt::Index m,
    const Ipopt::Number* /*g*/, const Ipopt::Number* lambda,
    Ipopt::Number /*objective*/,
    const Ipopt::IpoptData* /*ip_data*/, Ipopt::IpoptCalculatedQuantities* /*ip_cq*/
) {
    status_ = status;
    solution_.assign(x, x + n);
    for (Ipopt::Index i = 0; i < n; ++i) solution_[i] *= chart_[i];
    constraint_multipliers_.assign(lambda, lambda + m);
    lower_multipliers_.assign(z_L, z_L + n);
    for (Ipopt::Index i = 0; i < n; ++i) lower_multipliers_[i] /= chart_[i];
    if (compiled_.ideal || status != Ipopt::SUCCESS || restored_) return;
    auto endpoint = std::make_shared<OptimizerState>();
    endpoint->model = compiled_.model->identity();
    endpoint->declaration = optimizer_declaration(compiled_.problem);
    endpoint->basis = compiled_.B; endpoint->identity = compiled_.optimizer_identity();
    endpoint->point = solution_; endpoint->lambda = constraint_multipliers_;
    const double a = 1.0 / compiled_.feed_total;
    for (auto& v : endpoint->lambda) v *= a;
    for (Ipopt::Index i = 0; i < n; ++i) {
        const double unit = std::find(amount_columns_.begin(), amount_columns_.end(), i) != amount_columns_.end() ? compiled_.feed_total : 1.0;
        endpoint->lower.push_back(a * unit / chart_[i] * z_L[i]);
        endpoint->upper.push_back(a * unit / chart_[i] * z_U[i]);
    }
    if (all_numeric(endpoint->point) && all_numeric(endpoint->lambda) && all_numeric(endpoint->lower) && all_numeric(endpoint->upper)
        && std::all_of(endpoint->lower.begin(), endpoint->lower.end(), [](double v) { return v >= 0.0; })
        && std::all_of(endpoint->upper.begin(), endpoint->upper.end(), [](double v) { return v >= 0.0; })) endpoint_ = std::move(endpoint);

}

namespace {

void reject_elapsed(EquilibriumResult& result, core::Scope& scope, const DriverLimits* limits = nullptr) {
    auto& record = result.convergence;
    if (limits) limits->retain_denial(record);
    if (!record.criterion) core::stopping_criterion(record, result.declaration->solver_options, policy::row);
    record.stop = core::classify(record.residual, *record.criterion, record.floor,
                                record.contraction, true, record.amplification);
    refuse(result); scope.finish(record);
}

}  // namespace

std::string start_difference(const std::optional<EquilibriumResult>& start, const CompiledSystem& target) {
    if (!start || !start->has_state() || !start->declaration) return "solved state unavailable";
    const auto declaration = target.declaration();
    if (auto reason = declared_state_difference(*start->declaration, declaration, true); !reason.empty()) return reason;
    if (declaration.prescribed_liquid_composition && start->model_identity != target.model->identity())
        return "prescribed liquid requires the same model";
    const auto n = target.n_feed.size();
    for (std::size_t p = 0; p < declaration.phases.size(); ++p) {
        const auto& support = declaration.phases[p].support;
        if (!valid_previous_phase(*start, p, n) || std::any_of(support.begin(), support.end(),
            [&](auto j) { return !(start->mole_fractions[p * n + j] > 0.0); })) return "invalid density or fraction on phase support";
    }
    return {};
}

bool retain_limit(std::optional<core::Convergence>& first, const core::Convergence& record) {
    if (record.limit == core::WorkLimit::none || (first && first->limit != core::WorkLimit::none)) return false;
    first = record;
    return true;
}

bool same_result_origin(const CompiledSystem& compiled, const EquilibriumResult& result) {
    const bool model = compiled.model ? !result.ideal_identity && result.belongs_to(*compiled.model)
        : compiled.ideal && !result.model_identity && result.ideal_identity == compiled.ideal->identity();
    return model && result.declaration && (compiled.problem.prescribed_liquid_composition || compiled.has_molar_targets()
        ? same_solved_problem(*result.declaration, compiled.declaration())
        : same_solved_problem(*result.declaration, compiled.problem));
}

std::optional<double> EquilibriumResult::fluid_amount_mol() const {
    if (amounts.empty()) return std::nullopt;
    return sum(amounts);
}

std::vector<double> EquilibriumResult::phase_fractions() const {
    const auto total = fluid_amount_mol();
    if (!total || !(*total > 0.0)) return {};
    auto fractions = amounts;
    for (double& fraction : fractions) fraction /= *total;
    return fractions;
}

EquilibriumResult result_origin(const CompiledSystem& compiled) {
    EquilibriumResult result;
    if (compiled.model) result.model_identity = compiled.model->identity();
    if (compiled.ideal) result.ideal_identity = compiled.ideal->identity();
    result.declaration = std::make_shared<const EquilibriumProblem>(compiled.declaration());
    result.feed_composition = compiled.feed_composition;
    return result;
}

EquilibriumResult structural_result(const CompiledSystem& compiled, core::Scope& scope) {
    EquilibriumResult result = result_origin(compiled);
    if (compiled.problem.prescribed_liquid_composition) result.objective = NAN;
    result.rows = compiled.rows;
    result.reference_diagnostics = compiled.reference_diagnostics;
    result.phase_count = compiled.problem.phases.size();
    result.unknown_count = compiled.unknown_count();
    result.jacobian_rank = compiled.jacobian_rank;
    result.last_rank = compiled.last_rank;
    result.rank_records = compiled.rank_records;
    result.generic_nullity = compiled.generic_nullity;
    if (!compiled.feasible) {
        // Structural rank loss at the generic point: no start, no optimizer, no candidate.
        result.solver_status = "NOT_RUN";
        result.message = "rank-deficient declared equations; nonlinear solve not run";
        result.convergence.residual = std::numeric_limits<double>::quiet_NaN();
        result.convergence.stop = core::Stop::infeasible;
        scope.probe("generic_nullity", static_cast<double>(compiled.generic_nullity));
        scope.finish(result.convergence);
    }
    return result;
}

void retain_endpoint_rows(const CompiledSystem& compiled, const PhasePoint& at, PointEvaluation evaluation,
    EquilibriumResult& result, core::Convergence& convergence) {
    result.classified_residuals = compiled.classified_residuals(at, evaluation.values);
    result.residuals = std::move(evaluation.values);
    result.objective = evaluation.objective;
    convergence.residual = maximum_abs(result.classified_residuals);
    convergence.floor = evaluation.floor > 0.0 ? std::optional(evaluation.floor) : std::nullopt;
}

std::vector<IpoptIterationRecord>*& ipopt_iteration_log() noexcept {
    static thread_local std::vector<IpoptIterationRecord>* log = nullptr;
    return log;
}

const std::string& linear_solver() {
    static const std::string chosen = [] {
        const char* forced = std::getenv("EPCSAFT_IPOPT_LINEAR_SOLVER");
        const std::string name = forced ? forced : "";
        if (!name.empty() && name != "mumps" && name != "ma57")
            throw std::invalid_argument("EPCSAFT_IPOPT_LINEAR_SOLVER must be mumps or ma57, not " + name);
        if (name == "mumps") return name;
        if (IpoptGetAvailableLinearSolvers(1) & IPOPTLINEARSOLVER_MA57) return std::string("ma57");
        const char* path = std::getenv("EPCSAFT_HSL_LIBRARY");
        try {
            if (!(IpoptGetAvailableLinearSolvers(0) & IPOPTLINEARSOLVER_MA57))
                throw Ipopt::DYNAMIC_LIBRARY_FAILURE("this Ipopt build has no HSL loader", __FILE__, __LINE__);
            Ipopt::LibraryLoader loader(path && *path ? path : "libhsl.so");
            loader.loadSymbol("ma57ad");
            return std::string("ma57");
        } catch (const Ipopt::DYNAMIC_LIBRARY_FAILURE& error) {
            if (name == "ma57") throw std::invalid_argument(error.Message());
            return std::string("mumps");
        }
    }();
    return chosen;
}

// ALG-TERMINATION: the leading sentence of a topology rejection states what check_topology observed, at the
// declared intensives; it claims neither global stability nor a critical point (#976).
static std::string topology_sentence(const CompiledSystem& compiled, const TopologyCheck& topology) {
    const auto& p = compiled.problem;
    const auto number = [](double value) { char text[32]; std::snprintf(text, sizeof text, "%.6g", value); return std::string(text); };
    if (topology.event == TopologyEvent::PhaseDisappeared) return "phase " + p.phases[*topology.phase].name
        + " vanished: its amount reached at most PHASE_DISAPPEARANCE_AMOUNT of the feed; the declared split was rejected";
    const auto& a = p.phases[topology.pair->first];
    const auto& b = p.phases[topology.pair->second];
    const std::string pair = "declared phases " + a.name + " and " + b.name + " coalesced",
        distance = " (phase distance " + number(topology.distance) + " at most PHASE_COINCIDENCE_DISTANCE)";
    if (p.phases.size() == 2 && a.kind != b.kind && a.is_zero_pinned() != b.is_zero_pinned() && p.temperature.free != p.pressure.free)
        return std::string("no distinct ") + ((a.is_zero_pinned() ? a : b).kind == PhaseKind::Vapor ? "bubble" : "dew")
            + " point was found at " + (p.pressure.free ? "T = " + number(p.temperature.value) + " K" : "P = " + number(p.pressure.value) + " Pa")
            + ": " + pair + distance + "; a critical limit near these conditions is one possible, untested explanation";
    std::string at;
    if (!p.temperature.free) at += " at T = " + number(p.temperature.value) + " K";
    if (!p.pressure.free) at += (at.empty() ? " at P = " : ", P = ") + number(p.pressure.value) + " Pa";
    return pair + at + distance + "; the declared split was rejected; Discover() searches other phase sets";
}

static TopologyCheck endpoint_topology(const CompiledSystem& compiled, const std::vector<double>& point,
    const PhasePoint* at = nullptr) {
    TopologyCheck result;
    if (point.size() < compiled.primal_size) return result;
    if (compiled.ideal) {
        const auto local = at ? PhasePoint{} : compiled.prepare(point, true);
        const auto& phase = at ? *at : local;
        result.compositions = phase.composition;
        result.amounts = phase.amount;
        return result;
    }
    auto& compositions = result.compositions;
    for (std::size_t p = 0; p < compiled.shape.size(); ++p) {
        const auto& phase = compiled.problem.phases[p];
        const auto& layout = compiled.shape[p];
        auto& x = compositions.emplace_back(compiled.component_count(), 0.0);
        double total = 0.0;
        for (std::size_t i = 0; i < phase.support.size(); ++i) {
            const auto species = phase.support[i];
            x[species] = at ? at->composition[p][species] : std::exp(point[layout.x[i]]);
            total += x[species];
        }
        for (auto& value : x) value /= std::max(total, std::numeric_limits<double>::min());
        const double amount = layout.amount ? point[*layout.amount] : compiled.phase_amount(phase);
        result.amounts.push_back(amount);
        result.log_packing.push_back(point[layout.volume]);
        if (layout.amount && result.event == TopologyEvent::None
            && amount / compiled.feed_total <= policy::PHASE_DISAPPEARANCE_AMOUNT.value) {
            result.event = TopologyEvent::PhaseDisappeared;
            result.phase = p;
        }
    }
    for (std::size_t left = 0; left + 1 < compositions.size(); ++left) {
        for (std::size_t right = left + 1; right < compositions.size(); ++right) {
            const double distance = std::max(
                std::abs(result.log_packing[left] - result.log_packing[right]),
                largest_difference(compositions[left], compositions[right]));
            result.distances.push_back(distance);
            if (distance <= policy::PHASE_COINCIDENCE_DISTANCE.value
                && result.event == TopologyEvent::None) {
                result.event = TopologyEvent::PhasesCoalesced;
                result.pair = std::make_pair(left, right);
                result.distance = distance;
            }
        }
    }
    return result;
}

static bool solid_violates(const CompiledSystem& compiled, const PhasePoint& at, std::size_t s) {
    const auto& solid = compiled.solids[s];
    return solid.column && !(solid.present ? at.point[*solid.column] > 0.0
        : compiled.solid_affinity(at, s) <= compiled.problem.solver_options.value(policy::row));
}

static void append_name(std::string& names, const std::string& name) {
    if (!names.empty()) names += ", ";
    names += name;
}

static EquilibriumResult publish_endpoint(const CompiledSystem& compiled, const PhasePoint& prepared,
    EquilibriumResult result, core::Scope& scope, const DriverLimits* limits, const TopologyCheck& topology) {
    const auto* model = compiled.model;
    const auto& full = prepared.point;
    const double row_tolerance = compiled.problem.solver_options.value(policy::row);
    const auto expired = [&] { return limits && limits->expired(); };
    const double temperature = prepared.temperature;
    std::string topology_failure, cause;
    // One Engine verdict: a rejected point that classified as converged stops as infeasible; other stops stand.
    const auto infeasible = [&result](const char* reason) {
        auto& stop = result.convergence.stop;
        if (stop != core::Stop::converged && stop != core::Stop::converged_to_floor) return;
        stop = core::Stop::infeasible;
        result.convergence.cause = reason;
    };
    const auto& compositions = topology.compositions;
    const auto& amounts = topology.amounts;
    result.topology_event = topology.event;
    result.topology_phase = topology.phase;
    result.topology_pair = topology.pair;
    for (std::size_t phase = 0; !compiled.ideal && phase < compiled.problem.phases.size(); ++phase) {
        if (topology.event == TopologyEvent::PhaseDisappeared && topology.phase == phase) {
            cause = "phase_disappeared";
            if (compiled.has_reaction && compiled.problem.phases[phase].kind == PhaseKind::Liquid) {
                if (reservoir_applicable(compiled, phase)) result.vanished_composition = compositions[phase];
                result.vanished_amount = amounts[phase];
            }
        }
    }
    for (const double distance : topology.distances) scope.probe("phase_distance", distance);
    if (topology.event == TopologyEvent::PhasesCoalesced) {
        cause = "phases_coalesced";
        topology_failure = "phases_coincide: phase distance between "
            + compiled.problem.phases[topology.pair->first].name + " and "
            + compiled.problem.phases[topology.pair->second].name + " is too small: "
            + core::optional_number(topology.distance);
    }
    // The recomputed rows classify: a criterion-meeting point is accepted after any non-error
    // stop (error stops never classify as converged); a floor-limited point needs success.
    std::string present, violations;
    for (std::size_t s = 0; s < compiled.solids.size(); ++s) {
        const auto& name = compiled.problem.solids[s].name;
        if (compiled.solids[s].present) append_name(present, name);
        if (solid_violates(compiled, prepared, s)) append_name(violations, name);
    }
    if (!violations.empty()) {
        cause = "solid_classification";
        topology_failure = "solid classification violated after one flip round: " + violations;
    } else if (!present.empty()) {
        const auto info = inspect_sensitivity(compiled, full);
        result.last_rank = core::NumericalRank{"canonical", full.size(), info.rank, info.threshold};
        if (!info.nonsingular) {
            result.convergence.stop = core::Stop::singular;
            cause = "present_solid_rank";
            topology_failure = "rank-deficient classified equations with present solids: " + present;
        }
    }
    // Share the full-width defining rows across the rank and curvature checks.
    using Matrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    const auto n = static_cast<Eigen::Index>(full.size());
    std::vector<double> physical;
    Eigen::FullPivLU<Matrix> numerical;
    const auto factor = [&] { if (physical.empty()) physical = compiled.jacobian_at(prepared); numerical.compute(Eigen::Map<const Matrix>(compiled.numerical_rows(prepared, physical, full.size()).data(), n, n)); };
    if (result.candidate == Candidate::Admitted && cause.empty() && !result.held_species.empty()
        && !check_held_responses(compiled, [&]() -> Eigen::MatrixXd {
            physical = compiled.jacobian_at(prepared);
            return Eigen::Map<const Matrix>(physical.data(), static_cast<Eigen::Index>(compiled.rows.size()), n);
        }, coordinate_scale(compiled, prepared, n), result)) {
        refuse(result);
        return result;
    }
    if (!compiled.log_charge_rows.empty()) {
        factor();
        const auto raw = Eigen::Map<const Matrix>(physical.data(), n, n).fullPivLu();
        const auto physical_rank = raw.rank();
        core::retain_rank(result.rank_records, core::conditioning(raw, "raw_charge_endpoint", 0, "endpoint"), full);
        result.last_rank = core::conditioning(numerical, "log_charge", 0, "endpoint");
        const auto numerical_rank = static_cast<Eigen::Index>(result.last_rank->rank);
        scope.probe("charge_endpoint_ranks", {static_cast<double>(physical_rank), static_cast<double>(numerical_rank)});
        if (numerical_rank != n) { cause = "log_charge_rank"; topology_failure = "rank-deficient log-charge equations"; }
    }
    const bool admitted = !expired() && result.candidate == Candidate::Admitted;
    Candidate disposition = result.candidate == Candidate::Admitted ? Candidate::Refused : result.candidate;
    if (admitted && cause.empty()) {
        topology_failure = local_phase_instability(compiled, prepared, disposition);
        if (!topology_failure.empty())
            cause = disposition == Candidate::Unstable ? "local_phase_instability" : "phase_spectrum_unavailable";
    }
    if (!admitted || !cause.empty()) {
        if (!cause.empty()) {
            if (result.convergence.cause == result.solver_status && !result.convergence.cause.empty()
                && cause != "phases_coalesced" && cause != "phase_disappeared") {
                if (cause == "present_solid_rank" || cause == "log_charge_rank") result.convergence.stop = core::Stop::singular;
                result.convergence.cause = cause;
            }
            infeasible(cause.c_str());
            result.message = cause == "phases_coalesced" && compiled.problem.prescribed_liquid_composition ? "unresolved separation: " + topology_failure
                : cause == "phases_coalesced" ? topology_sentence(compiled, topology) + "; " + topology_failure
                : cause == "phase_disappeared" ? topology_sentence(compiled, topology) : topology_failure;
        }
        refuse(result, disposition);
        return result;
    }
    if (result.requested_tolerance_met.has_value() && !*result.requested_tolerance_met) {
        result.message += "; requested row tolerance " + core::optional_number(row_tolerance)
            + " not met by an available floor-limited state";
    }
    result.candidate = Candidate::Published; result.success = true;
    result.prepared_endpoint = std::make_shared<const PhasePoint>(prepared);
    result.temperature = temperature;
    result.pressure = prepared.pressure;
    if (!prepared.standard.reference_diagnostics.empty()) {
        result.reference_diagnostics = prepared.standard.reference_diagnostics;
    }
    if (!compiled.problem.prescribed_liquid_composition) result.amounts = amounts;
    std::vector<double> volumes;
    for (std::size_t phase = 0; phase < compositions.size(); ++phase) {
        const auto& x = compositions[phase];
        if (model) {
            const double coefficient = model->packing_fraction_coefficient(temperature, x);
            const double volume = model->parameters().ideal_gas ? prepared.volume[phase] / sum(prepared.composition[phase])
                : coefficient / std::exp(topology.log_packing[phase]);
            volumes.push_back(volume);
            result.molar_densities.push_back(1.0 / volume);
            result.packing_fractions.push_back(coefficient / volume);
        }
        result.mole_fractions.insert(result.mole_fractions.end(), x.begin(), x.end());
    }
    result.multipliers.assign(full.begin() + static_cast<std::ptrdiff_t>(compiled.primal_size), full.end());
    // Constraint multipliers at the returned (polished) point; the raw optimizer values stay a trace probe.
    const bool moiety_only = compiled.problem.volume_m3.has_value();
    std::vector<double> physical_weights;
    if (!compiled.feasibility_cell() || moiety_only) physical_weights = constraint_weights(compiled, prepared, full, moiety_only);
    if (!compiled.feasibility_cell()) result.constraint_multipliers = physical_weights;
    result.coordinates = full;
    if (expired()) { result.message = "elapsed work budget exhausted"; reject_elapsed(result, scope, limits); return result; }
    if (compiled.ideal) {
        const auto info = inspect_sensitivity(compiled, full);
        result.jacobian_rank = info.rank;
        result.last_rank = core::NumericalRank{"canonical", full.size(), info.rank, info.threshold};
        if (!info.nonsingular) {
             result.message = "rank-deficient ideal endpoint";
            result.convergence.stop = core::Stop::singular; refuse(result); return result;
        }
    }
    if (compiled.problem.internal_energy_j) for (std::size_t p = 0; p < amounts.size(); ++p) {
        const auto cv = model->state(temperature, 1.0 / volumes[p], compositions[p]).total_isochoric_heat_capacity;
        if (!cv || !(*cv > 0.0)) throw std::domain_error("UV phase has no positive isochoric heat capacity");
    }
    const bool caloric = compiled.has_caloric_condition() && !compiled.problem.internal_energy_j;
    const bool restricted = caloric && !(model->parameters().component_count() == 1 && compiled.problem.phases.size() == 2);
    if (caloric && !restricted) {
        if (!(amounts[0] > 0.0 && amounts[1] > 0.0) || volumes[0] == volumes[1]) {

            infeasible("caloric_split");
            result.message = "caloric coexistence requires an interior distinct split";
            refuse(result);
            return result;
        }
        result.message += "; coexistence equality root; fixed-TP Gibbs split is analytically flat";
    }
    // A caloric mixture checks curvature in the corresponding fixed-T,P Gibbs problem.
    const auto certify = [&](const PhasePoint& at, const std::vector<double>& point) {
        std::vector<double> jacobian;
        if (!restricted) return reduced_curvature_at(compiled, at, physical_weights, physical);
        auto diagnostic = compiled.problem;
        diagnostic.enthalpy_j.reset();
        diagnostic.entropy_j_per_k.reset();
        diagnostic.temperature = FreeValue::fixed(at.temperature);
        const auto tp = compile_problem(*model, diagnostic);
        auto* failure = &result.first_numerical_failure;
        auto point_tp = tp.generic_point();
        const auto& layout = tp.shape;
        for (std::size_t p = 0; p < layout.size(); ++p) {
            for (std::size_t i = 0; i < layout[p].x.size(); ++i) point_tp[layout[p].x[i]] = point[at.shape[p].x[i]];
            point_tp[layout[p].volume] = point[at.shape[p].volume];
            point_tp[*layout[p].amount] = at.amount[p];
        }
        point_tp.resize(tp.primal_size);
        point_tp = add_multipliers(tp, point_tp, &result);
        const auto at_tp = tp.prepare(point_tp, false, failure);
        return reduced_curvature_at(tp, at_tp, constraint_weights(tp, at_tp, point_tp, true), jacobian);
    };
    const Curvature curvature = certify(prepared, full);
    const bool decides = !compiled.feasibility_cell() || compiled.has_caloric_condition() || compiled.problem.volume_m3;
    result.reduced_hessian_minimum = curvature.minimum;
    scope.probe("reduced_hessian_equilibrated", curvature.equilibrated);
    double band = curvature.band;
    if (decides && curvature.scale > 0.0 && all_numeric(result.residuals)) {
        if (numerical.rows() != n) factor();
        const auto rows = compiled.numerical_rows(prepared, result.residuals);
        const Eigen::VectorXd step = numerical.solve(-Eigen::Map<const Eigen::VectorXd>(rows.data(), n));
        const auto scale = coordinate_scale(compiled, prepared, n);
        const auto primal = static_cast<Eigen::Index>(compiled.primal_size);
        // In a near-flat direction a small row defect can still move the state enough
        // to obscure the sign. Use the local correction scale without a second endpoint.
        band += curvature.scale * step.head(primal).cwiseQuotient(scale.head(primal)).lpNorm<Eigen::Infinity>();
    }
    scope.probe("reduced_hessian_band", band);
    if (decides && !(curvature.equilibrated > band)) {
        const bool unresolved = curvature.equilibrated >= -band;
        const bool finite = std::isfinite(curvature.equilibrated);
        if (unresolved || !finite)
            result.convergence.stop = finite ? core::Stop::singular : core::Stop::nonfinite;
        infeasible("reduced_hessian_not_positive_definite");
        result.message = std::string("reduced_hessian_stability ")
            + (unresolved ? "is indeterminate" : "is not positive definite") + ": equilibrated minimum "
            + core::optional_number(curvature.equilibrated) + ", local band " + core::optional_number(band);
        refuse(result, finite && !unresolved ? Candidate::Unstable : Candidate::Refused);
        return result;
    }
    if (expired()) { result.message = "elapsed work budget exhausted";
        reject_elapsed(result, scope, limits); return result; }
    scope.probe("returned_temperature", *result.temperature);
    scope.probe("returned_pressure", *result.pressure);
    scope.probe("returned_amounts", result.amounts);
    scope.probe("returned_mole_fractions", result.mole_fractions);
    scope.probe("returned_densities", result.molar_densities);
    for (std::size_t s = 0; s < compiled.solids.size(); ++s) {  // EqID solid_saturation_index
        result.solid_amounts.push_back(compiled.solids[s].column ? full[*compiled.solids[s].column] : 0.0);
        result.solid_affinity_decades.push_back(compiled.solid_affinity(prepared, s) / std::log(10.0));
    }
    if (!all_numeric(result.residuals) || result.rows.empty()) {
        throw std::runtime_error("equilibrium result has invalid residuals");
    }
    require_solution_shape(result, compiled.problem.phases.size(), compiled.component_count());
    if (const auto& prescribed = compiled.problem.prescribed_liquid_composition) {
        const auto reject = [&](const char* cause) {
            infeasible(cause);
            result.message = cause;
            refuse(result);
        };
        const double tolerance = policy::COMPOSITION_SUM_TOLERANCE.value;
        for (const auto& x : compositions) {
            const auto& charges = model->parameters().charge_number;
            if (std::abs(std::inner_product(x.begin(), x.end(), charges.begin(), 0.0)) > tolerance) {
                reject("prescribed liquid state charge unresolved");
                return result;
            }
        }
        if (largest_difference(*prescribed, compositions[0]) > tolerance) {
            reject("prescribed liquid composition unresolved");
            return result;
        }
        const auto error = equilibrium_numerical_estimates(compiled, result, &prepared, true);
        if (error.rank != full.size()) {
            reject("prescribed liquid endpoint Jacobian unresolved");
            return result;
        }
        const auto c = compiled.component_count();
        const double resolution = policy::PHASE_COINCIDENCE_DISTANCE.value;
        bool separated = false;
        if (error.cause.empty()) {
            separated = std::abs(topology.log_packing[0] - topology.log_packing[1])
                > std::max(resolution, error.packing[0].chart + error.packing[1].chart);
            for (std::size_t i = 0; i < c; ++i)
                separated = separated || std::abs(compositions[0][i] - compositions[1][i])
                    > std::max(resolution, error.composition[i].absolute + error.composition[c + i].absolute);
        }
        if (!separated) {
            reject("unresolved separation: phase distance does not exceed projected error");
            return result;
        }
    }
    const auto& phases = compiled.problem.phases;
    if (phases.size() == 2 && phases[0].kind == PhaseKind::Liquid && phases[1].kind == PhaseKind::Liquid
        && compiled.charge_row_count == 1) {
        const auto& charges = model->parameters().charge_number;
        for (std::size_t i = 0; i < charges.size(); ++i) {
            if (charges[i] == 0 || compositions[0][i] <= 0.0 || compositions[1][i] <= 0.0) continue;
            // EqID interphase_potential_equality: the omitted charge row fixes its multiplier to zero.
            const double phi = result.multipliers[compiled.rank];
            result.electric_potential_difference_v = GAS_CONSTANT_J_PER_MOL_K * temperature / FARADAY_C_PER_MOL
                * (compiled.charge_row[0] ? phi : -phi);
            break;
        }
    }
    return result;
}

EquilibriumResult publish_candidate(const CompiledSystem& compiled, const PhasePoint& prepared,
    EquilibriumResult result, core::Scope& scope, const DriverLimits* limits) {
    return publish_endpoint(compiled, prepared, std::move(result), scope, limits, check_topology(compiled, prepared.point));
}

EquilibriumResult spinodal_search_failure(const CompiledSystem& compiled, EquilibriumResult result, const std::string& cause, const SpinodalSearch* attempted) {
    refuse(result);
    result.message = cause; result.convergence.stop = core::Stop::left_domain;
    result.spinodal.emplace();
    if (attempted) result.spinodal->search = *attempted;
    else if (compiled.spinodal_diagnostics()) result.spinodal->search = *compiled.spinodal_diagnostics();
    core::retain_failure(result.first_numerical_failure, cause, "spinodal search");
    return result;
}

EquilibriumResult refine_selected_endpoint(const CompiledSystem&, EquilibriumResult result,
    core::Scope&, const DriverLimits*) {
    return result;
}

Retry retry_after(Attempt kind, bool reaction, bool non_error, bool fatal, Ipopt::SolverReturn status,
    TopologyEvent topology, core::Stop stop, Candidate candidate) {
    if (kind == Attempt::Newton || kind == Attempt::PhysicalAmounts) return Retry::None;
    const bool step = !fatal && status == Ipopt::ERROR_IN_STEP_COMPUTATION;
    if (reaction && !fatal && status == Ipopt::LOCAL_INFEASIBILITY && topology == TopologyEvent::None) return Retry::Source;
    if (reaction) return (non_error && ((status == Ipopt::RESTORATION_FAILURE && stop == core::Stop::stalled) || stop == core::Stop::budget_exhausted))
        || ((non_error || step) && topology == TopologyEvent::PhaseDisappeared) ? Retry::PhysicalAmounts : Retry::None;
    return !fatal && topology != TopologyEvent::PhaseDisappeared && (status == Ipopt::LOCAL_INFEASIBILITY || status == Ipopt::MAXITER_EXCEEDED
        || (step && topology == TopologyEvent::PhasesCoalesced)
        || ((status == Ipopt::SUCCESS || status == Ipopt::STOP_AT_ACCEPTABLE_POINT || status == Ipopt::FEASIBLE_POINT_FOUND)
            && (topology == TopologyEvent::PhasesCoalesced || candidate == Candidate::Unstable))) ? Retry::Source : Retry::None;
}

using RowMatrix = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;

struct CorrectorPoint {
    PhasePoint phase;
    PointEvaluation rows;
};

static CorrectorPoint correct_rows(const CompiledSystem& c, std::vector<double> point, EquilibriumResult& result,
    core::Scope& scope, const DriverLimits* limits, bool newton, bool trial, const std::vector<double>& lower, const std::vector<double>& upper) {
    const auto evaluate = [&](const std::vector<double>& x) {
        if (core::CalculationWork::stop_at("row correction")) throw BudgetExhausted("calculation work budget");
        if (limits) {
            limits->check();
            if (!limits->spend(limits->evaluations, limits->evaluation_cap))
                throw BudgetExhausted("row evaluation limit");
        }
        ++result.evaluations;
        auto at = c.prepare_values(x, true, &result.first_numerical_failure, {}, {}, false);
        if (limits && limits->admit)
            if (const auto cause = limits->admit(at)) throw std::domain_error(*cause);
        auto rows = c.evaluate_at(at);
        return CorrectorPoint{std::move(at), std::move(rows)};
    };
    const auto branch_admitted = [&](const PhasePoint& phase) {
        if (!trial || c.log_charge_rows.empty()) return true;
        EquilibriumResult view;
        view.coordinates = phase.point;
        for (std::size_t p = 0; p < phase.shape.size(); ++p) {
            const double total = sum(phase.composition[p]);
            if (!(total > 0.0 && std::isfinite(total))) return false;
            for (const auto i : phase.shape[p].x) view.coordinates[i] -= std::log(total);
        }
        const auto branch = check_density_branches(c, view, {}, true, scope, limits);
        if (!branch.accepted) core::retain_failure(result.first_numerical_failure, branch.message, "trial branch admission");
        return branch.accepted;
    };
    const double tolerance = c.problem.solver_options.value(policy::row);
    const bool bounded = !lower.empty();
    const auto within_bounds = [&](std::vector<double>& x) {
        if (!all_numeric(x)) return false;
        if (!bounded) return true;
        for (const auto& phase : c.shape)
            for (const auto i : phase.x)
                if (x[i] > upper[i] && x[i] <= 4.0 * std::numeric_limits<double>::epsilon()) x[i] = upper[i];
        for (std::size_t i = 0; i < x.size(); ++i)
            if (!(x[i] >= lower[i] && x[i] <= upper[i])) return false;
        return true;
    };
    c.pin_liquid_composition(point);
    if (!within_bounds(point)) throw std::domain_error("Newton seed bounds");
    auto at = evaluate(point);
    if (!branch_admitted(at.phase)) throw std::domain_error("trial seed left its density branch");
    const auto classify = [&](const CorrectorPoint& p) {
        return maximum_abs(c.classified_residuals(p.phase, p.rows.values));
    };
    std::optional<CorrectorPoint> best;
    double best_norm = classify(at);
    double next_damping = 1.0;
    const auto max_steps = static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value);
    const auto n = static_cast<Eigen::Index>(point.size());
    for (std::size_t k = 0; k < max_steps; ++k) {
        if (limits) {
            limits->check();
            if (newton && limits->iterations_spent()) throw BudgetExhausted("Newton iteration limit");
        }
        const auto rows = c.numerical_rows(at.phase, at.rows.values);
        const double norm = maximum_abs(rows);
        const bool ready = norm <= tolerance && classify(at) <= tolerance;
        auto entries = c.numerical_rows(at.phase, c.jacobian_at(at.phase), point.size());
        const Eigen::Map<const RowMatrix> jacobian(entries.data(), n, n);
        if (!jacobian.allFinite() || !std::isfinite(norm)) break;
        const auto factor = jacobian.fullPivLu();
        result.last_rank = core::numerical_rank(factor, "numerical");
        if (factor.rank() != n && (newton || !c.log_charge_rows.empty())) {
            auto rank = core::refusal("Newton defining Jacobian is rank deficient");
            rank.stop = core::Stop::singular;
            rank.residual = norm;
            rank.rank = std::make_shared<core::NumericalRank>(*result.last_rank);
            core::retain_first(result.first_numerical_failure, rank);
            break;
        }
        const Eigen::VectorXd delta = factor.solve(-Eigen::Map<const Eigen::VectorXd>(rows.data(), n));
        if (!delta.allFinite()) break;
        const double step = delta.cwiseQuotient(coordinate_scale(c, at.phase, n)).lpNorm<Eigen::Infinity>();
        if (ready && step <= policy::EQUILIBRIUM_POLISH_CORRECTION.value && (!newton || k > 0 || step == 0)) {
            if (!c.problem.solver_options.nested_solve && factor.rank() == n)
                result.last_rank = core::conditioning(factor, "numerical", k, "endpoint", {at.phase.temperature, at.phase.pressure});
            break;
        }
        double damping = next_damping;
        if (trial) {
            double largest = 0.0;
            for (const auto& p : c.shape) {
                for (auto i : p.x) largest = std::max(largest, std::abs(delta[i]));
                largest = std::max(largest, std::abs(delta[p.volume]));
            }
            if (largest > policy::EQUILIBRIUM_TRIAL_LOG_STEP.value)
                damping = std::min(damping, policy::EQUILIBRIUM_TRIAL_LOG_STEP.value / largest);
        }
        if (newton) {
            ++result.iterations;
            if (limits) ++limits->consumed;
        }
        bool moved = false;
        for (int backtrack = 0; backtrack < (trial ? 12 : 4); ++backtrack, damping *= 0.5) {
            auto candidate = shifted_coordinates(at.phase.point, delta, damping);
            c.pin_liquid_composition(candidate);
            if (!within_bounds(candidate) || candidate == at.phase.point) continue;
            try {
                auto tested = evaluate(candidate);
                const double tested_norm = maximum_abs(c.numerical_rows(tested.phase, tested.rows.values, 1, &at.phase));
                const double classified = classify(tested);
                if (!(tested_norm < norm || (ready && tested_norm <= tolerance && classified <= tolerance))
                    || !branch_admitted(tested.phase)) continue;
                if (classified <= std::max(best_norm, tolerance)) {
                    best_norm = classified;
                    best.reset();
                } else if (!best) {
                    best = std::move(at);
                }
                at = std::move(tested);
                next_damping = std::min(1.0, 2.0 * damping);
                moved = true;
                break;
            } catch (const BudgetExhausted&) {
                throw;
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                core::retain_failure(result.first_numerical_failure, error, "row correction");
            }
        }
        if (!moved || (newton && ready && !best)) break;
    }
    if (result.last_rank) core::retain_rank(result.rank_records, *result.last_rank);
    return best ? std::move(*best) : std::move(at);
}

// The full-row endpoint is the only producer of the declared state. Ipopt and the
// eligible Newton attempt use the same corrector and endpoint admission.
static EquilibriumResult run_driver_once(
    const CompiledSystem& declared, std::vector<double> initial, EquilibriumResult result, core::Scope& scope,
    std::vector<double>* attempt, const DriverLimits* limits, Attempt kind,
    std::shared_ptr<const OptimizerState> warm, bool predicted, bool trial, EquilibriumAttemptReporting reporting = {}) {
    core::AssociationObservations observations;
    result.attempt = kind == Attempt::Warm ? Attempt::Cold : kind;
    result.retry = Retry::None;
    result.convergence.residual = NAN;
    core::stopping_criterion(result.convergence, declared.problem.solver_options, policy::row);
    const double tolerance = result.convergence.criterion->value;
    const bool newton = kind == Attempt::Newton;
    const bool physical = kind == Attempt::PhysicalAmounts;
    const bool gibbs = !declared.feasibility_cell();
    Ipopt::SmartPtr<GibbsMinimizer> nlp;
    const auto finish = [&] {
        result.convergence.iterations = result.iterations;
        result.convergence.evaluations = result.evaluations;
        scope.finish(result.convergence);
        observations.merge(result.rank_records);
        return std::move(result);
    };
    try {
        if (limits) {
            if (limits->attempt_cap && limits->attempts >= limits->attempt_cap)
                limits->exhausted = limits->deny(core::WorkLimit::attempts);
            limits->check();
            ++limits->attempts;
        }
        if (core::CalculationWork::stop_at("driver attempt")) throw BudgetExhausted("calculation work budget");
        if (declared.problem.spinodal) {
            try { spinodal_search(declared, limits); }
            catch (const std::exception& error) {
                rethrow_driver_defect(error);
                return spinodal_search_failure(declared, std::move(result), error.what());
            }
        }
        nlp = new GibbsMinimizer(declared, initial, &scope, limits, physical, reporting.log_packing_lower_bound);
        Ipopt::SolverReturn status = Ipopt::SUCCESS;
        bool fatal = false;
        std::size_t remaining = 0;
        const auto cap = limits ? limits->attempt_iterations : static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value);
        if (!newton) {
            const auto warm_start = [&](double multiplier_cap) {
                if (!warm || !nlp->initialize_warm(*warm, multiplier_cap, predicted)) return false;
                result.attempt = Attempt::Warm;
                return true;
            };
            remaining = limits ? limits->iterations - std::min(limits->iterations, limits->consumed) : cap;
            if (const char* file = std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE")) result.diagnostic_options_file = file;
            nlp->begin_ipopt();
            result.solver_status = solver_status_name(Ipopt::UNASSIGNED);
            const auto [initialized, returned] = run_ipopt(nlp,
                tolerance * (gibbs ? policy::EQUILIBRIUM_INNER_TOLERANCE_FACTOR.value : 1.0),
                static_cast<int>(std::min(remaining, cap)),
                limits ? std::max(0.0, std::chrono::duration<double>(limits->deadline - std::chrono::steady_clock::now()).count()) : 0.0,
                true, 1.0 / declared.feed_total, &result.solver_settings, tolerance, warm_start, &result.linear_solver,
                nlp->amount_limited(), !gibbs, declared.problem.pressure.free,
                !declared.has_reaction && declared.problem.phases.size() > 1, reporting.positive_liquid_restart && !physical);
            nlp->finish_ipopt(int(initialized), int(returned), predicted, physical);
            nlp->publish_observations(result);
            result.iterations = nlp->iterations();
            result.evaluations = nlp->evaluations();
            result.hessian_calls = nlp->hessian_calls();
            result.convergence.amplification = nlp->regularization_size();
            status = nlp->status();
            fatal = initialized != Ipopt::Solve_Succeeded ||
                (returned <= Ipopt::Invalid_Problem_Definition && returned != Ipopt::Invalid_Number_Detected);
            result.solver_status = solver_status_name(status);
            if (fatal) result.solver_status += (initialized != Ipopt::Solve_Succeeded ? "; Initialize returned "
                : "; OptimizeTNLP returned ") + application_return_name(returned);
            nlp->rethrow_callback_defects();
            if (nlp->step_rule_error()) throw PhaseAmountStepError(*nlp->step_rule_error());
            if (nlp->last_rows()) {
                result.residuals = nlp->last_rows()->values;
                result.classified_residuals = nlp->last_classified();
                result.convergence.residual = maximum_abs(result.classified_residuals);
            }
        }
        if (limits) limits->check();
        const bool acceptable = !fatal && (status == Ipopt::SUCCESS || status == Ipopt::STOP_AT_ACCEPTABLE_POINT
            || status == Ipopt::STOP_AT_TINY_STEP || status == Ipopt::FEASIBLE_POINT_FOUND
            || status == Ipopt::RESTORATION_FAILURE || status == Ipopt::MAXITER_EXCEEDED || status == Ipopt::CPUTIME_EXCEEDED);
        if (core::CalculationWork::stop_at("optimizer endpoint")) throw BudgetExhausted("calculation work budget");
        const auto& optimizer = nlp->solution();
        const auto& cached = nlp->last_prepared();
        const auto& cached_rows = nlp->last_rows();
        const bool reuse = !optimizer.empty() && cached && cached_rows && cached->point == optimizer;
        auto full = optimizer.empty() ? initial : optimizer;
        if (gibbs) full = add_multipliers(declared, full, &result, reuse ? &*cached : nullptr, reuse ? &*cached_rows : nullptr);
        if (attempt && !fatal && (newton || !optimizer.empty())) *attempt = full;

        auto c = declared;
        const auto& bound = nlp->lower_multipliers();
        for (auto& solid : c.solids) if (solid.column) {
            const auto i = *solid.column;
            solid.present = full[i] / c.feed_total > (bound.empty() ? 0.0 : bound[i]);
            if (!solid.present) full[i] = 0.0;
        }
        std::vector<double> lower, upper;
        if (newton) {
            lower.assign(full.size(), -INFINITY);
            upper.assign(full.size(), INFINITY);
            if (!nlp->physical_bounds(lower, upper)) throw BudgetExhausted("Newton bounds evaluation");
            if (gibbs && check_topology(c, full).event != TopologyEvent::None) throw std::domain_error("Newton seed topology");
        }
        const auto prepare = [&](const std::vector<double>& x) {
            if (limits && !limits->spend(limits->evaluations, limits->evaluation_cap))
                throw BudgetExhausted("endpoint evaluation limit");
            ++result.evaluations;
            auto at = c.prepare(x, false, &result.first_numerical_failure);
            auto rows = c.evaluate_at(at);
            return CorrectorPoint{std::move(at), std::move(rows)};
        };
        auto endpoint = acceptable ? correct_rows(c, full, result, scope, limits, newton, trial, lower, upper) : prepare(full);
        bool flipped = false;
        for (std::size_t s = 0; acceptable && s < c.solids.size(); ++s) {
            auto& solid = c.solids[s];
            if (!solid.column || !solid_violates(c, endpoint.phase, s)) continue;
            if (!flipped) full = endpoint.phase.point;
            flipped = true;
            solid.present = !solid.present;
            if (!solid.present) full[*solid.column] = 0.0;
        }
        if (flipped) endpoint = correct_rows(c, full, result, scope, limits, newton, trial, lower, upper);
        if (trial && status == Ipopt::SUCCESS && !newton) {
            const auto before = check_topology(c, full);
            const auto after = check_topology(c, endpoint.phase.point);
            const auto distance = std::max(largest_difference(before.log_packing, after.log_packing),
                largest_difference(before.compositions.front(), after.compositions.front()));
            if (distance > policy::PHASE_COINCIDENCE_DISTANCE.value) {
                auto original = prepare(full);
                if (original.rows.objective < std::min(0.0, endpoint.rows.objective)) endpoint = std::move(original);
            }
        }
        retain_endpoint_rows(c, endpoint.phase, endpoint.rows, result, result.convergence);
        auto topology = endpoint_topology(c, endpoint.phase.point, &endpoint.phase);
        if (attempt && !fatal && (newton || !optimizer.empty())) *attempt = endpoint.phase.point;
        std::vector<std::size_t> held;
        if (gibbs && !newton && status == Ipopt::SUCCESS && !optimizer.empty() && result.diagnostic_options_file.empty()
            && result.convergence.residual > tolerance) {
            const auto box = composition_box(c);
            const auto push = result.solver_settings.at("bound_push");
            full = endpoint.phase.point;
            for (std::size_t i = 0; i < c.rows.size(); ++i) {
                auto& r = c.rows[i];
                if (r.kind != RowKind::Chemical || result.classified_residuals[i] <= tolerance) continue;
                const auto& phase = c.problem.phases[r.phase];
                const auto j = std::find(phase.support.begin(), phase.support.end(), r.index) - phase.support.begin();
                const auto column = c.shape[r.phase].x[j];
                const double bound_x = std::log(box[r.index]);
                if (optimizer[column] - bound_x > push * std::max(1.0, std::abs(bound_x))) continue;
                if (trial) result.bound_species.push_back(r.index);
                if (trial || c.reaction_relaxed_split || kind == Attempt::Warm || topology.event != TopologyEvent::None) continue;
                held.push_back(i);
                r.held_column = column;
                full[column] = std::log(policy::EQUILIBRIUM_HELD_FRACTION.value);
            }
        }
        bool held_valid = true;
        std::optional<CorrectorPoint> unheld;
        if (!held.empty()) {
            unheld.emplace(std::move(endpoint));
            endpoint = correct_rows(c, full, result, scope, limits, false, false, {}, {});
            if (maximum_abs(endpoint.rows.values) > tolerance) held_valid = false;
            bool released = false;
            for (const auto i : held) {
                auto& r = c.rows[i];
                const double x = endpoint.phase.composition[r.phase][r.index];
                if (c.chemical_row(endpoint.phase, r.phase, r.index, x) <= 0.0) {
                    r.held_column.reset();
                    released = true;
                }
            }
            if (held_valid && released) endpoint = correct_rows(c, endpoint.phase.point, result, scope, limits, false, false, {}, {});
            for (const auto i : held) {
                const auto& r = c.rows[i];
                const auto& at = endpoint.phase;
                const double x = at.composition[r.phase][r.index], affinity = c.chemical_row(at, r.phase, r.index, x);
                const double violation = at.amount[r.phase] * x / c.feed_total_at(at) * affinity;
                if (!r.held_column) held_valid &= std::abs(affinity) <= tolerance;
                else if (affinity > 0.0 && violation <= tolerance)
                    result.held_species.push_back({r.phase, r.index, x, affinity, violation});
                else held_valid = false;
            }
        }
        // Reprepare the published coordinates with full supported property derivatives.
        if (core::CalculationWork::stop_at("endpoint publication")) throw BudgetExhausted("calculation work budget");
        endpoint = prepare(endpoint.phase.point);
        auto& convergence = result.convergence;
        retain_endpoint_rows(c, endpoint.phase, std::move(endpoint.rows), result, convergence);
        topology = endpoint_topology(c, endpoint.phase.point, &endpoint.phase);
        if (attempt && !fatal && (newton || !optimizer.empty()) && held.empty()) *attempt = endpoint.phase.point;
        const bool budget = status == Ipopt::MAXITER_EXCEEDED || status == Ipopt::CPUTIME_EXCEEDED;
        convergence.stop = acceptable ? core::classify(convergence.residual, *convergence.criterion, convergence.floor, {}, budget)
            : status == Ipopt::INVALID_NUMBER_DETECTED ? core::Stop::nonfinite
            : status == Ipopt::DIVERGING_ITERATES ? core::Stop::left_domain
            : fatal || status == Ipopt::TOO_FEW_DEGREES_OF_FREEDOM ? core::Stop::infeasible : core::Stop::stalled;
        result.requested_tolerance_met = convergence.residual <= tolerance;
        result.message = core::describe(convergence);
        if (!held_valid) held_refusal(result, core::Stop::stalled, "held_complementarity", "held classification did not settle");
        const bool admitted = held_valid && acceptable && (convergence.stop == core::Stop::converged
            || (!newton && status == Ipopt::SUCCESS && convergence.stop == core::Stop::converged_to_floor));
        result.candidate = admitted ? Candidate::Admitted : fatal ? Candidate::Absent : Candidate::Refused;
        if (newton && admitted) result.solver_status = "NEWTON_CONVERGED";
        if (!gibbs) result.constraint_multipliers = newton ? std::vector<double>(c.rows.size()) : nlp->constraint_multipliers();
        result = publish_endpoint(c, endpoint.phase, std::move(result), scope, limits, topology);
        if (result.success && !held.empty()) {
            const auto branches = check_density_branches(declared, result, {}, true, scope, limits);
            if (!branches.accepted) {
                result.message = branches.message;
                refuse(result);
            }
        }
        if (unheld) {
            if (result.success) {
                if (attempt) *attempt = endpoint.phase.point;
            } else {
                result.held_species.clear();
                retain_endpoint_rows(declared, unheld->phase, std::move(unheld->rows), result, result.convergence);
                result.requested_tolerance_met = result.convergence.residual <= tolerance;
            }
        }
        if (!result.success) {
            auto& stop = result.convergence;
            if (status == Ipopt::CPUTIME_EXCEEDED) stop.limit = core::WorkLimit::deadline;
            if (status == Ipopt::MAXITER_EXCEEDED
                && result.solver_settings.at("max_iter") == static_cast<double>(std::min(remaining, cap)))
                stop.limit = limits && remaining <= cap ? core::WorkLimit::iterations : core::WorkLimit::attempt_iterations;
            result.retry = retry_after(result.attempt, declared.has_reaction, acceptable, fatal, status,
                result.topology_event, stop.stop, result.candidate);
        } else if (!newton && held.empty() && *result.requested_tolerance_met) {
            result.optimizer_state = nlp->optimizer_state();
        }
    } catch (const BudgetExhausted& error) {
        result.message = error.what();
        reject_elapsed(result, scope, limits);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        if (Ipopt::IsValid(nlp)) nlp->publish_observations(result);
        core::retain_failure(result.first_numerical_failure, error, "equilibrium driver");
        result.message = error.what();
        refuse(result);
        if (!newton) result.failure = std::current_exception();
    }
    return finish();
}

EquilibriumResult recover_physical_amounts(
    const CompiledSystem& compiled, EquilibriumResult result, bool eligible, core::Scope& scope,
    const std::vector<double>* restart, const DriverLimits* limits, std::vector<double>* attempt,
    bool admit_density, std::size_t* declarations, std::size_t declaration_budget,
    bool* invoked, Work counts, EquilibriumAttemptReporting reporting
) {
    const auto exhausted = [&] {
        return core::CalculationWork::stop_at("physical amount retry")
            || (limits && (limits->expired() || limits->iterations_spent()
                || (limits->recovery && limits->caps_spent())));
    };
    if (result.success || !eligible || !compiled.has_reaction || compiled.feasibility_cell()
        || !compiled.solids.empty() || exhausted()
        || (declarations && *declarations >= declaration_budget)) return result;
    if (declarations) ++*declarations;
    if (invoked) *invoked = false;
    core::Scope retry_scope("reacting_physical_amount_retry");
    StageWork work;
    work.add(result, counts);
    auto retried = structural_result(compiled, scope);
    retried.convergence.residual = std::numeric_limits<double>::quiet_NaN();
    std::vector<double> raw;
    const char* stage = "initialization";
    std::optional<std::string> cause;  // the failed stage's cause
    try {
        auto initial = restart ? *restart : boundary_start(compiled, true, limits, &work);
        if (exhausted()) cause = "work budget exhausted before physical-mol retry";
        else {
            stage = "driver";
            if (invoked) *invoked = true;
            auto driven = run_driver_once(compiled, std::move(initial), retried, retry_scope,
                &raw, limits, Attempt::PhysicalAmounts, {}, false, false, reporting);
            if (driven.failure) { cause = std::move(driven.message); driven.message = retried.message; }
            retried = std::move(driven);
        }
        if (!cause && retried.success && admit_density) {
            stage = "density branch admission";
            auto branches = check_density_branches(compiled, retried, {}, true, retry_scope, limits);
            if (!branches.accepted) cause = std::move(branches.message);
        }
        if (!cause && limits && limits->expired()) cause = "elapsed work budget exhausted";
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(retried.first_numerical_failure, error, "physical amount retry");
        cause = error.what();
    }
    if (cause) {
        if (!core::CalculationWork::stopped())
            core::retain_failure(retried.first_numerical_failure, *cause, "physical amount retry");
        retried.message = std::string(stage) + " failed: " + *cause + "; driver: " + retried.message;
        refuse(retried);
    }
    if (attempt && !raw.empty()) *attempt = std::move(raw);
    else if (attempt) {
        retried.topology_event = result.topology_event;
        retried.topology_phase = result.topology_phase;
        retried.topology_pair = result.topology_pair;
    }
    retried.message += "; amount chart physical_mol; retry after start_amount: " + result.message;
    return std::move(work).select(std::move(retried));
}

EquilibriumResult run_driver(
    const CompiledSystem& compiled,
    std::vector<double> initial, EquilibriumResult result, core::Scope& scope,
    std::vector<double>* attempt, const DriverLimits* limits, Attempt kind,
    std::shared_ptr<const OptimizerState> warm, bool predicted, bool refine_trial, Retry runs, EquilibriumAttemptReporting reporting
) {
    if (kind == Attempt::Newton) warm.reset();
    DriverLimits shared{static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value),
                        std::chrono::steady_clock::time_point::max()};
    const auto* work = limits ? limits : warm ? &shared : nullptr;
    auto selected = [&] {
        if (!warm) return run_driver_once(compiled, initial, result, scope, attempt, work, kind, {}, predicted, refine_trial, reporting);
        core::Scope warm_scope("equilibrium_warm_attempt");
        return run_driver_once(compiled, initial, result, warm_scope, attempt, work, Attempt::Warm, warm, predicted, refine_trial, reporting);
    }();
    if (!selected.success && warm && (selected.attempt == Attempt::Warm || selected.failure)) {
        if (core::CalculationWork::stop_at("warm fallback") || (work && work->expired())) return selected;
        StageWork stages;
        stages.add(selected);
        core::Scope cold_scope("equilibrium_cold_fallback");
        return std::move(stages).select(run_driver_once(compiled, std::move(initial), std::move(result), cold_scope,
            attempt, work, Attempt::Cold, {}, predicted, refine_trial, reporting));
    }
    if (runs == Retry::PhysicalAmounts && kind != Attempt::Newton && selected.retry == Retry::PhysicalAmounts)
        return recover_physical_amounts(compiled, std::move(selected), true, scope, &initial, work, attempt, false,
            nullptr, 0, nullptr, Work::Accumulated, reporting);
    return selected;
}


// Direct admission of a critical-equation candidate (EqID critical_equations) in place of the density-root
// rule, which refuses P_rho = 0: a regular augmented Jacobian and one lowest zero eigenvalue of M, read from the
// mode rows' u columns, within |lambda| <= ||M u||/||u|| + C eps ||M||, above no resolved negative one. No
// stability certificate; the record is retained either way.
BranchCheck admit_null_mode(const CompiledSystem& compiled, EquilibriumResult& result) {
    using Dense = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    const auto n = static_cast<Eigen::Index>(result.coordinates.size()), c = static_cast<Eigen::Index>(compiled.mode_count);
    const auto jacobian = compiled.jacobian(result.coordinates);
    const Eigen::Map<const Dense> J(jacobian.data(), n, n);
    const auto prepared = compiled.prepare(result.coordinates);
    const auto spectrum = helmholtz_spectrum(prepared.derivative[0], prepared.composition[0], compiled.problem.phases[0].support, compiled.feed_composition);
    const auto& M = spectrum.matrix;
    const Eigen::Map<const Eigen::VectorXd> u(result.coordinates.data() + compiled.mode_offset(), c);
    const auto lu = J.fullPivLu();
    const Eigen::VectorXd right = Eigen::VectorXd::Ones(n), solution = lu.solve(right);
    const auto singular = J.jacobiSvd().singularValues();
    HelmholtzModeRecord record;
    record.eigenvalues.assign(spectrum.values.data(), spectrum.values.data() + c);
    record.mode.assign(u.data(), u.data() + c);
    record.zero_band = (M * u).norm() / u.norm() + static_cast<double>(c) * std::numeric_limits<double>::epsilon() * M.norm();
    record.rank = static_cast<std::size_t>(lu.rank());
    result.last_rank = core::numerical_rank(lu, compiled.problem.critical ? "critical" : "diffusive_spinodal");
    record.condition_estimate = singular(0) / singular(n - 1);
    record.backward_error = core::backward_error((J * solution - right).cwiseAbs().maxCoeff(),
        J.cwiseAbs().rowwise().sum().maxCoeff(), solution.cwiseAbs().maxCoeff(), 1.0);
    if (compiled.problem.critical) {
        result.critical.emplace();
        static_cast<HelmholtzModeRecord&>(*result.critical) = record;
        result.critical->cubic = result.residuals.back();
    } else {
        SpinodalSearch attempted;
        const auto* carried = result.spinodal ? &result.spinodal->search : nullptr;
        try {
            attempted = spinodal_search(compiled, nullptr, result.molar_densities[0], carried, &attempted);
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            if (!carried && compiled.spinodal_diagnostics()) attempted = *compiled.spinodal_diagnostics();
            result.spinodal.emplace();
            result.spinodal->search = std::move(attempted);
            core::retain_failure(result.first_numerical_failure, error, "spinodal search");
            return {false, false, error.what()};
        }
        result.spinodal.emplace();
        static_cast<HelmholtzModeRecord&>(*result.spinodal) = record;
        result.spinodal->search = std::move(attempted);
        result.spinodal->normalized_null_residual = (M * u).norm() / M.norm();
    }
    BranchCheck outcome;
    if (record.rank != static_cast<std::size_t>(n))
        outcome.message = "augmented null-mode Jacobian is singular (rank " + std::to_string(record.rank) + ")";
    else if (compiled.problem.spinodal && (!((M * u).norm() / M.norm() <= policy::EQUILIBRIUM_ROW_RESIDUAL.value)
        || std::abs(u.squaredNorm() - 1) > policy::EQUILIBRIUM_ROW_RESIDUAL.value
        || result.molar_densities[0] < result.spinodal->search.lower || result.molar_densities[0] > result.spinodal->search.upper))
        outcome.message = "spinodal null mode or density bracket not satisfied";
    else if (!(std::abs(record.eigenvalues[0]) <= record.zero_band))
        outcome.message = "lowest eigenvalue of M is not a resolved zero";
    else if (c > 1 && !(record.eigenvalues[1] > record.zero_band))
        outcome.message = "second eigenvalue of M is not resolved positive";
    else {
        outcome.accepted = true;
        result.message += compiled.problem.critical ? "; critical-equation candidate, no stability certificate" : "; diffusive spinodal, no global stability certificate";
    }
    return outcome;
}

namespace {

// A cold reactive boundary at fixed T and free P: the phases present (nonzero amount) alone, in reaction
// equilibrium at the pressure seed, are the solution's present phases up to their pressure dependence. Their
// compositions replace the caller's guesses before the ordinary boundary start, and an unguessed zero-amount
// phase starts from the first present phase on its support (#152); none if any of it fails. It spends `limits`.
std::optional<std::vector<double>> speciated_start(const CompiledSystem& compiled, const DriverLimits* limits, StageWork& stages, bool correct_dense = false) {
    const auto& problem = compiled.problem;
    EquilibriumProblem present = problem;
    present.phases.erase(std::remove_if(present.phases.begin(), present.phases.end(),
        [](const PhaseSpec& phase) { return phase.is_zero_pinned(); }), present.phases.end());
    if (!compiled.has_reaction || !problem.pressure.free || problem.temperature.free || present.phases.empty()
        || present.phases.size() == problem.phases.size()) return std::nullopt;
    present.pressure = FreeValue::fixed(compiled.seed_pressure());
    try {
        const auto solved = try_solve_compiled(compile_problem(*compiled.model, present), std::nullopt, nullptr, limits);
        if (solved.failure) {
            stages.observe(solved);
            with_failure(solved.failure, [&](const std::exception& error) { core::retain_failure(stages.first_numerical_failure, error, "speciated start"); });
            return std::nullopt;
        }
        stages.add(solved);
        if (!solved.success || core::CalculationWork::stop_at("speciated boundary start")) return std::nullopt;
        const std::size_t components = compiled.model->parameters().component_count();
        CompiledSystem seeded = compiled;
        std::size_t index = 0;
        for (auto& phase : seeded.problem.phases) {
            const bool guessed = phase.composition_guess.size() == phase.support.size();
            if (phase.is_zero_pinned() && guessed) continue;
            const std::size_t source = phase.is_zero_pinned() ? 0 : index++;
            phase.composition_guess.clear();
            phase.declared_composition_guess = false;
            for (const std::size_t i : phase.support) phase.composition_guess.push_back(solved.mole_fractions[source * components + i]);
        }
        return boundary_start(seeded, true, limits, &stages, {}, correct_dense);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(stages.first_numerical_failure, error, "speciated start");
        return std::nullopt;
    }
}

std::optional<std::vector<double>> zero_pinned_liquid_start(
    const CompiledSystem& compiled, core::Scope& scope, const DriverLimits* limits, StageWork& stages
) {
    const auto& problem = compiled.problem;
    if (!compiled.has_reaction || problem.temperature.free || !problem.pressure.free || !problem.pressure.absent
        || problem.phases.size() != 2 || problem.volume_m3 || problem.envelope || !problem.solids.empty())
        return std::nullopt;
    for (const auto& phase : problem.phases)
        if (!phase.composition_guess.empty() || phase.packing_guess) return std::nullopt;
    const std::size_t l = problem.phases.front().kind == PhaseKind::Liquid ? 0 : 1, v = 1 - l;
    const auto& liquid = problem.phases[l];
    const auto& vapor = problem.phases[v];
    if (liquid.kind != PhaseKind::Liquid || !liquid.is_zero_pinned()
        || vapor.kind != PhaseKind::Vapor || !vapor.is_free()) return std::nullopt;

    // With zero liquid, B_v n_v = B_v n_feed uniquely gives n_v = n_feed on this support.
    const auto& y = compiled.feed_composition;
    const auto fed = std::count_if(y.begin(), y.end(), [](double x) { return x > 0.0; });
    if (static_cast<std::size_t>(fed) != vapor.support.size() || compiled.B.size() < vapor.support.size())
        return std::nullopt;
    Eigen::MatrixXd inventory(compiled.B.size(), vapor.support.size());
    for (std::size_t j = 0; j < vapor.support.size(); ++j) {
        const auto i = vapor.support[j];
        if (!(y[i] > 0.0) || std::find(liquid.support.begin(), liquid.support.end(), i) == liquid.support.end())
            return std::nullopt;
        for (std::size_t k = 0; k < compiled.B.size(); ++k) inventory(k, j) = compiled.B[k][i];
    }
    if (inventory.fullPivLu().rank() != inventory.cols()) return std::nullopt;

    const auto& model = *compiled.model;
    const double t = compiled.seed_temperature(), p = compiled.seed_pressure();
    auto source = problem;
    source.pressure = FreeValue::fixed(p);
    source.phases = {liquid};
    source.phases.front().amount = AmountSpec::free();
    const auto refuse = [&](const char* cause) {
        core::retain_failure(stages.first_numerical_failure, cause, "reacting dew start");
        scope.probe("reacting_dew_start", {}, 0, cause);
        return std::nullopt;
    };
    try {
        const auto solved = try_solve_compiled(compile_problem(model, source), std::nullopt, nullptr, limits);
        stages.add(solved);
        if (solved.failure) std::rethrow_exception(solved.failure);
        if (!solved.has_state()) return refuse(solved.message.c_str());
        if (core::CalculationWork::stop_at("reacting dew start")) return std::nullopt;
        if (limits) limits->check();
        const auto root = declared_root(model, t, p, y, PhaseKind::Vapor);
        core::retain_first(stages.first_numerical_failure, root.first_numerical_failure);
        const auto& x = solved.mole_fractions;
        const double eta_l = model.packing_fraction_coefficient(t, x) * solved.molar_densities.front();
        const double eta_v = model.packing_fraction_coefficient(t, y) * root.molar_density;
        if (!admitted_packing_fraction(eta_l) || !admitted_packing_fraction(eta_v) || eta_l <= eta_v)
            return refuse("reacting dew start requires liquid packing above vapor packing on the declared branches");
        auto point = compiled.generic_point();
        for (std::size_t j = 0; j < liquid.support.size(); ++j) {
            const double fraction = x[liquid.support[j]];
            if (!(fraction > 0.0)) return refuse("single-liquid source lost a dew liquid species");
            point[compiled.shape[l].x[j]] = std::log(fraction);
        }
        for (std::size_t j = 0; j < vapor.support.size(); ++j)
            point[compiled.shape[v].x[j]] = std::log(y[vapor.support[j]]);
        point[*compiled.shape[v].amount] = compiled.feed_total;
        point[compiled.shape[l].volume] = std::log(eta_l);
        point[compiled.shape[v].volume] = std::log(eta_v);
        scope.probe("reacting_dew_start", {p, solved.molar_densities.front(), root.molar_density,
            static_cast<double>(solved.iterations)});
        return point;
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(stages.first_numerical_failure, error, "reacting dew start");
        scope.probe("reacting_dew_start", {}, 0, error.what());
        return std::nullopt;
    }
}

}  // namespace

TopologyCheck check_topology(const CompiledSystem& compiled, const std::vector<double>& full) {
    return endpoint_topology(compiled, full);
}

// Observe only frozen returned states; isolated work never enters search accounting.
template <typename Model>
static void observe_endpoint(const Model& model, const CompiledSystem* compiled,
    EquilibriumResult& result, core::Scope& scope, std::uint32_t attempt = 0) noexcept {
    if (!scope.diagnostics_on() || !result.has_state() || result.numerical_estimates) return;
    scope.observe([&] {
        result.numerical_estimates = compiled ? equilibrium_numerical_estimates(*compiled, result)
            : equilibrium_numerical_estimates(model, result);
        const auto& e = *result.numerical_estimates;
        scope.probe("solved_endpoint_jacobian", {static_cast<double>(e.dimension), static_cast<double>(e.dimension),
            static_cast<double>(e.rank), e.condition}, attempt, e.cause.c_str());
    });
}

EquilibriumResult solve_equilibrium(const HelmholtzModel& model, const EquilibriumProblem& request,
                                    const std::optional<EquilibriumResult>& start, const std::vector<std::string>& component_ids,
                                    std::optional<std::size_t> work_limit, std::optional<std::size_t> branch_end_work_limit) {
    if (branch_end_work_limit && (!*branch_end_work_limit || !work_limit || !start))
        throw std::invalid_argument("positive branch_end_work_limit requires work_limit and an admitted bubble start");
    if (!work_limit) {
        std::optional<CompiledSystem> compiled;
        return solve_equilibrium_retaining_compiled(model, request, compiled, start, component_ids);
    }
    if (!*work_limit || !supports_work_limit(request) || model.parameters().component_count() < 2)
        throw std::invalid_argument("positive work_limit requires a declared mixture bubble");
    core::Scope scope("solve_equilibrium");
    core::CalculationWork::Limit limit{*work_limit};
    core::CalculationWork work(true, &limit);
    const auto compiled = compile_problem(model, request);
    EquilibriumAttemptReporting reporting;
    if (component_ids.size() == model.parameters().component_count()) reporting.composition_bound_species = &component_ids;
    auto seed = start;
    if (seed && seed->optimizer_state && seed->optimizer_state->model != model.identity()) seed->optimizer_state.reset();
    auto result = core::CalculationWork::stop_at("after compilation") ? structural_result(compiled, scope)
        : seed ? solve_from_feed_increment(compiled, *seed, scope, branch_end_work_limit)
               : try_solve_compiled(compiled, {}, &scope, nullptr, {}, false, true, reporting);
    if (work.units() > *work_limit) core::CalculationWork::stop_at("return");
    // A work stop determines request availability even when the last classified rows converged.
    result.convergence.stop = limit.boundary ? core::Stop::budget_exhausted : result.convergence.stop;
    if (limit.boundary) {
        result.message.insert(0, std::string("bubble work allowance exhausted at ") + limit.boundary
            + (result.message.empty() ? "" : "; "));
        refuse(result);
    }
    scope.probe("bubble_work", {static_cast<double>(work.units()), static_cast<double>(*work_limit)}, 0, limit.boundary ? limit.boundary : "");
    scope.finish(result.convergence);
    return result;
}

EquilibriumResult solve_equilibrium_retaining_compiled(const HelmholtzModel& model, const EquilibriumProblem& request,
    std::optional<CompiledSystem>& compiled, const std::optional<EquilibriumResult>& start,
    const std::vector<std::string>& component_ids, const CompiledSystem* prepared) {
    core::Scope scope("solve_equilibrium");  // compilation belongs to the solve's span
    EquilibriumAttemptReporting reporting;
    if (!request.discovery || request.prescribed_liquid_composition) {
        compiled = prepared ? refresh_problem(model, request, component_ids, *prepared) : compile_problem(model, request);
        if (component_ids.size() == model.parameters().component_count()) reporting.composition_bound_species = &component_ids;
    }
    auto result = request.discovery ? discover_phases(model, request) : solve_compiled(*compiled, start, &scope, nullptr,
        !request.prescribed_liquid_composition && start && start->belongs_to(model) && start->success && start->requested_tolerance_met.value_or(false)
            ? start->optimizer_state : nullptr, !start, true, reporting);
    if (scope.diagnostics_on() && !scope.nested("solve_equilibrium"))
        observe_endpoint(model, (!request.discovery || request.prescribed_liquid_composition) && compiled ? &*compiled : nullptr, result, scope);
    return result;
}

EquilibriumResult solve_equilibrium(const HelmholtzModel& model, const EquilibriumProblem& request,
    const std::optional<EquilibriumResult>& start, const std::vector<std::string>& component_ids, const CompiledSystem& prepared) {
    std::optional<CompiledSystem> compiled;
    return solve_equilibrium_retaining_compiled(model, request, compiled, start, component_ids, &prepared);
}

EquilibriumResult solve_equilibrium(const IdealMoleFraction& model, const EquilibriumProblem& request,
                                    const std::optional<EquilibriumResult>& start) {
    if (start) throw std::invalid_argument("ideal previous-result starts unsupported before calculation");
    core::Scope scope("solve_equilibrium");
    const auto compiled = compile_problem(model, request);
    auto result = solve_compiled(compiled, std::nullopt, &scope);
    observe_endpoint(model, &compiled, result, scope);
    return result;
}

bool newton_eligible(const CompiledSystem& compiled) {
    const auto& p = compiled.problem;
    if (!compiled.feasibility_cell() || compiled.unknown_count() != compiled.rows.size()
        || compiled.has_caloric_condition() || p.critical || p.spinodal || p.envelope || p.azeotrope || p.discovery
        || compiled.has_reaction || compiled.has_ions || p.phases.size() != 2 || compiled.free_intensive_count != 1) return false;
    const auto& a = p.phases[0]; const auto& b = p.phases[1];
    return a.kind != b.kind && ((a.is_zero_pinned() && b.is_free()) || (b.is_zero_pinned() && a.is_free()));
}

bool one_component_two_density_eligible(const CompiledSystem& c) {
    return !c.ideal && c.model && !c.model->parameters().ideal_gas && newton_eligible(c)
        && c.component_count() == 1 && !c.problem.source_reference && c.solids.empty()
        && c.problem.temperature.is_positive() && !c.problem.temperature.free && c.problem.pressure.free
        && c.problem.phases[0].support == std::vector<std::size_t>{0}
        && c.problem.phases[1].support == std::vector<std::size_t>{0};
}

namespace {
template<class Real>
struct TwoDensityRows {
    Eigen::Matrix<Real, 2, 1> values;
    Eigen::Matrix<Real, 2, 2, Eigen::RowMajor> jacobian;
    Real floor;
};

// Fixed-T coexistence after eliminating pressure, the common chemical multiplier,
// normalization and the feed amount. The two coordinates are ln(rho).
template<class Real>
TwoDensityRows<Real> two_density_rows(const PureIsothermalValues<Real>& l, const PureIsothermalValues<Real>& v,
    Real vl, Real vv, Real ul, Real uv, Real temperature) {
    const Real rt = GAS_CONSTANT_J_PER_MOL_K * temperature;
    const Real dp = (l.pressure - v.pressure) * vl / rt;
    const Real gl = vl * l.derivative.gradient[1];
    const Real gv = vv * v.derivative.gradient[1];
    const Real dm = (ul - uv) + (l.derivative.value - v.derivative.value) - (gl - gv);
    const Real kl = l.pressure_density_derivative / rt;
    const Real kv = v.pressure_density_derivative / rt;
    const Real scale = 1.0 + wide_math::abs(ul - uv) + wide_math::abs(l.derivative.value)
        + wide_math::abs(v.derivative.value) + wide_math::abs(gl) + wide_math::abs(gv);
    TwoDensityRows<Real> rows;
    rows.values << dp, dm;
    rows.jacobian << kl - dp, -vl / vv * kv, kl, -kv;
    rows.floor = std::numeric_limits<Real>::epsilon() * scale
        + vl * l.derivative.gradient_floor + vv * v.derivative.gradient_floor;
    return rows;
}

template<class Real, class Factor>
LinearSolveDiagnostics two_density_diagnostics(const TwoDensityRows<Real>& rows, const Factor& factor,
    std::size_t refinements = 0, Real export_shift = 0) {
    const Eigen::Matrix<Real, 2, 2> inverse = factor.inverse();
    const Real inverse_norm = inverse.cwiseAbs().rowwise().sum().maxCoeff();
    const Real norm = rows.values.cwiseAbs().maxCoeff();
    return {"one_component_two_density_reduction", "", double(norm), double(rows.floor), double(inverse_norm),
        double(rows.jacobian.cwiseAbs().rowwise().sum().maxCoeff() * inverse_norm),
        double(inverse_norm * (norm + rows.floor) + export_shift), std::numeric_limits<Real>::digits,
        refinements, "endpoint"};
}

void spend_saturation_evaluation(EquilibriumResult& result, const DriverLimits* limits) {
    if (limits) {
        limits->check();
        if (!limits->spend(limits->evaluations, limits->evaluation_cap)) throw BudgetExhausted("two-density evaluation limit");
    }
    ++result.evaluations;
}

void spend_saturation_iteration(EquilibriumResult& result, const DriverLimits* limits) {
    if (result.iterations >= policy::EQUILIBRIUM_MAX_ITERATIONS.value
        || (limits && (limits->expired() || limits->iterations_spent())))
        throw BudgetExhausted("two-density iteration limit");
    if (limits) ++limits->consumed;
    ++result.iterations;
}

// Near coalescence, a small mechanical and chemical defect can still move both
// roots materially. Keep the same two rows and factorization in a wider chart
// only when binary64 cannot resolve the returned log densities.
PhasePoint refine_two_density(const CompiledSystem& c, const PhasePoint& at, const std::vector<double>& logs,
    std::size_t vapor, double shift, EquilibriumResult& result, const DriverLimits* limits) {
    using Real = WiderScalar;
    using Vector = Eigen::Matrix<Real, 2, 1>;
    [[maybe_unused]] const core::ScopedX87Precision precision;
    const std::size_t liquid = 1 - vapor;
    const Real t = at.temperature;
    const auto evaluate = [&](const Vector& u) {
        spend_saturation_evaluation(result, limits);
        if (!(u[0] > u[1])) throw std::domain_error("two-density ordering");
        const Real vl = wide_math::exp(-u[0]);
        const Real vv = wide_math::exp(-u[1]);
        const auto l = c.model->pure_isothermal(t, vl);
        const auto v = c.model->pure_isothermal(t, vv);
        core::retain_first(result.first_numerical_failure, l.derivative.first_numerical_failure);
        core::retain_first(result.first_numerical_failure, v.derivative.first_numerical_failure);
        return std::tuple{two_density_rows(l, v, vl, vv, u[0], u[1], t), v.pressure, v.chemical_potential_over_rt};
    };
    Vector u{Real(logs[liquid]), Real(logs[vapor])};
    auto evaluated = evaluate(u);
    for (std::size_t k = 0;; ++k) {
        if (limits) limits->check();
        const auto& [rows, pressure, potential] = evaluated;
        const auto factor = rows.jacobian.fullPivLu();
        if (factor.rank() != 2) throw std::domain_error("two-density Jacobian rank");
        const Vector d = factor.solve(-rows.values);
        const Real norm = rows.values.cwiseAbs().maxCoeff();
        if (norm <= rows.floor || d.cwiseAbs().maxCoeff() <= policy::EQUILIBRIUM_POLISH_CORRECTION.value) {
            auto x = at.point;
            x[c.shape[liquid].volume] = double(u[0] + shift);
            x[c.shape[vapor].volume] = double(u[1] + shift);
            x[c.primal_size - 1] = double(pressure);
            x[c.primal_size] = double(potential + at.standard.derivative[0][0]);
            spend_saturation_evaluation(result, limits);
            auto endpoint = c.prepare(x, true, &result.first_numerical_failure);
            Vector exported(wide_math::log(Real(1.0 / endpoint.volume[liquid])),
                            wide_math::log(Real(1.0 / endpoint.volume[vapor])));
            const auto observed = std::get<0>(evaluate(exported));
            const auto returned = observed.jacobian.fullPivLu();
            if (returned.rank() != 2) throw std::domain_error("exported two-density Jacobian rank");
            result.linear_solve_diagnostics =
                two_density_diagnostics(observed, returned, k, Real((exported - u).cwiseAbs().maxCoeff()));
            return endpoint;
        }
        spend_saturation_iteration(result, limits);
        bool accepted = false;
        for (double alpha : {1.0, 0.5, 0.25}) {
            const Vector next = u + Real(alpha) * d;
            if (!(next[0] > next[1]) || next == u) continue;
            auto trial = evaluate(next);
            if (std::get<1>(trial) > 0 && std::get<0>(trial).values.cwiseAbs().maxCoeff() < norm) {
                u = next;
                evaluated = std::move(trial);
                accepted = true;
                break;
            }
        }
        if (!accepted) throw std::domain_error("two-density correction did not contract at working precision");
    }
}
}  // namespace

OneComponentTwoDensityPoint one_component_two_density_point(const CompiledSystem& c, const std::vector<double>& u,
    std::optional<core::Convergence>* first, const PhasePoint* layout, std::optional<double> log_coefficient) {
    if (u.size() != 2) throw std::invalid_argument("two-density point requires two log densities");
    const std::size_t liquid = c.problem.phases[0].kind == PhaseKind::Liquid ? 0 : 1;
    const auto vapor = 1 - liquid;
    if (!all_numeric(u) || !(u[liquid] > u[vapor])) throw std::domain_error("two-density ordering");
    const double t = c.problem.temperature.value;
    const double shift = log_coefficient ? *log_coefficient : std::log(c.model->packing_fraction_coefficient(t, {1.0}));
    auto point = layout ? layout->point : c.generic_point();
    for (std::size_t p = 0; p < 2; ++p) {
        const auto& shape = c.shape[p];
        point[shape.x.front()] = 0.0;
        point[shape.volume] = shift + u[p];
        if (shape.amount) point[*shape.amount] = c.feed_total;
    }
    auto at = c.prepare(point, true, first);
    const auto& l = at.pure[liquid];
    const auto& v = at.pure[vapor];
    auto rows = two_density_rows(l, v, at.volume[liquid], at.volume[vapor], u[liquid], u[vapor], t);
    if (liquid != 0) rows.jacobian.col(0).swap(rows.jacobian.col(1));
    at.point[c.primal_size] = v.chemical_potential_over_rt + at.standard.derivative[0][0];
    at.pressure = at.point[c.primal_size - 1] = v.pressure;
    return {std::move(at), {rows.values[0], rows.values[1]},
        std::vector<double>(rows.jacobian.data(), rows.jacobian.data() + 4), rows.floor};
}

EquilibriumResult one_component_two_density_attempt(const CompiledSystem& c, const std::vector<double>& initial,
    const EquilibriumResult& structural, core::Scope& scope, const DriverLimits* limits) {
    auto result = structural;
    result.attempt = Attempt::Newton;
    result.convergence.residual = NAN;
    core::stopping_criterion(result.convergence, c.problem.solver_options, policy::row);
    const auto evaluate = [&](const std::vector<double>& x, const PhasePoint* layout, double shift) {
        spend_saturation_evaluation(result, limits);
        return one_component_two_density_point(c, x, &result.first_numerical_failure, layout, shift);
    };
    try {
        const double shift = std::log(c.model->packing_fraction_coefficient(c.problem.temperature.value, {1.0}));
        std::vector<double> u{initial[c.shape[0].volume] - shift, initial[c.shape[1].volume] - shift};
        const std::size_t vapor = c.problem.phases[0].kind == PhaseKind::Vapor ? 0 : 1;
        auto at = evaluate(u, nullptr, shift);
        auto substituted = u;
        substituted[vapor] += at.rows[1];
        try {
            auto candidate = evaluate(substituted, &at.phase, shift);
            if (candidate.phase.pressure > 0.0 && maximum_abs(candidate.rows) < maximum_abs(at.rows)) {
                u = std::move(substituted);
                at = std::move(candidate);
            }
        } catch (const BudgetExhausted&) {
            throw;
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            core::retain_failure(result.first_numerical_failure, error, "two-density vapor seed");
        }
        const double tolerance = result.convergence.criterion->value;
        const auto cap = static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value);
        for (std::size_t step = 0; step < cap; ++step) {
            if (limits && (limits->expired() || limits->iterations_spent())) throw BudgetExhausted("two-density work limit");
            auto& convergence = result.convergence;
            retain_endpoint_rows(c, at.phase, c.evaluate_at(at.phase), result, convergence);
            const double norm = maximum_abs(at.rows);
            using Matrix = Eigen::Matrix<double, 2, 2, Eigen::RowMajor>;
            const Eigen::Map<const Matrix> j(at.jacobian.data());
            if (!j.allFinite() || !std::isfinite(norm)) throw std::domain_error("two-density nonfinite rows or Jacobian");
            const auto factor = j.fullPivLu();
            result.last_rank = core::numerical_rank(factor, "log_density");
            if (factor.rank() != 2) throw std::domain_error("two-density Jacobian rank");
            const Eigen::Vector2d delta = factor.solve(-Eigen::Vector2d(at.rows[0], at.rows[1]));
            const bool ready = convergence.residual <= tolerance && at.phase.pressure > 0.0;
            if (ready && (delta.lpNorm<Eigen::Infinity>() <= policy::EQUILIBRIUM_POLISH_CORRECTION.value
                || norm <= at.floor || u == shifted_coordinates(u, delta, 1.0))) {
                result.linear_solve_diagnostics = two_density_diagnostics(
                    TwoDensityRows<double>{Eigen::Vector2d(at.rows[0], at.rows[1]), j, at.floor}, factor);
                if (result.linear_solve_diagnostics->forward_error_estimate > policy::TWO_DENSITY_FORWARD_ERROR.value
                    && std::numeric_limits<WiderScalar>::digits > std::numeric_limits<double>::digits) {
                    core::ConditioningObservation warning{"two-density saturation", "", "infinity", "inverse action"};
                    warning.controls = {at.phase.temperature};
                    warning.error = result.linear_solve_diagnostics->forward_error_estimate;
                    warning.criterion = policy::TWO_DENSITY_FORWARD_ERROR.name;
                    warning.criterion_value = policy::TWO_DENSITY_FORWARD_ERROR.value;
                    core::observe_conditioning(*result.last_rank, warning, u);
                    at.phase = refine_two_density(c, at.phase, u, vapor, shift, result, limits);
                    retain_endpoint_rows(c, at.phase, c.evaluate_at(at.phase), result, convergence);
                    if (!(convergence.residual <= tolerance)) throw std::domain_error("two-density exported rows miss the caller criterion");
                }
                auto& rank = *result.last_rank;
                rank.observation.point_kind = "endpoint";
                rank.observation.available = std::isfinite(result.linear_solve_diagnostics->forward_error_estimate);
                rank.observation.precision_bits = result.linear_solve_diagnostics->precision_bits;
                rank.observation.condition = result.linear_solve_diagnostics->condition_estimate;
                rank.observation.error = result.linear_solve_diagnostics->forward_error_estimate;
                core::retain_rank(result.rank_records, rank);
                convergence.stop = core::Stop::converged;
                convergence.iterations = result.iterations;
                convergence.evaluations = result.evaluations;
                result.last_full_evaluation = convergence;
                result.requested_tolerance_met = true;
                result.candidate = Candidate::Admitted;
                result.solver_status = "NEWTON_CONVERGED";
                result.constraint_multipliers.assign(c.rows.size(), 0.0);
                result.message = core::describe(convergence);
                result = publish_candidate(c, at.phase, std::move(result), scope, limits);
                if (result.success) {
                    const auto branch = check_density_branches(c, result, {}, true, scope, limits);
                    if (!branch.accepted) throw std::domain_error(branch.message);
                    for (const auto rho : result.molar_densities)
                        result.phase_pressures.push_back(c.model->pure_isothermal(*result.temperature, 1.0 / rho).pressure);
                }
                scope.finish(result.convergence);
                return result;
            }
            if (!delta.allFinite()) throw std::domain_error("two-density nonfinite direction");
            spend_saturation_iteration(result, limits);
            bool moved = false;
            for (double damping : {1.0, 0.5, 0.25, 0.125}) {
                auto trial = shifted_coordinates(u, delta, damping);
                try {
                    auto candidate = evaluate(trial, &at.phase, shift);
                    if (candidate.phase.pressure <= 0.0 || !(maximum_abs(candidate.rows) < norm)) continue;
                    u = std::move(trial);
                    at = std::move(candidate);
                    moved = true;
                    break;
                } catch (const BudgetExhausted&) {
                    throw;
                } catch (const std::exception& error) {
                    rethrow_driver_defect(error);
                    core::retain_failure(result.first_numerical_failure, error, "two-density correction");
                }
            }
            if (!moved) throw std::domain_error("two-density rows did not contract");
        }
        throw BudgetExhausted("two-density iteration limit");
    } catch (const BudgetExhausted& error) {
        result.message = error.what();
        reject_elapsed(result, scope, limits);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(result.first_numerical_failure, error, "two-density attempt");
        result.message = error.what();
        refuse(result);
    }
    result.convergence.iterations = result.iterations;
    result.convergence.evaluations = result.evaluations;
    return result;
}

EquilibriumResult solve_saturation(const CompiledSystem& c) {
    if (!one_component_two_density_eligible(c)) return solve_compiled(c);
    core::Scope scope("solve_saturation");
    auto result = structural_result(c, scope);
    try {
        result = continue_compiled(c, {}, scope, nullptr, {}, false, result);
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        result.failure = std::current_exception();
    }
    if (result.failure) with_failure(result.failure, [&](const std::exception& error) {
        core::retain_failure(result.first_numerical_failure, error, "saturation");
        if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error)) result.terminal_numerical_failure = failure->record;
        result.message = error.what();
        refuse(result);
    });
    if (!result.success) result = recover_from_source(c, std::move(result));
    if (result.success && result.phase_pressures.empty())
        for (const auto rho : result.molar_densities)
            result.phase_pressures.push_back(c.model->pure_isothermal(*result.temperature, 1.0 / rho).pressure);
    return result;
}

static bool free_amount_newton_eligible(const CompiledSystem& compiled, bool discovery = false) {
    const auto& p = compiled.problem;
    if (compiled.feasibility_cell() || compiled.unknown_count() != compiled.rows.size()
        || compiled.free_intensive_count != 0 || !p.temperature.is_positive() || !p.pressure.is_positive()
        || compiled.has_caloric_condition() || p.critical || p.spinodal || p.envelope || p.discovery || p.source_reference
        || compiled.has_reaction || compiled.has_ions
        || (p.phases.size() != 2 && !(discovery && p.phases.size() == 1))) return false;
    if (std::any_of(compiled.model->parameters().charge_number.begin(), compiled.model->parameters().charge_number.end(),
        [](double z) { return z != 0.0; })) return false;
    const auto& a = p.phases[0]; const auto& b = p.phases.back();
    if (!a.is_free() || !b.is_free() || a.support != b.support || (p.phases.size() == 2 && (a.support.size() < 2
        || (a.kind == PhaseKind::Vapor && b.kind == PhaseKind::Vapor)))) return false;
    for (std::size_t i = 0; i < compiled.n_feed.size(); ++i)
        if ((compiled.n_feed[i] > 0.0) != (std::find(a.support.begin(), a.support.end(), i) != a.support.end())) return false;
    return true;
}

bool discovery_newton_eligible(const CompiledSystem& compiled) {
    return !compiled.ideal && !compiled.problem.azeotrope && compiled.problem.solids.empty()
        && !std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE") && free_amount_newton_eligible(compiled, true);
}

EquilibriumResult newton_attempt(const CompiledSystem& compiled, const std::vector<double>& initial,
    const EquilibriumResult& structural, const DriverLimits* limits, std::vector<double>* attempt) {
    core::Scope scope("newton_fast_path");
    auto fast = structural;
    std::vector<double> coordinates;
    try {
        fast = run_driver(compiled, initial, structural, scope, &coordinates, limits, Attempt::Newton);
        const auto branch = fast.success ? check_density_branches(compiled, fast, {}, true, scope, limits) : BranchCheck{};
        const bool accepted = fast.success && branch.accepted;
        if (fast.success && !accepted && !core::CalculationWork::stopped())
            core::retain_failure(fast.first_numerical_failure, branch.message, "Newton admission");
        scope.probe("newton_fast_path_outcome", {static_cast<double>(fast.evaluations)}, 0,
            accepted ? "accepted" : fast.success ? "admission" : fast.message.c_str());
        if (accepted) { if (attempt) *attempt = std::move(coordinates); return fast; }
    } catch (const std::exception& error) {
        rethrow_driver_defect(error);
        core::retain_failure(fast.first_numerical_failure, error, "Newton attempt");
        scope.probe("newton_fast_path_outcome", {static_cast<double>(fast.evaluations)}, 0, error.what());
    }
    refuse(fast);
    return fast;
}

// The #565 recovery domain: a neutral nonreacting non-associating L+V boundary or TP flash on the full positive feed,
// never an azeotrope cell.
bool recovery_eligible(const CompiledSystem& compiled) {
    if (compiled.ideal) return false;
    const auto& p = compiled.problem;
    const auto components = compiled.model->parameters().component_count();
    return (newton_eligible(compiled) || free_amount_newton_eligible(compiled)) && p.phases[0].kind != p.phases[1].kind
        && !p.source_reference && !p.azeotrope && compiled.model->parameters().site_component.empty()
        && p.phases[0].support.size() == components && p.phases[1].support.size() == components
        && std::all_of(compiled.n_feed.begin(), compiled.n_feed.end(), [](double n) { return n > 0.0; });
}

EquilibriumResult continue_compiled(const CompiledSystem& declared, const std::optional<EquilibriumResult>& start,
    core::Scope& scope, const DriverLimits* limits, std::shared_ptr<const OptimizerState> warm,
    bool recover, const EquilibriumResult& structural, StageWork stages,
    std::optional<std::vector<double>> original, std::shared_ptr<const EquilibriumResult> rejected, bool select_endpoint,
    EquilibriumAttemptReporting reporting) {
    std::optional<CompiledSystem> selected_crossing;
    if (declared.problem.spinodal && start && start->has_state() && start->spinodal && start->belongs_to(*declared.model)
        && start->declaration && start->declaration->spinodal && valid_previous_phase(*start, 0, declared.component_count())
        && declaration_difference(*start->declaration, declared.problem).empty()) {
        SpinodalSearch scan;
        try { selected_crossing = spinodal_corrector(declared, limits, start->molar_densities[0], &start->spinodal->search, scan); }
        catch (const std::exception& error) {
            rethrow_driver_defect(error);
            return spinodal_search_failure(declared, structural, error.what(), &scan);
        }
    }
    const auto& compiled = selected_crossing ? *selected_crossing : declared;
    const auto& model = *compiled.model;
    const bool pure_source = start && start->success && limits && limits->recovery && one_component_two_density_eligible(compiled);
    const bool use_start = pure_source || (start.has_value() && usable_start(compiled, *start));
    // A previous result that start_point copies replaces the start's composition; skip its speciation.
    const bool copied = start.has_value() && start->phase_count == compiled.problem.phases.size()
        && valid_previous_phase(*start, 0, model.parameters().component_count());
    auto cold = start && !use_start ? std::make_optional(compiled) : std::nullopt;
    if (cold && start->phase_count == cold->problem.phases.size()) {
        for (std::size_t phase = 0; phase < start->phase_count; ++phase) {
            if (valid_previous_phase(*start, phase, model.parameters().component_count()))
                cold->problem.phases[phase].declared_composition_guess = false;
        }
    }
    const bool prescribed = compiled.problem.prescribed_liquid_composition.has_value();
    auto liquid_start = start || original || warm ? std::nullopt : zero_pinned_liquid_start(compiled, scope, limits, stages);
    auto seeded = start || original || liquid_start ? std::nullopt : speciated_start(compiled, limits, stages, true);
    if (prescribed && use_start) seeded = start_point(compiled, *start, compiled.generic_point());
    EquilibriumResult result;
    std::optional<core::Convergence> limit_record;
    bool admission_refused = false;
    const auto admit_branches = [&](EquilibriumResult& candidate, core::Scope& trace) {
        BranchCheck branches;
        try {
            branches = compiled.mode_count ? admit_null_mode(compiled, candidate)
                : check_density_branches(compiled, candidate, {}, true, trace, limits);
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            branches.message = std::string("density branch admission failed: ") + error.what();
        }
        if (!branches.accepted) {
            candidate.message = branches.message;
            refuse(candidate);
        }
        return branches.accepted;
    };
    // The speciated seed when there is one; the caller's start alone or after the seed's failure.
    for (int attempt = seeded ? 0 : 1; attempt < 2 && !result.success && !core::CalculationWork::stop_at("next start"); ++attempt) {
        stages.add(result);  // a failed seeded attempt
        std::vector<double> initial;
        if (original) initial = *original;
        else if (attempt == 0) {
            initial = std::move(*seeded);
        } else if (liquid_start) {
            initial = std::move(*liquid_start);
        } else {
            try { initial = use_start && !prescribed ? compiled.generic_point() : boundary_start(cold ? *cold : compiled, !copied, limits, &stages); }
            catch (const std::exception& error) {
                rethrow_driver_defect(error);
                core::retain_failure(stages.first_numerical_failure, error, "solve initialization");
                if (compiled.problem.spinodal && compiled.spinodal_diagnostics()) {
                    result = spinodal_search_failure(compiled, structural, error.what());
                    return std::move(stages).select(std::move(result));
                }
                result = structural;
                result.limit_record = limit_record;
                stages.report_observations(result);
                result.message = error.what();
                result.failure = std::current_exception();
                return result;
            }
            if (start.has_value() && !prescribed) initial = start_point(compiled, *start, std::move(initial));
            if (pure_source) {
                const double shift = std::log(model.packing_fraction_coefficient(compiled.seed_temperature(), {1.0})
                    / model.packing_fraction_coefficient(*start->temperature, {1.0}));
                for (const auto& phase : compiled.shape) initial[phase.volume] += shift;
            }
        }
        const bool reduced = one_component_two_density_eligible(compiled);
        if (!original && (reduced || newton_eligible(compiled)
            || (!warm && !std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE") && free_amount_newton_eligible(compiled)))) {
            auto fast = reduced ? one_component_two_density_attempt(compiled, initial, structural, scope, limits)
                                : newton_attempt(compiled, initial, structural, limits);
            if (fast.success) {
                fast.rejected_reduction = rejected;
                return std::move(stages).select(std::move(fast));
            }
            stages.add(fast);
            if (reduced) rejected = std::make_shared<const EquilibriumResult>(std::move(fast));
        }
        result = run_driver(compiled, std::move(initial), structural, scope, nullptr, limits, Attempt::Cold, warm, false, false, Retry::None, reporting);
        if (!result.success) retain_limit(limit_record, solve_refusal(result));
        if (result.failure && attempt == 0) continue;  // the seeded attempt's failure falls back to the declared start
        if (result.failure) {
            std::move(stages).report(result);
            result.rejected_reduction = rejected;
            result.limit_record = std::move(limit_record);
            return result;
        }
        if (result.success && !admit_branches(result, scope)) admission_refused = true;
    }
    if (!result.declaration) result = structural;
    std::move(stages).report(result);
    const bool retry = result.retry == Retry::PhysicalAmounts && !admission_refused;
    const auto vanished_phase = result.topology_event == TopologyEvent::PhaseDisappeared ? result.topology_phase : std::nullopt;
    auto primary_disappearance = retry && vanished_phase ? std::make_optional(result) : std::nullopt;
    const auto vanished = result.vanished_composition;
    result = recover_physical_amounts(compiled, std::move(result), retry,
        scope, original ? &*original : nullptr, limits, nullptr, true, nullptr, 0, nullptr, Work::Accumulated, reporting);
    if (!result.success) retain_limit(limit_record, solve_refusal(result));
    if (!result.success) result.limit_record = std::move(limit_record);
    result.rejected_reduction = rejected;
    // ALG-EQUILIBRIUM recovery work: its own caps, within any caller remainder.
    const auto allowance = [&] {
        const auto cap = static_cast<std::size_t>(policy::EQUILIBRIUM_RECOVERY_WORK.value);
        const auto left = limits ? limits->iterations - std::min(limits->consumed, limits->iterations) : cap;
        const auto deadline = limits ? limits->deadline : std::chrono::steady_clock::time_point::max();
        return DriverLimits::recovery_allowance(deadline, std::min(cap, left));
    };
    // ALG-STABILITY: a vanished declared phase at fixed T and P is named from the surviving declaration under that
    // allowance. The reservoir may follow a conserved transfer to the declared split.
    const auto retry_phase = result.topology_event == TopologyEvent::PhaseDisappeared ? result.topology_phase : std::nullopt;
    const auto can_test_phase = [&](std::size_t phase) {
        return recover || (retry && select_endpoint && start && !limits && reservoir_applicable(compiled, phase));
    };
    const auto phase = vanished_phase && can_test_phase(*vanished_phase) ? vanished_phase : retry_phase;
    const auto test_vanished_phase = [&](std::size_t trial_phase) {
        auto probe = allowance();
        auto report = vanished_phase_stability(compiled, trial_phase, probe,
            trial_phase == vanished_phase ? vanished : std::vector<double>{}, result);
        if (limits) limits->consumed += probe.consumed;
        const bool restore_primary = !result.success && primary_disappearance && trial_phase == vanished_phase
            && trial_phase != retry_phase && report.no_descent_in_trial_set;
        if (restore_primary) {
            auto& primary = *primary_disappearance;
            primary.iterations = result.iterations;
            primary.evaluations = result.evaluations;
            primary.hessian_calls = result.hessian_calls;
            primary.limit_record = std::move(result.limit_record);
            StageWork::publish_observations(result, primary);
            primary.message += "; physical-mol retry: " + result.message;
            result = std::move(primary);
        }
        // Driver plus tangent-plane work, as the report keeps them; the original solve's work is the remainder.
        auto& w = report.work;
        result.iterations += static_cast<std::size_t>(w["iterations"] + w["trial_tangent_plane_iterations"]);
        result.evaluations += static_cast<std::size_t>(w["evaluations"] + w["trial_tangent_plane_evaluations"]);
        result.hessian_calls += static_cast<std::size_t>(w["hessian_calls"] + w["trial_tangent_plane_hessian_evaluations"]);
        const bool selected_report = result.success || restore_primary || !retry_phase || trial_phase == retry_phase;
        if (selected_report) {
            result.message += "; " + report.message;
            result.vanished_phase_stability = std::make_shared<const StabilityReport>(std::move(report));
        } else {
            result.message += "; trial search for " + compiled.problem.phases[trial_phase].name + ": " + report.message;
        }
        return selected_report;
    };
    if (!result.success && phase && compiled.problem.phases.size() > 1 && !compiled.problem.temperature.free && !compiled.problem.pressure.free
        && !compiled.ideal && !model.parameters().ideal_gas && compiled.problem.solids.empty() && can_test_phase(*phase)) {
        if (!test_vanished_phase(*phase) && retry_phase && can_test_phase(*retry_phase))
            test_vanished_phase(*retry_phase);
    }
    if (result.success || !recover || one_component_two_density_eligible(compiled) || admission_refused || (limits && (limits->expired() || limits->iterations_spent()))
        || !recovery_eligible(compiled) || result.retry != Retry::Source) return result;
    // Neutral recovery: both causes and all work are kept.
    auto work = allowance();
    // ALG-STABILITY (#987): after coalescence at fixed T and P, the finite trial search under the same allowance
    // construction; no descent in it ends the solve without recovery. It is not a global stability certificate.
    if (result.topology_event == TopologyEvent::PhasesCoalesced && !compiled.problem.temperature.free
        && !compiled.problem.pressure.free && !model.parameters().ideal_gas && compiled.problem.solids.empty()) {
        auto probe = work;  // the same allowance construction; recovery's remainder shrinks by its use below
        result.recovery_stability = std::make_shared<const StabilityReport>(recovery_stability(compiled, probe));
        if (limits) limits->consumed += probe.consumed;
        if (limits) work.iterations = std::min(work.iterations, limits->iterations - limits->consumed);
        result.iterations += probe.consumed;
        result.evaluations += probe.evaluations;
        result.hessian_calls += probe.hessian_calls;
        result.message += "; " + result.recovery_stability->message;
        if (result.recovery_stability->no_descent_in_trial_set) {
            result.message += "; not a global stability certificate: a split outside this finite trial set is not excluded; recovery not run";
            return result;
        }
    }
    auto recovered = recover_from_source(compiled, work);
    StageWork history;
    history.add(result);
    history.observe(recovered);
    history.add_counts(work.consumed, work.evaluations, work.hessian_calls);
    if (limits) limits->consumed += work.consumed;
    if (recovered.success) {
        recovered.rejected_reduction = rejected;
        recovered.recovery_stability = result.recovery_stability;
        recovered.message += "; recovered after: " + result.message;
        result = std::move(recovered);
    } else result.message += "; recovery: " + recovered.message;
    std::move(history).publish(result);
    return result;
}

// Reduced temperature and packing starts; coefficients are initialization heuristics (ALG-EQUILIBRIUM).
static std::vector<std::array<double, 2>> critical_seed_scales(const HelmholtzModel& model) {
    const auto& p = model.parameters();
    const double theta = p.dispersion_energy_over_k[0], base = theta * (1 + 0.35 * p.segment_count[0]);
    double energy = 0;
    for (std::size_t i = 0; i < p.association_active.size(); ++i)
        if (p.association_active[i] && p.association_volume[i] > 0) energy = std::max(energy, p.association_energy_over_k[i]);
    std::vector<std::array<double, 2>> seeds{{4 * theta, 0.025}, {3 * theta, 0.04}, {base, 0.12}, {1.5 * base, 0.072}};
    if (energy > 0) {
        const double associated = std::max(base, energy / 4);
        seeds.push_back({associated, 0.025});
        seeds.push_back({associated, 0.12});
    }
    return seeds;
}

// One driver, finite physical starts, and no selection between distinguishable critical candidates.
static EquilibriumResult recover_critical(const CompiledSystem& compiled, EquilibriumResult original, core::Scope& scope) {
    auto search = std::make_shared<CriticalSearch>();
    search->seeds.push_back({compiled.seed_temperature(), compiled.problem.critical->density_guess_mol_per_m3});
    search->results.push_back(original);
    search->added_work.push_back({0, 0, 0});
    const auto seeds = critical_seed_scales(*compiled.model);
    search->scheduled = seeds.size();
    const auto cap = static_cast<std::size_t>(policy::EQUILIBRIUM_RECOVERY_WORK.value);
    auto work = DriverLimits::recovery_allowance(std::chrono::steady_clock::time_point::max(), cap);
    StageWork stages;
    stages.add(original);
    bool comparable = true;
    for (const auto& seed : seeds) {
        if (work.expired() || work.caps_spent()) break;
        auto declaration = compiled.problem;
        declaration.temperature = FreeValue::variable(seed[0]);
        declaration.critical->mode_guess.clear();
        EquilibriumResult result;
        double rho = NAN;
        try {
            rho = seed[1] / compiled.model->packing_fraction_coefficient(seed[0], compiled.feed_composition);
            declaration.critical->density_guess_mol_per_m3 = rho;
            const auto cell = compile_problem(*compiled.model, declaration);
            result = try_solve_compiled(cell, {}, &scope, &work);
            if (result.failure) with_failure(result.failure, [&](const std::exception& error) {
                core::retain_failure(result.first_numerical_failure, error, "critical start");
                result.message = std::string("; critical start: ") + error.what(); });
            if (result.success && work.spend(work.evaluations, work.evaluation_cap) && !work.expired()) {
                result.numerical_estimates = equilibrium_numerical_estimates(cell, result);
                work.check();
            }
        } catch (const std::exception& error) {
            rethrow_driver_defect(error);
            core::retain_failure(result.first_numerical_failure, error, "critical start");
            result.message += std::string("; critical start: ") + error.what();
        }
        stages.observe(result);
        search->seeds.push_back({seed[0], rho});
        search->results.push_back(std::move(result));
        search->added_work.push_back({work.consumed, work.evaluations, work.hessian_calls});
        const auto index = search->results.size() - 1;
        const auto& current = search->results.back();
        if (!current.has_state()) continue;
        const auto& estimate = current.numerical_estimates;
        if (!estimate || !estimate->cause.empty() || !estimate->temperature.resolved || !estimate->pressure.resolved
            || estimate->densities.empty() || !estimate->densities[0].resolved) comparable = false;
        if (!search->selected) search->selected = index;
        if (!comparable) continue;
        const auto& b = *estimate;
        const auto agrees = [](equilibrium::Quantity quantity, double x, double y, const equilibrium::NumericalEstimate& ex, const equilibrium::NumericalEstimate& ey) {
            return equilibrium::compare_equilibrium_quantity(quantity, x, y, 0, ex, ey, {}, equilibrium::ComparisonMode::EstimatedError).judgment != "failed";
        };
        for (std::size_t i = 1; comparable && i < index; ++i) {
            const auto& previous = search->results[i];
            if (!previous.has_state()) continue;
            const auto& a = *previous.numerical_estimates;
            comparable = agrees(equilibrium::Quantity::Linear, *previous.temperature, *current.temperature, a.temperature, b.temperature)
                && agrees(equilibrium::Quantity::Linear, *previous.pressure, *current.pressure, a.pressure, b.pressure)
                && agrees(equilibrium::Quantity::Positive, previous.molar_densities[0], current.molar_densities[0], a.densities[0], b.densities[0]);
        }
    }
    search->budget_exhausted = work.expired() || work.caps_spent();
    if (!comparable) search->selected.reset();
    auto result = search->selected ? search->results[*search->selected] : std::move(original);
    if (!search->selected) { refuse(result); }
    result.message += search->selected ? "; finite critical start search" : "; critical starts unresolved or no admitted candidate";
    if (search->budget_exhausted) result.message += "; critical start allowance exhausted";
    result.iterations = work.consumed;
    result.evaluations = work.evaluations;
    result.hessian_calls = work.hessian_calls;
    std::move(stages).report(result);
    result.critical_search = std::move(search);
    return result;
}

EquilibriumResult try_solve_compiled(const CompiledSystem& compiled, const std::optional<EquilibriumResult>& start,
                                 core::Scope* outer, const DriverLimits* limits, std::shared_ptr<const OptimizerState> warm,
                                 bool recover, bool select_endpoint, EquilibriumAttemptReporting reporting) {
    std::optional<core::Scope> own;
    auto& scope = outer != nullptr ? *outer : own.emplace("solve_equilibrium");
    if (compiled.ideal && start) throw std::invalid_argument("ideal previous-result starts unsupported before calculation");
    if (warm && (!compiled.model || warm->model != compiled.model->identity())) warm.reset();
    const EquilibriumResult structural = structural_result(compiled, scope);
    if (!compiled.feasible) return structural;
    if (compiled.ideal) return run_driver_once(compiled, compiled.generic_point(), structural, scope,
        nullptr, limits, Attempt::Cold, {}, false, false);
    const bool automatic_recovery = recover && !limits && !start && !warm && !std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE");
    const bool pure_recovery = automatic_recovery && one_component_two_density_eligible(compiled);
    const bool critical = recover && !start && !limits && !warm && compiled.problem.critical
        && compiled.n_feed.size() == 1 && !std::getenv("EPCSAFT_IPOPT_OPTIONS_FILE");
    auto result = [&] {
        try { return continue_compiled(compiled, start, scope, limits, std::move(warm), recover, structural, {}, std::nullopt, {}, select_endpoint, reporting); }
        catch (const std::exception& error) {
            rethrow_driver_defect(error);
            auto failed = structural;
            failed.message = error.what();
            failed.failure = std::current_exception();
            return failed;
        }
    }();
    if (pure_recovery || (automatic_recovery && compiled.has_reaction && result.retry == Retry::Source)) {
        if (result.failure) with_failure(result.failure, [&](const std::exception& error) {
            core::retain_failure(result.first_numerical_failure, error, "saturation initialization");
            if (const auto* failure = dynamic_cast<const core::ConvergenceFailure*>(&error)) result.terminal_numerical_failure = failure->record;
            refuse(result);
            if (!result.last_full_evaluation) result.convergence.residual = std::numeric_limits<double>::quiet_NaN();
        });
        return recover_from_source(compiled, std::move(result));
    }
    if (critical && result.failure) with_failure(result.failure, [&](const std::exception& error) {
        core::retain_failure(result.first_numerical_failure, error, "critical initialization"); });
    return critical && !result.success ? recover_critical(compiled, std::move(result), scope) : result;
}

EquilibriumResult solve_compiled(const CompiledSystem& compiled) { return solve_compiled(compiled, std::nullopt); }

EquilibriumResult solve_compiled(const CompiledSystem& compiled, const std::optional<EquilibriumResult>& start,
                                 core::Scope* outer, const DriverLimits* limits, std::shared_ptr<const OptimizerState> warm,
                                 bool recover, bool select_endpoint, EquilibriumAttemptReporting reporting) {
    auto result = try_solve_compiled(compiled, start, outer, limits, std::move(warm), recover, select_endpoint, reporting);
    if (result.failure) std::rethrow_exception(result.failure);
    return result;
}

EquilibriumStartsResult solve_equilibrium_starts(const HelmholtzModel& model,
    const EquilibriumProblem& problem, const std::vector<EquilibriumStart>& starts,
    const EquilibriumWorkLimits& limits) {
    core::Scope scope("solve_equilibrium_starts");
    using Clock = std::chrono::steady_clock;
    const auto begun = Clock::now();
    const auto deadline_at = [](Clock::time_point now, const std::optional<double>& seconds) {
        if (seconds && (!std::isfinite(*seconds) || *seconds < 0.0))
            throw std::invalid_argument("work seconds must be finite and nonnegative");
        if (!seconds || *seconds >= std::chrono::duration<double>(Clock::time_point::max() - now).count())
            return Clock::time_point::max();
        return now + std::chrono::duration_cast<Clock::duration>(std::chrono::duration<double>(*seconds));
    };
    const auto deadline = deadline_at(begun, limits.seconds);
    deadline_at(begun, limits.attempt_seconds);  // validate even an unattempted set
    EquilibriumStartsResult out;
    std::optional<std::size_t> first_published;
    out.results.resize(starts.size()); out.causes.assign(starts.size(), "unattempted");
    out.attempt_seconds.resize(starts.size(), 0.0);
    const auto exhausted = [&] { return Clock::now() >= deadline
        || (limits.iterations && out.iterations >= *limits.iterations); };
    std::optional<CompiledSystem> retained;
    if (!exhausted()) {
        auto& compiled = retained.emplace(compile_problem(model, problem));
        const auto declaration = compiled.declaration();
        for (const auto& seed : starts) if (seed.previous) {
            const auto& old = *seed.previous;
            if (!old.declaration || old.model_identity != model.identity())
                throw std::invalid_argument("previous start model/parameters or declaration differs");
            if (const auto difference = declared_state_difference(*old.declaration, declaration); !difference.empty())
                throw std::invalid_argument("previous start: " + difference);
        }
        for (std::size_t i = 0; i < starts.size(); ++i) {
            if (exhausted() || (limits.attempts && i >= *limits.attempts)) { out.budget_exhausted = true; break; }
            core::Scope scope("equilibrium_start_attempt");
            scope.probe("declared_start_index", static_cast<double>(i));
            const auto& seed = starts[i];
            const auto attempt_begun = Clock::now();
            DriverLimits work{std::min(limits.attempt_iterations.value_or(static_cast<std::size_t>(policy::EQUILIBRIUM_MAX_ITERATIONS.value)),
                limits.iterations ? *limits.iterations - out.iterations : std::numeric_limits<std::size_t>::max()),
                std::min(deadline, deadline_at(Clock::now(), limits.attempt_seconds))};
            if (work.iterations == 0 || work.expired()) { out.causes[i] = "attempt budget exhausted"; continue; }
            std::optional<EquilibriumResult> audit;
            StageWork stages;
            try {
                auto initial = seed.coordinates;
                const auto check = [](bool ok, const std::string& text) { if (!ok) throw std::domain_error(text); };
                const auto field = [](const std::string& text) { return "invalid declared seed: " + text; };
                check((initial.empty() && !seed.previous) || (seed.compositions.empty() && seed.packing_fractions.empty()
                    && seed.amounts.empty() && !seed.temperature && !seed.pressure && !(seed.previous && !initial.empty())),
                    field("coordinates or a previous state exclude every other seed field"));
                if (seed.previous) { check(seed.previous->has_state(), field("previous state has no solved state")); initial = seed.previous->coordinates; }
                else if (initial.empty()) {
                    auto seeded = compiled;
                    check(seed.compositions.empty() || seed.compositions.size() == compiled.problem.phases.size(),
                          field("compositions: one entry per declared phase"));
                    check(seed.packing_fractions.empty() || seed.packing_fractions.size() == compiled.problem.phases.size(),
                          field("packing_fractions: one entry per declared phase"));
                    check(seed.amounts.empty() || seed.amounts.size() == compiled.problem.phases.size(),
                          field("amounts: one entry per declared phase"));
                    // Complete: the seed supplies every coordinate the plain solve's cold start would generate.
                    bool uncomposed = true, complete = (!seed.amounts.empty() || compiled.problem.phases.size() == compiled.pinned_count)
                        && (seed.temperature || !problem.temperature.free) && (seed.pressure || !problem.pressure.free);
                    const auto composed = [&](std::size_t p) { return !seed.compositions.empty() && !seed.compositions[p].empty(); };
                    const auto packed = [&](std::size_t p) { return !seed.packing_fractions.empty() && seed.packing_fractions[p]; };
                    for (std::size_t p = 0; p < seeded.problem.phases.size(); ++p) {
                        auto& phase = seeded.problem.phases[p];
                        if (composed(p)) {
                            check(seed.compositions[p].size() == compiled.declared_supports[p].size()
                                  && std::all_of(seed.compositions[p].begin(), seed.compositions[p].end(), [](double x) { return std::isfinite(x) && x >= 0.0 && x <= 1.0; }),
                                  field("composition for phase " + phase.name + ": one fraction in [0, 1] per declared species"));
                            phase.composition_guess = seed.compositions[p];
                            phase.declared_composition_guess = false;
                            restrict_composition_guess(phase, compiled.declared_supports[p]);
                        }
                        check(!model.parameters().ideal_gas || !packed(p), "ideal-gas packing seeds are undefined");
                        if (packed(p)) phase.packing_guess = seed.packing_fractions[p];
                        check(phase.composition_guess.empty() || phase.composition_guess.size() == phase.support.size(),
                              field("composition for phase " + phase.name + " does not match its species support"));
                        for (const double x : phase.composition_guess)
                            check(std::isfinite(x) && x > 0.0 && x <= 1.0,
                                  "composition for phase " + phase.name + " is outside the admitted range");
                        check(!phase.packing_guess || admitted_packing_fraction(*phase.packing_guess),
                              "packing for phase " + phase.name + " is outside the admitted range");
                        if (!seed.amounts.empty() && (!std::isfinite(seed.amounts[p]) || seed.amounts[p] < 0.0
                            || (phase.is_pinned() && seed.amounts[p] != compiled.phase_amount(phase))))
                            throw std::domain_error("amount for phase " + phase.name + " is nonfinite, negative or conflicts with its pin");
                        complete = complete && composed(p) && packed(p);
                        uncomposed = uncomposed && !composed(p);
                    }
                    if (seed.temperature) { check(problem.temperature.free, field("temperature seed on a fixed temperature")); seeded.problem.temperature = FreeValue::variable(*seed.temperature); }
                    if (seed.pressure) { check(problem.pressure.free, field("pressure seed on a fixed pressure")); seeded.problem.pressure = FreeValue::variable(*seed.pressure); }
                    work.check("elapsed work budget exhausted in initialization");
                    auto speciated = complete || !uncomposed ? std::nullopt : speciated_start(seeded, &work, stages);
                    std::vector<bool> packings(seeded.problem.phases.size());
                    for (std::size_t p = 0; p < packings.size(); ++p) packings[p] = packed(p);
                    initial = complete ? seeded.generic_point() : speciated ? std::move(*speciated)
                        : boundary_start(seeded, uncomposed, &work, &stages, packings);
                    for (std::size_t p = 0; p < seeded.problem.phases.size(); ++p) {
                        const auto& phase = seeded.problem.phases[p];
                        const auto& layout = seeded.shape[p];
                        if (composed(p)) for (std::size_t j = 0; j < layout.x.size(); ++j)
                            initial[layout.x[j]] = std::log(phase.composition_guess[j]);
                        if (layout.amount && !seed.amounts.empty()) initial[*layout.amount] = seed.amounts[p];
                        if (packed(p)) initial[layout.volume] = std::log(*phase.packing_guess);
                    }
                    auto cursor = compiled.primal_size - compiled.free_intensive_count;
                    if (problem.temperature.free) { if (seed.temperature) initial[cursor] = *seed.temperature; ++cursor; }
                    if (problem.pressure.free && seed.pressure) initial[cursor] = *seed.pressure;
                }
                if (work.consumed >= work.iterations) throw std::runtime_error("iteration budget exhausted by the seed solves");
                check(initial.size() == compiled.unknown_count() && all_numeric(initial), field("coordinates: one finite value per unknown"));
                for (std::size_t p = 0; p < compiled.shape.size(); ++p) {
                    const auto& layout = compiled.shape[p];
                    const auto& name = compiled.problem.phases[p].name;
                    for (const auto i : layout.x)
                        if (!(std::exp(initial[i]) > 0.0)) throw std::domain_error(field("composition coordinate for phase " + name + " is not positive"));
                    if (layout.amount && initial[*layout.amount] < 0.0)
                        throw std::domain_error(field("amount for phase " + name + " is negative"));
                    const double eta = std::exp(initial[layout.volume]);
                    if (!(model.parameters().ideal_gas ? std::isfinite(eta) && eta > 0.0 : admitted_packing_fraction(eta)))
                        throw std::domain_error(field("packing for phase " + name + " is outside the admitted range"));
                }
                for (auto j = compiled.primal_size - compiled.free_intensive_count; j < compiled.primal_size; ++j)
                    check(initial[j] > 0.0, field("free temperature or pressure is not positive"));
                audit = structural_result(compiled, scope);
                audit->convergence.residual = std::numeric_limits<double>::quiet_NaN();
                if (compiled.feasible) audit = run_driver(compiled, std::move(initial), std::move(*audit), scope, nullptr, &work);
                if (audit->failure) std::rethrow_exception(audit->failure);  // the attempt's one failure handler below
                std::move(stages).report(*audit);
                auto& result = *audit;
                if (work.expired()) { result.message += "; elapsed work budget exhausted";
                    reject_elapsed(result, scope); }
                if (result.success) {
                    BranchCheck branch;
                    try {
                        branch = compiled.mode_count ? admit_null_mode(compiled, result)
                              : check_density_branches(compiled, result, {}, true, scope, &work);
                        if (!branch.accepted || work.expired()) {
                            result.message = (work.expired() ? "elapsed work budget exhausted in admission" : branch.message) + "; driver: " + result.message;
                            if (work.expired()) reject_elapsed(result, scope); else refuse(result);
                        }
                    } catch (const std::exception& error) {
                        rethrow_driver_defect(error);
                        const bool budget = dynamic_cast<const BudgetExhausted*>(&error);
                        result.message = std::string(budget ? "elapsed work budget exhausted in admission" : error.what()) + "; driver: " + result.message;
                        if (budget) reject_elapsed(result, scope); else refuse(result);
                    }
                }
                scope.finish(result.convergence);
                out.causes[i] = result.message;
                out.results[i] = std::move(audit);
                if (out.results[i]->success) {
                    if (out.results[i]->requested_tolerance_met.value_or(false)) out.selected = i;
                    else if (!first_published) first_published = i;
                }
            } catch (const std::exception& error) {
                rethrow_driver_defect(error);
                const bool budget = dynamic_cast<const BudgetExhausted*>(&error);
                out.causes[i] = std::string(audit ? "driver/post-driver: " : "initialization: ") + error.what();
                if (budget) out.causes[i] += "; elapsed deadline exhausted";
                if (audit) { audit->message = out.causes[i]; std::move(stages).report(*audit);
                    if (budget) reject_elapsed(*audit, scope); else refuse(*audit);
                    out.results[i] = std::move(audit); }
            }
            if (out.results[i]) for (auto& rank : out.results[i]->rank_records)
                if (rank.first_conditioning_warning && !rank.first_conditioning_warning->attempt) (rank.first_conditioning_warning = std::make_shared<core::ConditioningObservation>(*rank.first_conditioning_warning))->attempt = i;
            out.iterations += work.consumed;
            out.attempt_seconds[i] = std::chrono::duration<double>(Clock::now() - attempt_begun).count();
            if (out.selected) break;
        }
    } else out.budget_exhausted = true;
    out.budget_exhausted = out.budget_exhausted || (!out.selected && exhausted());
    if (!out.selected) out.selected = first_published;
    out.seconds = std::chrono::duration<double>(Clock::now() - begun).count();
    out.overrun_seconds = limits.seconds ? std::max(0.0, out.seconds - *limits.seconds) : 0.0;
    if (limits.attempt_seconds) for (const double t : out.attempt_seconds)
        out.overrun_seconds = std::max(out.overrun_seconds, t - *limits.attempt_seconds);
    if (scope.diagnostics_on() && retained) for (std::size_t i = 0; i < out.results.size(); ++i)
        if (out.results[i]) observe_endpoint(model, &*retained, *out.results[i], scope, i);
    return out;
}

EquilibriumResult solve_equilibrium_from_coordinates(
    const HelmholtzModel& model, const EquilibriumProblem& request, const std::vector<double>& coordinates,
    std::vector<double>* attempt, const DriverLimits* limits, std::shared_ptr<const OptimizerState> warm
) {
    const auto compiled = compile_problem(model, request);
    return solve_equilibrium_from_coordinates(compiled, coordinates, attempt, limits, std::move(warm));
}

EquilibriumResult solve_equilibrium_from_coordinates(
    const CompiledSystem& compiled, const std::vector<double>& coordinates, std::vector<double>* attempt,
    const DriverLimits* limits, std::shared_ptr<const OptimizerState> warm
) {
    core::Scope scope("solve_equilibrium");
    EquilibriumResult result = structural_result(compiled, scope);
    if (!compiled.feasible) return result;
    if (coordinates.size() != compiled.unknown_count() || !all_numeric(coordinates))
        throw std::invalid_argument("continuation coordinates do not match the compiled layout");
    return run_driver(compiled, coordinates, std::move(result), scope, attempt, limits, Attempt::Cold, std::move(warm), true);
}

}  // namespace epcsaft::equilibrium
